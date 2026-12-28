//! --mode mtdna：mtDNA VCF → 比对 FASTA。
//!
//! - 比对列 = rCRS 16569 个位置删去 mask 位置（默认 15 个，可用 --extra-mask 追加）；
//! - 只用 SNV 记录（REF 与所有 ALT 都是 1 个字符，ALT 为 `.` 也算），indel 丢弃；
//! - 所有 SNV 的 REF 必须与 rCRS 相符，否则中止；
//! - 基因型：单倍体按纯合处理；两个等位基因文本相同且为大写 A/C/G/T → 该碱基，否则（缺失、杂合、
//!   `*`、小写、IUPAC 码、下标超出 ALT 数）→ N；
//! - 行尾 CRLF 与 LF 均可；
//! - VCF 中没有记录（或只有 indel 记录）的列填 rCRS 碱基；同一 POS 有多条 SNV 记录时以最后一条为准；
//! - 指定 -S 时按名单顺序输出（允许重复），否则按 VCF 样本顺序。
//! - 只保存与 rCRS 不同的基因型（稀疏），写出时逐批样本由模板序列打补丁生成。

use crate::{
    cli::Cli,
    reader::{BufferSizes, ChunkReader},
    ui::Ui,
    writer::{self, Batches},
};
use anyhow::{anyhow, bail, Context, Result};
use rayon::prelude::*;
use std::{borrow::Cow, path::Path};

const BUFFERS: BufferSizes = BufferSizes {
    batch: 32 << 20,
    compressed: 8 << 20,
};

const MT_LENGTH: usize = 16569;
/// 内置 rCRS (NC_012920.1)，编译期去掉标题和换行，运行时直接借用，无需读文件或解析
static RCRS: [u8; MT_LENGTH] = embedded_rcrs(include_bytes!("../../data/rcrs.fasta"));

/// 序列长度不是 16569 时编译失败。
const fn embedded_rcrs(fasta: &[u8]) -> [u8; MT_LENGTH] {
    let mut seq = [0; MT_LENGTH];
    let (mut i, mut n, mut header) = (0, 0, false);
    while i < fasta.len() {
        match fasta[i] {
            b'>' => header = true,
            b'\n' => header = false,
            b'\r' => {}
            base if !header => {
                seq[n] = base.to_ascii_uppercase();
                n += 1;
            }
            _ => {}
        }
        i += 1;
    }
    assert!(n == MT_LENGTH);
    seq
}

/// rCRS 3107 为占位 N
const PLACEHOLDER_POSITION: u32 = 3107;
/// 默认 mask：poly-C / AC-repeat 区
const DEFAULT_MASK_POSITIONS: [u32; 14] = [
    309, 315, 515, 516, 517, 518, 519, 520, 521, 522, 16182, 16183, 16193, 16519,
];

// --------------------------------------------------------------- 基因型编码
// 低 3 位：输出碱基 0..3 = A C G T，4 = N；以下标志位只用于统计
const F_MISSING: u8 = 1 << 3; // 第一个等位基因为 '.'
const F_HET: u8 = 1 << 4; // 两个等位基因文本不同
const F_AMBIG: u8 = 1 << 5; // 第一个等位基因不是 ACGT 也不是 '.'
const BASES: [u8; 5] = *b"ACGTN";
/// 等位基因下标超出 ALT 数时的占位文本（输出 N）
const OUT: u8 = 0;

fn base_code(c: u8) -> u8 {
    match c {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

struct Site {
    /// 等位基因文本：[REF, ALT1, ...]，均为 1 个字节
    alleles: Vec<u8>,
}

/// 解析一个样本的 GT 子字段，返回编码；不合法时返回错误说明。
#[inline]
fn gt_code(gt: &[u8], site: &Site) -> Result<u8, &'static str> {
    // 快速路径：单字符下标的二倍体
    if gt.len() == 3 && (gt[1] == b'/' || gt[1] == b'|') {
        let (x, y) = (gt[0], gt[2]);
        let na = site.alleles.len() as u8;
        let ax = match x {
            b'.' => b'.',
            b'0'..=b'9' if x - b'0' < na => site.alleles[(x - b'0') as usize],
            b'0'..=b'9' => OUT,
            _ => return Err("不是合法的 GT"),
        };
        let ay = match y {
            b'.' => b'.',
            b'0'..=b'9' if y - b'0' < na => site.alleles[(y - b'0') as usize],
            b'0'..=b'9' => OUT,
            _ => return Err("不是合法的 GT"),
        };
        return Ok(combine(ax, ay));
    }
    let mut parts = gt.split(|&c| c == b'/' || c == b'|');
    let a = parts.next().ok_or("为空")?;
    let ax = allele_text(a, site)?;
    let ay = match parts.next() {
        None => ax, // 单倍体：按纯合处理
        Some(b) => allele_text(b, site)?,
    };
    if parts.next().is_some() {
        return Err("多于两个等位基因");
    }
    Ok(combine(ax, ay))
}

fn allele_text(a: &[u8], site: &Site) -> Result<u8, &'static str> {
    if a == b"." {
        return Ok(b'.');
    }
    let d = a.strip_prefix(b"+").unwrap_or(a);
    if d.is_empty() || !d.iter().all(|c| c.is_ascii_digit()) {
        return Err("不是合法的 GT");
    }
    let mut v: usize = 0;
    for &c in d {
        v = v.saturating_mul(10).saturating_add((c - b'0') as usize);
    }
    Ok(site.alleles.get(v).copied().unwrap_or(OUT))
}

#[inline]
fn combine(x: u8, y: u8) -> u8 {
    let mut f = 0u8;
    if x == b'.' {
        f |= F_MISSING;
    } else if base_code(x) == 4 {
        f |= F_AMBIG;
    }
    if x != y {
        f |= F_HET;
        return f | 4;
    }
    f | base_code(x)
}

// --------------------------------------------------------------- 逐行解析

enum LineOut {
    /// 非 SNV（indel 等）
    Indel,
    /// REF 与 rCRS 不符
    Mismatch { pos: u32, refb: u8, obs: u8 },
    /// SNV 落在 mask 位置
    Masked,
    /// 保留的 SNV：与 rCRS 不同的 (输出样本下标 << 3 | 碱基码)
    Kept {
        pos: u32,
        exc: Vec<u32>,
        counts: [u64; 3],
    },
    /// 保留的 SNV 上基因型不合法（在 REF 检查之后报告）
    GtErr(String),
}

struct Ctx<'a> {
    reference: &'a [u8],
    masked: &'a [bool],
    n_vcf: usize,
    /// 输出样本 → VCF 样本下标
    src: &'a [u32],
    needed: &'a [bool],
}

fn parse_line(l: &[u8], line_no: u64, cx: &Ctx, codes: &mut Vec<u8>) -> Result<LineOut> {
    let e = |m: String| anyhow!("第 {} 行: {}", line_no, m);
    let mut cols: [&[u8]; 9] = [&[]; 9];
    let mut p = 0usize;
    for (k, c) in cols.iter_mut().enumerate() {
        match memchr::memchr(b'\t', &l[p..]) {
            Some(t) => {
                *c = &l[p..p + t];
                p += t + 1;
            }
            None => {
                if cx.n_vcf == 0 && k == 8 {
                    *c = &l[p..];
                    p = l.len();
                } else {
                    return Err(e(format!("列数不足（只有 {} 列）", k + 1)));
                }
            }
        }
    }
    let (refa, alt) = (cols[3], cols[4]);
    let is_snv = refa.len() == 1 && alt.split(|&c| c == b',').all(|a| a.len() == 1);
    if !is_snv {
        return Ok(LineOut::Indel);
    }
    let pos: u32 = std::str::from_utf8(cols[1])
        .ok()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| {
            e(format!(
                "POS '{}' 不是合法整数",
                String::from_utf8_lossy(cols[1])
            ))
        })?;
    if pos == 0 || pos as usize > MT_LENGTH {
        return Err(e(format!("POS {} 超出 rCRS 范围 1..{}", pos, MT_LENGTH)));
    }
    let obs = cx.reference[pos as usize - 1];
    if refa[0] != obs {
        return Ok(LineOut::Mismatch {
            pos,
            refb: refa[0],
            obs,
        });
    }
    if cx.masked[pos as usize] {
        return Ok(LineOut::Masked);
    }
    let gt_err = |m: String| {
        Ok(LineOut::GtErr(format!(
            "第 {} 行 (pos {}): {}",
            line_no, pos, m
        )))
    };

    // 等位基因：REF + ALT（ALT 为 '.' 表示没有 ALT）
    let mut alleles = vec![refa[0]];
    if alt != b"." {
        alleles.extend(alt.split(|&c| c == b',').map(|a| a[0]));
    }
    let site = Site { alleles };
    let fmt = cols[8];
    let gt_idx = match fmt.split(|&c| c == b':').position(|k| k == b"GT") {
        Some(i) => i,
        None => return gt_err("FORMAT 中没有 GT".into()),
    };

    // 逐样本解析（只解析被选中的样本）
    codes.clear();
    codes.resize(cx.n_vcf, 0);
    for j in 0..cx.n_vcf {
        if p > l.len() {
            return Err(e(format!("样本列数少于表头样本数 {}", cx.n_vcf)));
        }
        let end = memchr::memchr(b'\t', &l[p..])
            .map(|x| p + x)
            .unwrap_or(l.len());
        if cx.needed[j] {
            let field = &l[p..end];
            let mut rest = field;
            let mut sub: Option<&[u8]> = None;
            for k in 0..=gt_idx {
                match memchr::memchr(b':', rest) {
                    Some(c) => {
                        if k == gt_idx {
                            sub = Some(&rest[..c]);
                        }
                        rest = &rest[c + 1..];
                    }
                    None => {
                        if k == gt_idx {
                            sub = Some(rest);
                        }
                        break;
                    }
                }
            }
            let gt = match sub {
                Some(g) => g,
                None => return gt_err(format!("第 {} 个样本缺少 GT", j + 1)),
            };
            match gt_code(gt, &site) {
                Ok(c) => codes[j] = c,
                Err(m) => {
                    return gt_err(format!(
                        "第 {} 个样本的 GT '{}' {}",
                        j + 1,
                        String::from_utf8_lossy(gt),
                        m
                    ));
                }
            }
        }
        p = end + 1;
    }

    let rc = match obs {
        b'A' | b'C' | b'G' | b'T' | b'N' => base_code(obs),
        _ => 0xff, // 模板碱基不是 ACGTN：任何基因型都需写出
    };
    let mut exc = Vec::new();
    let mut counts = [0u64; 3];
    for (o, &s) in cx.src.iter().enumerate() {
        let c = codes[s as usize];
        counts[0] += (c & F_MISSING != 0) as u64;
        counts[1] += (c & F_HET != 0) as u64;
        counts[2] += (c & F_AMBIG != 0) as u64;
        let b = c & 7;
        if b != rc {
            exc.push(((o as u32) << 3) | b as u32);
        }
    }
    Ok(LineOut::Kept { pos, exc, counts })
}

// --------------------------------------------------------------- 主流程

fn read_reference(path: &Path) -> Result<Vec<u8>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("无法读取 {}", path.display()))?;
    let mut seq = Vec::with_capacity(MT_LENGTH);
    for line in text.lines() {
        if line.starts_with('>') {
            continue;
        }
        seq.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
    }
    if seq.len() != MT_LENGTH {
        bail!(
            "参考序列长度为 {}，期望 {}: {}",
            seq.len(),
            MT_LENGTH,
            path.display()
        );
    }
    Ok(seq)
}

pub fn run(cli: &Cli, ui: &Ui) -> Result<()> {
    let (reference, source) = match cli.reference.as_deref() {
        Some(path) => (
            Cow::Owned(read_reference(path)?),
            path.display().to_string(),
        ),
        None => (Cow::Borrowed(&RCRS[..]), "built-in NC_012920.1".to_owned()),
    };
    let mut masked = vec![false; MT_LENGTH + 1];
    for &p in DEFAULT_MASK_POSITIONS
        .iter()
        .chain([PLACEHOLDER_POSITION].iter())
        .chain(cli.extra_mask.iter())
    {
        if p == 0 || p as usize > MT_LENGTH {
            bail!("mask 位置 {} 超出 1..{}", p, MT_LENGTH);
        }
        masked[p as usize] = true;
    }
    let mask_count = masked.iter().filter(|&&x| x).count();
    ui.info(format_args!(
        "rCRS   {source}  |  {mask_count} positions masked"
    ));
    // 列号（0 起）
    let mut col_of_pos = vec![u32::MAX; MT_LENGTH + 1];
    let mut template = Vec::with_capacity(MT_LENGTH);
    for p in 1..=MT_LENGTH {
        if !masked[p] {
            col_of_pos[p] = template.len() as u32;
            template.push(reference[p - 1]);
        }
    }

    let reading = ui.read(&cli.input);
    let mut rdr = ChunkReader::open(&cli.input, BUFFERS, reading.counter())?;
    let mut buf: Vec<u8> = Vec::new();
    let mut line_no: u64 = 0;
    let mut names: Option<Vec<Vec<u8>>> = None;
    let mut out_names: Vec<Vec<u8>> = Vec::new();
    let mut src: Vec<u32> = Vec::new();
    let mut needed: Vec<bool> = Vec::new();
    // 按 POS 存放保留的 SNV（同一 POS 多条时后者覆盖前者）
    let mut sites: Vec<Option<Vec<u32>>> = vec![None; MT_LENGTH + 1];
    let (mut n_total, mut n_indel, mut n_snv, mut n_masked, mut n_kept) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut counts = [0u64; 3];
    let mut mismatches: Vec<(u32, u8, u8)> = Vec::new();
    let mut first_gt_err: Option<String> = None;

    loop {
        let eof = !rdr.next_into(&mut buf)?;
        let end = if eof {
            buf.len()
        } else {
            match memchr::memrchr(b'\n', &buf) {
                Some(p) => p + 1,
                None => continue,
            }
        };
        let data = &buf[..end];
        let mut lines: Vec<(u64, &[u8])> = Vec::new();
        let mut s = 0usize;
        while s < data.len() {
            let e = memchr::memchr(b'\n', &data[s..])
                .map(|x| s + x)
                .unwrap_or(data.len());
            let l = data[s..e].strip_suffix(b"\r").unwrap_or(&data[s..e]);
            s = e + 1;
            line_no += 1;
            if l.is_empty() {
                continue;
            }
            if l[0] == b'#' {
                if l.starts_with(b"##") {
                    continue;
                }
                if names.is_some() {
                    bail!("第 {} 行: 重复的 #CHROM 表头", line_no);
                }
                let cols: Vec<&[u8]> = l.split(|&c| c == b'\t').collect();
                if cols.len() < 9 || cols[0] != b"#CHROM" {
                    bail!("第 {} 行: 表头格式不对", line_no);
                }
                let vn: Vec<Vec<u8>> = cols[9..].iter().map(|c| c.to_vec()).collect();
                // 选择输出样本
                match &cli.samples {
                    None => {
                        src = (0..vn.len() as u32).collect();
                        out_names = vn.clone();
                    }
                    Some(path) => {
                        let text = std::fs::read(path)
                            .with_context(|| format!("无法读取 {}", path.display()))?;
                        let mut idx = std::collections::HashMap::with_capacity(vn.len());
                        for (i, n) in vn.iter().enumerate() {
                            idx.entry(n.as_slice()).or_insert(i as u32);
                        }
                        let mut missing = Vec::new();
                        for w in text
                            .split(|c| c.is_ascii_whitespace())
                            .filter(|w| !w.is_empty())
                        {
                            match idx.get(w) {
                                Some(&i) => {
                                    src.push(i);
                                    out_names.push(w.to_vec());
                                }
                                None => missing.push(String::from_utf8_lossy(w).into_owned()),
                            }
                        }
                        if !missing.is_empty() {
                            bail!(
                                "--samples 中有 {} 个名字不在 VCF 里，例如: {:?}",
                                missing.len(),
                                &missing[..missing.len().min(5)]
                            );
                        }
                    }
                }
                needed = vec![false; vn.len()];
                for &s in &src {
                    needed[s as usize] = true;
                }
                names = Some(vn);
                continue;
            }
            if names.is_none() {
                bail!("第 {} 行: 在 #CHROM 表头之前出现数据行", line_no);
            }
            lines.push((line_no, l));
        }
        if !lines.is_empty() {
            let cx = Ctx {
                reference: &reference,
                masked: &masked,
                n_vcf: names.as_ref().unwrap().len(),
                src: &src,
                needed: &needed,
            };
            let parsed: Vec<Result<LineOut>> = lines
                .par_iter()
                .map_init(Vec::new, |codes, &(ln, l)| parse_line(l, ln, &cx, codes))
                .collect();
            for r in parsed {
                n_total += 1;
                match r? {
                    LineOut::Indel => n_indel += 1,
                    LineOut::Mismatch { pos, refb, obs } => {
                        n_snv += 1;
                        mismatches.push((pos, refb, obs));
                    }
                    LineOut::Masked => {
                        n_snv += 1;
                        n_masked += 1;
                    }
                    LineOut::Kept {
                        pos,
                        exc,
                        counts: c,
                    } => {
                        n_snv += 1;
                        n_kept += 1;
                        for k in 0..3 {
                            counts[k] += c[k];
                        }
                        sites[pos as usize] = Some(exc);
                    }
                    LineOut::GtErr(m) => {
                        n_snv += 1;
                        n_kept += 1;
                        first_gt_err.get_or_insert(m);
                    }
                }
            }
        }
        buf.drain(..end);
        if eof {
            break;
        }
    }
    if names.is_none() {
        bail!("没有找到 #CHROM 表头");
    }
    if !mismatches.is_empty() {
        let ex: Vec<String> = mismatches
            .iter()
            .take(5)
            .map(|&(p, r, o)| format!("({}, '{}', '{}')", p, r as char, o as char))
            .collect();
        bail!(
            "有 {} 条 SNV 记录的 REF 与参考序列不符，例如 [{}]。这说明 VCF 与参考不是同一坐标系，已中止。",
            mismatches.len(),
            ex.join(", ")
        );
    }
    if let Some(m) = first_gt_err {
        bail!("{}", m);
    }
    reading.finish();
    let n_out = src.len();
    let gt_total = n_kept * n_out as u64;
    ui.info(format_args!(
        "Samples {}/{}  |  Alignment columns {}",
        n_out,
        names.as_ref().unwrap().len(),
        template.len()
    ));
    ui.info(format_args!(
        "Records {n_total}  |  SNVs {n_snv}  |  Kept {n_kept}  |  Indels skipped {n_indel}  |  Masked {n_masked}"
    ));
    ui.info(format_args!(
        "GT {gt_total}  |  Missing {} ({:.3}%)  |  Ambiguous {}  |  Heterozygous {}",
        counts[0],
        100.0 * counts[0] as f64 / gt_total.max(1) as f64,
        counts[2],
        counts[1]
    ));

    // ------------------------------------------------ 稀疏矩阵转为按样本 (CSR)
    let mut off = vec![0u64; n_out + 1];
    for e in sites.iter().flatten() {
        for &x in e {
            off[(x >> 3) as usize + 1] += 1;
        }
    }
    for i in 0..n_out {
        off[i + 1] += off[i];
    }
    let mut fill: Vec<u64> = off[..n_out].to_vec();
    let mut csr = vec![0u32; off[n_out] as usize];
    for (p, e) in sites.iter_mut().enumerate() {
        if let Some(v) = e.take() {
            let col = col_of_pos[p];
            for x in v {
                let o = (x >> 3) as usize;
                csr[fill[o] as usize] = (col << 3) | (x & 7);
                fill[o] += 1;
            }
        }
    }
    drop(fill);

    // ------------------------------------------------ 写出
    writer::write_fasta(&cli.output, n_out, Batches::mtdna(), ui, |s0, s1| {
        let mut out = Vec::with_capacity((s1 - s0) * (template.len() + 32));
        for o in s0..s1 {
            out.push(b'>');
            out.extend_from_slice(&out_names[o]);
            out.push(b'\n');
            let st = out.len();
            out.extend_from_slice(&template);
            for &x in &csr[off[o] as usize..off[o + 1] as usize] {
                out[st + (x >> 3) as usize] = BASES[(x & 7) as usize];
            }
            out.push(b'\n');
        }
        out
    })
}
