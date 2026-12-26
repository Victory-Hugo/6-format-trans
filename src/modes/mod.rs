//! 🧬FormatTrans 的通用 VCF / BCF 转 FASTA 模式。
//!
//! --mode plink（默认）：逐字节复现原流程
//!   plink --vcf X --recode --double-id --allow-extra-chr [--snps-only]
//!   取 PED 每个位点第一个等位基因拼接，去除行首尾空白，将序列中的 '0' 替换为 'N'。
//! --mode vcf：严格按 VCF 原始基因型输出（见 vcf.rs）。

mod arp;
pub mod fasta;
mod metadata;
pub mod mtdna;
mod nex;
mod plink;
mod rdf;
mod vcf;

use crate::{
    cli::{Cli, CompatArg, Mode},
    common::{self, Codes, Variant, VcfError},
    reader::{BufferSizes, ChunkReader},
    ui::Ui,
    writer::{self, Batches},
};
use anyhow::{bail, ensure, Context, Result};
use rayon::prelude::*;

const BUFFERS: BufferSizes = BufferSizes {
    batch: 256 << 20,
    compressed: 64 << 20,
};

pub fn run(cli: &Cli, ui: &Ui) -> Result<()> {
    let (ids, variants, stats) = load_vcf(cli, ui)?;
    ui.info(format_args!(
        "Samples {}  |  Records {}  |  Kept {}  |  Skipped {}",
        ids.len(),
        stats.records,
        variants.len(),
        stats.records - variants.len() as u64
    ));
    if stats.no_gt > 0 {
        ui.warn(format_args!(
            "Records without GT (treated as missing)  {}",
            stats.no_gt
        ));
    }
    if let Some(rdf) = stats.rdf {
        return rdf.write(cli, ui, &ids, &variants);
    }
    write_fasta(cli, &ids, &variants, ui)
}

// ------------------------------------------------------------------ 读取

struct Stats {
    records: u64,
    no_gt: u64,
    rdf: Option<rdf::Selection>,
}

/// 第 9 列（FORMAT）是否含 GT：plink 模式只看前两个字节（与 PLINK 相同），vcf 模式按键名。
fn has_gt_field(l: &[u8], plink: bool) -> bool {
    let mut p = common::skip_initial_spaces(l);
    for _ in 0..8 {
        match memchr::memchr(b'\t', &l[p..]) {
            Some(x) => p += x + 1,
            None => return true, // 列数不足：解析阶段会报错
        }
    }
    let end = memchr::memchr(b'\t', &l[p..])
        .map(|x| p + x)
        .unwrap_or(l.len());
    let fmt = &l[p..end];
    if plink {
        fmt.starts_with(b"GT")
    } else {
        fmt.split(|&c| c == b':').any(|k| k == b"GT")
    }
}

fn load_vcf(cli: &Cli, ui: &Ui) -> Result<(Vec<Vec<u8>>, Vec<Variant>, Stats)> {
    let plink_mode = cli.mode == Mode::Plink;
    let compat = match cli.plink_compat.unwrap_or_default() {
        CompatArg::B8 => plink::Compat::B8,
        CompatArg::Latest => plink::Compat::Latest,
    };
    let reading = ui.read(&cli.input);
    let mut rdr = ChunkReader::open(&cli.input, BUFFERS, reading.counter())?;
    let mut buf: Vec<u8> = Vec::new();
    let mut line_no: u64 = 0;
    let mut ids: Option<Vec<Vec<u8>>> = None;
    let mut n = 0usize;
    let mut variants: Vec<Variant> = Vec::new();
    let mut bim = plink::BimState::new(cli.snps_only);
    let mut stats = Stats {
        records: 0,
        no_gt: 0,
        rdf: (cli.mode == Mode::Rdf).then(rdf::Selection::default),
    };

    loop {
        let got = rdr.next_into(&mut buf)?;
        let eof = !got;
        let end = if eof {
            buf.len()
        } else {
            match memchr::memrchr(b'\n', &buf) {
                Some(p) => p + 1,
                None => continue,
            }
        };
        // 切分整行（含结尾 '\n'）
        let data = &buf[..end];
        let mut lines: Vec<(u64, &[u8])> = Vec::new();
        let mut s = 0usize;
        while s < data.len() {
            let e = match memchr::memchr(b'\n', &data[s..]) {
                Some(x) => s + x + 1,
                None => data.len(),
            };
            let l = &data[s..e];
            s = e;
            line_no += 1;
            if ids.is_none() {
                if common::is_blank(l) {
                    continue;
                }
                let p = common::skip_initial_spaces(l);
                if l[p] != b'#' {
                    bail!("Missing header line in .vcf file.");
                }
                if l.get(p + 1) == Some(&b'#') {
                    continue;
                }
                let mut v = if plink_mode {
                    plink::parse_header_line(l, line_no)?
                } else {
                    vcf::parse_header_line(l, line_no)?
                };
                n = v.len();
                if matches!(cli.mode, Mode::Microarray | Mode::Rdf) {
                    let mut unique = std::collections::HashSet::new();
                    for id in &v {
                        ensure!(
                            !id.is_empty() && unique.insert(id),
                            "空白或重复的样本名 {}",
                            String::from_utf8_lossy(id)
                        );
                    }
                }
                if let Some(rdf) = &mut stats.rdf {
                    rdf.select(cli.metadata.as_ref().context("缺少 --metadata")?, &mut v)?;
                }
                ids = Some(v);
                continue;
            }
            if common::is_blank(l) {
                continue;
            }
            lines.push((line_no, l));
        }
        if !lines.is_empty() {
            stats.records += lines.len() as u64;
            stats.no_gt += lines
                .par_iter()
                .filter(|(_, l)| !has_gt_field(l, plink_mode))
                .count() as u64;
            if plink_mode {
                let parsed: Vec<Result<plink::Rec, VcfError>> = lines
                    .par_iter()
                    .map_init(plink::Scratch::new, |sc, &(ln, l)| {
                        plink::parse_record(l, ln, n, compat, sc)
                    })
                    .collect();
                for r in parsed {
                    // VCF 导入阶段的错误立即终止（与 PLINK 相同）；.bim 读回阶段的错误先记下，
                    // 等整个 VCF 导入完成后再报告
                    let rec = r?;
                    if let Some(v) = bim.load(rec) {
                        variants.push(v);
                    }
                }
            } else {
                let keep = stats.rdf.as_ref().map(|r| r.keep.as_slice());
                let parsed: Vec<Result<Option<Variant>, VcfError>> = lines
                    .par_iter()
                    .map(|&(ln, l)| vcf::parse_record(l, ln, n, cli.snps_only, cli.mode, keep))
                    .collect();
                for (r, (ln, line)) in parsed.into_iter().zip(lines) {
                    if let Some(v) = r? {
                        if let Some(rdf) = &mut stats.rdf {
                            rdf.add_site(line, ln)?;
                        }
                        variants.push(v);
                    }
                }
            }
        }
        buf.drain(..end);
        if eof {
            break;
        }
    }
    let ids = match ids {
        Some(v) => v,
        None => bail!("Missing header line in .vcf file."),
    };
    if stats.records == 0 {
        bail!("No variants in VCF file.");
    }
    if plink_mode {
        if let Some(e) = bim.pass1_err.take() {
            return Err(e.into());
        }
        if let Some(e) = bim.pass2_err.take() {
            return Err(e.into());
        }
        if variants.is_empty() {
            bail!("All variants excluded.");
        }
    } else if variants.is_empty() {
        bail!("没有可输出的位点（全部被 --snps-only 排除）");
    }
    reading.finish();
    Ok((ids, variants, stats))
}

// ------------------------------------------------------------------ 写出

/// Python `str.strip()` 的空白集合（UTF-8 编码）。
fn py_ws_prefix_len(b: &[u8]) -> usize {
    match b {
        [c, ..] if matches!(*c, 9..=13 | 28..=32) => 1,
        [0xC2, 0x85 | 0xA0, ..] => 2,
        [0xE1, 0x9A, 0x80, ..] => 3,
        [0xE2, 0x80, 0x80..=0x8A | 0xA8 | 0xA9 | 0xAF, ..] => 3,
        [0xE2, 0x81, 0x9F, ..] => 3,
        [0xE3, 0x80, 0x80, ..] => 3,
        _ => 0,
    }
}

fn py_ws_suffix_len(b: &[u8]) -> usize {
    match b {
        [.., c] if matches!(*c, 9..=13 | 28..=32) => 1,
        [.., 0xC2, 0x85 | 0xA0] => 2,
        [.., 0xE1, 0x9A, 0x80] => 3,
        [.., 0xE2, 0x80, 0x80..=0x8A | 0xA8 | 0xA9 | 0xAF] => 3,
        [.., 0xE2, 0x81, 0x9F] => 3,
        [.., 0xE3, 0x80, 0x80] => 3,
        _ => 0,
    }
}

fn py_strip(mut b: &[u8]) -> &[u8] {
    loop {
        let k = py_ws_prefix_len(b);
        if k == 0 {
            break;
        }
        b = &b[k..];
    }
    loop {
        let k = py_ws_suffix_len(b);
        if k == 0 {
            break;
        }
        b = &b[..b.len() - k];
    }
    b
}

/// 输出行的后处理方式
#[derive(Clone, Copy, PartialEq, Eq)]
enum Post {
    /// awk 原样输出（--keep-zero）
    Raw,
    /// 去掉首尾空白后，在非 '>' 开头的行中将 '0' 替换为 'N'。
    ZeroToN,
    /// vcf 模式：原样
    Strict,
}

#[inline(always)]
fn push_tok(seq: &mut Vec<u8>, tok: &[u8]) {
    if tok.len() == 1 {
        seq.push(tok[0]);
    } else {
        seq.extend_from_slice(tok);
    }
}

fn build_chunk(
    s0: usize,
    s1: usize,
    ids: &[Vec<u8>],
    variants: &[Variant],
    est: usize,
    post: Post,
) -> Vec<u8> {
    let m = s1 - s0;
    let mut seqs: Vec<Vec<u8>> = (0..m).map(|_| Vec::with_capacity(est)).collect();
    for v in variants {
        let t = &v.tokens;
        match &v.codes {
            Codes::Bits2(p) => {
                for (i, seq) in seqs.iter_mut().enumerate() {
                    let s = s0 + i;
                    let c = (p[s >> 2] >> ((s & 3) * 2)) & 3;
                    push_tok(seq, &t[c as usize]);
                }
            }
            Codes::U8(p) => {
                for (i, seq) in seqs.iter_mut().enumerate() {
                    push_tok(seq, &t[p[s0 + i] as usize]);
                }
            }
            Codes::U16(p) => {
                for (i, seq) in seqs.iter_mut().enumerate() {
                    push_tok(seq, &t[p[s0 + i] as usize]);
                }
            }
        }
    }
    let mut out = Vec::with_capacity(m * (est + 32));
    for (i, seq) in seqs.iter_mut().enumerate() {
        // 拷入 out 后立即释放该样本的缓冲，峰值约为一份序列而非两份
        let seq = std::mem::take(seq);
        let id = &ids[s0 + i];
        match post {
            Post::Raw | Post::Strict => {
                // awk: printf(">%s\n", FID); printf("%s\n", seq)
                out.push(b'>');
                out.extend_from_slice(id);
                out.push(b'\n');
                out.extend_from_slice(&seq);
                out.push(b'\n');
            }
            Post::ZeroToN => {
                let mut hdr = Vec::with_capacity(id.len() + 1);
                hdr.push(b'>');
                hdr.extend_from_slice(id);
                out.extend_from_slice(py_strip(&hdr));
                out.push(b'\n');
                let sq = py_strip(&seq);
                let st = out.len();
                out.extend_from_slice(sq);
                if !sq.starts_with(b">") {
                    for b in &mut out[st..] {
                        if *b == b'0' {
                            *b = b'N';
                        }
                    }
                }
                out.push(b'\n');
            }
        }
    }
    out
}

fn write_fasta(cli: &Cli, ids: &[Vec<u8>], variants: &[Variant], ui: &Ui) -> Result<()> {
    let post = match (cli.mode, cli.keep_zero) {
        (Mode::Plink, true) => Post::Raw,
        (Mode::Plink, false) => Post::ZeroToN,
        _ => Post::Strict,
    };
    let est: usize = variants
        .iter()
        .map(|v| v.tokens.iter().map(|t| t.len()).max().unwrap_or(1).max(1))
        .sum();

    writer::write_fasta(
        &cli.output,
        ids.len(),
        Batches::variants(est),
        ui,
        |s0, s1| build_chunk(s0, s1, ids, variants, est, post),
    )
}
