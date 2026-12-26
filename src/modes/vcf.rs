//! 严格 VCF 语义模式（--mode vcf）：完全按 VCF 原始基因型输出，不做任何 PLINK 式改写。
//!
//! 每个样本在每个位点上的输出：
//! - 所有等位基因相同（单倍体/二倍体/多倍体纯合）→ 该等位基因原文（REF 或对应 ALT）
//! - 等位基因不同（杂合）→ 若都是单碱基 A/C/G/T，输出 IUPAC 简并碱基；否则输出 N × len(REF)
//! - 任一等位基因缺失（`.`、`./.`、`./1`）或无 GT 字段 → N × len(REF)
//!
//! 与 PLINK 模式的区别：保留所有 ALT（不只保留最常见的一个）、不做次要等位基因重排、
//! 没有 b.8 在 ALT≥10 位点丢弃 ALT 的缺陷、等位基因原文不做 0→N 替换、GT 键按名字查找。
//! 不合规范的输入（列数不符、GT 含非法字符、等位基因下标越界）直接报错并给出行号。

use crate::{cli::Mode, common::*};

/// 解析 `#CHROM` 行：按 tab 切分，第 10 列起为样本名（原样保留）。
pub fn parse_header_line(l: &[u8], line_no: u64) -> Result<Vec<Vec<u8>>, VcfError> {
    let l = trim_eol(l);
    let cols: Vec<&[u8]> = l.split(|&c| c == b'\t').collect();
    const H: [&[u8]; 9] = [
        b"#CHROM", b"POS", b"ID", b"REF", b"ALT", b"QUAL", b"FILTER", b"INFO", b"FORMAT",
    ];
    if cols.len() < 10 || cols[..9] != H {
        return Err(err(line_no, "表头应为 #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT 样本…（tab 分隔，至少 1 个样本）"));
    }
    Ok(cols[9..].iter().map(|c| c.to_vec()).collect())
}

fn trim_eol(mut l: &[u8]) -> &[u8] {
    while let [rest @ .., b'\n' | b'\r'] = l {
        l = rest;
    }
    l
}

fn is_base(c: u8) -> bool {
    matches!(c.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

fn is_snp_allele(a: &[u8]) -> bool {
    a.len() == 1 && matches!(a[0].to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N')
}

fn iupac(mask: u8) -> u8 {
    // bit0=A bit1=C bit2=G bit3=T
    match mask {
        0b0001 => b'A',
        0b0010 => b'C',
        0b0100 => b'G',
        0b1000 => b'T',
        0b0101 => b'R',
        0b1010 => b'Y',
        0b0110 => b'S',
        0b1001 => b'W',
        0b1100 => b'K',
        0b0011 => b'M',
        0b1110 => b'B',
        0b1101 => b'D',
        0b1011 => b'H',
        0b0111 => b'V',
        _ => b'N',
    }
}

fn base_bit(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        _ => 8,
    }
}

/// 返回 None 表示该位点被 --snps-only 排除。
pub fn parse_record(
    line: &[u8],
    line_no: u64,
    n: usize,
    snps_only: bool,
    mode: Mode,
    keep: Option<&[bool]>,
) -> Result<Option<Variant>, VcfError> {
    let chip = matches!(mode, Mode::Microarray | Mode::Rdf);
    let l = trim_eol(line);
    // 前 9 列
    let mut cols: [&[u8]; 9] = [&[]; 9];
    let mut p = 0usize;
    for (k, c) in cols.iter_mut().enumerate() {
        match find_tab(l, p) {
            Some(t) => {
                *c = &l[p..t];
                p = t + 1;
            }
            None => {
                return Err(err(
                    line_no,
                    format!("列数不足：只有 {} 列，至少需要 10 列", k + 1),
                ));
            }
        }
    }
    let refa = cols[3];
    if refa.is_empty() {
        return Err(err(line_no, "REF 为空"));
    }
    let alts: Vec<&[u8]> = if cols[4] == b"." || (chip && cols[4] == b"X") {
        Vec::new()
    } else {
        cols[4].split(|&c| c == b',').collect()
    };
    if alts.iter().any(|a| a.is_empty()) {
        return Err(err(line_no, "ALT 中有空等位基因"));
    }
    if (snps_only || mode == Mode::Rdf)
        && !(is_snp_allele(refa) && alts.iter().all(|a| is_snp_allele(a)))
    {
        if snps_only {
            return Ok(None);
        }
        return Err(err(
            line_no,
            "RDF 要求每个位点对应一个碱基，请使用 --snps-only 过滤非 SNP 记录",
        ));
    }
    let gt_idx = cols[8].split(|&c| c == b':').position(|k| k == b"GT");

    // 候选输出：0 = N×len(REF)；1.. = 各等位基因原文；之后按需追加 IUPAC 碱基
    let nall = alts.len() + 1;
    let mut tokens: Vec<Vec<u8>> = Vec::with_capacity(nall + 4);
    tokens.push(vec![b'N'; if chip { 1 } else { refa.len() }]);
    tokens.push(refa.to_vec());
    for a in &alts {
        // Symbolic, breakend and spanning-deletion ALT values are not DNA.
        if chip
            && (a.starts_with(b"<")
                || a == b"*"
                || a.starts_with(b".")
                || a.ends_with(b".")
                || a.contains(&b'[')
                || a.contains(&b']'))
        {
            tokens.push(vec![b'N']);
        } else {
            tokens.push(a.to_vec());
        }
    }
    let alleles: Vec<&[u8]> = std::iter::once(refa).chain(alts.iter().copied()).collect();
    let mut iupac_tok: [u16; 16] = [u16::MAX; 16];

    if tokens.len() > u16::MAX as usize {
        return Err(err(line_no, "等位基因过多"));
    }
    let mut idx: Vec<u16> = Vec::with_capacity(n);
    let gt_idx = match gt_idx {
        Some(i) => i,
        None => {
            // 无 GT 字段：全部缺失（仍检查列数）
            let cnt = l[p..].split(|&c| c == b'\t').count();
            if cnt != n {
                return Err(err(
                    line_no,
                    format!("样本列数 {} 与表头样本数 {} 不符", cnt, n),
                ));
            }
            idx.resize(
                keep.map_or(n, |mask| mask.iter().filter(|&&yes| yes).count()),
                0,
            );
            return Ok(Some(Variant {
                codes: Codes::from_indices(&idx, tokens.len()),
                tokens,
            }));
        }
    };

    let mut s = 0usize;
    loop {
        if s >= n {
            return Err(err(line_no, format!("样本列数多于表头样本数 {}", n)));
        }
        let end = find_tab_short(l, p).unwrap_or(l.len());
        if keep.is_some_and(|mask| !mask[s]) {
            s += 1;
            if end == l.len() {
                break;
            }
            p = end + 1;
            continue;
        }
        let field = &l[p..end];
        // 取第 gt_idx 个子字段
        let mut sub: Option<&[u8]> = None;
        let mut rest = field;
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
        let code = match sub {
            None => 0, // 末尾子字段被省略：缺失
            // Chip scripts emit a single N for invalid, mixed or missing calls.
            Some(gt) if chip => {
                // VCF 4.5 may explicitly mark the phase of the first allele.
                let gt = match gt {
                    [b'|' | b'/', rest @ ..] => rest,
                    _ => gt,
                };
                gt_code(gt, nall, &alleles, &mut tokens, &mut iupac_tok, false).unwrap_or(0)
            }
            Some(gt) => {
                gt_code(gt, nall, &alleles, &mut tokens, &mut iupac_tok, true).map_err(|m| {
                    err(
                        line_no,
                        format!(
                            "第 {} 个样本的 GT '{}' {}",
                            s + 1,
                            String::from_utf8_lossy(gt),
                            m
                        ),
                    )
                })?
            }
        };
        idx.push(code);
        s += 1;
        if end >= l.len() {
            break;
        }
        p = end + 1;
    }
    if s != n {
        return Err(err(line_no, format!("样本列数 {} 少于表头样本数 {}", s, n)));
    }
    if tokens.len() > u16::MAX as usize {
        return Err(err(line_no, "等位基因过多"));
    }
    Ok(Some(Variant {
        codes: Codes::from_indices(&idx, tokens.len()),
        tokens,
    }))
}

/// 解析一个 GT 串，返回 token 下标。
#[inline]
fn gt_code(
    gt: &[u8],
    nall: usize,
    alleles: &[&[u8]],
    tokens: &mut Vec<Vec<u8>>,
    iupac_tok: &mut [u16; 16],
    use_iupac: bool,
) -> Result<u16, &'static str> {
    // 快速路径：单字符等位基因的常见形式
    match gt {
        [a] if a.is_ascii_digit() => {
            let k = (a - b'0') as usize;
            return if k < nall {
                Ok(1 + k as u16)
            } else {
                Err("的等位基因下标超出 ALT 数")
            };
        }
        [b'.'] => return Ok(0),
        [a, b'/' | b'|', b] if a.is_ascii_digit() && a == b => {
            let k = (a - b'0') as usize;
            return if k < nall {
                Ok(1 + k as u16)
            } else {
                Err("的等位基因下标超出 ALT 数")
            };
        }
        _ => {}
    }
    if gt.is_empty() {
        return Err("为空");
    }
    let mut first: Option<usize> = None;
    let mut all_same = true;
    let mut missing = false;
    let mut mask: u8 = 0;
    let mut all_base = true;
    for a in gt.split(|&c| c == b'/' || c == b'|') {
        if a == b"." {
            missing = true;
            continue;
        }
        if a.is_empty() || !a.iter().all(|c| c.is_ascii_digit()) || a.len() > 9 {
            return Err("不是合法的 GT");
        }
        let k: usize = std::str::from_utf8(a).unwrap().parse().unwrap();
        if k >= nall {
            return Err("的等位基因下标超出 ALT 数");
        }
        match first {
            None => first = Some(k),
            Some(f) if f != k => all_same = false,
            _ => {}
        }
        let al = alleles[k];
        if al.len() == 1 && is_base(al[0]) {
            mask |= base_bit(al[0]);
        } else {
            all_base = false;
        }
    }
    if missing {
        return Ok(0);
    }
    let k = first.unwrap();
    if all_same {
        return Ok(1 + k as u16);
    }
    if !use_iupac || !all_base {
        return Ok(0);
    }
    let m = mask as usize;
    if iupac_tok[m] == u16::MAX {
        iupac_tok[m] = tokens.len() as u16;
        tokens.push(vec![iupac(mask)]);
    }
    Ok(iupac_tok[m])
}
