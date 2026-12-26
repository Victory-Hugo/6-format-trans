//! 逐字节复现 PLINK 1.9（默认参数）的
//!   vcf_to_bed（VCF → .bed/.bim）、load_bim（.bim 读回）、次要等位基因重排、--recode ped，
//! 以及原流程 awk 取每个位点第一个等位基因的行为。

use crate::common::*;

/// PLINK 中 X/Y/XY/MT 等特殊染色体在 `get_chrom_code_raw` 里的编码基数。
const MAX_POSSIBLE_CHROM: i64 = 65280;
const MAX_ID_SLEN: usize = 16000;
const MAX_VCF_ALT: u32 = 65534;
const CHROM_Y: u32 = 24;

#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub enum ChromKey {
    Code(u32),
    Name(Vec<u8>),
}

// ---------------------------------------------------------------- header

/// 解析 `#CHROM` 行，返回样本 ID（--double-id：FID=IID=样本名）。
pub fn parse_header_line(l: &[u8], line_no: u64) -> Result<Vec<Vec<u8>>, VcfError> {
    let p = skip_initial_spaces(l);
    const H: &[u8] = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    if l.len() < p + H.len() || &l[p..p + H.len()] != H {
        return Err(err(line_no, "Improperly formatted .vcf header line."));
    }
    let rest = &l[p + H.len()..];
    if rest.len() < 8 || &rest[..8] != b"\tFORMAT\t" {
        return Err(err(line_no, "No samples in .vcf file."));
    }
    let s = &rest[8..];
    if memchr::memchr(b' ', s).is_some() {
        return Err(err(
            line_no,
            "VCF/BCF2 sample ID contains space(s).（PLINK 默认报错）",
        ));
    }
    let mut ids = Vec::new();
    let mut i = 0usize;
    while g(s, i) >= b' ' {
        let (end, has_tab) = match find_tab(s, i) {
            Some(t) => (t, true),
            None => {
                let mut e = i;
                while !is_space_or_eoln(g(s, e)) {
                    e += 1;
                }
                (e, false)
            }
        };
        let id = &s[i..end];
        if id.len() > MAX_ID_SLEN {
            return Err(err(
                line_no,
                "--vcf does not support sample IDs longer than 16000 characters.",
            ));
        }
        if id == b"0" {
            return Err(err(line_no, "Sample ID cannot be '0'."));
        }
        ids.push(id.to_vec());
        if !has_tab {
            break;
        }
        i = end + 1;
    }
    if ids.is_empty() {
        return Err(err(line_no, "No samples in .vcf file."));
    }
    Ok(ids)
}

// ---------------------------------------------------------------- chrom

fn single_letter_chrom(c: u8) -> i64 {
    match c & 0xdf {
        b'X' => MAX_POSSIBLE_CHROM,
        b'Y' => MAX_POSSIBLE_CHROM + 1,
        b'M' => MAX_POSSIBLE_CHROM + 3,
        _ => -1,
    }
}

/// `get_chrom_code_raw`；`cg(i)` 模拟以 NUL 结尾（原 tab 被替换为 NUL）的名字缓冲。
fn chrom_code_raw(cg: &dyn Fn(usize) -> u8) -> i64 {
    let mut o = 0usize;
    let mut c0 = cg(0) as u32;
    let mut c1 = cg(1) as u32;
    if (c0 & 0xdf) == b'C' as u32 {
        if (c1 & 0xdf) == b'H' as u32 && ((cg(2) as u32) & 0xdf) == b'R' as u32 {
            o = 3;
            c0 = cg(3) as u32;
            c1 = cg(4) as u32;
        } else {
            return -1;
        }
    }
    if c1 > b' ' as u32 {
        if cg(o + 2) > b' ' {
            return -1;
        }
        let t0 = c0.wrapping_sub(b'0' as u32);
        if t0 < 10 {
            let t1 = c1.wrapping_sub(b'0' as u32);
            if t1 < 10 {
                return (t0 * 10 + t1) as i64;
            } else if t0 == 0 {
                return single_letter_chrom(c1 as u8);
            }
        } else {
            let f = c0 & 0xdf;
            if f == b'X' as u32 {
                if c1 == b'Y' as u32 || c1 == b'y' as u32 {
                    return MAX_POSSIBLE_CHROM + 2;
                }
            } else if f == b'M' as u32 && (c1 == b'T' as u32 || c1 == b't' as u32) {
                return MAX_POSSIBLE_CHROM + 3;
            }
        }
    } else {
        let t0 = c0.wrapping_sub(b'0' as u32);
        if t0 < 10 {
            return t0 as i64;
        }
        return single_letter_chrom(c0 as u8);
    }
    -1
}

fn chrom_key(line: &[u8], start: usize, tab: usize, line_no: u64) -> Result<ChromKey, VcfError> {
    let name = &line[start..tab];
    let cg = |i: usize| -> u8 {
        if i < name.len() {
            name[i]
        } else if i == name.len() {
            0
        } else {
            g(line, tab + (i - name.len()))
        }
    };
    let raw = chrom_code_raw(&cg);
    if raw == -1 {
        if name.first() == Some(&b'#') {
            return Err(err(
                line_no,
                "Chromosome/contig names may not begin with '#'.",
            ));
        }
        if name.len() > MAX_ID_SLEN {
            return Err(err(line_no, "excessively long chromosome/contig name."));
        }
        return Ok(ChromKey::Name(name.to_vec()));
    }
    if (0..=26).contains(&raw) {
        return Ok(ChromKey::Code(raw as u32));
    }
    if raw >= MAX_POSSIBLE_CHROM {
        return Ok(ChromKey::Code((23 + raw - MAX_POSSIBLE_CHROM) as u32));
    }
    Err(err(
        line_no,
        format!(
            "Invalid chromosome code '{}' on line {} of .vcf file.",
            String::from_utf8_lossy(name),
            line_no
        ),
    ))
}

// ---------------------------------------------------------------- record

/// 复现哪个 PLINK 1.9 版本的 VCF 导入行为。
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Compat {
    /// PLINK v1.9.0-b.8 (22 Oct 2024)：本机安装的版本。
    /// ALT ≥ 10 个的位点存在上游缺陷：第二遍读取时无条件调用 vcf_gp_invalid()，
    /// 导致几乎所有 ALT 基因型被置为缺失；且不检查等位基因下标越界。
    B8,
    /// 上游 1.9 当前版本（2026-11 已修复上述缺陷，越界下标报错）。
    Latest,
}

pub struct Scratch {
    pairs: Vec<(u32, u32)>,
    aux: Vec<Aux>,
    counts: Vec<u64>,
    state: Vec<u8>,
}

impl Scratch {
    pub fn new() -> Self {
        Scratch {
            pairs: Vec::new(),
            aux: Vec::new(),
            counts: Vec::new(),
            state: Vec::new(),
        }
    }
}

/// b.8 第二遍需要的信息：原始下标、数字之后的位置、PLINK 意义上的字段末尾、是否单倍体
#[derive(Clone, Copy)]
pub struct Aux {
    raw: (u32, u32),
    after: usize,
    fend: usize,
    haploid: bool,
}

const NONE: u32 = u32::MAX;
/// 越界的等位基因下标（B8 模式不报错，只是不计入任何等位基因）
const OUT: u32 = u32::MAX - 1;

const HALF: &str = "has a GT half-call.（PLINK 默认 --vcf-half-call error）";
const INVALID_GT: &str = "has an invalid GT field.";
const MISSING_TOKENS: &str = "has fewer tokens than expected.";

/// vcf_to_bed 阶段的结果：写入 .bim 的那一行 + 每样本状态（0 缺失 1 纯合A2 2 纯合A1 3 杂合）。
pub struct Rec {
    pub bim_line: Vec<u8>,
    pub packed: Vec<u8>,
    pub hom_ref: u64,
    pub hom_alt: u64,
}

pub fn parse_record(
    line: &[u8],
    line_no: u64,
    n: usize,
    compat: Compat,
    sc: &mut Scratch,
) -> Result<Rec, VcfError> {
    let p0 = skip_initial_spaces(line);
    let t_chrom = find_tab(line, p0).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    // VCF 阶段只用于报错（非法染色体代码等）；之后以 .bim 读回的染色体为准
    chrom_key(line, p0, t_chrom, line_no)?;
    let pos_s = t_chrom + 1;
    let t_pos = find_tab(line, pos_s).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    if g(line, pos_s).wrapping_sub(b'0') >= 10 {
        return Err(err(line_no, "Invalid variant bp coordinate."));
    }
    let id_s = t_pos + 1;
    let t_id = find_tab(line, id_s).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    let ref_s = t_id + 1;
    let t_ref = find_tab(line, ref_s).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    let refa = &line[ref_s..t_ref];

    // ---- ALT（与 vcf_to_bed 相同的扫描规则）
    let a0 = t_ref + 1;
    let mut alt_ct: u32 = 1;
    let mut b = a0;
    let mut cc = g(line, b);
    let mut alts: Vec<(usize, usize)> = Vec::with_capacity(2);
    let mut first_dot = g(line, a0) == b'.';
    loop {
        if cc <= b',' && cc != b'*' {
            return Err(err(line_no, "Invalid alternate allele."));
        }
        let s = b;
        loop {
            b += 1;
            cc = g(line, b);
            if !(cc > b',' || cc == b'*') {
                break;
            }
        }
        if b - s == refa.len() && &line[s..b] == refa {
            if alt_ct != 1 || cc == b',' {
                return Err(err(line_no, "ALT allele duplicates REF allele."));
            }
            first_dot = true; // tolerate SHAPEIT output
        }
        alts.push((s, b));
        if cc != b',' {
            break;
        }
        b += 1;
        cc = g(line, b);
        alt_ct += 1;
    }
    if cc != b'\t' {
        return Err(err(line_no, "Malformed ALT field."));
    }
    if alt_ct > MAX_VCF_ALT {
        // b.8 无此检查但会越界写内存；两种模式都拒绝
        return Err(err(line_no, "Too many alternate alleles."));
    }

    // QUAL / FILTER / INFO / FORMAT
    let q_s = b + 1;
    let t_q = find_tab(line, q_s).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    let t_f = find_tab(line, t_q + 1).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    let t_i = find_tab(line, t_f + 1).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    let fmt_s = t_i + 1;
    let t_fmt = find_tab(line, fmt_s).ok_or_else(|| err(line_no, MISSING_TOKENS))?;
    // 与 PLINK 一致：只比较 FORMAT 前两个字节（memcmp(bufptr, "GT", 2)），
    // 因此 "GTQ:GT" 也被当作 GT 开头——已实测 PLINK b.8 如此处理，不要"修正"。
    let has_gt = g(line, fmt_s) == b'G' && g(line, fmt_s + 1) == b'T';

    let words = n.div_ceil(4);
    let mut packed = vec![0u8; words];
    // .bim 行：CHROM \t ID \t 0 \t POS \t A1 \t REF \n（A1 为所选 ALT；ALT 首字符为 '.' 时写 '0'）
    // 注意：vcf_to_bed 中 "REF 为 N 时写 0" 的判断要求 ref[1]=='\t'，但此前该 tab
    // 已被改写为 '\n'，所以该分支永不生效 —— REF 'N' 原样保留（已实测验证）。
    let bim = |alt_idx: usize| -> Vec<u8> {
        let mut b = Vec::with_capacity(64);
        b.extend_from_slice(&line[p0..t_chrom]);
        b.push(b'\t');
        b.extend_from_slice(&line[id_s..t_id]);
        b.extend_from_slice(b"\t0\t");
        b.extend_from_slice(&line[pos_s..t_pos]);
        b.push(b'\t');
        if first_dot {
            b.push(b'0');
        } else {
            let (s, e) = alts[alt_idx - 1];
            b.extend_from_slice(&line[s..e]);
        }
        b.push(b'\t');
        b.extend_from_slice(refa);
        b.push(b'\n');
        b
    };

    if !has_gt {
        // "variant record had no GT field" → 全部缺失，A1 取第一个 ALT
        return Ok(Rec {
            bim_line: bim(1),
            packed,
            hom_ref: 0,
            hom_alt: 0,
        });
    }

    // ---- 第一遍：解析每个样本的 GT 为 (u, j)
    let fast = alt_ct < 10;
    let need_aux = !fast && compat == Compat::B8;
    let Scratch {
        pairs,
        aux,
        counts,
        state,
    } = sc;
    pairs.clear();
    pairs.reserve(n);
    aux.clear();
    let mut p = t_fmt + 1;
    for s in 0..n {
        let (fend_next, fend_plink) = match find_tab_short(line, p) {
            Some(t) => (t, t),
            None => {
                if s != n - 1 {
                    return Err(err(line_no, MISSING_TOKENS));
                }
                let mut e = p;
                while !is_space_or_eoln(g(line, e)) {
                    e += 1;
                }
                (line.len(), e)
            }
        };
        if fast {
            pairs.push(gt_fast(line, p, line_no)?);
        } else {
            let (pr, raw, after, haploid) = gt_multi(line, p, alt_ct, compat, line_no)?;
            pairs.push(pr);
            if need_aux {
                aux.push(Aux {
                    raw,
                    after,
                    fend: fend_plink,
                    haploid,
                });
            }
        }
        p = fend_next + 1;
    }

    // ---- 选择最常见的 ALT（并列取下标最小者）
    let slots = std::cmp::max(10, alt_ct as usize + 1);
    counts.clear();
    counts.resize(slots, 0);
    for &(u, j) in pairs.iter() {
        if u != NONE {
            if (u as usize) < slots {
                counts[u as usize] += 1;
            }
            if (j as usize) < slots {
                counts[j as usize] += 1;
            }
        }
    }
    let mut alt_idx: u32 = 1;
    let mut best = counts[1];
    for (k, &count) in counts.iter().enumerate().take(alt_ct as usize + 1).skip(2) {
        if count > best {
            best = count;
            alt_idx = k as u32;
        }
    }

    // ---- 生成每个样本的状态并统计纯合数
    // 临时编码：0 缺失 1 纯合REF 2 纯合ALT 3 杂合
    let mut hom_ref: u64 = 0;
    let mut hom_alt: u64 = 0;
    state.clear();
    for (s, &(u, j)) in pairs.iter().enumerate() {
        let st = if u == NONE {
            0
        } else {
            let r = (u == 0) as u8 + (j == 0) as u8;
            let mut a = (u == alt_idx) as u8 + (j == alt_idx) as u8;
            if a > 0 && need_aux {
                // b.8：第二遍中 ALT 位仅在 vcf_gp_invalid() 返回 0 时才写入
                let x = aux[s];
                let entry = if x.haploid {
                    x.raw.0
                } else {
                    tri_index(x.raw.0, x.raw.1)
                };
                if !b8_gp_valid(line, x.after, x.fend, entry) {
                    a = 0;
                }
            }
            if r + a != 2 {
                0
            } else if r == 2 {
                hom_ref += 1;
                1
            } else if a == 2 {
                hom_alt += 1;
                2
            } else {
                3
            }
        };
        state.push(st);
    }
    for (s, &st) in state.iter().enumerate() {
        packed[s >> 2] |= st << ((s & 3) * 2);
    }
    Ok(Rec {
        bim_line: bim(alt_idx as usize),
        packed,
        hom_ref,
        hom_alt,
    })
}

#[inline]
fn tri_index(u: u32, j: u32) -> u32 {
    if u <= j {
        (j.wrapping_mul(j.wrapping_add(1)) / 2).wrapping_add(u)
    } else {
        (u.wrapping_mul(u.wrapping_add(1)) / 2).wrapping_add(j)
    }
}

/// b.8 `vcf_gp_invalid(bufptr, bufptr2, -1, 0, entry_idx)` 取反（true = 写入 ALT）。
fn b8_gp_valid(l: &[u8], p: usize, fend: usize, entry_idx: u32) -> bool {
    let c = g(l, p);
    let c1 = g(l, p + 1) as i8; // C 中 char 为有符号
    if (c == b'.' || c == b'?') && c1 < b'.' as i8 {
        return true;
    }
    let mut q = p;
    for _ in 0..entry_idx {
        let hit = if q < fend {
            memchr::memchr(b',', &l[q..fend])
        } else {
            None
        };
        match hit {
            Some(i) => q = q + i + 1,
            None => return false,
        }
    }
    match c_strtod(l, q) {
        None => false,
        Some(v) => v.is_nan() || v >= -1.0,
    }
}

#[inline(always)]
fn is_sep(c: u8) -> bool {
    c == b'/' || c == b'|'
}

/// alt_ct < 10 的单字符快速路径（plink_data.c 8380-8485，b.8 与最新版相同）。
/// 下标超过 alt_ct 不报错，只是不匹配任何等位基因。
#[inline(always)]
fn gt_fast(l: &[u8], p: usize, line_no: u64) -> Result<(u32, u32), VcfError> {
    let c0 = g(l, p);
    let u = c0.wrapping_sub(b'0');
    if u <= 9 {
        let c1 = g(l, p + 1);
        if !is_sep(c1) {
            return Ok((u as u32, u as u32)); // 单倍体，按 2 份计
        }
        let c3 = g(l, p + 3);
        if !is_sep(c3) || g(l, p + 4) == b'.' {
            let c2 = g(l, p + 2);
            let j = c2.wrapping_sub(b'0');
            if j > 9 {
                if c2 == b'.' {
                    return Err(err(line_no, HALF));
                }
                return Err(err(line_no, INVALID_GT));
            }
            return Ok((u as u32, j as u32));
        }
        Ok((NONE, NONE)) // 三倍体及以上 → 缺失
    } else if c0 != b'.' {
        Err(err(line_no, INVALID_GT))
    } else {
        let c2 = g(l, p + 2);
        if c2 != b'.' && is_sep(g(l, p + 1)) {
            if c2.wrapping_sub(b'0') > 9 {
                return Err(err(line_no, INVALID_GT));
            }
            return Err(err(line_no, HALF));
        }
        Ok((NONE, NONE))
    }
}

/// (有效等位基因对，原始等位基因对，GT 结束偏移，是否单倍体)。
type MultiGt = ((u32, u32), (u32, u32), usize, bool);

/// alt_ct >= 10 的多位数路径（plink_data.c 8612-8858）。
fn gt_multi(
    l: &[u8],
    p: usize,
    alt_ct: u32,
    compat: Compat,
    line_no: u64,
) -> Result<MultiGt, VcfError> {
    let clamp = |x: u32| if x > alt_ct { OUT } else { x };
    let c0 = g(l, p);
    let mut u = (c0 as u32).wrapping_sub(b'0' as u32);
    if u <= 9 {
        let mut q = p;
        let mut d;
        loop {
            q += 1;
            d = (g(l, q) as u32).wrapping_sub(48);
            if d > 9 {
                break;
            }
            u = u.wrapping_mul(10).wrapping_add(d);
        }
        if d != 0xffff_ffff && d != 76 {
            if u > alt_ct && compat == Compat::Latest {
                return Err(err(line_no, INVALID_GT));
            }
            let c = clamp(u);
            return Ok(((c, c), (u, u), q, true));
        }
        q += 1;
        let cj = g(l, q);
        let mut j = (cj as u32).wrapping_sub(b'0' as u32);
        if j > 9 {
            if cj == b'.' {
                return Err(err(line_no, HALF));
            }
            return Err(err(line_no, INVALID_GT));
        }
        let mut k;
        loop {
            q += 1;
            k = (g(l, q) as u32).wrapping_sub(48);
            if k > 9 {
                break;
            }
            j = j.wrapping_mul(10).wrapping_add(k);
        }
        if (k != 0xffff_ffff && k != 76) || g(l, q + 1) == b'.' {
            if (u > alt_ct || j > alt_ct) && compat == Compat::Latest {
                return Err(err(line_no, INVALID_GT));
            }
            return Ok(((clamp(u), clamp(j)), (u, j), q, false));
        }
        Ok(((NONE, NONE), (0, 0), q, false))
    } else if c0 != b'.' {
        Err(err(line_no, INVALID_GT))
    } else {
        if g(l, p + 2) != b'.' && is_sep(g(l, p + 1)) {
            if g(l, p + 2).wrapping_sub(b'0') > 9 {
                return Err(err(line_no, INVALID_GT));
            }
            return Err(err(line_no, HALF));
        }
        Ok(((NONE, NONE), (0, 0), p, false))
    }
}

// ---------------------------------------------------------------- load_bim

/// token_endnn：假定当前字符非空白，前进到下一个 <= ' ' 的字节。
fn token_endnn(l: &[u8], mut i: usize) -> usize {
    loop {
        i += 1;
        if is_space_or_eoln(g(l, i)) {
            return i;
        }
    }
}

/// next_token_mult(sptr, ct)（ct >= 1）
fn next_token_mult(l: &[u8], mut i: usize, ct: u32) -> Option<usize> {
    for _ in 0..ct {
        while g(l, i) > b' ' {
            i += 1;
        }
        while g(l, i) == b' ' || g(l, i) == b'\t' {
            i += 1;
        }
        if g(l, i) <= b' ' {
            return None;
        }
    }
    Some(i)
}

fn next_token(l: &[u8], i: usize) -> Option<usize> {
    next_token_mult(l, i, 1)
}

fn strlen_se(l: &[u8], i: usize) -> usize {
    let mut e = i;
    while !is_space_or_eoln(g(l, e)) {
        e += 1;
    }
    e - i
}

/// scan_int_abs_defcap：可选 '+'/'-'，至少一位数字，读到第一个非数字为止，|值| <= 0x7ffffffe。
fn scan_int_abs_defcap(l: &[u8], mut i: usize) -> Option<i64> {
    let mut sign = 1i64;
    let c = g(l, i);
    if !c.is_ascii_digit() {
        if c == b'-' {
            sign = -1;
        } else if c != b'+' {
            return None;
        }
        i += 1;
        if !g(l, i).is_ascii_digit() {
            return None;
        }
    }
    let mut v: u64 = 0;
    while g(l, i).is_ascii_digit() {
        v = v * 10 + (g(l, i) - b'0') as u64;
        if v > 0x7fff_fffe {
            return None;
        }
        i += 1;
    }
    Some(sign * v as i64)
}

/// 对 .bim 读回阶段进行的顺序处理（PLINK 先完成整个 VCF 导入，再两遍读 .bim）。
pub struct BimState {
    snps_only: bool,
    first: bool,
    mcm2: u32,
    loaded: std::collections::HashSet<ChromKey>,
    prev: Option<ChromKey>,
    /// 第一遍（计数/列检查）中遇到的第一个错误
    pub pass1_err: Option<VcfError>,
    /// 第二遍（逐行装载）中遇到的第一个错误
    pub pass2_err: Option<VcfError>,
    records: u64,
}

impl BimState {
    pub fn new(snps_only: bool) -> Self {
        BimState {
            snps_only,
            first: true,
            mcm2: 1,
            loaded: Default::default(),
            prev: None,
            pass1_err: None,
            pass2_err: None,
            records: 0,
        }
    }

    /// 处理一个位点；返回 Some(输出位点) 或 None（被排除 / 已出错）。
    pub fn load(&mut self, rec: Rec) -> Option<Variant> {
        self.records += 1;
        let bim_no = self.records; // .bim 中的行号（从 1 开始）
        if self.pass1_err.is_some() {
            return None; // PLINK 在第一遍就会退出，后续结果无意义
        }
        let l = &rec.bim_line[..];
        let e1 = |m: &str| err(0, format!("Line {} of .bim file: {}", bim_no, m));
        // ---- 第一遍
        let ft = skip_initial_spaces(l);
        // 首字符不可能 <= ' ' 或为 '#'（VCF 阶段已排除），无需处理注释行
        let fte = token_endnn(l, ft);
        let col2 = skip_spaces_from(l, fte);
        if is_space_or_eoln(g(l, col2)) {
            self.pass1_err = Some(e1("fewer tokens than expected."));
            return None;
        }
        let chrom = match chrom_key(l, ft, fte, bim_no) {
            Ok(c) => c,
            Err(e) => {
                self.pass1_err = Some(e1(&e.msg));
                return None;
            }
        };
        let col2_end = token_endnn(l, col2);
        if self.first {
            self.first = false;
            match next_token_mult(l, col2_end, 3) {
                None => {
                    self.pass1_err = Some(e1("fewer tokens than expected."));
                    return None;
                }
                Some(b2) => {
                    let after = skip_spaces_from(l, token_endnn(l, b2));
                    if !is_space_or_eoln(g(l, after)) {
                        self.mcm2 = 2;
                    }
                }
            }
        }
        let b4 = next_token_mult(l, col2_end, self.mcm2 + 1);
        let b5 = b4.and_then(|x| next_token(l, x));
        let (b4, b5) = match (b4, b5) {
            (Some(a), Some(b)) => (a, b),
            _ => {
                self.pass1_err = Some(e1("fewer tokens than expected."));
                return None;
            }
        };
        let len5 = strlen_se(l, b5);
        if memchr::memchr(b',', &l[b4..(b5 + len5).min(l.len())]).is_some() {
            self.pass1_err = Some(e1("Comma-containing allele code."));
            return None;
        }
        if self.pass2_err.is_some() {
            return None;
        }
        // ---- 第二遍
        if self.prev.as_ref() != Some(&chrom) {
            if self.loaded.contains(&chrom) {
                self.pass2_err = Some(err(
                    0,
                    ".bim file has a split chromosome.（同一染色体的位点不连续，PLINK --recode 报错）",
                ));
                return None;
            }
            self.loaded.insert(chrom.clone());
            self.prev = Some(chrom.clone());
        }
        let e2 = |m: &str| err(0, format!("Line {} of .bim file: {}", bim_no, m));
        let bp_tok = if self.mcm2 == 2 {
            // --recode 需要 cM 列
            let cm = match next_token(l, col2) {
                Some(x) => x,
                None => {
                    self.pass2_err = Some(e2("fewer tokens than expected."));
                    return None;
                }
            };
            if (g(l, cm) != b'0' || g(l, cm + 1) > b' ') && c_strtod(l, cm).is_none() {
                self.pass2_err = Some(e2("Invalid centimorgan position."));
                return None;
            }
            next_token(l, cm)
        } else {
            next_token_mult(l, col2, self.mcm2)
        };
        let bp_tok = match bp_tok {
            Some(x) => x,
            None => {
                self.pass2_err = Some(e2("fewer tokens than expected."));
                return None;
            }
        };
        let bp = match scan_int_abs_defcap(l, bp_tok) {
            Some(v) => v,
            None => {
                self.pass2_err = Some(e2("Invalid bp coordinate."));
                return None;
            }
        };
        if bp < 0 {
            return None; // 负坐标：该位点被排除
        }
        let a1s = next_token(l, bp_tok);
        let a2s = a1s.and_then(|x| next_token(l, x));
        let (a1s, a2s) = match (a1s, a2s) {
            (Some(a), Some(b)) => (a, b),
            _ => {
                self.pass2_err = Some(e2("fewer tokens than expected."));
                return None;
            }
        };
        let tok = |s: usize| -> Vec<u8> {
            let t = &l[s..s + strlen_se(l, s)];
            if t == b"." {
                b"0".to_vec()
            } else {
                t.to_vec()
            }
        };
        let a1 = tok(a1s);
        let a2 = tok(a2s);
        if self.snps_only && (a1.len() != 1 || a2.len() != 1) {
            return None; // --snps-only
        }
        // 次要等位基因为 A1：A2 频率 < 0.5 时交换。
        // 二倍体/MT/X(性别未知按非男性)：(2*homA2+het)/(2N) < 0.5 ⇔ homA2 < homA1。
        // Y：无男性样本 → 频率按 0.5 → 不交换。
        let swap = chrom != ChromKey::Code(CHROM_Y) && rec.hom_ref < rec.hom_alt;
        let het = if swap { a2.clone() } else { a1.clone() };
        Some(Variant {
            tokens: vec![b"0".to_vec(), a2, a1, het],
            codes: Codes::Bits2(rec.packed),
        })
    }
}
