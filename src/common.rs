//! 公共工具：C 风格字节读取、错误类型、输出位点表示。

use std::fmt;

#[derive(Debug)]
pub struct VcfError {
    pub line: u64,
    pub msg: String,
}

impl fmt::Display for VcfError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.line > 0 {
            write!(f, "第 {} 行: {}", self.line, self.msg)
        } else {
            write!(f, "{}", self.msg)
        }
    }
}

impl std::error::Error for VcfError {}

pub fn err(line: u64, msg: impl Into<String>) -> VcfError {
    VcfError {
        line,
        msg: msg.into(),
    }
}

/// 模拟 C 字符串读取：越界返回 0（相当于 gzgets/fgets 写入的 '\0'）。
#[inline(always)]
pub fn g(l: &[u8], i: usize) -> u8 {
    if i < l.len() {
        unsafe { *l.get_unchecked(i) }
    } else {
        0
    }
}

/// strchr(p, '\t') 的等价物；行尾即停止。
#[inline(always)]
pub fn find_tab(l: &[u8], from: usize) -> Option<usize> {
    if from >= l.len() {
        return None;
    }
    memchr::memchr(b'\t', &l[from..]).map(|x| x + from)
}

/// 样本字段通常只有 3~4 字节，手写扫描比 memchr 的启动开销更低。
#[inline(always)]
pub fn find_tab_short(l: &[u8], from: usize) -> Option<usize> {
    let end = std::cmp::min(l.len(), from + 16);
    let mut i = from;
    while i < end {
        if unsafe { *l.get_unchecked(i) } == b'\t' {
            return Some(i);
        }
        i += 1;
    }
    find_tab(l, i)
}

/// PLINK 1.9 `is_space_or_eoln` / `is_eoln_kns`：任何 <= ' ' 的字节。
#[inline(always)]
pub fn is_space_or_eoln(c: u8) -> bool {
    c <= b' '
}

pub fn skip_initial_spaces(l: &[u8]) -> usize {
    skip_spaces_from(l, 0)
}

#[inline(always)]
pub fn skip_spaces_from(l: &[u8], mut i: usize) -> usize {
    while i < l.len() && (l[i] == b' ' || l[i] == b'\t') {
        i += 1;
    }
    i
}

/// 行是否为空（PLINK `is_eoln_kns(*skip_initial_spaces(line))`）
pub fn is_blank(l: &[u8]) -> bool {
    let i = skip_initial_spaces(l);
    is_space_or_eoln(g(l, i))
}

/// 每个位点的输出：若干候选输出串 + 每个样本选哪一个。
pub struct Variant {
    pub tokens: Vec<Vec<u8>>,
    pub codes: Codes,
}

/// 每样本的 token 下标，按候选数量选择存储宽度。
pub enum Codes {
    /// 2 bit/样本（候选 <= 4）
    Bits2(Vec<u8>),
    /// 1 字节/样本（候选 <= 256）
    U8(Vec<u8>),
    /// 2 字节/样本
    U16(Vec<u16>),
}

impl Codes {
    pub fn from_indices(idx: &[u16], ntok: usize) -> Codes {
        if ntok <= 4 {
            let mut p = vec![0u8; idx.len().div_ceil(4)];
            for (s, &c) in idx.iter().enumerate() {
                p[s >> 2] |= (c as u8) << ((s & 3) * 2);
            }
            Codes::Bits2(p)
        } else if ntok <= 256 {
            Codes::U8(idx.iter().map(|&c| c as u8).collect())
        } else {
            Codes::U16(idx.to_vec())
        }
    }
}

/// glibc strtod（C locale）的前缀解析；None 表示未解析出任何数字。
pub fn c_strtod(l: &[u8], mut i: usize) -> Option<f64> {
    while matches!(g(l, i), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if g(l, i) == b'+' || g(l, i) == b'-' {
        neg = g(l, i) == b'-';
        i += 1;
    }
    let lower = |k: usize| g(l, k).to_ascii_lowercase();
    let sign = |v: f64| if neg { -v } else { v };
    if lower(i) == b'i' && lower(i + 1) == b'n' && lower(i + 2) == b'f' {
        return Some(sign(f64::INFINITY));
    }
    if lower(i) == b'n' && lower(i + 1) == b'a' && lower(i + 2) == b'n' {
        return Some(f64::NAN);
    }
    // 十六进制浮点
    if g(l, i) == b'0' && lower(i + 1) == b'x' {
        let mut k = i + 2;
        let mut mant = 0f64;
        let mut any = false;
        let mut frac_digits: i32 = 0;
        let mut seen_dot = false;
        loop {
            let c = lower(k);
            let d = match c {
                b'0'..=b'9' => (c - b'0') as f64,
                b'a'..=b'f' => (c - b'a' + 10) as f64,
                b'.' if !seen_dot => {
                    seen_dot = true;
                    k += 1;
                    continue;
                }
                _ => break,
            };
            mant = mant * 16.0 + d;
            if seen_dot {
                frac_digits += 1;
            }
            any = true;
            k += 1;
        }
        if !any {
            return Some(sign(0.0)); // "0x" 只解析出 "0"
        }
        let mut exp: i32 = -4 * frac_digits;
        if lower(k) == b'p' {
            let mut e = k + 1;
            let mut eneg = false;
            if g(l, e) == b'+' || g(l, e) == b'-' {
                eneg = g(l, e) == b'-';
                e += 1;
            }
            if g(l, e).is_ascii_digit() {
                let mut ev: i32 = 0;
                while g(l, e).is_ascii_digit() {
                    ev = ev
                        .saturating_mul(10)
                        .saturating_add((g(l, e) - b'0') as i32);
                    e += 1;
                }
                exp = exp.saturating_add(if eneg { -ev } else { ev });
            }
        }
        return Some(sign(mant * 2f64.powi(exp)));
    }
    let s = i;
    let mut k = i;
    let mut digits = 0;
    while g(l, k).is_ascii_digit() {
        k += 1;
        digits += 1;
    }
    if g(l, k) == b'.' {
        k += 1;
        while g(l, k).is_ascii_digit() {
            k += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return None;
    }
    if lower(k) == b'e' {
        let mut e = k + 1;
        if g(l, e) == b'+' || g(l, e) == b'-' {
            e += 1;
        }
        if g(l, e).is_ascii_digit() {
            while g(l, e).is_ascii_digit() {
                e += 1;
            }
            k = e;
        }
    }
    let txt = std::str::from_utf8(&l[s..k]).ok()?;
    let v: f64 = txt.parse().ok()?;
    Some(sign(v))
}
