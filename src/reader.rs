//! 并行解压 BGZF 文件，流式读取普通 gzip 文件和纯文本。

mod bcf;

use anyhow::{bail, ensure, Context, Result};
use flate2::bufread::MultiGzDecoder;
use libdeflater::Decompressor;
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

// Replay the header so a pipe and a regular file can both be read in one pass.
type Source = io::Chain<Cursor<Vec<u8>>, File>;

// Count bytes consumed by the decoder, excluding buffered read-ahead.
struct Counted<R> {
    input: R,
    bytes: Arc<AtomicU64>,
}

impl<R: Read> Read for Counted<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.input.read(buf)?;
        self.bytes.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

impl<R: BufRead> BufRead for Counted<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.input.fill_buf()
    }

    fn consume(&mut self, n: usize) {
        self.input.consume(n);
        self.bytes.fetch_add(n as u64, Ordering::Relaxed);
    }
}

pub struct BufferSizes {
    /// 每批读取的目标字节数，按解压后的数据计算。
    pub batch: usize,
    /// BGZF 压缩数据的缓冲区字节数，至少容纳一个最大块。
    pub compressed: usize,
}

struct Blocks {
    inner: Inner,
    batch: usize,
}

/// Sniff the decompressed payload, including when the filename has no extension.
pub struct ChunkReader(Format);

enum Format {
    Vcf { prefix: Vec<u8>, blocks: Blocks },
    Bcf(Box<bcf::Decoder>),
}

impl ChunkReader {
    pub fn open(path: &Path, sizes: BufferSizes, bytes: Arc<AtomicU64>) -> Result<Self> {
        let batch = sizes.batch;
        let mut blocks = Blocks::open(path, sizes, bytes)?;
        blocks.batch = batch.min(4 << 20);
        let mut prefix = Vec::new();
        while prefix.len() < 3 && blocks.next_into(&mut prefix)? {}
        if prefix.starts_with(b"BCF") {
            let input = BlockStream {
                blocks,
                current: Cursor::new(prefix),
            };
            Ok(Self(Format::Bcf(Box::new(bcf::Decoder::new(input)?))))
        } else {
            blocks.batch = batch;
            Ok(Self(Format::Vcf { prefix, blocks }))
        }
    }

    pub fn next_into(&mut self, out: &mut Vec<u8>) -> Result<bool> {
        match &mut self.0 {
            Format::Vcf { prefix, .. } if !prefix.is_empty() => {
                debug_assert!(out.is_empty());
                std::mem::swap(out, prefix);
                Ok(true)
            }
            Format::Vcf { blocks, .. } => blocks.next_into(out),
            Format::Bcf(decoder) => decoder.next_into(out),
        }
    }
}

/// Sequential text reader for plain, gzip and BGZF files.
pub fn text(path: &Path, bytes: Arc<AtomicU64>) -> Result<impl BufRead> {
    let sizes = BufferSizes {
        batch: 1 << 20,
        compressed: 1 << 20,
    };
    let blocks = Blocks::open(path, sizes, bytes)?;
    Ok(BufReader::with_capacity(
        64 << 10,
        BlockStream {
            blocks,
            current: Cursor::new(Vec::new()),
        },
    ))
}

/// Supply the BCF decoder with a continuous stream across BGZF block boundaries.
struct BlockStream {
    blocks: Blocks,
    current: Cursor<Vec<u8>>,
}

impl Read for BlockStream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.current.position() as usize == self.current.get_ref().len() {
            self.current.set_position(0);
            self.current.get_mut().clear();
            self.blocks
                .next_into(self.current.get_mut())
                .map_err(io::Error::other)?;
        }
        self.current.read(buf)
    }
}

enum Inner {
    Bgzf(Bgzf),
    Stream(Box<dyn Read + Send>),
}

struct Bgzf {
    file: Source,
    bytes: Arc<AtomicU64>,
    buf: Vec<u8>,
    start: usize,
    end: usize,
    eof: bool,
}

struct Block {
    cstart: usize,
    cend: usize,
    crc: u32,
    isize: usize,
}

fn is_bgzf_header(h: &[u8]) -> bool {
    h.len() >= 16
        && h[0] == 0x1f
        && h[1] == 0x8b
        && h[2] == 8
        && (h[3] & 4) != 0
        && h[12] == b'B'
        && h[13] == b'C'
}

impl Blocks {
    pub fn open(path: &Path, sizes: BufferSizes, bytes: Arc<AtomicU64>) -> Result<Self> {
        ensure!(sizes.batch > 0, "每批读取的字节数必须大于零");
        ensure!(sizes.compressed >= 64 << 10, "BGZF 缓冲区不能小于 64 KiB");
        let mut f = File::open(path).with_context(|| format!("无法打开 {}", path.display()))?;
        let mut head = [0u8; 18];
        let mut got = 0;
        while got < head.len() {
            let n = f.read(&mut head[got..])?;
            if n == 0 {
                break;
            }
            got += n;
        }
        let source = Cursor::new(head[..got].to_vec()).chain(f);
        let inner = if is_bgzf_header(&head[..got]) {
            Inner::Bgzf(Bgzf {
                file: source,
                bytes,
                buf: vec![0u8; sizes.compressed],
                start: 0,
                end: 0,
                eof: false,
            })
        } else {
            let input = Counted {
                input: BufReader::with_capacity(8 << 20, source),
                bytes,
            };
            if got >= 2 && head[0] == 0x1f && head[1] == 0x8b {
                Inner::Stream(Box::new(MultiGzDecoder::new(input)))
            } else {
                Inner::Stream(Box::new(input))
            }
        };
        Ok(Self {
            inner,
            batch: sizes.batch,
        })
    }

    /// 把下一批解压数据追加到 `out` 末尾。返回 false 表示已到文件末尾（未追加任何数据）。
    pub fn next_into(&mut self, out: &mut Vec<u8>) -> Result<bool> {
        match &mut self.inner {
            Inner::Bgzf(b) => b.next_into(out, self.batch),
            Inner::Stream(r) => {
                let n = r
                    .take(self.batch as u64)
                    .read_to_end(out)
                    .context("读取/解压输入失败")?;
                Ok(n > 0)
            }
        }
    }
}

impl Bgzf {
    fn refill(&mut self) -> Result<()> {
        if self.start > 0 {
            self.buf.copy_within(self.start..self.end, 0);
            self.end -= self.start;
            self.start = 0;
        }
        while !self.eof && self.end < self.buf.len() {
            let n = self.file.read(&mut self.buf[self.end..])?;
            if n == 0 {
                self.eof = true;
            } else {
                self.end += n;
            }
        }
        Ok(())
    }

    fn next_into(&mut self, out: &mut Vec<u8>, batch: usize) -> Result<bool> {
        loop {
            self.refill()?;
            let mut blocks: Vec<Block> = Vec::new();
            let mut total = 0usize;
            let mut pos = self.start;
            while total < batch {
                let avail = self.end - pos;
                if avail == 0 {
                    break;
                }
                if avail < 18 {
                    if self.eof {
                        bail!("BGZF 文件被截断");
                    }
                    break;
                }
                let h = &self.buf[pos..self.end];
                if h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || (h[3] & 4) == 0 {
                    bail!("BGZF 块头损坏（偏移附近 {}）", pos);
                }
                let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
                if 12 + xlen > self.buf.len() {
                    bail!("BGZF 块头超过读取缓冲区大小");
                }
                if avail < 12 + xlen {
                    if self.eof {
                        bail!("BGZF 文件被截断");
                    }
                    break;
                }
                let mut bsize: Option<usize> = None;
                let mut x = 12;
                while x + 4 <= 12 + xlen {
                    let slen = u16::from_le_bytes([h[x + 2], h[x + 3]]) as usize;
                    if h[x] == b'B' && h[x + 1] == b'C' && slen == 2 && x + 6 <= 12 + xlen {
                        bsize = Some(u16::from_le_bytes([h[x + 4], h[x + 5]]) as usize + 1);
                        break;
                    }
                    x += 4 + slen;
                }
                let bsize = match bsize {
                    Some(b) => b,
                    None => bail!("gzip 成员不是 BGZF 块（缺少 BC 子字段）"),
                };
                if bsize < 12 + xlen + 8 {
                    bail!("BGZF 块大小非法");
                }
                if avail < bsize {
                    if self.eof {
                        bail!("BGZF 文件被截断");
                    }
                    break;
                }
                let tail = &h[bsize - 8..bsize];
                let crc = u32::from_le_bytes([tail[0], tail[1], tail[2], tail[3]]);
                let isize = u32::from_le_bytes([tail[4], tail[5], tail[6], tail[7]]) as usize;
                blocks.push(Block {
                    cstart: pos + 12 + xlen,
                    cend: pos + bsize - 8,
                    crc,
                    isize,
                });
                total += isize;
                pos += bsize;
            }
            let consumed = pos - self.start;
            self.start = pos;
            if blocks.is_empty() {
                if self.eof && self.start == self.end {
                    return Ok(false);
                }
                continue;
            }
            let base = out.len();
            out.resize(base + total, 0);
            let mut slices: Vec<&mut [u8]> = Vec::with_capacity(blocks.len());
            let mut rest: &mut [u8] = &mut out[base..];
            for b in &blocks {
                let (a, r) = std::mem::take(&mut rest).split_at_mut(b.isize);
                slices.push(a);
                rest = r;
            }
            let cbuf = &self.buf;
            blocks
                .par_iter()
                .zip(slices.into_par_iter())
                .try_for_each_init(Decompressor::new, |d, (b, dst)| -> Result<()> {
                    let n = d
                        .deflate_decompress(&cbuf[b.cstart..b.cend], dst)
                        .map_err(|e| anyhow::anyhow!("BGZF 块解压失败: {:?}", e))?;
                    if n != dst.len() {
                        bail!("BGZF 块解压长度与 ISIZE 不符");
                    }
                    if libdeflater::crc32(dst) != b.crc {
                        bail!("BGZF 块 CRC32 校验失败");
                    }
                    Ok(())
                })?;
            self.bytes.fetch_add(consumed as u64, Ordering::Relaxed);
            if total == 0 {
                // 只有空块（如 EOF 标记块），继续读
                continue;
            }
            return Ok(true);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn input_meter_excludes_buffered_read_ahead() -> Result<()> {
        let bytes = Arc::new(AtomicU64::new(0));
        let mut stream = Counted {
            input: BufReader::new(&b"header\nbody"[..]),
            bytes: bytes.clone(),
        };
        assert_eq!(stream.fill_buf()?, b"header\nbody");
        assert_eq!(bytes.load(Ordering::Relaxed), 0);
        stream.consume(7);
        assert_eq!(bytes.load(Ordering::Relaxed), 7);
        let mut tail = [0; 4];
        stream.read_exact(&mut tail)?;
        assert_eq!(&tail, b"body");
        assert_eq!(bytes.load(Ordering::Relaxed), 11);
        Ok(())
    }

    #[test]
    fn stream_appends_batches_and_preserves_partial_lines() -> Result<()> {
        let mut reader = Blocks {
            inner: Inner::Stream(Box::new(&b"OM\nMT"[..])),
            batch: 3,
        };
        let mut out = b"#CHR".to_vec();
        assert!(reader.next_into(&mut out)?);
        assert_eq!(out, b"#CHROM\n");
        assert!(reader.next_into(&mut out)?);
        assert_eq!(out, b"#CHROM\nMT");
        assert!(!reader.next_into(&mut out)?);
        assert_eq!(out, b"#CHROM\nMT");
        Ok(())
    }
}
