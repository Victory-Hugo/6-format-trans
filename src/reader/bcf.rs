//! Decode BCF records in bounded batches for the same parsers as text VCF.
//! No intermediate file or external converter is needed.

use super::BlockStream;
use anyhow::{ensure, Context, Result};
use noodles_bcf as bcf;
use noodles_vcf::{
    self as vcf,
    variant::{
        io::Write as _,
        record::{AlternateBases, Samples},
    },
};
use std::io::Write;

pub(super) struct Decoder {
    reader: bcf::io::Reader<BlockStream>,
    header: vcf::Header,
    record: bcf::Record,
    gt_id: Option<usize>,
    number: u64,
    emit_header: bool,
}

impl Decoder {
    pub(super) fn new(input: BlockStream) -> Result<Self> {
        let mut reader = bcf::io::Reader::from(input);
        let header = reader
            .read_header()
            .context("无法解析 BCF 表头（需要 BCF 2.2）")?;
        let gt_id = header.string_maps().strings().get_index_of("GT");
        Ok(Self {
            reader,
            header,
            record: bcf::Record::default(),
            gt_id,
            number: 0,
            emit_header: true,
        })
    }

    pub(super) fn next_into(&mut self, out: &mut Vec<u8>) -> Result<bool> {
        let start = out.len();
        if self.emit_header {
            out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
            for name in self.header.sample_names() {
                out.push(b'\t');
                out.extend_from_slice(name.as_bytes());
            }
            out.push(b'\n');
            self.emit_header = false;
        }

        while out.len() - start < 16 << 20 {
            let len = self
                .reader
                .read_record(&mut self.record)
                .with_context(|| format!("无法读取 BCF 记录 {}", self.number + 1))?;
            if len == 0 {
                break;
            }
            self.number += 1;
            self.append_record(out)
                .with_context(|| format!("无法解析 BCF 记录 {}", self.number))?;
        }

        Ok(out.len() > start)
    }

    fn append_record(&self, out: &mut Vec<u8>) -> Result<()> {
        let rec = &self.record;
        let samples = rec.samples()?;
        let n = self.header.sample_names().len();
        ensure!(samples.len() == n, "样本数与 BCF 表头不符");

        // Most files encode GT first with an int8 dictionary index and one or
        // two int8 alleles. Avoid materializing unrelated INFO and FORMAT fields
        // or allocating per genotype for large cohorts.
        if let [0x11, id, ty @ (0x11 | 0x21), rest @ ..] = samples.as_ref() {
            // PLINK b8 may inspect fields after GT on sites with >= 10 ALTs.
            let needs_aux = rec.alternate_bases().len() >= 10 && samples.format_count() > 1;
            if Some(usize::from(*id)) == self.gt_id && *id < 128 && !needs_aux {
                let width = usize::from(ty >> 4);
                let calls = rest.get(..n * width).context("BCF GT 数据被截断")?;
                let chrom = rec.reference_sequence_name(self.header.string_maps())?;
                let pos = rec
                    .variant_start()
                    .transpose()?
                    .map(usize::from)
                    .unwrap_or(0);
                write!(out, "{chrom}\t{pos}\t")?;
                let ids = rec.ids();
                out.extend_from_slice(if ids.as_ref().is_empty() {
                    b"."
                } else {
                    ids.as_ref()
                });
                out.push(b'\t');
                out.extend_from_slice(rec.reference_bases().as_ref());
                out.push(b'\t');
                let alts = rec.alternate_bases();
                if alts.is_empty() {
                    out.push(b'.');
                }
                for (i, alt) in alts.iter().enumerate() {
                    if i != 0 {
                        out.push(b',');
                    }
                    out.extend_from_slice(alt?.unwrap_or(".").as_bytes());
                }
                out.extend_from_slice(b"\t.\t.\t.\tGT");
                out.reserve(n * (2 * width) + 1);
                for gt in calls.chunks_exact(width) {
                    out.push(b'\t');
                    push_allele(out, gt[0])?;
                    // 0x81 terminates a haploid call in a diploid vector.
                    if width == 2 && gt[1] != 0x81 {
                        out.push(if gt[1] & 1 == 0 { b'/' } else { b'|' });
                        push_allele(out, gt[1])?;
                    }
                }
                out.push(b'\n');
                return Ok(());
            }
        }
        // Wider integers, polyploid samples, and nonstandard FORMAT layouts.
        vcf::io::Writer::new(out).write_variant_record(&self.header, rec)?;
        Ok(())
    }
}

#[inline]
fn push_allele(out: &mut Vec<u8>, code: u8) -> Result<()> {
    ensure!(code < 128, "无效的 BCF GT 编码");
    match code >> 1 {
        0 => out.push(b'.'),
        n @ 1..=10 => out.push(b'0' + n - 1),
        n => write!(out, "{}", n - 1)?,
    }
    Ok(())
}
