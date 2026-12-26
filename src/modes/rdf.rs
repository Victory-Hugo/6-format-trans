//! Network RDF with one base per position and a reversible sample ID table.
use super::{build_chunk, metadata, Post};
use crate::{
    cli::Cli,
    common::Variant,
    ui::Ui,
    writer::{self, Batches},
};
use anyhow::{ensure, Context, Result};
use std::{collections::HashSet, path::Path};

#[derive(Default)]
pub struct Selection {
    /// Always indexed by *original* VCF column, including unselected samples.
    pub keep: Vec<bool>,
    mapping: Vec<(String, String)>,
    positions: Vec<u8>,
    chromosome: Option<Vec<u8>>,
}

impl Selection {
    pub fn select(&mut self, path: &Path, ids: &mut Vec<Vec<u8>>) -> Result<()> {
        let table = metadata::read_csv(path, true)?;
        let mut headers = Vec::new();
        for raw in ids.iter() {
            let id = std::str::from_utf8(raw)?;
            let annotation = table.get(id);
            self.keep.push(annotation.is_some());
            if let Some(a) = annotation {
                ensure!(!id.contains([';', '\r', '\n']), "RDF 样本名包含分隔符 {id}");
                let mut name = String::new();
                name.push(id.chars().next().context("空样本名")?);
                if let Some(c) = id.split('_').nth(1).and_then(|s| s.chars().next()) {
                    name.push(c);
                }
                name.push_str(&(headers.len() + 1).to_string());
                headers.push(format!("{name};1;{};{};", a.region, a.haplogroup).into_bytes());
                self.mapping.push((id.to_owned(), name));
            }
        }
        ensure!(!headers.is_empty(), "VCF 与 CSV 之间没有匹配的样本 ID");
        let mut names = HashSet::new();
        for (_, name) in &self.mapping {
            ensure!(names.insert(name), "RDF 样本改名后发生冲突 {name}");
        }
        *ids = headers;
        Ok(())
    }

    pub fn add_site(&mut self, line: &[u8], number: u64) -> Result<()> {
        let mut columns = line.split(|&ch| ch == b'\t');
        let chrom = columns.next().context("缺少 CHROM")?;
        ensure!(
            !chrom.is_empty() && chrom != b".",
            "第 {number} 行 CHROM 无效"
        );
        let first = self.chromosome.get_or_insert_with(|| chrom.to_vec());
        ensure!(
            first == chrom,
            "第 {number} 行含不同染色体，RDF 仅记录 POS，请先筛选单条染色体"
        );
        let position = columns.next().context("缺少 POS")?;
        ensure!(
            !position.is_empty() && position.iter().all(u8::is_ascii_digit),
            "第 {number} 行 POS 无效"
        );
        self.positions.extend_from_slice(position);
        self.positions.push(b';');
        Ok(())
    }

    pub fn write(
        &self,
        cli: &Cli,
        ui: &Ui,
        headers: &[Vec<u8>],
        variants: &[Variant],
    ) -> Result<()> {
        let path = cli.mapping_out.as_ref().context("缺少 --mapping-out")?;
        ui.info(format_args!(
            "Matched {}  |  Excluded {}",
            headers.len(),
            self.keep.len() - headers.len()
        ));
        let writing = ui.write(headers.len());
        let mapping = writer::stage(path, |out| {
            let mut csv = csv::WriterBuilder::new()
                .terminator(csv::Terminator::CRLF)
                .from_writer(out);
            csv.write_record(["Original Name", "New Name"])?;
            for (original, new) in &self.mapping {
                csv.write_record([original, new])?;
            }
            csv.flush()?;
            Ok(())
        })?;
        let rdf = writer::stage(&cli.output, |out| {
            out.write_all(b"  ;1.0\n")?;
            out.write_all(&self.positions)?;
            out.write_all(b"\n")?;
            for _ in variants {
                out.write_all(b"10;")?;
            }
            out.write_all(b"\n\n")?;
            writer::write_batches(
                out,
                headers.len(),
                Batches::variants(variants.len()),
                &writing,
                |a, b| build_chunk(a, b, headers, variants, variants.len(), Post::Strict),
            )
        })?;
        rdf.publish_pair(mapping)?;
        writing.finish();
        Ok(())
    }
}
