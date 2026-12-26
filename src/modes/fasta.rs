//! FASTA input. ARP uses the first word, PopART matches the complete header.
use super::{arp, nex};
use crate::{
    cli::{Cli, Mode},
    reader,
    ui::Ui,
    writer,
};
use anyhow::{ensure, Context, Result};
use std::{collections::HashSet, io::BufRead};

pub struct Record {
    pub id: String,
    pub seq: String,
}

// Use one encoding per file. In particular, a Latin-1 name may itself
// consist of bytes which also happen to be a valid UTF-8 sequence.
pub fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&c| char::from(c)).collect()
}

fn dna(base: u8) -> bool {
    b"ACGTURYSWKMBDHVNX-?.".contains(&base.to_ascii_uppercase())
}

pub fn run(cli: &Cli, ui: &Ui) -> Result<()> {
    if cli.mode == Mode::Mtphyl {
        return mtphyl(cli, ui);
    }
    let reading = ui.read(&cli.input);
    let mut input = reader::text(&cli.input, reading.counter())?;
    let mut raw = Vec::<(Vec<u8>, String)>::new();
    let mut line = Vec::new();
    let arp = cli.mode == Mode::Arp;
    let mut is_latin1 = false;
    while input.read_until(b'\n', &mut line)? > 0 {
        let bytes = line
            .strip_prefix(b"\xef\xbb\xbf")
            .unwrap_or(&line)
            .trim_ascii();
        if let Some(header) = bytes.strip_prefix(b">") {
            if std::str::from_utf8(header).is_err() {
                ensure!(arp, "PopART FASTA 标题必须使用 UTF-8 编码");
                is_latin1 = true;
            }
            raw.push((header.to_vec(), String::new()));
        } else if !bytes.is_empty() {
            let (header, seq) = raw.last_mut().context("FASTA 应从 >样本名 开始")?;
            ensure!(
                bytes.iter().copied().all(dna),
                "样本 {} 序列包含无效 DNA 字符",
                String::from_utf8_lossy(header)
            );
            seq.push_str(std::str::from_utf8(bytes)?);
        }
        line.clear();
    }
    let mut records = Vec::with_capacity(raw.len());
    let mut names = HashSet::new();
    for (header, seq) in raw {
        let header = if is_latin1 {
            latin1(&header)
        } else {
            String::from_utf8(header)?
        };
        let id = if arp {
            header.split_whitespace().next().unwrap_or("")
        } else {
            header.trim()
        };
        ensure!(!id.is_empty(), "FASTA 标题缺少样本 ID");
        ensure!(names.insert(id.to_owned()), "FASTA 样本 ID 重复 {id}");
        records.push(Record {
            id: id.to_owned(),
            seq,
        });
    }
    let len = records.first().context("FASTA 中没有序列")?.seq.len();
    ensure!(len > 0, "FASTA 包含空序列");
    for record in &records {
        ensure!(
            record.seq.len() == len,
            "需要等长比对，样本 {} 长度 {}，预期 {len}",
            record.id,
            record.seq.len()
        );
    }
    reading.finish();
    ui.info(format_args!("Samples {}  |  Length {len}", records.len()));
    if arp {
        arp::write(cli, ui, &records)
    } else {
        nex::write(cli, ui, &records)
    }
}

/// Only the header prefix changes. Keep descriptions, line breaks and wrapping.
fn mtphyl(cli: &Cli, ui: &Ui) -> Result<()> {
    let copying = ui.copy(&cli.input);
    let mut input = reader::text(&cli.input, copying.counter())?;
    let mut line = Vec::new();
    let mut count = 0;
    let mut has_seq = false;
    let mut names = HashSet::new();
    let pending = writer::stage(&cli.output, |out| {
        while input.read_until(b'\n', &mut line)? > 0 {
            let bytes = line.strip_prefix(b"\xef\xbb\xbf").unwrap_or(&line);
            if let Some(header) = bytes.strip_prefix(b">") {
                ensure!(count == 0 || has_seq, "第 {count} 条 FASTA 序列为空");
                let name = header.strip_prefix(b"gi|").unwrap_or(header);
                ensure!(!name.trim_ascii().is_empty(), "FASTA 标题缺少样本 ID");
                let id = name
                    .trim_ascii()
                    .split(u8::is_ascii_whitespace)
                    .next()
                    .context("空样本名")?;
                ensure!(
                    names.insert(id.to_vec()),
                    "mtPhyl 添加前缀后样本 ID 重复 {}",
                    String::from_utf8_lossy(id)
                );
                count += 1;
                has_seq = false;
                out.write_all(b">gi|")?;
                out.write_all(name)?;
            } else {
                if !bytes.trim_ascii().is_empty() {
                    ensure!(count > 0, "FASTA 应从 >样本名 开始");
                    has_seq = true;
                }
                out.write_all(bytes)?;
            }
            line.clear();
        }
        ensure!(has_seq, "FASTA 缺少序列");
        Ok(())
    })?;
    pending.publish()?;
    copying.finish();
    ui.info(format_args!("Samples {count}"));
    Ok(())
}
