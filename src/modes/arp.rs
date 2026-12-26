//! Arlequin project with populations in order of first appearance.
use super::fasta::{latin1, Record};
use crate::{cli::Cli, reader, ui::Ui, writer};
use anyhow::{ensure, Context, Result};
use std::{
    collections::{HashMap, HashSet},
    io::Read,
    sync::atomic::Ordering,
};

pub fn write(cli: &Cli, ui: &Ui, records: &[Record]) -> Result<()> {
    let sequences: HashMap<_, _> = records
        .iter()
        .map(|r| (r.id.as_str(), r.seq.as_str()))
        .collect();
    let groups_file = cli.groups.as_ref().context("缺少 --groups")?;
    let mut groups: Vec<(String, Vec<String>)> = Vec::new();
    let mut indices = HashMap::new();
    let mut seen = HashSet::new();
    let mut absent = 0;
    let mut skipped = 0;
    let mut bytes = Vec::new();
    reader::text(groups_file, Default::default())?.read_to_end(&mut bytes)?;
    let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(&bytes);
    let decoded;
    let table = match std::str::from_utf8(bytes) {
        Ok(text) => text,
        Err(_) => {
            decoded = latin1(bytes);
            &decoded
        }
    };
    for text in table.lines() {
        if text.trim().is_empty() {
            continue;
        }
        let mut fields = text.split('\t').map(str::trim);
        let (Some(id), Some(group), None) = (fields.next(), fields.next(), fields.next()) else {
            skipped += 1;
            continue;
        };
        ensure!(
            !id.is_empty()
                && !id.contains(char::is_whitespace)
                && !group.is_empty()
                && !group.contains('"'),
            "无效的分组记录 {text}"
        );
        ensure!(seen.insert(id.to_owned()), "分组表中样本 ID 重复 {id}");
        if !sequences.contains_key(id) {
            absent += 1;
        }
        let index = indices.entry(group.to_owned()).or_insert_with(|| {
            groups.push((group.to_owned(), Vec::new()));
            groups.len() - 1
        });
        groups[*index].1.push(id.to_owned());
    }
    ensure!(!groups.is_empty(), "分组文件需要两列，用制表符分隔");
    let size = seen.len();
    let fallback = "N".repeat(records[0].seq.len());
    ui.info(format_args!(
        "Groups {}  |  Matched {}  |  Missing {absent}  |  Skipped {skipped}",
        groups.len(),
        size - absent
    ));
    if absent > 0 {
        ui.warn(format_args!(
            "{absent} 个样本无序列，按比对长度 {} 补 N",
            fallback.len()
        ));
    }
    let writing = ui.write(size);
    let counter = writing.counter();
    writer::stage(&cli.output, |out| {
        writeln!(out, "[Profile]\n   Title = \"Genetic Diversity Analysis\"\n   NbSamples = {}", groups.len())?;
        writeln!(out, "   DataType = DNA\n   GenotypicData = 0\n   LocusSeparator = NONE\n   MissingData = \"N\"\n   CompDistMatrix = 1\n\n[Data]\n")?;
        for (name, samples) in groups {
            writeln!(out, "[[Samples]]\n   SampleName = \"{name}\"\n   SampleSize = {}\n   SampleData= {{", samples.len())?;
            for id in samples {
                let seq = sequences.get(id.as_str()).copied().unwrap_or(&fallback);
                writeln!(out, "       {id} 1 {seq}")?;
                counter.fetch_add(1, Ordering::Relaxed);
            }
            writeln!(out, "   }}\n")?;
        }
        Ok(())
    })?.publish()?;
    writing.finish();
    Ok(())
}
