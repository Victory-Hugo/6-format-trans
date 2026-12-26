//! PopART NEXUS: Data and Traits share the exact same taxon labels.
use super::{fasta::Record, metadata};
use crate::{cli::Cli, ui::Ui, writer};
use anyhow::{ensure, Context, Result};
use std::{
    collections::{BTreeSet, HashSet},
    sync::atomic::Ordering,
};

fn label(name: &str) -> String {
    if name
        .chars()
        .all(|c| c.is_alphanumeric() || matches!(c, '_' | '.' | '-'))
    {
        name.to_owned()
    } else {
        format!("'{}'", name.replace('\'', "''"))
    }
}

pub fn write(cli: &Cli, ui: &Ui, records: &[Record]) -> Result<()> {
    let table = metadata::read_csv(cli.metadata.as_ref().context("缺少 --metadata")?, false)?;
    let fasta_path = cli.fasta_out.as_ref().context("缺少 --fasta-out")?;
    let regions: BTreeSet<_> = table.values().map(|a| a.region.as_str()).collect();
    let mut ids = HashSet::new();
    let mut missing = 0;
    let mut taxa = Vec::with_capacity(records.len());
    for record in records {
        let annotation = table.get(&record.id);
        if annotation.is_none() {
            missing += 1;
        }
        let hap = annotation.map_or("Unknown", |a| a.haplogroup.as_str());
        let id = format!("{}_{hap}", record.id);
        ensure!(ids.insert(id.clone()), "添加单倍群后样本名称重复 {id}");
        taxa.push((label(&id), id, annotation.map(|a| a.region.as_str())));
    }
    ui.info(format_args!(
        "Regions {}  |  Matched {}  |  Unknown {missing}",
        regions.len(),
        records.len() - missing
    ));
    // One FASTA record, one Data entry and one Traits row per sample.
    let writing = ui.write_rows(3 * records.len());
    let counter = writing.counter();
    let fasta = writer::stage(fasta_path, |out| {
        for ((_, name, _), record) in taxa.iter().zip(records) {
            writeln!(out, ">{name}\n{}", record.seq)?;
            counter.fetch_add(1, Ordering::Relaxed);
        }
        Ok(())
    })?;
    let nexus = writer::stage(&cli.output, |out| {
        writeln!(
            out,
            "#NEXUS\n\nBegin Data;\n\tDimensions ntax={} NCHAR={};",
            records.len(),
            records[0].seq.len()
        )?;
        writeln!(out, "\tFormat datatype=DNA missing=N GAP=-;\n\tMATRIX")?;
        for ((taxon, _, _), record) in taxa.iter().zip(records) {
            writeln!(out, "\t{taxon}\n{}", record.seq)?;
            counter.fetch_add(1, Ordering::Relaxed);
        }
        writeln!(
            out,
            ";\nEND;\n\nBegin Traits;\nDimensions NTraits={};",
            regions.len()
        )?;
        writeln!(out, "Format labels=yes missing=? separator=Comma;")?;
        let labels = regions
            .iter()
            .map(|s| label(s))
            .collect::<Vec<_>>()
            .join(" ");
        writeln!(out, "TraitLabels {labels};\nMatrix")?;
        let regions: Vec<_> = regions.into_iter().collect();
        let mut flags = vec![b','; regions.len() * 2 - 1];
        for flag in flags.iter_mut().step_by(2) {
            *flag = b'0';
        }
        for (taxon, _, region) in &taxa {
            let index = region.and_then(|r| regions.binary_search(&r).ok());
            if let Some(i) = index {
                flags[2 * i] = b'1';
            }
            write!(out, "{taxon} ")?;
            out.write_all(&flags)?;
            out.write_all(b"\n")?;
            if let Some(i) = index {
                flags[2 * i] = b'0';
            }
            counter.fetch_add(1, Ordering::Relaxed);
        }
        writeln!(out, ";\nend;")?;
        Ok(())
    })?;
    nexus.publish_pair(fasta)?;
    writing.finish();
    Ok(())
}
