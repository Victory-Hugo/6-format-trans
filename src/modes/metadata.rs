//! Metadata tables keyed by the original (string) sample ID.
use crate::reader;
use anyhow::{ensure, Context, Result};
use std::{collections::HashMap, path::Path};

pub struct Annotation {
    pub region: String,
    pub haplogroup: String,
}

pub type Table = HashMap<String, Annotation>;

pub fn read_csv(path: &Path, rdf: bool) -> Result<Table> {
    let input = reader::text(path, Default::default())?;
    let mut csv = csv::ReaderBuilder::new()
        .has_headers(rdf)
        .trim(csv::Trim::All)
        .from_reader(input);
    let mut columns = [0, 1, 2];
    if rdf {
        let header = csv.headers()?;
        for (i, key) in ["Object_ID", "Re_Population_Province", "Haplogrouper"]
            .iter()
            .enumerate()
        {
            ensure!(
                header.iter().filter(|h| h == key).count() <= 1,
                "CSV 表头列重复 {key}"
            );
            columns[i] = header
                .iter()
                .position(|h| h == *key)
                .with_context(|| format!("{} 缺少列 {key}", path.display()))?;
        }
    }
    let mut table = Table::new();
    for (i, row) in csv.records().enumerate() {
        let row = row.with_context(|| format!("CSV 解析失败 {}", path.display()))?;
        if !rdf {
            ensure!(
                row.len() == 3,
                "PopART CSV 应包含 SampleID,Region,Haplogroup 三列"
            );
            if i == 0 && row.iter().eq(["SampleID", "Region", "Haplogroup"]) {
                continue;
            }
        }
        let [id, region, hap] = columns.map(|col| &row[col]);
        ensure!(!id.is_empty(), "{} 存在空样本 ID", path.display());
        for field in [id, region, hap] {
            ensure!(
                !field.contains(['\r', '\n']) && !(rdf && field.contains(';')),
                "样本 {id} 包含不支持的分隔符"
            );
        }
        ensure!(rdf || !region.is_empty(), "样本 {id} 缺少 Region");
        let annotation = Annotation {
            region: region.to_owned(),
            haplogroup: if !rdf && hap.is_empty() {
                "Unknown"
            } else {
                hap
            }
            .to_owned(),
        };
        ensure!(
            table.insert(id.to_owned(), annotation).is_none(),
            "CSV 中样本 ID 重复 {id}"
        );
    }
    ensure!(!table.is_empty(), "无可用样本信息 {}", path.display());
    Ok(table)
}
