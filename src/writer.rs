//! Ordered FASTA output. Workers build batches, one writer owns the (optional) gzip stream.
use crate::ui::Ui;
use anyhow::{anyhow, Context, Result};
use flate2::{write::GzEncoder, Compression};
use rayon::prelude::*;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering;

pub fn is_gzip(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
}

pub struct Batches {
    chunk: usize,
    group: usize,
    queue: usize,
}

impl Batches {
    // Cap the number of sequences in flight for long, whole-genome samples.
    pub fn variants(seq_len: usize) -> Self {
        let per_sample = seq_len + 32;
        let chunk = ((32 << 20) / per_sample).clamp(1, 256);
        let batch_bytes = chunk * per_sample;
        Self {
            chunk,
            group: ((2usize << 30) / batch_bytes).clamp(1, rayon::current_num_threads() * 2),
            queue: ((1 << 30) / batch_bytes).clamp(2, 64),
        }
    }

    pub fn mtdna() -> Self {
        Self {
            chunk: 128,
            group: rayon::current_num_threads(),
            queue: 8,
        }
    }
}

/// Stage new format outputs next to their destination, so a parse error
/// cannot truncate an existing file. Finish both streams before publishing a pair.
pub struct Pending {
    path: PathBuf,
    temp: Option<tempfile::TempPath>,
}

impl Pending {
    pub fn publish(self) -> Result<()> {
        if let Some(temp) = self.temp {
            temp.persist(&self.path)
                .with_context(|| format!("无法保存 {}", self.path.display()))?;
        }
        Ok(())
    }

    /// Restore an existing sidecar if the main rename fails (e.g. permissions).
    pub fn publish_pair(self, sidecar: Pending) -> Result<()> {
        if self.temp.is_none() || sidecar.temp.is_none() {
            sidecar.publish()?;
            return self.publish();
        }
        let path = sidecar.path.clone();
        let backup = if path.try_exists()? {
            let dir = tempfile::tempdir_in(path.parent().context("无效附加文件路径")?)?;
            fs::rename(&path, dir.path().join("previous"))
                .with_context(|| format!("无法替换 {}", path.display()))?;
            Some(dir)
        } else {
            None
        };
        let side_result = sidecar.publish();
        let published = side_result.is_ok();
        let result = side_result.and_then(|_| self.publish());
        if result.is_err() {
            if let Some(dir) = backup {
                if let Err(err) = fs::rename(dir.path().join("previous"), &path) {
                    let saved = dir.keep().join("previous");
                    return result.context(format!(
                        "还原附加文件失败 ({err})，原件位于 {}",
                        saved.display()
                    ));
                }
            } else if published {
                fs::remove_file(&path)?;
            }
        }
        result
    }
}

pub fn stage(
    path: &Path,
    write: impl FnOnce(&mut (dyn Write + Send)) -> Result<()>,
) -> Result<Pending> {
    // Preserve output symlinks. Device and process descriptors are streams.
    let direct = matches!(path.to_str(), Some("/dev/stdout" | "/dev/stderr"))
        || path.starts_with("/dev/fd")
        || path.starts_with("/proc")
        || path.metadata().is_ok_and(|m| !m.is_file());
    let target = if !direct && path.is_symlink() {
        path.canonicalize()?
    } else {
        path.to_owned()
    };
    let (file, temp) = if direct {
        (File::create(path)?, None)
    } else {
        let parent = target.parent().unwrap_or(Path::new("."));
        let (file, temp) = tempfile::NamedTempFile::new_in(parent)
            .with_context(|| format!("无法创建输出 {}", path.display()))?
            .into_parts();
        (file, Some(temp))
    };
    stream(file, is_gzip(path), write).with_context(|| format!("写出失败 {}", path.display()))?;
    Ok(Pending { path: target, temp })
}

fn stream(
    file: File,
    gzip: bool,
    write: impl FnOnce(&mut (dyn Write + Send)) -> Result<()>,
) -> Result<()> {
    let mut output = BufWriter::with_capacity(8 << 20, file);
    if gzip {
        let mut encoder = GzEncoder::new(&mut output, Compression::fast());
        write(&mut encoder)?;
        encoder.finish()?;
    } else {
        write(&mut output)?;
    }
    output.flush()?;
    Ok(())
}

pub fn write_fasta(
    path: &Path,
    samples: usize,
    batches: Batches,
    ui: &Ui,
    build: impl Fn(usize, usize) -> Vec<u8> + Sync,
) -> Result<()> {
    let file = File::create(path).with_context(|| format!("无法创建 {}", path.display()))?;
    let writing = ui.write(samples);
    stream(file, is_gzip(path), |out| {
        write_batches(out, samples, batches, &writing, build)
    })
    .with_context(|| format!("写出 FASTA 失败 {}", path.display()))?;
    writing.finish();
    Ok(())
}

pub fn write_batches(
    out: &mut (dyn Write + Send),
    samples: usize,
    batches: Batches,
    writing: &crate::ui::Progress,
    build: impl Fn(usize, usize) -> Vec<u8> + Sync,
) -> Result<()> {
    let written = writing.counter();
    let (tx, rx) = crossbeam_channel::bounded::<(usize, Vec<u8>)>(batches.queue);
    std::thread::scope(|scope| {
        let writer = scope.spawn(move || -> Result<()> {
            for (end, buf) in rx {
                out.write_all(&buf)?;
                written.store(end as u64, Ordering::Relaxed);
            }
            Ok(())
        });
        let ranges: Vec<_> = (0..samples)
            .step_by(batches.chunk)
            .map(|s| (s, (s + batches.chunk).min(samples)))
            .collect();
        'groups: for group in ranges.chunks(batches.group) {
            let chunks: Vec<_> = group
                .par_iter()
                .map(|&(start, end)| (end, build(start, end)))
                .collect();
            for chunk in chunks {
                if tx.send(chunk).is_err() {
                    break 'groups;
                }
            }
        }
        drop(tx);
        writer.join().map_err(|_| anyhow!("写线程异常退出"))?
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failed_main_rename_restores_sidecar() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let output = dir.path().join("out.rdf");
        let mapping = dir.path().join("out.mapping.csv");
        fs::write(&mapping, "previous")?;
        let main = stage(&output, |_| Ok(()))?;
        let side = stage(&mapping, |_| Ok(()))?;
        // Simulate a directory appearing after CLI validation.
        fs::create_dir(&output)?;
        assert!(main.publish_pair(side).is_err());
        assert_eq!(fs::read(&mapping)?, b"previous");
        Ok(())
    }
}
