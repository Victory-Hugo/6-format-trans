use crate::ui::{self, text};
use crate::APP_NAME;
use anyhow::{ensure, Context, Result};
use clap::{Parser, ValueEnum};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Mode {
    Plink,
    Vcf,
    Mtdna,
    Microarray,
    Rdf,
    Arp,
    Nex,
    Mtphyl,
}

impl Mode {
    pub fn label(self) -> &'static str {
        match self {
            Self::Plink => "PLINK",
            Self::Vcf => "VCF",
            Self::Mtdna => "mtDNA",
            Self::Microarray => "Microarray",
            Self::Rdf => "Network",
            Self::Arp => "Arlequin",
            Self::Nex => "PopART",
            Self::Mtphyl => "mtPhyl",
        }
    }
}

#[derive(Clone, Copy, Default, ValueEnum)]
pub enum CompatArg {
    #[default]
    B8,
    Latest,
}

#[derive(Parser)]
#[command(
    name = APP_NAME, bin_name = APP_NAME,
    version, styles = ui::styles(), color = ui::color_choice(), arg_required_else_help = true,
    about = ui::heading(APP_NAME, env!("CARGO_PKG_VERSION"),
        "VCF, BCF & FASTA converter / 遗传数据格式转换"),
    after_help = ui::examples(APP_NAME, &[
        ("PLINK / 默认兼容模式", &[
            "-i in.vcf -o out.fasta",
            "-i in.vcf.gz -o out.fasta.gz -t 24",
            "-i in.bcf -o out.fasta --mode plink --keep-zero",
        ]),
        ("VCF - IUPAC / 杂合 SNP 使用简并碱基", &[
            "-i in.vcf.gz -o snps.fasta --mode vcf --snps-only",
            "-i in.bcf -o snps.fasta.gz --mode vcf --snps-only -t 16",
        ]),
        ("mtDNA - rCRS / 线粒体全序列重建", &[
            "-i mt.vcf.gz -o mt.fasta.gz --mode mtdna -r data/rcrs.fasta",
            "-i mt.bcf -o mt.fasta --mode mtdna -r data/rcrs.fasta -S samples.txt",
        ]),
        ("Microarray - heterozygotes to N / 芯片 VCF，杂合写为 N", &[
            "-i chip.vcf.gz -o chip.fasta --mode microarray",
            "-i chip.bcf -o chip.fasta.gz --mode microarray --snps-only",
        ]),
        ("Network - RDF + mapping CSV / 位点与样本改名对照表", &[
            "-i mt.vcf.gz -o network.rdf --mode rdf --metadata info.csv",
            "-i mt.bcf -o network.rdf --mode rdf --metadata info.csv --snps-only --mapping-out names.csv",
        ]),
        ("Arlequin - ARP / 按群体分组", &[
            "-i aligned.fasta -o population.arp --mode arp --groups groups.tsv",
        ]),
        ("PopART - NEXUS + FASTA / 地区性状矩阵及改名序列", &[
            "-i aligned.fasta.gz -o network.nex --mode nex --metadata groups.csv",
            "-i aligned.fasta -o network.nex --mode nex --metadata groups.csv --fasta-out renamed.fasta",
        ]),
        ("mtPhyl - gi| prefix / 添加序列标题前缀", &[
            "-i in.fasta -o mtPhyl.fasta --mode mtphyl",
        ]),
    ])
)]
pub struct Cli {
    #[arg(short, long, short_alias = 'v', alias = "vcf", value_name = "FILE",
        help = text("VCF, BCF or FASTA (gzip supported) / 支持 gzip 压缩"))]
    pub input: PathBuf,
    #[arg(short, long, value_name = "FILE",
        help = text("FASTA, RDF, ARP or NEX (.gz) / 按 .gz 后缀压缩"))]
    pub output: PathBuf,
    #[arg(long, value_enum, default_value_t = Mode::Plink, ignore_case = true,
        hide_possible_values = true, help = text("plink | vcf | mtdna | microarray | rdf | arp | nex | mtphyl / 转换模式"))]
    pub mode: Mode,
    #[arg(short, long, default_value_t = 0, hide_default_value = true, value_name = "N",
        help = text("Threads (0 = auto) / 线程数，默认自动"))]
    pub threads: usize,
    #[arg(short, long, help = text("Show errors only / 静默运行，仅显示错误"))]
    pub quiet: bool,

    #[arg(long, help_heading = "PLINK / VCF / Microarray / RDF", help = text("Keep SNPs only / 仅保留 SNP 位点"))]
    pub snps_only: bool,
    #[arg(long, help_heading = "PLINK", help = text("PLINK only, keep 0 / 保留缺失编码 0"))]
    pub keep_zero: bool,
    #[arg(long, value_enum, hide_possible_values = true, value_name = "VERSION",
        help_heading = "PLINK", help = text("PLINK b8 (default) or latest / 兼容版本"))]
    pub plink_compat: Option<CompatArg>,

    #[arg(short = 'r', long = "ref", value_name = "FASTA", help_heading = "mtDNA",
        help = text("Required rCRS reference / 16569 bp 参考序列"))]
    pub reference: Option<PathBuf>,
    #[arg(short = 'S', long, value_name = "FILE", help_heading = "mtDNA",
        help = text("Sample IDs in output order / 按名单筛选并排序"))]
    pub samples: Option<PathBuf>,
    #[arg(long, num_args = 1.., value_delimiter = ' ', value_name = "POS", help_heading = "mtDNA",
        help = text("Extra positions to mask / 额外屏蔽的位置"))]
    pub extra_mask: Vec<u32>,

    #[arg(long, value_name = "TSV", help_heading = "Arlequin / Network / PopART",
        help = text("ARP: SampleID<TAB>Group (no header) / 两列，无表头"))]
    pub groups: Option<PathBuf>,
    #[arg(
        long,
        value_name = "CSV",
        help_heading = "Arlequin / Network / PopART",
        help = format!("{}\n{}", text("RDF: Object_ID,Re_Population_Province,Haplogrouper (header required) / 必须有表头"), text("NEX: SampleID,Region,Haplogroup (header optional) / 可省略表头"))
    )]
    pub metadata: Option<PathBuf>,
    #[arg(long, value_name = "CSV", help_heading = "Arlequin / Network / PopART",
        help = text("RDF: <stem>.mapping.csv / 样本改名对照表"))]
    pub mapping_out: Option<PathBuf>,
    #[arg(long, value_name = "FASTA", help_heading = "Arlequin / Network / PopART",
        help = text("NEX: <stem>.haplogroup.fasta / 带单倍群的序列"))]
    pub fasta_out: Option<PathBuf>,
}

impl Cli {
    pub fn validate(&mut self) -> Result<()> {
        if self.mode != Mode::Plink {
            ensure!(
                !self.keep_zero && self.plink_compat.is_none(),
                "--keep-zero 和 --plink-compat 只适用于 --mode plink"
            );
        }
        if self.mode == Mode::Mtdna {
            ensure!(
                !self.snps_only,
                "mtDNA 模式已按 SNV 规则筛选，请移除 --snps-only"
            );
        } else {
            ensure!(
                self.reference.is_none() && self.samples.is_none() && self.extra_mask.is_empty(),
                "-r/--ref、-S/--samples 和 --extra-mask 只适用于 --mode mtdna"
            );
        }
        ensure!(
            !self.snps_only
                || matches!(
                    self.mode,
                    Mode::Plink | Mode::Vcf | Mode::Microarray | Mode::Rdf
                ),
            "--snps-only 只适用于 plink、vcf、microarray 和 rdf"
        );
        ensure!(
            self.groups.is_some() == (self.mode == Mode::Arp),
            "--groups <TSV> 是 arp 模式的必填专用参数"
        );
        ensure!(
            self.metadata.is_some() == matches!(self.mode, Mode::Nex | Mode::Rdf),
            "--metadata <CSV> 是 rdf 和 nex 模式的必填专用参数"
        );
        ensure!(
            self.mapping_out.is_none() || self.mode == Mode::Rdf,
            "--mapping-out 只适用于 rdf"
        );
        ensure!(
            self.fasta_out.is_none() || self.mode == Mode::Nex,
            "--fasta-out 只适用于 nex"
        );

        let mut base = self.output.clone();
        if crate::writer::is_gzip(&base) {
            base.set_extension("");
        }
        match self.mode {
            Mode::Rdf => {
                self.mapping_out
                    .get_or_insert_with(|| base.with_extension("mapping.csv"));
            }
            Mode::Nex => {
                self.fasta_out
                    .get_or_insert_with(|| base.with_extension("haplogroup.fasta"));
            }
            _ => {}
        }
        let mut paths = vec![&self.input];
        paths.extend(
            [&self.groups, &self.metadata, &self.reference, &self.samples]
                .into_iter()
                .flatten(),
        );
        for output in std::iter::once(&self.output)
            .chain(self.mapping_out.iter())
            .chain(self.fasta_out.iter())
        {
            let name = output.as_os_str().as_encoded_bytes();
            ensure!(
                !name.is_empty()
                    && !name.ends_with(b"/")
                    && !name.ends_with(b"/.")
                    && output.file_name().is_some(),
                "输出必须是文件路径 {}",
                output.display()
            );
            let exists = output
                .try_exists()
                .with_context(|| format!("无法访问输出路径 {}", output.display()))?;
            ensure!(
                exists || !output.is_symlink(),
                "输出是失效的符号链接 {}",
                output.display()
            );
            ensure!(!output.is_dir(), "输出路径是目录 {}", output.display());
            for other in &paths {
                ensure!(
                    !same_file(output, other)?,
                    "输出路径冲突 {} 和 {}",
                    output.display(),
                    other.display()
                );
            }
            paths.push(output);
        }
        Ok(())
    }
}

fn same_file(a: &Path, b: &Path) -> Result<bool> {
    #[cfg(unix)]
    match (a.metadata(), b.metadata()) {
        (Ok(x), Ok(y)) => {
            use std::os::unix::fs::MetadataExt;
            return Ok(x.dev() == y.dev() && x.ino() == y.ino());
        }
        // A pipe such as /dev/fd/63 has an inode but cannot be canonicalized.
        (Ok(_), Err(_)) | (Err(_), Ok(_)) => return Ok(false),
        _ => {}
    }
    // Resolve parent aliases even when neither output exists yet.
    fn resolved(p: &Path) -> Result<PathBuf> {
        if p.exists() {
            return Ok(p.canonicalize()?);
        }
        let parent = p
            .parent()
            .filter(|s| !s.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        Ok(parent
            .canonicalize()
            .with_context(|| format!("无法访问目录 {}", parent.display()))?
            .join(p.file_name().context("无效文件名")?))
    }
    Ok(resolved(a)? == resolved(b)?)
}
