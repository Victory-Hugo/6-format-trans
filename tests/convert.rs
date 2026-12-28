//! The BCF fixture is produced with
//! bcftools view --no-version -Ob -o mixed.bcf mixed.vcf
//! The tests themselves do not use any external tools.
use flate2::{read::MultiGzDecoder, write::GzEncoder, Compression};
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let root = std::env::temp_dir().join(format!("FormatTrans-{}-{name}", std::process::id()));
        fs::create_dir(&root).unwrap();
        Self(root)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn decode(bytes: &[u8]) -> Vec<u8> {
    let mut result = Vec::new();
    MultiGzDecoder::new(bytes).read_to_end(&mut result).unwrap();
    result
}

fn convert(input: &Path, output: &Path, args: &[&str]) -> Vec<u8> {
    let run = Command::new(env!("CARGO_BIN_EXE_FormatTrans"))
        .args(["-t", "2", "-i"])
        .arg(input)
        .arg("-o")
        .arg(output)
        .args(args)
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{input:?} {args:?}: {log}");
    assert!(log.starts_with("🧬FormatTrans "));
    assert!(run.stdout.is_empty() && !log.contains(['\r', '\x1b']));
    if args.contains(&"mtphyl") {
        assert!(log.contains("1/1 COPY"));
    } else {
        assert!(log.contains("1/2 READ") && log.contains("2/2 WRITE"));
    }
    assert!(log.contains("DONE"));
    let data = fs::read(output).unwrap();
    if output.extension().unwrap() == "gz" {
        assert!(data.starts_with(&[0x1f, 0x8b]));
        decode(&data)
    } else {
        data
    }
}

#[test]
fn command_name() {
    let output = |arg: &str| {
        let run = Command::new(env!("CARGO_BIN_EXE_FormatTrans"))
            .env("NO_COLOR", "1")
            .arg(arg)
            .output()
            .unwrap();
        assert!(run.status.success());
        String::from_utf8(run.stdout).unwrap()
    };
    let help = output("--help");
    assert!(help.starts_with("🧬FormatTrans "));
    assert!(help.contains("用法: 🧬FormatTrans "));
    assert!(help.contains("🧬FormatTrans -i in.bcf"));
    assert_eq!(
        output("--version").trim(),
        concat!("🧬FormatTrans ", env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn format_matrix() {
    let temp = Scratch::new("matrix");
    let vcf = Path::new("tests/fixtures/mixed.vcf");
    let bcf = Path::new("tests/fixtures/mixed.bcf");
    let gz = temp.0.join("mixed.vcf.gz");
    let mut encoder = GzEncoder::new(fs::File::create(&gz).unwrap(), Compression::fast());
    encoder.write_all(&fs::read(vcf).unwrap()).unwrap();
    encoder.finish().unwrap();
    let raw = temp.0.join("raw-without-extension");
    fs::write(&raw, decode(&fs::read(bcf).unwrap())).unwrap();

    for mode in ["plink", "vcf", "mtdna"] {
        let args = match mode {
            "plink" => vec![],
            "vcf" => vec!["--mode", "vcf", "--snps-only"],
            _ => vec!["--mode", "mtdna"],
        };
        let expected = convert(vcf, &temp.0.join("baseline.fasta"), &args);
        match mode {
            "plink" => assert_eq!(expected, b">s1\nGGTCN\n>s2\nANTATA\n>s3\nANTNA\n"),
            "vcf" => assert_eq!(expected, b">s1\nGGCN\n>s2\nANTA\n>s3\nRWNA\n"),
            _ => {
                let text = std::str::from_utf8(&expected).unwrap();
                let seqs: Vec<_> = text.lines().skip(1).step_by(2).collect();
                assert_eq!(seqs.len(), 3);
                assert!(seqs.iter().all(|s| s.len() == 16554));
                assert!(seqs[0].starts_with("GGTCN") && seqs[2].starts_with("NNTNA"));
            }
        }
        for input in [vcf, &gz, bcf, &raw] {
            for file in ["out.fasta", "out.fasta.gz"] {
                let observed = convert(input, &temp.0.join(file), &args);
                assert!(observed == expected, "{mode} {input:?} {file}");
            }
        }
    }
}

#[test]
fn embedded_rcrs_matches_the_reference_file() {
    let temp = Scratch::new("rcrs");
    let input = Path::new("tests/fixtures/mixed.vcf");
    let run = |args: &[&str]| convert(input, &temp.0.join("out.fasta"), args);
    let embedded = run(&["--mode", "mtdna"]);
    assert_eq!(embedded, run(&["--mode", "mtdna", "-r", "data/rcrs.fasta"]));
}

#[test]
fn mtdna_reordering_and_mask() {
    let temp = Scratch::new("subset");
    let list = temp.0.join("ids.txt");
    fs::write(&list, "s3\ns1\n").unwrap();
    let output = convert(
        Path::new("tests/fixtures/mixed.bcf"),
        &temp.0.join("subset.fasta.gz"),
        &[
            "--mode",
            "mtdna",
            "-S",
            list.to_str().unwrap(),
            "--extra-mask",
            "1",
            "2",
        ],
    );
    let text = std::str::from_utf8(&output).unwrap();
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len(), 4);
    assert_eq!((lines[0], lines[2]), (">s3", ">s1"));
    assert_eq!(lines[1].len(), 16552);
    assert!(lines[1].starts_with("TNA"));
}

#[test]
fn invalid_inputs_do_not_report_success() {
    let temp = Scratch::new("invalid");
    let truncated = temp.0.join("broken.bcf");
    let mut bcf = decode(include_bytes!("fixtures/mixed.bcf"));
    bcf.pop();
    fs::write(&truncated, bcf).unwrap();
    let out = temp.0.join("out.fasta.gz");
    for args in [
        vec!["-i", truncated.to_str().unwrap()],
        vec![
            "-i",
            "tests/fixtures/mixed.vcf",
            "--mode",
            "mtdna",
            "-r",
            "tests/fixtures/mixed.vcf",
        ],
        vec![
            "-i",
            "tests/fixtures/mixed.vcf",
            "--mode",
            "vcf",
            "--keep-zero",
        ],
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_FormatTrans"))
            .args(args)
            .arg("-o")
            .arg(&out)
            .output()
            .unwrap();
        assert!(!result.status.success() && !out.exists());
        assert!(!String::from_utf8_lossy(&result.stderr).contains("DONE"));
    }
}

#[test]
fn chip_and_rdf_use_the_original_sample_columns() {
    let temp = Scratch::new("chip");
    let vcf = Path::new("tests/fixtures/mixed.vcf");
    let gz = temp.0.join("chip.vcf.gz");
    let mut encoder = GzEncoder::new(fs::File::create(&gz).unwrap(), Compression::fast());
    encoder.write_all(&fs::read(vcf).unwrap()).unwrap();
    encoder.finish().unwrap();

    let info = temp.0.join("info.csv");
    fs::write(&info, "\u{feff}Haplogrouper,Object_ID,Unused,Re_Population_Province\nC,s3,1,\"重庆,中国\"\nA,s1,2,四川\n").unwrap();
    for input in [vcf, &gz, Path::new("tests/fixtures/mixed.bcf")] {
        let chip = convert(input, &temp.0.join("chip.fa.gz"), &["--mode", "microarray"]);
        assert_eq!(chip, b">s1\nGGTCN\n>s2\nANTATA\n>s3\nNNTNA\n");
        let rdf = convert(
            input,
            &temp.0.join("test.net.rdf.gz"),
            &[
                "--mode",
                "rdf",
                "--metadata",
                info.to_str().unwrap(),
                "--snps-only",
            ],
        );
        assert_eq!(
            String::from_utf8(rdf).unwrap(),
            "  ;1.0\n1;2;4;5;\n10;10;10;10;\n\n>s1;1;四川;A;\nGGCN\n>s2;1;重庆,中国;C;\nNNNA\n"
        );
        assert_eq!(
            fs::read(temp.0.join("test.net.mapping.csv")).unwrap(),
            b"Original Name,New Name\r\ns1,s1\r\ns3,s2\r\n"
        );
    }
}

#[test]
fn phased_and_invalid_calls() {
    let temp = Scratch::new("phased");
    let vcf = temp.0.join("phased.vcf");
    fs::write(
        &vcf,
        concat!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tother\tA_X\t001\n",
            "MT\t1\t.\tG\tA\t.\t.\t.\tDP:GT\t1:1\t2:0|0\t3:1|1\n",
            "MT\t2\t.\tT\tA,C\t.\t.\t.\tGT\t0\t2/2/2\t2/1\n",
            "MT\t3\t.\tT\tX\t.\t.\t.\tGT\t0\t1\t0\n",
            "MT\t4\t.\tC\tG\t.\t.\t.\tGT\t1\t2\ta\n",
            "MT\t5\t.\tA\tG\t.\t.\t.\tDP\t1\t2\t3"
        ),
    )
    .unwrap();
    let info = temp.0.join("meta.csv");
    fs::write(
        &info,
        "Object_ID,Re_Population_Province,Haplogrouper\n001,SC,D\nA_X,CQ,B\n",
    )
    .unwrap();
    let map = temp.0.join("mapping.csv.gz");
    let rdf = convert(
        &vcf,
        &temp.0.join("sites.rdf"),
        &[
            "--mode",
            "rdf",
            "--metadata",
            info.to_str().unwrap(),
            "--mapping-out",
            map.to_str().unwrap(),
        ],
    );
    assert_eq!(
        rdf,
        b"  ;1.0\n1;2;3;4;5;\n10;10;10;10;10;\n\n>AX1;1;CQ;B;\nGCNNN\n>02;1;SC;D;\nANTNN\n"
    );
    assert_eq!(
        decode(&fs::read(map).unwrap()),
        b"Original Name,New Name\r\nA_X,AX1\r\n001,02\r\n"
    );
    assert!(!temp.0.join("sites.mapping.csv").exists());
}

#[test]
fn arlequin_preserves_order_and_pads_to_alignment_length() {
    let temp = Scratch::new("arp");
    let input = temp.0.join("in.fa");
    fs::write(&input, ">S1 description\nAC\nGT\n>S2\nTG-C\n").unwrap();
    let groups = temp.0.join("groups.tsv");
    fs::write(&groups, b"S2\tZ\nS1\tCaf\xe9\nS3\tZ\n").unwrap();
    let arp = convert(
        &input,
        &temp.0.join("group.arp.gz"),
        &["--mode", "arp", "--groups", groups.to_str().unwrap()],
    );
    let arp = String::from_utf8(arp).unwrap();
    assert!(arp.contains("NbSamples = 2\n"));
    assert!(arp.contains("SampleName = \"Z\"\n   SampleSize = 2\n   SampleData= {\n       S2 1 TG-C\n       S3 1 NNNN\n"));
    assert!(arp.ends_with(
        "SampleName = \"Café\"\n   SampleSize = 1\n   SampleData= {\n       S1 1 ACGT\n   }\n\n"
    ));
}

#[test]
fn nexus_traits_default_and_explicit_sidecar() {
    let temp = Scratch::new("nex");
    let input = temp.0.join("aligned.fa.gz");
    let mut encoder = GzEncoder::new(fs::File::create(&input).unwrap(), Compression::fast());
    encoder
        .write_all(b">S2\nAC\nGT\n>S1\nTG-C\n>S3\nNNNN")
        .unwrap();
    encoder.finish().unwrap();
    let groups = temp.0.join("groups.csv");
    let rows = "S1,A,H1\nS2,\"Z,Z\",H2\n";
    fs::write(&groups, rows).unwrap();
    let mut args = vec!["--mode", "nex", "--metadata", groups.to_str().unwrap()];
    let output = temp.0.join("net.nex.gz");
    let nex = convert(&input, &output, &args);
    let text = std::str::from_utf8(&nex).unwrap();
    assert!(text.contains("ntax=3 NCHAR=4;"));
    assert!(text.contains("\tS2_H2\nACGT\n\tS1_H1\nTG-C\n\tS3_Unknown\nNNNN\n"));
    assert!(text.contains("TraitLabels A 'Z,Z';\nMatrix\nS2_H2 0,1\nS1_H1 1,0\nS3_Unknown 0,0\n"));
    let fasta = fs::read(temp.0.join("net.haplogroup.fasta")).unwrap();
    assert_eq!(fasta, b">S2_H2\nACGT\n>S1_H1\nTG-C\n>S3_Unknown\nNNNN\n");
    fs::write(&groups, format!("SampleID,Region,Haplogroup\n{rows}")).unwrap();
    let extra = temp.0.join("renamed.fa.gz");
    args.extend(["--fasta-out", extra.to_str().unwrap()]);
    assert_eq!(nex, convert(&input, &output, &args));
    assert_eq!(decode(&fs::read(extra).unwrap()), fasta);
}

#[test]
fn mtphyl_streams_and_is_idempotent() {
    let temp = Scratch::new("gi");
    let input = temp.0.join("in.fa");
    let gz = temp.0.join("out.fasta.gz");
    fs::write(&input, b">S1 description\r\nAC\r\nGT\r\n>gi|S2\nTA").unwrap();
    let expected = b">gi|S1 description\r\nAC\r\nGT\r\n>gi|S2\nTA";
    let args = ["--mode", "mtphyl"];
    assert_eq!(convert(&input, &gz, &args), expected);
    assert_eq!(convert(&gz, &temp.0.join("again.fa"), &args), expected);
}

#[test]
fn invalid_conversions_preserve_inputs_and_existing_outputs() {
    let temp = Scratch::new("bad");
    let dir = &temp.0;
    let info = "Object_ID,Re_Population_Province,Haplogrouper\ns1,CQ,H\n";
    fs::write(dir.join("info.csv"), info).unwrap();
    fs::write(dir.join("bad.fa"), ">s1\nAC\n>s2\nT\n").unwrap();
    fs::write(dir.join("groups.csv"), "s1,CQ,H\n").unwrap();
    fs::write(dir.join("empty.fa"), ">A\n").unwrap();
    fs::write(dir.join("out"), "old").unwrap();
    fs::write(dir.join("in.vcf"), include_bytes!("fixtures/mixed.vcf")).unwrap();
    for (args, expected) in [
        ("--mode rdf -i in.vcf --metadata info.csv", "--snps-only"),
        ("--mode rdf -i in.vcf --metadata groups.csv", "Object_ID"),
        (
            "--mode rdf -i in.vcf --metadata info.csv --mapping-out info.csv",
            "路径冲突",
        ),
        (
            "--mode nex -i bad.fa --metadata groups.csv --fasta-out ./out",
            "路径冲突",
        ),
        ("--mode nex -i bad.fa --metadata groups.csv", "等长"),
        ("--mode mtphyl -i empty.fa", "缺少序列"),
        ("--mode arp -i bad.fa", "--groups"),
        (
            "--mode microarray -i in.vcf --snps-only --fasta-out extra",
            "--fasta-out",
        ),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_FormatTrans"))
            .current_dir(dir)
            .args(["-o", "out", "-t", "2"])
            .args(args.split_whitespace())
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && log.contains(expected) && !log.contains("DONE"),
            "{args}: {log}"
        );
        assert_eq!(fs::read(dir.join("out")).unwrap(), b"old");
        assert_eq!(fs::read_to_string(dir.join("info.csv")).unwrap(), info);
        assert!(
            !dir.join("out.haplogroup.fasta").exists() && !dir.join("out.mapping.csv").exists()
        );
    }
}

#[test]
fn run_every_help_example() {
    let temp = Scratch::new("examples");
    let dir = &temp.0;
    let vcf = include_str!("fixtures/mixed.vcf")
        .lines()
        .filter(|line| !line.contains("\tTA\t"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    fs::write(dir.join("in.vcf"), &vcf).unwrap();
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(vcf.as_bytes()).unwrap();
    let gz = encoder.finish().unwrap();
    for name in ["in", "mt", "chip"] {
        fs::write(dir.join(format!("{name}.vcf.gz")), &gz).unwrap();
        fs::copy("tests/fixtures/mixed.bcf", dir.join(format!("{name}.bcf"))).unwrap();
    }
    for name in ["info.csv", "groups.tsv", "groups.csv"] {
        fs::copy(Path::new("tests/fixtures").join(name), dir.join(name)).unwrap();
    }
    fs::write(dir.join("samples.txt"), "s3\ns1\n").unwrap();
    let aligned = b">s1\nGGCN\n>s2\nANTA\n>s3\nNNNA\n";
    fs::write(dir.join("in.fasta"), aligned).unwrap();
    fs::write(dir.join("aligned.fasta"), aligned).unwrap();
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(aligned).unwrap();
    fs::write(dir.join("aligned.fasta.gz"), encoder.finish().unwrap()).unwrap();
    let command = || Command::new(env!("CARGO_BIN_EXE_FormatTrans"));
    let help = command()
        .arg("--help")
        .env("NO_COLOR", "1")
        .output()
        .unwrap();
    let help = String::from_utf8(help.stdout).unwrap();
    let mut count = 0;
    for args in help
        .lines()
        .filter_map(|l| l.trim().strip_prefix("🧬FormatTrans -i "))
    {
        let run = command()
            .current_dir(dir)
            .args(["-q", "-i"])
            .args(args.split_whitespace())
            .output()
            .unwrap();
        assert!(
            run.status.success() && run.stderr.is_empty() && run.stdout.is_empty(),
            "{args}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        count += 1;
    }
    assert_eq!(count, 16);
}

#[test]
fn leading_phase_markers_match_bcf_and_symbolic_calls_are_missing() {
    let temp = Scratch::new("vcf45");
    for input in ["tests/fixtures/phase.vcf", "tests/fixtures/phase.bcf"] {
        let fa = convert(
            Path::new(input),
            &temp.0.join("test.fa"),
            &["--mode", "microarray"],
        );
        assert_eq!(fa, b">s1\nAN\n>s2\nTT\n>s3\nTG\n");
        let rdf = convert(
            Path::new(input),
            &temp.0.join("out.rdf"),
            &["--mode", "rdf", "--metadata", "tests/fixtures/info.csv"],
        );
        assert_eq!(
            String::from_utf8(rdf).unwrap(),
            "  ;1.0\n7;8;\n10;10;\n\n>s1;1;四川;D4;\nAN\n>s2;1;重庆;M7;\nTT\n>s3;1;四川;B4;\nTG\n"
        );
    }
    let input = temp.0.join("symbolic.vcf");
    fs::write(
        &input,
        concat!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n",
            "MT\t1\t.\tA\t<DEL>,*,A[MT:5[\t.\t.\t.\tGT\t1\t2\t3\n",
            "MT\t2\t.\tAC\tG\t.\t.\t.\tGT\t0\t1\t0/1\n"
        ),
    )
    .unwrap();
    assert_eq!(
        convert(&input, &temp.0.join("out.fa"), &["--mode", "microarray"]),
        b">s1\nNAC\n>s2\nNG\n>s3\nNN\n"
    );
}

#[test]
fn reject_ambiguous_ids_coordinates_and_unsafe_paths() {
    let temp = Scratch::new("ambiguous");
    let d = &temp.0;
    fs::write(d.join("repeated.fa"), ">x a\nAC\n>gi|x other\nGT\n").unwrap();
    fs::write(d.join("invalid.fa"), ">x\nAC;T\n").unwrap();
    fs::write(d.join("info.csv"), include_bytes!("fixtures/info.csv")).unwrap();
    fs::write(
        d.join("duplicate.csv"),
        "Object_ID,Object_ID,Re_Population_Province,Haplogrouper\ns1,s2,CQ,D\n",
    )
    .unwrap();
    fs::write(
        d.join("mixed.vcf"),
        include_str!("fixtures/phase.vcf").replace("MT\t8", "chr1\t8"),
    )
    .unwrap();
    fs::write(d.join("names.csv"), "original").unwrap();
    for (args, expected) in [
        ("-i repeated.fa --mode mtphyl -o out.fa", "ID 重复"),
        (
            "-i invalid.fa --mode nex --metadata info.csv -o out.nex",
            "DNA",
        ),
        (
            "-i mixed.vcf --mode rdf --metadata info.csv -o out.rdf",
            "染色体",
        ),
        (
            "-i mixed.vcf --mode rdf --metadata duplicate.csv -o out.rdf",
            "表头列重复",
        ),
        (
            "-i mixed.vcf --mode rdf --metadata info.csv -o missing/ --mapping-out names.csv",
            "文件路径",
        ),
    ] {
        let run = Command::new(env!("CARGO_BIN_EXE_FormatTrans"))
            .current_dir(d)
            .args(args.split_whitespace())
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success() && log.contains(expected) && !log.contains("DONE"),
            "{args}: {log}"
        );
    }
    assert_eq!(fs::read(d.join("names.csv")).unwrap(), b"original");
    assert!(!d.join("out.fa").exists());
}

#[test]
fn arlequin_latin1_fallback_applies_to_whole_file() {
    let temp = Scratch::new("latin1");
    let input = temp.0.join("input.fa");
    let groups = temp.0.join("groups.tsv");
    fs::write(&input, b">\xc3\xa9\nAC\n>\xe9\nGT\n").unwrap();
    fs::write(&groups, b"\xc3\xa9\tA\n\xe9\tA\n").unwrap();
    let arp = convert(
        &input,
        &temp.0.join("out.arp"),
        &["--mode", "arp", "--groups", groups.to_str().unwrap()],
    );
    assert!(String::from_utf8(arp)
        .unwrap()
        .contains("Ã© 1 AC\n       é 1 GT"));
}

#[cfg(target_os = "linux")]
#[test]
fn piped_input_and_symlink_output() {
    use std::process::Stdio;
    let temp = Scratch::new("pipes");
    let real = temp.0.join("real.fa");
    let link = temp.0.join("link.fa");
    fs::write(&real, b"old").unwrap();
    std::os::unix::fs::symlink(&real, &link).unwrap();
    for output in [temp.0.join("plain.fa"), link.clone()] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_FormatTrans"))
            .args(["--mode", "mtphyl", "-i", "/dev/stdin", "-o"])
            .arg(&output)
            .stdin(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.take().unwrap().write_all(b">S1\nAC\n").unwrap();
        let result = child.wait_with_output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        assert_eq!(fs::read(&output).unwrap(), b">gi|S1\nAC\n");
    }
    assert!(link.is_symlink());
    assert_eq!(fs::read(real).unwrap(), b">gi|S1\nAC\n");
}
