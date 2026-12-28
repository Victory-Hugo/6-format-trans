# 🧬FormatTrans

🧬FormatTrans 是一款用 Rust 编写的遗传数据格式转换工具。一个命令提供 8 种模式，可读取 **VCF、BCF 和 FASTA**，生成 **FASTA、Network RDF、Arlequin ARP 和 PopART NEXUS**，支持 gzip 压缩。

## 快速开始

Linux x86_64 用户可直接运行仓库中的 [bin/🧬FormatTrans](bin/🧬FormatTrans)。程序采用静态链接，无需安装 Rust、Python、PLINK、bcftools 或外部压缩工具。

```bash
git clone https://github.com/Victory-Hugo/6-format-trans.git
cd 6-format-trans
./bin/🧬FormatTrans --version
./bin/🧬FormatTrans --help
```

已有本地仓库时，直接在 **仓库根目录** 运行。可执行文件位于 `bin/`，参考序列位于 `data/`，Cargo 的构建和测试命令也在根目录执行。

用自带的 [BCF 样例](tests/fixtures/mixed.bcf) 提取 SNP 并检查结果。输出的 FASTA 文件应包含 3 条序列。

```bash
mkdir -p output
./bin/🧬FormatTrans -i tests/fixtures/mixed.bcf -o output/demo.fasta --mode vcf --snps-only
cat output/demo.fasta
```

## 常用命令

将示例文件名换成实际输入路径。`--help` 中按模式列出了 16 条命令。

```bash
mkdir -p output

# 提取 SNP，按原始基因型转换，直接写入压缩文件
./bin/🧬FormatTrans -i input.vcf.gz -o output/snps.fasta.gz --mode vcf --snps-only -t 24

# 从 BCF 生成普通 FASTA，默认使用 PLINK 兼容模式
./bin/🧬FormatTrans -i input.bcf -o output/variants.fasta

# 根据内置 rCRS 生成 mtDNA 比对，每个样本 16554 个碱基
./bin/🧬FormatTrans -i mt.vcf -o output/alignment.fasta.gz --mode mtdna
```

如果复制文件时丢失了执行权限，可运行 `chmod +x bin/🧬FormatTrans` 恢复。

## 选择转换模式

| `--mode` | 序列生成方式 | 相关选项 |
| --- | --- | --- |
| [plink](docs/variants.md)（默认） | 按位点顺序拼接，兼容 PLINK 1.9 流程 | `--snps-only`、`--keep-zero`、`--plink-compat b8` 或 `latest` |
| [vcf](docs/variants.md) | 按原始 GT 转换，杂合 SNP 使用 IUPAC 简并碱基 | `--snps-only` |
| [mtdna](docs/mtdna.md) | 按 rCRS 坐标生成全长比对，默认删除 15 个屏蔽位置 | rCRS 已内置，可选 `-S`、`--extra-mask` 和 `-r` |
| microarray | 从芯片 VCF 或 BCF 按记录顺序拼接，杂合及缺失写为单个 N | `--snps-only` |
| rdf | 按芯片规则生成 Network RDF 和样本改名对照表 | `--metadata` 必填，可用 `--mapping-out`、`--snps-only` |
| arp | 从等长 FASTA 和群体分组生成 Arlequin 项目 | 必填 `--groups` |
| nex | 从等长 FASTA 生成 PopART NEXUS 和带单倍群的 FASTA | `--metadata` 必填，可用 `--fasta-out` |
| mtphyl | 给 FASTA 标题添加 `gi\|` 前缀，保留描述和换行 | 无需分组或参考序列 |

迁移旧脚本时，将 `vcf2fasta` 替换为 `🧬FormatTrans`，将独立的 `mtvcf2fasta` 替换为 `🧬FormatTrans --mode mtdna`。旧输入选项 `-v` 和 `--vcf` 仍可作为 `-i` 的别名。

## 用自带数据试跑其他五种模式

以下命令可直接在项目根目录运行。示例中的样本名和群体信息为测试数据。

```bash
mkdir -p output
./bin/🧬FormatTrans --mode microarray -i tests/fixtures/mixed.bcf --snps-only -o output/chip.fasta.gz
./bin/🧬FormatTrans --mode rdf -i tests/fixtures/mixed.vcf --snps-only --metadata tests/fixtures/info.csv -o output/network.rdf
./bin/🧬FormatTrans --mode arp -i output/chip.fasta.gz --groups tests/fixtures/groups.tsv -o output/population.arp
./bin/🧬FormatTrans --mode nex -i output/chip.fasta.gz --metadata tests/fixtures/groups.csv -o output/network.nex
./bin/🧬FormatTrans --mode mtphyl -i output/chip.fasta.gz -o output/mtPhyl.fasta
```

### 芯片和 Network

`microarray` 和 `rdf` 的起点是已经生成的 VCF 或 BCF。程序按 FORMAT 中的 GT 键读取基因型，单倍体和纯合基因型保留对应的 REF 或 ALT，支持多等位位点及相位分隔符。杂合、缺失、非法或越界的 GT 输出单个 `N`。整个 ALT 为 `X` 或 `.` 时视为没有替代等位基因。芯片模式遇到符号 ALT（如 `<DEL>`）、断点或 `*` 占位符时以 `N` 代替。其余情况直接拼接等位基因，含插入缺失时序列长度可能不同。需要等长序列时加 `--snps-only`。根据参考基因组补齐其余位置请用 `mtdna`。

RDF 要求每个位点对应一个碱基，遇到非单碱基记录时会提示使用 `--snps-only`。RDF 只记录 POS，保留的位点来自多条染色体时程序会报错。程序按原变异文件的样本顺序保留与 CSV 匹配的列，位点权重为 10。新名称依次拼接原名首字符、第一个下划线后的首字符（如有）以及从 1 开始的序号。

[`--metadata info.csv`](tests/fixtures/info.csv) 必须有以下列名，允许调换列顺序及保留其他列。样本 ID 按字符串匹配，保留前导零。

```csv
Object_ID,Re_Population_Province,Haplogrouper
s1,四川,D4
s2,重庆,M7
```

### Arlequin、PopART 和 mtPhyl

- **ARP** 使用 [`--groups groups.tsv`](tests/fixtures/groups.tsv)，无表头，每行依次为样本 ID 和群体名，两列之间用一个制表符分隔。匹配 FASTA 标题的第一个单词，按分组表中群体及样本出现顺序写出。分组表中缺少对应序列的样本按实际比对长度补 `N` 并警告。支持 UTF-8 和 Latin-1 文件。
- **NEX** 使用 [`--metadata groups.csv`](tests/fixtures/groups.csv)，三列依次为样本名、地区和单倍群，可选表头 `SampleID,Region,Haplogroup`。按完整 FASTA 标题匹配，保持序列顺序。Regions 按名称排序，Traits 用 1 标记所属地区，其他地区为 0。未匹配样本添加 `_Unknown` 并写入全零行。
- **mtPhyl** 会把 `>s1 description` 转为 `>gi|s1 description`。已有 `gi|` 的标题不会重复添加。添加前缀后，标题首个单词必须唯一。支持多行和不等长序列。

```csv
s1,Sichuan,D4
s2,Chongqing,M7
```

### 自动生成的附加文件

| 主文件 | 同目录默认附加文件 | 自定义路径示例 |
| --- | --- | --- |
| `network.rdf` 或 `network.rdf.gz` | `network.mapping.csv` | `--mapping-out names.csv` |
| `network.nex` 或 `network.nex.gz` | `network.haplogroup.fasta` | `--fasta-out renamed.fasta.gz` |

主文件和附加文件分别按各自的扩展名选择压缩方式。输出路径必须与输入文件不同，已有同名输出会被替换。

## 输入和输出

- `-i/--input` 根据模式读取变异文件或 FASTA，按内容识别压缩。FASTA 支持纯文本、gzip 和 BGZF。变异模式支持纯文本 VCF、普通 gzip 或 BGZF 压缩的 VCF，以及常用的 BGZF 压缩和未压缩 BCF 2.2。顺序读取整个文件，无需索引。
- `-o/--output` 的格式由 `--mode` 决定。以 `.gz` 结尾时直接写入标准 gzip 流，例如 `out.fasta.gz` 或 `out.fa.gz`。其他文件名输出未压缩文本。
- `-t/--threads` 设置并行处理线程数，默认自动选择。变异转换按样本顺序写出，每个文件使用单一 gzip 流。输出目录需事先存在。
- `data/rcrs.fasta` 是 mtDNA 参考序列（NC_012920.1），编译时已内嵌到程序中，运行时无需指定。需要换用其他 16569 bp 参考序列时用 `-r`。`data/ID.txt` 是原项目的样本名单，只有显式指定 `-S data/ID.txt` 时才使用。名单中的样本必须存在于输入文件中。

## 进度与日志

1. **1/2 READ** 按输入字节数显示进度。压缩文件使用压缩后的大小。100% 表示读取、解析和校验完成。
2. **2/2 WRITE** 按输出样本数显示进度。PopART 按记录数显示进度，每个样本在 FASTA、Data 和 Traits 中各计一次。所有序列写入完成、gzip 流正常结束且缓冲区成功刷新后，才显示 100% 和 `DONE`。

mtPhyl 为流式转换，使用 **1/1 COPY** 显示输入字节进度。其他模式的 READ 和 WRITE 分别计量。进度条写入标准错误流，按终端宽度显示计数、速率、耗时和可估算的剩余时间。重定向或使用 `TERM=dumb` 时输出普通文本。`-q/--quiet` 仅保留错误。

非空的 `NO_COLOR` 会关闭颜色。可以用 `env -u NO_COLOR ./bin/🧬FormatTrans --help` 仅为当前命令启用终端配色。

在 Linux 上，程序会将主线程名设为 `🧬FormatTrans`，恰好占 15 个 UTF-8 字节。如果 `top` 的 `COMMAND` 列显示为 `🧬Forma+`，请拉宽终端窗口。本机在 90 列和 120 列下均能显示完整名称。终端字体也需要支持 🧬。

## 编译和测试

从源码构建需要 Rust 1.91 或更新版本、Cargo 和 C 编译器。Rust 包名使用 `FormatTrans`，安装时将可执行文件命名为 `🧬FormatTrans`。以下命令构建本机版本并更新 `bin/`。

```bash
cargo test --locked
cargo build --release --locked
install -Dm755 target/release/FormatTrans bin/🧬FormatTrans
```

在安装了静态 C 运行库的 Linux x86_64 环境下，可按以下方式生成与项目自带程序同类型的静态版本。

```bash
CC=/usr/bin/cc CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER=/usr/bin/cc \
  RUSTFLAGS="-C target-feature=+crt-static" \
  cargo build --release --locked --target x86_64-unknown-linux-gnu
install -Dm755 target/x86_64-unknown-linux-gnu/release/FormatTrans bin/🧬FormatTrans
```

## 仓库目录

- `Cargo.toml` 和 `Cargo.lock` 定义 Rust 项目及依赖版本。
- `data/` 存放 rCRS 参考序列和样本名单。
- `docs/` 存放 [PLINK 与 VCF 模式说明](docs/variants.md)和 [mtDNA 模式说明](docs/mtdna.md)。

- `bin/` 存放单个可执行文件。
- `src/modes/` 存放八种模式的转换逻辑。
- `src/reader.rs` 和 `src/reader/bcf.rs` 负责解压、格式识别和 BCF 解码。`src/writer.rs` 负责按序写出、暂存新格式文件和 gzip 压缩。
- `src/cli.rs`、`src/ui.rs` 和 `src/ui/progress.rs` 负责命令行、日志与进度条。
- `tests/` 存放输入输出格式、样本顺序和异常处理的集成测试及小型测试文件。
