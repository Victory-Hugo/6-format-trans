# 🧬FormatTrans 的 plink 和 vcf 模式

VCF 或 BCF → FASTA（每个样本一条序列，按 VCF 记录顺序拼接各位点的等位基因），**不依赖 PLINK 和 Python**。

## 使用

在[项目根目录](../README.md)执行。以下三种用法分别输出到不同文件。

```bash
mkdir -p output
./bin/🧬FormatTrans -i in.vcf.gz -o output/plink.fasta -t 24
./bin/🧬FormatTrans -i in.vcf.gz -o output/vcf.fasta --mode vcf
./bin/🧬FormatTrans -i in.vcf.gz -o output/snps.fasta.gz --mode vcf --snps-only
```

| 参数 | 说明 |
|---|---|
| `-i/--input` | VCF、VCF.gz 或 BCF，自动识别 |
| `-o/--output` | 输出 FASTA，文件名以 `.gz` 结尾时自动压缩 |
| `-t/--threads` | 线程数，默认使用全部核 |
| `-q/--quiet` | 只输出错误，关闭进度条和运行摘要 |
| `--mode plink\|vcf` | 默认 `plink`，见下文 |
| `--snps-only` | 只输出 SNP 位点（两种模式都可用，规则见下文） |
| `--keep-zero` | [plink] 不做 0→N，等同 awk 中间文件 `OUT_PREFIX.fasta` |
| `--plink-compat b8\|latest` | [plink] 默认 `b8`，见下文 |

## `--mode plink`：与原流程逐字节一致

默认模式模拟 `plink --vcf X --recode --double-id --allow-extra-chr` 的行为，取 PED 每个位点的第一个等位基因拼接，并将序列中的 `0` 替换为 `N`。程序直接写出 FASTA，无需生成 PED 中间文件。

复现的 PLINK 1.9 行为（依据 plink-ng 源码，并逐条实测）：

- 多等位位点只保留剂量计数最多的 ALT（并列时取下标小的），其他 ALT 的调用记为缺失 → `N`。
- 杂合位点输出 A1（次要等位基因）：纯合 A2 数 < 纯合 A1 数时输出 REF，否则输出 ALT；chrY 永不交换。
- 单倍体 GT 视同纯合；三倍体及以上记为缺失；FORMAT 只比较前两个字节是否为 `GT`。
- 完整复现 PLINK 先写 `.bim` 再按空白重新切分读回的过程：ID/REF 含空格或为空时列会错位，
  cM 列由第一行判断，bp 解析、负坐标排除、`.`→`0` 都与 PLINK 一致。
- PLINK 报错的输入本程序同样报错（half-call `./1`、非法 GT、染色体不连续、非法染色体代码、
  样本名含空格或为 `0`、bp 超过 2147483646 等）；PLINK 接受的（如重复样本名）本程序也接受。
- `--snps-only`：与 `plink --snps-only` 相同——读回 `.bim` 后两个等位基因编码都是 1 个字符才保留
  （因此 ALT 为 `.` 的单态位点、`*` 都会保留；只检查选中的那个 ALT）。

### `--plink-compat`

本机 PLINK v1.9.0-b.8（2024-10-22）在 **ALT 数 ≥ 10** 的位点上有缺陷：第二遍读取时无条件调用
`vcf_gp_invalid()`，这些位点上几乎所有 ALT 基因型都被置为缺失（上游 2026-11 已修复）。

- `b8`（默认）：连同这个缺陷一起复现，与本机结果逐字节一致。
- `latest`：修复后的行为。

## `--mode vcf`：严格按 VCF 原始基因型

| 基因型 | 输出 |
|---|---|
| 所有等位基因相同（`1`、`2/2`、`3/3/3`…） | 该等位基因原文（REF 或对应的 ALT，保留全部 ALT） |
| 杂合，且涉及的等位基因都是单个 A/C/G/T | IUPAC 简并碱基（`0/1` A/G → `R`，三个碱基 → `B/D/H/V`） |
| 杂合，涉及 indel 或非 ACGT | `N` × len(REF) |
| 任一等位基因缺失（`.`、`./.`、`./1`）、缺少 GT 子字段、FORMAT 无 GT | `N` × len(REF) |

- 不做次要等位基因重排，不丢弃非主要 ALT，没有 b.8 缺陷，等位基因原文不做 0→N 替换；样本名原样输出。
- GT 按 FORMAT 中的键名查找；相位 `|` 与 `/` 等价。
- 不合规范的输入直接报错并给出行号：列数与样本数不符、GT 含非法字符、等位基因下标超出 ALT 数、REF 为空等。
- `--snps-only`：REF 与全部 ALT 都是单个 A/C/G/T/N 才保留；ALT 为 `.` 的单态位点保留，`*`、indel、
  符号等位基因排除。这样输出的所有序列等长，可直接作为比对矩阵。
- 注意：VCF 中相互重叠的记录（例如一个缺失后面紧跟着它覆盖到的位置）会按记录逐条拼接，
  这与原流程相同；如需按坐标生成一致性序列，应使用 `bcftools consensus`。

## 原 VCF 转换流程的历史验证记录

测试数据 `GSRD-mtDNA-new_clean-2026-11-11.vcf.gz`（18,771 个位点 × 159,312 个样本）：

- `--mode plink`：输出 MD5 与 PLINK + awk + Python 原流程一致；`--keep-zero` 与 awk 中间文件一致；
  `--snps-only` 与 `plink --snps-only` 流程一致。
- `--mode vcf`、`--mode vcf --snps-only`：用独立 Python 脚本直接从 GT 推导 2,000 个随机样本的序列，0 处不一致。

随机构造 1,300 个 VCF（多等位、≥10 个 ALT、单倍体/相位/三倍体、X/Y/MT/非标准 contig、`.`/`*`/N 等位基因、
GT 之后的各种 FORMAT 字段、CRLF、gzip/BGZF、异常 ID/REF/POS、重复样本名，约一半加 `--snps-only`），
逐一与 PLINK 原流程对比：结果一致或两边都报错，0 个不一致。

| | 原流程 | Rust |
|---|---|---|
| 耗时 | 约 237 s（PLINK 51 + awk 178 + Python 8.5） | 约 6 s |
| 内存峰值 | 6.8 GB | 1.5 GB |
| 中间文件 | 13 GB `.ped` | 无 |
