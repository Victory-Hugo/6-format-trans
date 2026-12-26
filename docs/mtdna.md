# 🧬FormatTrans --mode mtdna

mtDNA VCF 或 BCF → 比对 FASTA，每个样本一条 rCRS 全长序列（删去 mask 位置）。

## 使用

在[项目根目录](../README.md)执行。第一条转换命令处理全部样本，第二条按名单筛选并额外去除两个位置。

```bash
mkdir -p output
./bin/🧬FormatTrans --mode mtdna -i in.vcf.gz -r data/rcrs.fasta -o output/alignment.fasta
./bin/🧬FormatTrans --mode mtdna -i in.vcf.gz -r data/rcrs.fasta -o output/subset.fasta.gz \
    -S data/ID.txt -t 24 --extra-mask 3106 3108
```

| 参数 | 说明 |
|---|---|
| `-i/--input` | VCF、VCF.gz 或 BCF，自动识别 |
| `-r/--ref` | rCRS FASTA，16569 bp |
| `-o/--output` | 输出 FASTA，文件名以 `.gz` 结尾时自动压缩 |
| `-S/--samples` | 样本名单（空白分隔），按名单顺序输出；不给则输出 VCF 全部样本 |
| `--extra-mask` | 在默认 mask 之外再剔除的 rCRS 位置 |
| `-t/--threads` | 线程数，默认全部核 |
| `-q/--quiet` | 只输出错误，关闭进度条和运行摘要 |

## 规则

- 比对列：rCRS 1–16569 删去 mask 位置。默认 mask 为 309、315、515–522、3107、16182、16183、16193、16519，共 15 个，剩 16554 列。
- 只用 SNV 记录：REF 和所有 ALT 都是 1 个字符（ALT 为 `.` 也算）。indel 记录丢弃。
- SNV 的 REF 与 rCRS 不符时报错退出。
- GT 可为二倍体（`0/0`、`0|1`）或单倍体（`0`、`1`，按纯合处理）。等位基因相同且为大写 A/C/G/T 时输出该碱基，其余情况都输出 `N`：缺失、杂合、`*`、小写、IUPAC 码、下标超出 ALT 数。
- 支持 LF 与 CRLF 换行。
- VCF 中没有 SNV 记录的列填 rCRS 碱基。同一 POS 有多条 SNV 记录时取最后一条。CHROM 列不参与判断。
- 只在内存中保存与 rCRS 不同的基因型，写出时由模板序列逐批打补丁生成。
