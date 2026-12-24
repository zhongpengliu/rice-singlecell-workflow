# 01_tss：提取 TSS DNA 序列

在项目根目录激活 singlecell 环境后运行，统一使用根目录的 config.yaml。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. prepare_gene_tss_fasta.py

读取 genome_fasta 和 tss_gtf，输出 Rice_gene_tss.fasta；查看基因 ID 和序列长度。

```bash
python3 modules/01_tss/prepare_gene_tss_fasta.py --config "$PWD/config.yaml"
```
