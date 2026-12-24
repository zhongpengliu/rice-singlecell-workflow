# 01_tss：提取 TSS DNA 序列

统一配置文件：`/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml`。

每次只运行下面一个命令；完成并查看结果后，再运行下一步。
输出目录在 config.yaml 的 outputs 中指定，存在时停止。

## 1. prepare_gene_tss_fasta.py

读取 genome_fasta 和 tss_gtf，输出 Rice_gene_tss.fasta；查看基因 ID 和序列长度。

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/01_tss/prepare_gene_tss_fasta.py --config /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml
```
