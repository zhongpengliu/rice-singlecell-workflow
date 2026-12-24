# SCENIC 可视化

在项目根目录使用 singlecell 环境，分别运行所需脚本。配置与分析步骤共用。

```bash
Rscript modules/12_visualization/01_plot_organ_activity.R "$PWD/config.yaml"
```

读取 06 的 metadata 和 10 的 AUC，按 metadata 的 organ 列计算器官均值。旧表缺少该列时，仅接受符合旧版格式的 metacell 名称。查看 outputs.activity 下的均值表、原始 AUC 热图、行 Z-score 热图和箱线图。热图按器官均值的标准差选取前 30 个 regulon。

```bash
Rscript modules/12_visualization/02_plot_TF_network.R "$PWD/config.yaml"
```

读取 11 的 regulon 摘要和成员表。parameters.network_regulon 可指定完整的 regulon 名称，留空时选成员最多的一组。outputs.network 含网络图、成员表和 GraphML。边表示集合成员关系，强度与因果方向需要额外证据。
