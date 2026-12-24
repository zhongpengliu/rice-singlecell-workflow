# 06：对照00_metacell.R逐段阅读

主入口仍为`01_prepare_metacells.R`，不是另造演示脚本。现在优先沿用案例段名/对象：Aims → 读入数据 → 创建meta cell → `mc.mat`/`mc.cellmeta`合并与`summary(CELL_COUNT)` → 保存 → TF list → 表达过滤 → rankings交集 → 直接`build_loom`/`close`。

- 只依据用户贴出的代码和已读取的原脚本映射；没有收到/观看视频，不推测讲解内容。
- 物种/参考替代：HGNC/hg38、人类TF资源 → 本工程MSU7/LOC-Os、rice参考。
- 已选方法差异并非物种强制：RNA PCA而非二维UMAP、organ×type×bio分层、global/local表达规则、候选TF全集表达过滤、当前raw/log与基因顺序策略。本轮不更改这些选择。
- 真实输入本来就是器官list，不伪造CTRL/STIM。仍通过workflow.py的06事务和配置运行，不随意setwd/source。
- 为保持现有写出/报错顺序，TF段先指定目录，实际读写在过滤后；原审计/metadata/raw/log文件和文件名均保留。
- 当前只有已有CELL_COUNT的summary控制台显示；未新增DimPlot/FeatureScatter或伪造任何真实QC结果。

辅助文件只承担RNA/metadata准备、PCA细节、ID前缀、局部表达规则和成员metadata写出；主脚本直接展示makeMetaCells、矩阵合并、表达/TF/库交集及loom构建。makeMetaCells.R核心字节不改，无第二套生产实现。

11场景合成前后行为对照使用上轮真实55行入口及其旧辅助文件，比较聚合/过滤/TF/文件值、调用/写出顺序、RNG与错误。Seurat/PCA/arrow/真实loom接口仍mock；真实RDS、生物重复和原13超时等未验收边界不变。新段落映射与验收见`../../docs/06_CASE_ALIGNMENT_20261125.md`；旧结构/格式报告是历史记录，不代表当前入口AST相同。
