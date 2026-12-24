# 最终统一版的验证范围

核对日期：2026-11-10。

## 已实际通过的计算

- TSS：作业 77143，55,986 条序列，4,144–6,001 bp。
- CIS-BP 四步：1,296 个有效 motif，738 个有支持的 TF，10,378 条注释。
- PlantTFDB 四步：259 个矩阵，269 条注释。
- 合并与验证四步：1,403 个 motif，10,498 条注释，804 个有支持的 TF。
- 建库：作业 77145，24 CPU/24 线程、120G、seed=42，35 分 58 秒成功；排名库 gene/motif 集合与输入一致。
- metacell：作业 77148，5 分 29 秒成功；2,714 个 metacell、34,438 个保留基因、793 个候选 TF。
- 主机 Python/YAML、R 所需包、pySCENIC SIF 和建库依赖的环境测试通过。

## 本次统一涉及的变更

- 将已获授权且实测成功的建库 24 线程设置合并到唯一 config.yaml 和 modules/05_rankings/build_rankings.slurm。
- 将 GRN 的 Normal 分区、12 小时时限合并到 modules/07_grn/run_GRN.slurm；GRN 科学计算设置保持 16×4、30GB/worker、seed=1。
- 输入、输出路径与已有成功结果保持一致。
- 没有修改科学计算实现；makeMetaCells.R 原样保留。
- 统一版 Python/Bash 语法、配置一致性，以及与现有排队 GRN 的输入/计算配置一致性已在服务器切换时核对通过。

## 尚未完成的全量验证

GRN 作业 77149 仍在等待资源；ctx、GMT/TXT、AUCell 和汇总尚未完成本版全量验证。
这是一套统一的正式代码入口，不是“全流程测试已通过”的证明。

正式入口已切换到 workflow_singlecell 根目录；根目录仅有一个 config.yaml。旧代码完整归档于 archive/v1_before_final_20261110，已完成的 results 和 logs 原位保留。GRN 作业 77149 切换时短暂挂起，核对后恢复同一作业，没有重复提交。
