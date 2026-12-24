> 历史记录：本页07 Dask实现与测试已被当前07_MULTIPROCESSING_20261125.md替代；08实现未变。此前测试通过不验证新的multiprocessing版本。

# 07/08：按案例01_run_pyscenic逐段对照

2026-11-25（北京时间）。只按已完整读取的两份原脚本，不推测未提供的视频。当前属于呈现/执行适配和廉价验证，不是正式建网或生产验收。

## 先看哪份代码

1. 案例的`1. build GRN`：看`modules/07_grn/run_GRN_16workers_4threads.py`。真实`main(["grn", ...])`直接展示参数；它调用pySCENIC grn解析入口，不是自写第二种GRN算法。
2. 案例的`2. cisTarget`：看`modules/08_ctx/run_ctx.sh`。`time pyscenic ctx`是唯一真实ctx命令；`run_ctx.py`负责把同一配置传给shell及保留原输出校验，不另算一次。
3. 案例末尾GMT属于09，本轮不修改或自动运行。

选择现有Singularity路线，因为工程原本已经通过其配置启动pySCENIC容器。已核实配置中的singularity程序和`/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif`文件存在；本轮未安装/切换环境，也未为查版本启动镜像。镜像名称不是本轮软件版本实测。

conda与Singularity案例展示同一条GRNBoost2→cisTarget路线，并非两套都要跑；原conda脚本实际上用arboreto_with_multiprocessing.py，Singularity脚本用pyscenic grn。执行后端、版本和参数可能不同，不宣称它们逐位等价或视频示例科学最优。

## 原脚本 → 当前入口

|原案例段落|conda原行|Singularity原行|当前真实实现|
|---|---:|---:|---|
|inputs / f_loom_grn|1–2|1–2|07 Python inputs；08 shell inputs（值由Python配置适配器传入）|
|outputs / grn_output / ctx_output|4–6|4–6|保留变量名；文件名保持当前工程接口，不强改为案例文件名|
|reference / TF、annotation、rankings|8–12|11–16|Rice_expressed_TFs、rice motif_annotations、RiceCombined单库|
|1. build GRN|15–23|19–29|07 Python中直接main(["grn",...])；保留LocalCluster/heartbeat|
|2. cisTarget|26–34|31–41|08 shell直接time pyscenic ctx，多行参数对应展示|
|regulon→GMT|36|43–47|09，保持原样，不自动串联|

07仍用实际Dask driver而不是照抄一条新的shell GRN命令：否则可能丢掉既有16×4进程/线程配置、30GB/worker上限、临时目录与心跳。主脚本明示该差异；没有伪装成arboreto_with_multiprocessing或执行两份实现。

08已在workflow启动的容器内执行，shell不嵌套Singularity。17个值由适配器逐项从配置传入，shell各变量/真实参数直接可见；没有复制另一套默认科学参数。两个旧.slurm入口仍退出64，不能被误作新提交脚本。

## 差异分类：不为外观改变科学参数

|事项|原案例|当前保留|分类/理由|
|---|---|---|---|
|TF资源|hsa_hgnc_tfs.motifs-v10.txt|06 Rice_expressed_TFs.txt|**物种/参考必改**：不能把人类TF表用于水稻；候选全集表达过滤则是本工程方法选择，不是物种强制|
|注释/排名库|HGNC注释、两个hg38窗口库|rice motif_annotations.tbl、正式执行须经05/05v验证的RiceCombined单库|**物种/参考必改**；库的窗口/数量是参考设计差异，不能凭两个文件名伪造等价水稻库|
|数据/输出路径|../output或/data,/cisdb|真实HOME下当前工程，事务输出后发布|**环境/工程**：不用案例作者绝对路径或将删除的旧share软链接|
|GRN调用|conda multiprocessing脚本；容器pyscenic grn|容器内pySCENIC grn Python入口+外部LocalCluster|**执行/资源差异**，不声称后端逐位等价；只有一份实际算法调用|
|GRN seed / workers|777 / 10|**1 / 16×4**；30GB/worker，heartbeat60秒|**已选方法/资源**，本轮不变，不照搬视频数字|
|Slurm资源|原脚本无此申请|当前Normal、64 CPU、490GiB、12h声明|**环境资源**；本轮未提交或实测其运行时间|
|ctx workers/mode|10；mode未显式指定|64 / dask_multiprocessing|**执行/资源差异**，沿用当前设置|
|ctx显式科学参数|大部分省略，取安装版本默认|rank5000、AUC0.05、NES3、identity0、similarityFDR0.001；thresholds[0.75,0.9]、targets[50]、regulators[5,10,50]、min_genes20；mask_dropouts=false、all_modules=false|**方法参数显式化**，全部保留；不能由原脚本未写参数断定默认值完全相同或更优|
|表达尺度|本案例shell仅指定loom，未证明内部尺度|沿用06 raw_sum主输入|**本工程方法**，不是物种强制，不借视频回退/改归一化|
|执行顺序|shell顺次GRN→ctx→GMT|07、08各一步，09不自动接|**审查/安全合同**，保持一步一确认|

identity/FDR等参数沿用现状，不把其数值解释为额外真实序列一致率或实测FDR。没有增加motif过滤、GRN边筛选或新科学门槛。

## 两步实际输入输出（同一真实HOME根）

根：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2`。

|步骤|读取|成功后的正式输出|
|---|---|---|
|07|results/main_seed1/06_metacells/00-2.mc_mat_for_step1.loom；同目录Rice_expressed_TFs.txt|results/main_seed1/07_grn/01_GRNBoost2_adjacencies.tsv、QC.json、_SUCCESS.json|
|08|上述07邻接表；06 loom；results/main_seed1/05_rankings/RiceCombined.genes_vs_motifs.rankings.feather；results/main_seed1/04_combined/03_final/motif_annotations.tbl|results/main_seed1/08_ctx/02_ctx_regulons.tsv、QC.json、_SUCCESS.json|

计算时实际先写`_scratch/transactions/<stage_id>/output`；非空、有限importance/无self-loop等原校验通过后才由workflow发布，不直接绕过事务写正式目录。Dask临时文件仍在`_scratch/dask`，容器bind、cwd/tmp/cache、原日志路径未改。正式作业日志仍由workflow写logs/07_*.log或08_*.log；本轮只有测试记录，没有真实GRN/ctx日志。

## 保留与必要框架改动

- 上游_SUCCESS/来源hash、同批次/同配置、输出不覆盖、失败隔离、日志/CPU检查及原输出校验保留。07算法异常时增加finally停止心跳、关闭client并有限等待线程，LocalCluster上下文继续管理worker；这是收尾修正，不是方法改变。
- 唯一框架改动：workflow.py原来两处code_tree只追踪.py/.R，现在同样追踪.sh。否则新的真实ctx shell可能绕过来源合同。AST检查确认框架只改这两个后缀列表；没有改DAG、提交、事务或容器命令。
- 原_SUCCESS若来自不同源码仍会被拒绝；不伪造新代码可复用旧完成标志。正式results当前为空，没有因本轮适配重新计算任何上游。
- 06、09及后续、config.yaml、run_stage.slurm、第三方软件和原项目均不修改。

## 验证及边界

部署前、部署后用旧源码快照比较：10个GRN场景、8个ctx场景，实际GRN argv/资源参数和实际shell产生的ctx argv（含空格/方括号路径、列表与布尔开关）与旧实现一致。另测直接入口拒绝、旧slurm禁用、shell hash记录与混源码上游拒绝。23项原合同重跑；Python AST/编译与bash -n结果见本轮证据。

算法、Dask/client/线程为mock，不创建worker；ctx真正执行bash，但PATH中的pyscenic是只记录argv/写小文件的假程序。宿主测试环境没有pandas，首轮测试据实失败后，未安装包，改为mock所用DataFrame接口；因此也不能把GRN测试当作真实容器pandas解析验证。真实rankings/loom/annotation、Dask故障与计算、容器端Bash/依赖集成均未验收。没有读真实RDS、提交/取消Slurm或操作RStudio。

真实生物重复阻断保留，preflight仍应退出1；原13增强AUCell超时仍未解决。测试通过不等于生产验收。记录见`docs/grn_ctx_case_20261125/`；部署前备份为`_archive/grn_ctx_case_before_20261125_015455/`。
