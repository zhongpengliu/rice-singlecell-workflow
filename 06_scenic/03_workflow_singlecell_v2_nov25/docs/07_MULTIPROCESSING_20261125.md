# 07真正切换为案例multiprocessing（仅源码与静态检查）

2026-11-25，北京时间。用户要求不测试运行；本轮没有执行项目、mock/合成/合同测试、preflight、GRN/ctx、容器、Slurm或RStudio，也没有读真实RDS。

## 先看真实命令

正式入口仍是workflow.py单步07；实际命令位于`modules/07_grn/run_GRN.sh`：

```bash
time arboreto_with_multiprocessing.py \
    "$f_loom_grn" \
    "$f_tfs" \
    --method grnboost2 \
    --output "$grn_output" \
    --num_workers "$num_workers" \
    --seed "$seed"
```

这次不是外观改写：不再创建LocalCluster，不再使用pyscenic grn的Dask client，不再启动Dask heartbeat。`run_GRN.py`只把配置传给这一个真实命令并执行原输出校验。历史`run_GRN_16workers_4threads.py`停用退出64，不留第二套可计算实现；原run_GRN.slurm仍是禁用占位，不改为可提交入口。进度改用该已安装脚本自带的Loaded/starting/tqdm/Done输出，不伪造本轮运行日志。

## 静态确认该入口真实存在

宿主已查的conda/mamba环境bin中未找到该脚本，所以没有编造宿主路径或切换未知环境。继续使用配置现有镜像：

`/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif`

用`singularity sif list`读取分区表，再通过`sif dump 4`导出SquashFS归档，以unsquashfs只提取以下源码/环境文件。没有singularity exec/run，没有执行镜像内Python、--help或算法。

- `/opt/venv/bin/arboreto_with_multiprocessing.py`：5818字节，shebang为`#!/opt/venv/bin/python`。
- `/opt/venv/lib/python3.10/site-packages/pyscenic/cli/arboreto_with_multiprocessing.py`：同一脚本的包内源码。
- `/.singularity.d/env/10-docker2singularity.sh`：明确export PATH包含`/opt/venv/bin`。
- 包`__init__.py`及环境90脚本仅作源码证据，没有执行版本函数。镜像名0.12.1不是本轮运行时版本实测。

argparse源码确认两个位置参数expression_mtx_fname/tfs_fname，以及--method、--output、--num_workers、--seed；源码明确`with Pool(args.num_workers)`，grnboost2选择SGBM_KWARGS，seed传给infer_partial_network。脚本参数不是凭记忆猜测。原source hash与静态索引保存在`docs/grn_multiprocessing_20261125/`。

系统旧unsquashfs不支持直接偏移读取，因此用了原生SIF分区导出再读归档，未升级/安装工具或绕权限。约299,778,048字节分区副本留在本轮_scratch，非输入数据迁移；没有擅自删除。

## 参数与资源语义

- 默认仍是GRNBoost2、**16个Pool工作进程、seed1**。原视频案例10进程/777并未自动照搬。
- 算法家族相同，执行实现已变；不保证与旧Dask结果逐位相等。任务顺序、内存布局、输出同权重排序等均不能凭同一seed假定等价。
- 移除仅属于旧GRN Dask的threads_per_worker、memory_per_worker、heartbeat_seconds，以及已无消费者的runtime.dask；加入implementation=arboreto_multiprocessing，拒绝旧Dask键混入当前配置。
- CPU检查改为Pool工作进程数，且07 shell明确将OMP/OpenBLAS/MKL/NUMEXPR线程上限设为1，延续原单线程BLAS意图并避免cleanenv丢失。它不是每worker4线程，也不意味着16×4必然使用64核；还存在父进程等开销，实际占用没有测量。
- **Normal / 64 CPU / 490GiB / 12h模板及总内存预算检查保留**，不擅自增减申请。现在没有30GB/worker限制、Dask spill或重启预算。源码默认dense加载，收集各target结果后concat/sort；真实内存峰值/运行时间未验证，不能承诺原资源一定够。

## 输入输出与正式合同不变

根目录：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2`。

输入仍为06产物`results/main_seed1/06_metacells/00-2.mc_mat_for_step1.loom`、`Rice_expressed_TFs.txt`。仍用水稻TF目录，不回退到人类HGNC或motif-only目录，不改变06表达尺度/筛选。

07先写事务`_scratch/transactions/07_<id>/output`的`01_GRNBoost2_adjacencies.tsv`与QC.json；原非空、importance有限/非负、无self-loop、非空边校验保留。通过后才由workflow发布`results/main_seed1/07_grn`和_SUCCESS.json；上游来源/配置hash、失败隔离、不覆盖不绕过。shell已经纳入原.py/.R/.sh来源hash合同，08不会自动接着运行。

workflow仅改07程序路由、07最小CPU预算及取消无消费者Dask临时目录创建；config_utils只改对应实现/CPU/失效预算校验。08代码/算法、06、09后续、容器绑定、总Slurm资源及原始数据不改。

## 静态检查，不是测试通过

允许范围仅为：Python AST解析、bash -n、YAML差异解析、源码参数/路由及输出名核对、08/06等未改文件hash比对、部署hash防覆盖。没有调用load_config/read_yaml项目函数进行预检，更没有运行测试函数或项目入口。

`tests/test_grn_ctx_case.py`已将旧Dask GRN对照替换为**未来待跑**的multiprocessing假入口参数检查，保留ctx相关未来检查；增加显式--execute-tests防误运行。当前没有执行这些测试。上轮23合同、5专项/18场景、18 R等通过记录只属于旧Dask实现，不能作为新07已验证的证据。

真实生物重复尚未确认的既有门槛保留，本轮没有重新运行preflight；原13增强AUCell超时仍未解决。静态检查不证明镜像运行依赖、multiprocessing内存/兼容性或真实GRN正确。只有未来另获授权后才能做相应运行验证。

部署前完整源码备份：`_archive/grn_multiprocessing_before_20261125_023220/`。静态检查与当前hash见`docs/grn_multiprocessing_20261125/`。
