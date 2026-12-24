# 07：案例同款arboreto multiprocessing

先读真实命令`run_GRN.sh`；`run_GRN.py`仅做配置适配和原邻接表校验。正式仍通过workflow.py的07单步事务，不自动接08、不提交作业。历史run_GRN_16workers_4threads.py停用退出64，无第二套Dask实现；旧run_GRN.slurm占位不变。

当前GRNBoost2、16个Pool工作进程、seed1；不是案例10/777，也不是16×4线程。OMP/OpenBLAS/MKL/NUMEXPR每进程上限明确设为1，不保证总CPU占用或速度。已移除GRN的Dask线程、每worker内存、心跳配置及旧预算；Normal64CPU/490GiB/12h申请声明保持不变，未提交。内存只有作业总预算，没有30GB/worker限制或Dask spill，真实峰值尚未测。

现有SIF被静态读取，确有/opt/venv/bin/arboreto_with_multiprocessing.py，shebang为同venv Python；镜像PATH包含该目录。源码argparse支持本脚本参数，内部Pool(args.num_workers)、SGBM_KWARGS和seed转发已只读核查。没有启动容器或下载/安装环境。

输入仍是06 raw loom、Rice_expressed_TFs；输出01_GRNBoost2_adjacencies.tsv和QC.json，原非空/有限/非负/无self-loop校验保留。单步事务、来源hash、失败隔离和不覆盖合同不变。新后端不保证与旧Dask结果逐位相等，仍需未来经授权验证。

本轮只修改源码、Python AST解析、bash-n、配置差异/路由静态核对和部署hash。未运行任何mock/合成/合同/算法测试、preflight、RDS、容器或Slurm；旧Dask通过记录不覆盖当前实现。详见../../docs/07_MULTIPROCESSING_20261125.md。
