# 静态检查记录（非运行验收）

本次仅对3份R源码执行R parse（不source、不library）；对新launcher执行bash -n。
部署器对原模块/配置/工具及原launcher校验部署前后SHA256，新文件逐项校验。

精确命令、返回码、输出与新文件SHA256保存在本次新根_archive/add15_.../deployment_report.json，随box交付摘要提供该绝对路径。仅在该记录返回码为0时，才可称语法/传输核对通过。

没有执行：测试、合成/mocks、preflight、包加载、真实RDS/评分/PCA/UMAP、容器、Slurm或RStudio。
静态parse不加载R包，故即便语法通过也不能证明缺包已解决。R_ENV静态未找到AUCell/clusterProfiler/qs；默认GMT不存在；真实输入及旧科学阻断未验收。
