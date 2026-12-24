# 追加七器官RDS移动验收

## 追加七器官RDS保全（2026-11-24T23:40:16.295824+08:00，Asia/Shanghai）

本批移动7文件，共4,560,305,953字节；累计3050文件，共10,999,271,483字节。每项目标SHA256/大小独立复核且源路径不存在。

- Culm：`Culm_annotated.rds`，754,145,244字节。
- Root：`Root_annotated.rds`，1,302,430,150字节。
- SAM：`SAM_annotated.rds`，730,294,496字节。
- Tiller_Bud：`Tiller_Bud_annotated.rds`，358,916,202字节。
- Spikelet：`Spikelet_annotated.rds`，199,172,733字节。
- Leaf：`Leaf_annotated.rds`，533,953,745字节。
- SP：`SP_annotated.rds`，681,393,383字节。

统一目标：`/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/inputs/expression`。已有Flag_Leaf文件未再次移动。config未变，仍以annotated_list.rds为实际主输入；不声称总RDS与单器官等价，也未解码内部外部指针。未反序列化、未真实分析、未提交/取消作业、未操作RStudio。当前preflight退出1，原生物重复阻塞及科学未验收状态不变。详细记录见追加7_RDS保全.json。
