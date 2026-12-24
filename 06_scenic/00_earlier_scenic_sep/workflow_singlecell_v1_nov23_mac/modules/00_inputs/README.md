# 原始输入

在项目根目录的 config.yaml 填写 inputs 和 software。已有原始资料从其实际位置读取。

- genome_fasta 和 tss_gtf 用于 TSS 序列，msu7_gtf 和 rap_msu 用于 MSU7 locus 核对和映射。
- cisbp_records 和 cisbp_pwm_dir 对应 CIS-BP 3.10 水稻注释和 PWM。
- plant_meme、plant_info、plant_tf_list 对应 PlantTFDB v5 日本晴矩阵、来源和候选 TF。
- seurat_rds 是按器官命名的对象列表，需 RNA counts、配置指定的降维和 sample/cell_type 列。
- software 指定 Rscript、Singularity、pySCENIC 镜像和建库环境。登录节点使用含 PyYAML 的 python3，R 通过 jsonlite 读取同一份解析后的配置。

原始包和环境需要单独准备。若复用已经建好的参考，在 reuse_inputs 填写 rankings 和 combined_reference 的绝对路径。其余中间文件默认从当前 result_dir 读取。
