# 56 · 只读复检已有的 v4.0.0 分析副本

[项目首页](../README.md) · [第 53 步源码复检](53_release.md) · [第 56 步脚本](check_analysis_copy.py) · [样本核查](../08_sample_audit/README.md)

这是一次特定迁移的复检工具，适用于同时保留第 53 步候选版和第 55 步正式版原目录的维护者。**首次安装或直接做第 57 步时请跳过。** 要核对当前分支刚导出的源码，请用[第 53 步](53_release.md)。

## 需要的原件

两个目录须同级，保留原名。传入正式分析目录的真实路径。第 56 步只读取以下内容，不会复制、重新下载、修复或覆盖文件。

```text
parent/
├── workflow_scenic_v4_rc1/
└── workflow_scenic_v4.0.0_analysis/
    ├── 01_reference/ … 07_validation/
    └── versions/56_analysis/origin/
        ├── workflow_scenic_step53_source.zip
        └── workflow_scenic_v4.0.0_source.zip
```

两份归档须为原版，内部顶层名均为 `workflow_scenic/`。不要把含样本核查的维护分支当作待查的正式版。为避免影响旧结果，请在当前分支的另一个工作目录运行命令，无须向待查目录写入脚本。

## 执行一次复检

在含 `pixi.toml` 且已安装 `base` 的项目根目录执行，替换最后一个参数。在允许读取大量文件的节点运行。

```bash
pixi run --locked --no-install --offline -e base python -I -B 05_tests/check_analysis_copy.py /path/to/workflow_scenic_v4.0.0_analysis
```

检查两份源码分别与 244、245 个归档文件一致，再按模块比较同名数据。原 RC1 侧跳过教学结果、第 03 模块的 `example` 和未修正的 ctx 对照。程序逐块比对文件内容，检查副本独立、无链接，正式目录及数据文件不对组和其他用户开放。第 57–60 步的 `08_sample_audit/` 在本次比对范围外。

**验收时看最后一行**，应含 `PASS  56`、`3378` 个文件和 `13841741718` 字节。数字仅用于这批归档，不能据此判定其他项目是否完整。若失败，请先核对版本、路径、权限和差异文件，保留现有目录。
