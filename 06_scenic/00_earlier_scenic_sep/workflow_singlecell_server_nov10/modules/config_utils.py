"""各模块共用：读取 YAML、保护输出目录；不运行其他分析步骤。"""
import argparse
from pathlib import Path
import sys
import yaml


def read_yaml(path):
    with Path(path).open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    # 防止相对输出路径意外写到提交作业时的当前目录。
    paths = [cfg["project_root"]]
    for group in ("inputs", "outputs", "software"):
        paths.extend(cfg[group].values())
    if any(not Path(value).is_absolute() for value in paths):
        raise ValueError("config.yaml 中的输入、输出和软件路径必须是绝对路径")
    return cfg


def load_config():
    parser = argparse.ArgumentParser(description="只运行当前模块，完成后停止")
    parser.add_argument("--config", required=True, type=Path)
    return read_yaml(parser.parse_args().config)


def new_output_dir(path):
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"输出目录已存在，停止：{path}。请检查旧结果，或在 config.yaml 指定新目录。")
    path.mkdir(parents=True)
    return path


if __name__ == "__main__":
    # 仅供 Slurm 读取软件路径，例如：config_utils.py config.yaml software.singularity
    value = read_yaml(sys.argv[1])
    for key in sys.argv[2].split("."):
        value = value[key]
    print(value)
