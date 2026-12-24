"""04 共用：从 config.yaml 读取 motif 来源列表（motif_sources），检查格式。

每个来源是一条：
  - key:      来源键，例如 CISBP_3.10。会写进注释表 description（[CISBP_3.10] ...）和来源追踪表，
              所以一旦用过就不要改；merge_rule 里用 key 中第一个 “_” 之前的部分（CISBP）。
  - label:    人读名称，例如 CIS-BP，只用于摘要文字。
  - final_dir: 该来源模块的 04_final 目录（绝对路径），必须满足 README.md 里的“标准输出约定”。
  - rank:     代表矩阵优先级，1 最高。数字小的来源在容差合并时当代表矩阵，
              所以应把小数精度更高、来源更可靠的数据库排在前面。rank 不能重复。
处理顺序 = 列表顺序（决定输出表里的行顺序）；合并优先级只看 rank。
"""

import math
import re
from pathlib import Path

REQUIRED_KEYS = ("key", "label", "final_dir", "rank")


def load_motif_sources(cfg):
    sources = cfg.get("motif_sources")
    if not isinstance(sources, list) or not sources:
        raise ValueError("config.yaml 缺少 motif_sources 列表（至少 1 个来源）")
    out = []
    for i, s in enumerate(sources, start=1):
        missing = [k for k in REQUIRED_KEYS if k not in s]
        if missing:
            raise ValueError(f"motif_sources 第 {i} 条缺少字段：{missing}")
        if not re.fullmatch(r"[A-Za-z0-9]+(_[A-Za-z0-9.]+)*", str(s["key"])):
            raise ValueError(f"motif_sources key 只能是字母数字加 _ 和 .：{s['key']}")
        final_dir = Path(s["final_dir"])
        if not final_dir.is_absolute():
            raise ValueError(f"motif_sources {s['key']} 的 final_dir 必须是绝对路径")
        if not isinstance(s["rank"], int) or s["rank"] < 1:
            raise ValueError(f"motif_sources {s['key']} 的 rank 必须是 ≥1 的整数")
        out.append(
            {
                "key": str(s["key"]),
                "label": str(s["label"]),
                "final_dir": final_dir,
                "rank": s["rank"],
                "tag": str(s["key"]).split("_")[0],
            }
        )
    for field in ("key", "rank", "tag"):
        values = [s[field] for s in out]
        if len(values) != len(set(values)):
            raise ValueError(f"motif_sources 的 {field} 有重复：{values}")
    return out


def combined_params(cfg):
    """04 的数值参数；缺省值就是当前主流程的值（8 位小数完全相同；选项 B 容差 1e-4；近似情景 0.02）。"""
    p = (cfg.get("parameters") or {}).get("combined") or {}
    params = {
        "round_digits": int(p.get("round_digits", 8)),
        "tolerance": float(p.get("tolerance", 1e-4)),
        "near_threshold": float(p.get("near_threshold", 0.02)),
    }
    if not (0 < params["tolerance"] < 0.01 and math.isfinite(params["tolerance"])):
        raise ValueError("parameters.combined.tolerance 应在 (0, 0.01) 之间")
    return params


def tol_label(tol):
    """1e-4 → '1e-4'（与 77502 的 merge_rule 文字一致）。"""
    mantissa, exponent = f"{tol:.0e}".split("e")
    return f"{mantissa}e{int(exponent)}"
