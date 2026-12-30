"""第 66 步只读验收使用的相对路径。文件名与第 61–65 步各自的输出一一对应。"""
from pathlib import Path
import re
import sys

MODULE = Path("09_candidate_prioritization")
STEPS = {
    61: ("step61_ranking", ""),
    62: ("step62_expression_support", "expression_support"),
    63: ("step63_robustness", "expression_robustness"),
    64: ("step64_integration", "final_grading"),
    65: ("step65_visualization", "candidate_report"),
}

# 这里只列正式结果。不比较日志、运行时间和说明文件。
TABLES = {
    (61,"ranking"): "ranked_edges robust contexts summary by_tf",
    (62,"global"): "all.gz robust",
    (62,"organ"): "all.gz robust",
    (62,"cell_type"): "all.gz robust",
    (62,"review"): "all_edges robust_edges contexts.gz robust_contexts by_group by_tf summary",
    (63,"sensitivity"): "all_edges robust robust_contexts support.gz by_setting",
    (63,"matching"): "matches.gz robust blocks by_tf balance",
    (63,"comparison"): "by_tf contrasts leave_one_tf robust",
    (63,"permutation"): "tests",
    (64,"evidence"): "all_edges robust_contexts cohort_tests",
    (64,"graded"): "all_edges robust review strict_contexts summary by_tf by_group",
}
FIGURES = {
    "selection": ("A_selection","B_grades"),
    "evidence": ("C_factors","D_paths"),
    "networks": ("E_review","F_first"),
    "contexts": ("G_types","H_samples"),
}


def valid(name):
    if not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*",name):
        sys.exit("运行名需要以字母或数字开头，且只含英文字母、数字、短横线和下划线")
    return name


def directory(project, step, area, run, legacy=False):
    base = project/MODULE
    new, old = STEPS[step]
    return (base/old if legacy else base/"v2"/new)/area/run


def expected():
    for (step,area),words in TABLES.items():
        for word in words.split():
            name = word[:-3]+".tsv.gz" if word.endswith(".gz") else word+".tsv"
            yield step,area,name
    for area,stems in FIGURES.items():
        for stem in stems:
            for ext in (".svg",".pdf",".png"):
                yield 65,area,stem+ext
    for ext in (".pdf",".html"):
        yield 65,"report","candidates"+ext
