"""09：ctx regulons导出GMT/TXT；案例式CLI和项目模式共用同一循环。"""
import argparse
import os
import sys
import tempfile
from pathlib import Path


def export_regulons(regulon_file, output_prefix, min_members=10,
                    policy_file=None, entry_mode="standalone"):
    """展示导出门槛含TF自身（若存在）；不修改完整ctx或AUCell集合。"""
    if type(min_members) is not int or min_members < 1:
        raise ValueError("min_members must be a positive integer")
    regulon_file = Path(regulon_file).expanduser().resolve(strict=True)
    if not regulon_file.is_file():
        raise ValueError("regulon_file must be a file")
    prefix = Path(output_prefix).expanduser()
    if prefix.name in ("", ".", ".."):
        raise ValueError("output_prefix must include a filename prefix")
    # 前缀不是已有文件：仅解析父目录，避免误随同名前缀链接改变输出位置。
    prefix = prefix.parent.resolve() / prefix.name
    gmt_file = Path(str(prefix) + ".regulons.gmt")
    txt_file = Path(str(prefix) + ".regulons.txt")
    policy_file = Path(policy_file) if policy_file is not None else Path(str(prefix) + ".POLICY.txt")
    policy_file = policy_file.expanduser()
    policy_file = policy_file.parent.resolve() / policy_file.name
    outputs = [gmt_file, txt_file, policy_file]
    if len(set(outputs)) != 3 or any(path.parent != prefix.parent for path in outputs):
        raise ValueError("GMT, TXT and POLICY must be distinct files in one directory")
    # 三份目标全部提前检查，连损坏的符号链接也不能覆盖。
    for path in outputs:
        if path.exists() or path.is_symlink():
            raise FileExistsError("Never overwrite existing output: " + str(path))

    ## 读入regulons：只需一个load_signatures、一套导出循环。
    from pyscenic.cli.utils import load_signatures

    regs = sorted(load_signatures(str(regulon_file)), key=lambda r: r.name)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".regulon-export-", dir=prefix.parent) as directory:
        staged = [Path(directory) / path.name for path in outputs]
        with (
            staged[0].open("x", encoding="utf-8") as gmt,
            staged[1].open("x", encoding="utf-8") as txt,
            staged[2].open("x", encoding="utf-8") as policy,
        ):
            txt.write("Regulon\tGenes\n")
            seen = set()
            n_exported = 0
            for r in regs:
                if not isinstance(r.name, str) or not r.name or any(c in r.name for c in "\t\r\n"):
                    raise ValueError("Invalid regulon ID")
                if r.name in seen:
                    raise ValueError("Duplicate canonical regulon ID: " + r.name)
                seen.add(r.name)
                # 成员总数包括集合中的TF；不删TF、不改成TF(Ng)名称。
                if len(r.genes) >= min_members:
                    genes = sorted(r.genes)
                    if any(not isinstance(g, str) or not g or any(c in g for c in "\t\r\n,") for g in genes):
                        raise ValueError("Gene IDs cannot contain empty/tab/newline/comma delimiters")
                    gmt.write("\t".join([r.name, "members_including_TF_if_present"] + genes) + "\n")
                    txt.write("\t".join([r.name, ",".join(genes)]) + "\n")
                    n_exported += 1

            ## 导出说明：保留原POLICY首行；独立导出不声称验证上游_SUCCESS。
            policy.write("Display/export subset only; AUCell uses full canonical ctx IDs and no GMT gate.\n")
            policy.write(f"min_members={min_members}; includes TF if present; weights omitted\n")
            policy.write("canonical r.name preserved; regulons and genes sorted; no human logo URL\n")
            policy.write("TXT columns: Regulon<TAB>Genes(comma-separated); header included\n")
            policy.write(f"input={str(regulon_file)!r}\nentry_mode={entry_mode}\n")
            policy.write(f"n_loaded={len(regs)}\nn_exported={n_exported}\n")
            if entry_mode == "standalone":
                policy.write("No workflow upstream provenance verified; this is NOT a _SUCCESS manifest.\n")
            for stream in (gmt, txt, policy):
                stream.flush()
                os.fsync(stream.fileno())
        publish_new_files(staged, outputs)
    return n_exported, outputs


def publish_new_files(staged, outputs):
    """同目录临时文件逐份排他发布，POLICY最后；普通失败回收自身链接。"""
    try:
        for source, destination in zip(staged, outputs):
            # link遇已有目标会失败，不像replace那样覆盖；临时目录位于同一文件系统。
            os.link(source, destination)
    except BaseException:
        for source, destination in zip(staged, outputs):
            try:
                if destination.samefile(source):
                    destination.unlink()
            except FileNotFoundError:
                pass
            except OSError as error:
                print("Cleanup warning (inspect this export):", destination, error, file=sys.stderr)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("regulon_file", nargs="?", type=Path, help="案例模式：已有ctx结果")
    parser.add_argument("output_prefix", nargs="?", type=Path, help="案例模式：输出前缀")
    parser.add_argument("--config", type=Path, help="项目模式：只由workflow传入runtime配置")
    parser.add_argument("--min-members", type=int, default=None, help="仅案例模式；默认10，含TF自身")
    args = parser.parse_args()
    if (args.regulon_file is None) != (args.output_prefix is None):
        parser.error("Provide BOTH regulon_file and output_prefix, or neither")

    if args.regulon_file is not None:
        if args.config is not None:
            parser.error("Two-position CLI cannot be combined with --config")
        regulon_file = args.regulon_file
        output_prefix = args.output_prefix
        min_members = 10 if args.min_members is None else args.min_members
        policy_file = None
        entry_mode = "standalone"
    else:
        if args.config is None:
            parser.error("Project mode requires --config via workflow.py")
        if args.min_members is not None:
            parser.error("Project mode uses config export_min_members; no CLI override")
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from config_utils import load_config, new_output_dir

        c = load_config()
        out = new_output_dir(c["outputs"]["regulon_export"])
        regulon_file = c["inputs"]["ctx_regulons"]
        output_prefix = out / "02_ctx"
        min_members = c["parameters"]["export_min_members"]
        policy_file = out / "POLICY.txt"
        entry_mode = "workflow_transaction"

    n_exported, outputs = export_regulons(
        regulon_file, output_prefix, min_members, policy_file, entry_mode
    )
    print(f"Exported {n_exported} regulons (display subset only)")
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
