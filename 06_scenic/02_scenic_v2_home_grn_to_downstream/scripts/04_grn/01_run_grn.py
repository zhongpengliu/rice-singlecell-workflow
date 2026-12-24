#!/usr/bin/env python3
"""04-1：GRN（共表达网络）推断，一次运行 = 一个种子。在 pySCENIC 0.12.1 容器里运行。

用法：python 01_run_grn.py --config CONFIG --run-index I
  I 从 0 开始，对应 parameters.grn.seeds[I]；slurm 数组作业里 I = $SLURM_ARRAY_TASK_ID。

输入（config.yaml）：inputs.grn_loom、inputs.grn_tf_list
参数（config.yaml）：parameters.grn.method / seeds / backend / dask_n_workers / dask_threads_per_worker / dask_memory_limit / num_workers
输出（config.yaml）：outputs.grn/run_{I:02d}_seed{SEED}/adjacencies.tsv、run_info.txt、progress.log（仅心跳，不影响结果）

设计：
- 种子必须显式给出（不用 pySCENIC 默认的随机种子），否则无法复现；
- backend=dask：在本进程里建 dask LocalCluster（worker 数、线程数、每 worker 内存上限都显式写在 config），
  再调用 pySCENIC 自己的 CLI 入口 `pyscenic grn ... --client_or_address <地址>`（与旧流程同一调用方式）；
  不用 `--num_workers` 的原因：那样 dask 按 cgroup 内存 / worker 数自动设上限（例如 128G/64≈2G），接近单个 worker 持有表达矩阵的内存，容易溢写/暂停；
  backend=multiprocessing：调用容器内 /opt/venv/bin/arboreto_with_multiprocessing.py（同一套 arboreto 回归代码，不经过 dask）；
- 先写到 *.tmp，成功后改名；输出目录已存在就报错，不覆盖旧结果。
- 心跳线程每 60 秒读一次 scheduler 状态（任务状态计数、worker 内存/溢出/重启），只记录、不改算法或种子。
"""
import os, sys, subprocess, time, socket, hashlib, threading
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import argparse, yaml

HEARTBEAT_SEC = 60


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()


def _gb(n):
    try:
        return f"{int(n) / (1024 ** 3):.2f}G"
    except (TypeError, ValueError):
        return "NA"


def _dask_progress_snapshot(dask_scheduler):
    """在 scheduler 进程里取样，只读，不改动任何任务。"""
    from collections import Counter
    states = Counter(ts.state for ts in dask_scheduler.tasks.values())
    workers = []
    for addr, ws in dask_scheduler.workers.items():
        metrics = getattr(ws, "metrics", {}) or {}
        mem = metrics.get("memory", 0)
        if isinstance(mem, dict):
            mem = mem.get("rss", 0) or mem.get("managed", 0) or 0
        spilled = metrics.get("spilled_nbytes", 0) or metrics.get("memory_spilled", 0) or 0
        if isinstance(spilled, dict):
            spilled = spilled.get("spilled", 0) or 0
        workers.append({
            "addr": addr,
            "name": str(getattr(ws, "name", addr)),
            "processing": len(getattr(ws, "processing", {}) or {}),
            "memory_bytes": int(mem or 0),
            "spilled_bytes": int(spilled or 0),
            "cpu": float(metrics.get("cpu", 0) or 0),
            "nthreads": int(getattr(ws, "nthreads", 0) or 0),
        })
    return {"states": dict(states), "n_tasks": int(sum(states.values())), "workers": workers, "n_workers": len(workers)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--run-index", required=True, type=int)
    a = ap.parse_args()
    cfg = yaml.safe_load(a.config.open(encoding="utf-8"))
    P = cfg["parameters"]["grn"]
    loom = cfg["inputs"]["grn_loom"]; tfs = cfg["inputs"]["grn_tf_list"]
    seeds = list(P["seeds"])
    if not (0 <= a.run_index < len(seeds)):
        sys.exit(f"run-index {a.run_index} 超出 seeds 长度 {len(seeds)}")
    seed = int(seeds[a.run_index])
    method = P.get("method", "grnboost2"); assert method in ("grnboost2", "genie3")
    backend = P.get("backend", "dask"); assert backend in ("dask", "multiprocessing")
    ncpu = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    mem_limit = P.get("dask_memory_limit", "12GB")
    if backend == "dask":
        tpw = int(P.get("dask_threads_per_worker", 1))
        nw = int(P.get("dask_n_workers") or max(1, ncpu // tpw))
        assert nw * tpw <= ncpu, f"dask worker×线程 {nw}×{tpw} 超过申请的 CPU {ncpu}"
    else:
        nw = int(P.get("num_workers") or ncpu)
        tpw = 1

    out = Path(cfg["outputs"]["grn"]) / f"run_{a.run_index:02d}_seed{seed}"
    if out.exists():
        sys.exit(f"输出目录已存在，不覆盖：{out}")
    out.mkdir(parents=True)
    tmp = out / "adjacencies.tmp.tsv"; final = out / "adjacencies.tsv"
    progress = out / "progress.log"

    if backend == "dask":
        cmd = ["pyscenic", "grn", loom, tfs, "-m", method, "--seed", str(seed),
               "--client_or_address", "<LocalCluster>", "-o", str(tmp)]
    else:
        cmd = ["python", "/opt/venv/bin/arboreto_with_multiprocessing.py", loom, tfs, "--method", method,
               "--seed", str(seed), "--num_workers", str(nw), "--output", str(tmp)]

    t0 = time.time()
    if backend == "dask":
        from dask.distributed import LocalCluster, Client
        from pyscenic.cli.pyscenic import main as pyscenic_main
        cluster = LocalCluster(n_workers=nw, threads_per_worker=tpw, memory_limit=mem_limit,
                               processes=True, dashboard_address=":0")
        client = Client(cluster)
        cmd[cmd.index("<LocalCluster>")] = cluster.scheduler_address
        print("运行：", " ".join(cmd), flush=True)
        print(f"dask：{nw} worker × {tpw} 线程，每 worker 上限 {mem_limit}；心跳每 {HEARTBEAT_SEC} 秒写入 {progress}", flush=True)

        stop = threading.Event()
        seen_workers = set()
        n_restarts = 0
        last_states = {}

        def log_line(msg):
            line = f"[heartbeat {time.strftime('%F %T')} +{(time.time() - t0) / 60:.1f} min] {msg}"
            print(line, flush=True)
            with progress.open("a", encoding="utf-8") as fh:
                fh.write(line + "\n")

        def beat():
            nonlocal n_restarts, last_states
            snap = client.run_on_scheduler(_dask_progress_snapshot)
            names = {w["name"] for w in snap["workers"]}
            if seen_workers:
                gone = seen_workers - names
                new = names - seen_workers
                if gone or new:
                    n_restarts += max(len(gone), len(new))
                    log_line(f"worker 变化：离开 {sorted(gone) or '-'} 加入 {sorted(new) or '-'} 累计重启 {n_restarts}")
            seen_workers.update(names)
            mem_sum = sum(w["memory_bytes"] for w in snap["workers"])
            spilled = sum(w["spilled_bytes"] for w in snap["workers"])
            proc = sum(w["processing"] for w in snap["workers"])
            cpu = sum(w["cpu"] for w in snap["workers"])
            mems = [w["memory_bytes"] for w in snap["workers"]]
            states = snap["states"]
            st = " ".join(f"{k}={v}" for k, v in sorted(states.items())) or "无任务"
            # 任务状态变化时多写一句，便于判断是在推进还是卡住
            delta = {k: states.get(k, 0) - last_states.get(k, 0) for k in set(states) | set(last_states) if states.get(k, 0) != last_states.get(k, 0)}
            last_states = dict(states)
            extra = f"；状态变化 {delta}" if delta else "；状态无变化"
            mem_rng = f"{_gb(min(mems))}-{_gb(max(mems))}" if mems else "NA"
            log_line(
                f"workers={snap['n_workers']}/{nw} processing={proc} 任务={snap['n_tasks']} ({st}) "
                f"cpu={cpu:.0f}% 内存合计={_gb(mem_sum)}（每 worker {mem_rng}）溢出={_gb(spilled)} 累计重启={n_restarts}"
                f"{extra}"
            )

        def loop():
            first = True
            while True:
                if not first and stop.wait(HEARTBEAT_SEC):
                    break
                first = False
                if stop.is_set():
                    break
                try:
                    beat()
                except Exception as e:
                    if not stop.is_set():
                        log_line(f"读取失败：{e!r}")

        th = threading.Thread(target=loop, name="grn-heartbeat", daemon=True)
        th.start()
        try:
            pyscenic_main(cmd[1:]); rc = 0
        except SystemExit as e:
            rc = int(e.code or 0)
        finally:
            stop.set()
            th.join(timeout=5)
            try:
                log_line(f"计算结束 rc={rc} 累计重启={n_restarts}")
            except Exception:
                pass
            client.close(); cluster.close()
    else:
        print("运行：", " ".join(cmd), flush=True)
        rc = subprocess.call(cmd)
    el = time.time() - t0
    if rc != 0 or not tmp.exists() or tmp.stat().st_size == 0:
        sys.exit(f"GRN 失败：rc={rc}")
    tmp.rename(final)
    with final.open() as f:
        header = f.readline().rstrip("\n"); n = sum(1 for _ in f)
    if header.split("\t") != ["TF", "target", "importance"]:
        sys.exit(f"表头不对：{header!r}")
    info = {"run_index": a.run_index, "seed": seed, "method": method, "backend": backend, "n_workers": nw, "threads_per_worker": (tpw if backend == "dask" else 1),
            "dask_memory_limit": (mem_limit if backend == "dask" else "NA"),
            "host": socket.gethostname(), "elapsed_sec": round(el, 1), "n_edges": n,
            "loom": loom, "loom_md5": md5(loom), "tf_list": tfs, "tf_list_md5": md5(tfs),
            "command": " ".join(cmd)}
    (out / "run_info.txt").write_text("".join(f"{k}\t{v}\n" for k, v in info.items()), encoding="utf-8")
    print(f"完成：{n} 条边，{el/60:.1f} 分钟 → {final}")


# dask 用 spawn 启动 worker 进程，会重新导入本文件；必须有这个保护，否则 worker 会重复执行主程序
if __name__ == "__main__":
    main()
