#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
整档扫描（垫片轮扫）端到端验收与性能闸门（仅 Python 标准库）。

任务条款（r1=0.60, r2=0.45, N=65536, 起止档 0～128 含首尾）：
  1. 数值一致：一次批量请求返回的 64 格最低功率 min_curve[j]，与“改动前同参
     逐档试算”——即对同一求解器保留的单档 /api/solve 等价 CLI 路径逐档
     k=0..128 各跑一次后取 min——逐格相差不超过 1e-10；
  2. 推荐格：best=max(min_curve)，按 1e-11 绝对容差保留全部并列格；
     任务基准下应为 j={21,53}（s=21/64、53/64，周期对称对）；
  3. 提速：整轮批量求解 self-reported solve_ms（取多次中位数）不超过
     129 次逐档单算 solve_ms 之和的 1/2（同机、同一二进制）；
  4. 内存：批量常规求解进程 VmHWM 与 getrusage ru_maxrss 均 <= 32 MiB；
  5. 漂移守卫：全档 max relative_drift < 1e-9 且 scan.drift_gears 为空；
  6. 附带：别名/子范围与 HTTP 契约由 tools/web_check.py 覆盖。

用法：
  python3 tools/batch_check.py [--solver build/solver] [--repeats 3]
                               [--report build/batch-report.json]
退出码 0 表示全部闸门通过。
"""

import argparse
import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHIFT_N = 64
DRIFT_LIMIT = 1e-9
RSS_LIMIT_KIB = 32 * 1024
MIN_TOL = 1e-10          # 逐格最低值 vs 逐档参考的允许差
TIE_TOL = 1e-11          # 推荐格并列容差（绝对透射率）
TASK = {"r1": 0.6, "r2": 0.45, "samples": 65536, "lo": 0, "hi": 128}
EXPECTED_RECOMMENDED = [21, 53]
EXPECTED_BEST = 0.2330945773273


def run_cli(bin_path, payload, timeout=240):
    """跑一次求解器 CLI，返回 (data, wall_ms, proc)。"""
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(bin_path)], input=json.dumps(payload, ensure_ascii=False),
        text=True, capture_output=True, timeout=timeout,
    )
    wall_ms = (time.perf_counter() - t0) * 1000.0
    if proc.stderr and any(m in proc.stderr for m in
                           ("AddressSanitizer", "UndefinedBehaviorSanitizer",
                            "LeakSanitizer", "runtime error:")):
        raise AssertionError(f"求解器出现消毒报告:\n{proc.stderr[:2000]}")
    try:
        data = json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        raise AssertionError(f"求解器输出不是 JSON: {exc}\nstdout={proc.stdout[:500]}")
    return data, wall_ms, proc


def reference_gear_loop(bin_path, r1, r2, samples, lo, hi, progress=None):
    """改动前逐档试算方式：每个档一个独立求解进程（保留的单档路径）。"""
    mins = [float("inf")] * SHIFT_N
    min_gear = [-1] * SHIFT_N
    solve_ms_sum = 0.0
    wall_ms_sum = 0.0
    max_drift = 0.0
    per_gear = []
    for k in range(lo, hi + 1):
        payload = {"r1": r1, "r2": r2, "gear": k, "samples": samples}
        d, wall_ms, _ = run_cli(bin_path, payload)
        if not d.get("ok"):
            raise AssertionError(f"逐档参考 k={k} 返回 ok=false: {d.get('error')}")
        solve_ms_sum += float(d["timing"]["solve_ms"])
        wall_ms_sum += wall_ms
        drift = float(d["power"]["relative_drift"])
        max_drift = max(max_drift, drift)
        curve = d["curve"]
        if len(curve) != SHIFT_N:
            raise AssertionError(f"k={k} 曲线长度 {len(curve)} != 64")
        for j, v in enumerate(curve):
            if v < mins[j]:
                mins[j] = float(v)
                min_gear[j] = k
        per_gear.append({"gear": k, "solve_ms": d["timing"]["solve_ms"],
                         "wall_ms": round(wall_ms, 3), "drift": drift})
        if progress:
            progress(k, hi)
    return {
        "mins": mins, "min_gear": min_gear,
        "solve_ms_sum": solve_ms_sum, "wall_ms_sum": wall_ms_sum,
        "max_drift": max_drift, "n_gears": hi - lo + 1, "per_gear": per_gear,
    }


def tie_cells(values, tol=TIE_TOL):
    best = max(values)
    return [j for j, v in enumerate(values) if v >= best - tol * max(1.0, best)], best


def evaluate(bin_path, repeats=3, do_reference=True):
    """执行全部验收，返回报告 dict（不抛断言，失败项写入 checks）。"""
    report = {"solver": str(bin_path), "task": TASK, "checks": [], "passed": False}

    def check(name, cond, detail=""):
        report["checks"].append({"name": name, "passed": bool(cond), "detail": detail})
        print(f"  [{'PASS' if cond else 'FAIL'}] {name}" + (f" — {detail}" if detail else ""))
        return cond

    r1, r2, n = TASK["r1"], TASK["r2"], TASK["samples"]
    lo, hi = TASK["lo"], TASK["hi"]

    ref = None
    if do_reference:
        print(f"[1] 逐档参考：{lo}～{hi} 共 {hi-lo+1} 个独立单档进程（r1={r1},r2={r2},N={n}）")
        ref = reference_gear_loop(
            bin_path, r1, r2, n, lo, hi,
            progress=lambda k, h: print(f"\r    k={k}/{h}", end="", flush=True),
        )
        print()
        print(f"    逐档 solve_ms 合计 = {ref['solve_ms_sum']:.1f} ms；"
              f"进程墙钟合计 = {ref['wall_ms_sum']:.1f} ms；最大漂移 = {ref['max_drift']:.2e}")
        report["reference"] = {k_: v for k_, v in ref.items() if k_ != "per_gear"}
        report["reference"]["per_gear"] = ref["per_gear"]

    print(f"[2] 一次批量扫描（重复 {repeats} 次取中位数计时）")
    batch_runs = []
    batch_data = None
    for i in range(max(1, repeats)):
        payload = {"r1": r1, "r2": r2, "samples": n,
                   "gear_start": lo, "gear_end": hi}
        d, wall_ms, proc = run_cli(bin_path, payload)
        batch_runs.append({"solve_ms": float(d.get("timing", {}).get("solve_ms", 0.0)),
                           "wall_ms": wall_ms,
                           "rc": proc.returncode})
        if i == 0:
            batch_data = d
        print(f"    run {i+1}: solve_ms={d.get('timing',{}).get('solve_ms'):.2f} "
              f"wall_ms={wall_ms:.1f} ok={d.get('ok')}")
    report["batch_runs"] = batch_runs
    report["batch"] = {k: batch_data.get(k) for k in
                       ("mode", "ok", "min_curve", "min_gears", "recommended",
                        "best_min_transmission", "n_recommended", "scan", "power",
                        "timing", "process", "params", "error")}

    if not batch_data.get("ok"):
        check("批量扫描返回 ok=true", False, json.dumps(batch_data.get("error"), ensure_ascii=False))
        report["result"] = "FAIL"
        return report
    check("批量响应 mode=gear_scan", batch_data.get("mode") == "gear_scan",
          str(batch_data.get("mode")))
    check("min_curve 恰为 64 点", len(batch_data.get("min_curve", [])) == SHIFT_N)
    check("min_gears 恰为 64 且档位合法",
          len(batch_data.get("min_gears", [])) == SHIFT_N and
          all(isinstance(k, int) and lo <= k <= hi for k in batch_data["min_gears"]))
    check("扫描档数 = 129（含首尾）",
          batch_data["params"]["gears_scanned"] == hi - lo + 1 and
          batch_data["scan"]["n_gears"] == hi - lo + 1)

    mins = [float(v) for v in batch_data["min_curve"]]
    rec_idx = [p["index"] for p in batch_data.get("recommended", [])]
    batch_ties, best = tie_cells(mins)
    check("recommended 与 1e-11 并列容差集合一致", rec_idx == batch_ties,
          f"recommended={rec_idx} ties={batch_ties}")
    check("任务基准推荐格 == [21,53]", rec_idx == EXPECTED_RECOMMENDED, str(rec_idx))
    check(f"best_min ≈ {EXPECTED_BEST}（|差|<1e-10）",
          abs(best - EXPECTED_BEST) < MIN_TOL, f"got={best!r} diff={best-EXPECTED_BEST:.3e}")
    check("recommended 条目携带 min_transmission/min_gear/shift",
          all(abs(p["min_transmission"] - mins[p["index"]]) < 1e-15 and
              p["min_gear"] == batch_data["min_gears"][p["index"]] for p in batch_data["recommended"]))

    if ref is not None:
        diffs = [abs(a - b) for a, b in zip(mins, ref["mins"])]
        worst = max(diffs)
        worst_j = max(range(SHIFT_N), key=lambda j: diffs[j])
        check(f"64 格最低值 vs 逐档参考最大差 <= {MIN_TOL:g}", worst <= MIN_TOL,
              f"worst={worst:.3e} at j={worst_j}（参考 j={worst_j}={ref['mins'][worst_j]!r},"
              f"批量={mins[worst_j]!r}）")
        ref_ties, ref_best = tie_cells(ref["mins"])
        check("推荐格与逐档参考的 1e-11 并列集一致", rec_idx == ref_ties,
              f"batch={rec_idx} ref={ref_ties}")
        report["max_min_diff_vs_reference"] = worst

        batch_solve_med = statistics.median(r["solve_ms"] for r in batch_runs)
        batch_wall_med = statistics.median(r["wall_ms"] for r in batch_runs)
        ratio_solve = batch_solve_med / ref["solve_ms_sum"]
        ratio_wall = batch_wall_med / ref["wall_ms_sum"]
        report["speed"] = {
            "reference_solve_ms_sum": ref["solve_ms_sum"],
            "batch_solve_ms_median": batch_solve_med,
            "ratio_solve": ratio_solve,
            "reference_wall_ms_sum": ref["wall_ms_sum"],
            "batch_wall_ms_median": batch_wall_med,
            "ratio_wall": ratio_wall,
            "gate": 0.5,
        }
        check("提速闸门：批量 solve_ms 中位数 <= 逐档 solve_ms 合计的 1/2",
              ratio_solve <= 0.5,
              f"batch={batch_solve_med:.1f}ms / refSum={ref['solve_ms_sum']:.1f}ms "
              f"ratio={ratio_solve:.3f}（要求 <=0.5）")
        check("墙钟口径：批量墙钟中位数 <= 129 进程墙钟合计的 1/2（信息性）",
              ratio_wall <= 0.5,
              f"batch={batch_wall_med:.1f}ms / refWallSum={ref['wall_ms_sum']:.1f}ms "
              f"ratio={ratio_wall:.3f}")

    proc_info = batch_data.get("process", {})
    vmhwm = int(proc_info.get("vm_hwm_kb", -1))
    rss_self = int(proc_info.get("peak_rss_kb", -1))
    check(f"批量进程 VmHWM <= {RSS_LIMIT_KIB} KiB（32 MiB）", 0 < vmhwm <= RSS_LIMIT_KIB,
          f"vm_hwm_kb={vmhwm}（{vmhwm/1024:.2f} MiB）")
    check(f"批量进程 getrusage ru_maxrss <= {RSS_LIMIT_KIB} KiB",
          0 < rss_self <= RSS_LIMIT_KIB, f"peak_rss_kb={rss_self}（{rss_self/1024:.2f} MiB）")

    scan = batch_data.get("scan", {})
    max_drift = float(scan.get("max_relative_drift", batch_data.get("power", {}).get("relative_drift", 1)))
    drift_gears = scan.get("drift_gears", [])
    check("全档最大功率漂移 < 1e-9", max_drift < DRIFT_LIMIT, f"max_drift={max_drift:.3e}")
    check("scan.drift_gears 为空", drift_gears == [], str(drift_gears))

    # 子范围别名快速核对（N=256，10..20），验证范围语义与别名链路
    sub_d, _, _ = run_cli(bin_path, {"r1": r1, "r2": r2, "samples": 256,
                                      "k_start": 10, "k_end": 20})
    sub_ok = sub_d.get("ok") and sub_d["params"]["gears_scanned"] == 11 and \
        len(sub_d["min_curve"]) == SHIFT_N
    check("子范围 k_start/k_end=10..20（N=256）返回 11 档结果", bool(sub_ok),
          f"ok={sub_d.get('ok')} n={sub_d.get('params',{}).get('gears_scanned')}")

    passed = all(c["passed"] for c in report["checks"])
    report["result"] = "PASS" if passed else "FAIL"
    report["passed"] = passed
    return report


def main():
    ap = argparse.ArgumentParser(description="整档扫描验收与性能闸门")
    ap.add_argument("--solver", default=str(ROOT / "build" / "solver"))
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--report", default=str(ROOT / "build" / "batch-report.json"))
    ap.add_argument("--no-reference", action="store_true",
                    help="跳过 129 次逐档参考（仅批量自身结构/内存检查）")
    args = ap.parse_args()

    bin_path = Path(args.solver).resolve()
    if not bin_path.exists():
        print(f"求解器不存在: {bin_path}；请先 make build", file=sys.stderr)
        return 2
    print(f"批量验收求解器: {bin_path}")
    print(f"Python: {sys.version.split()[0]}  平台: {os.uname().sysname} {os.uname().machine}")

    t0 = time.perf_counter()
    try:
        report = evaluate(bin_path, repeats=args.repeats, do_reference=not args.no_reference)
    except AssertionError as exc:
        print(f"\nBATCH CHECK ERROR: {exc}", file=sys.stderr)
        report = {"result": "FAIL", "passed": False, "error": str(exc), "checks": []}
    report["elapsed_seconds"] = round(time.perf_counter() - t0, 2)

    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n报告已写入 {args.report}（耗时 {report['elapsed_seconds']} s）")
    if report.get("passed"):
        print("================ BATCH CHECK PASS ================")
        return 0
    print("================ BATCH CHECK FAIL ================", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
