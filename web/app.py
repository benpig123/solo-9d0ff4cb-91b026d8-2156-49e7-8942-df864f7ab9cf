# -*- coding: utf-8 -*-
"""
双光栅装调试算页 —— Flask 后端。

职责：
  * 提供中文试算页面（GET /）与健康检查（GET /healthz）；
  * POST /api/solve 校验表单参数，以子进程方式调用 C++ 求解器
    （solver/solver.cpp 编译出的单一可执行文件，stdin/stdout JSON 契约），
    透传 64 点透光曲线、全部最高点、求解耗时与功率漂移；
  * 求解器报告 POWER_DRIFT（两片间功率相对漂移 > 1e-9）时返回 422 且不带曲线，
    前端据此报错并撤下曲线。

求解器路径由环境变量 SOLVER_BIN 指定；缺省取仓库根的 build/solver
（Docker 镜像内由 Dockerfile/compose 设为 /app/solver/solver）。
"""

import json
import math
import os
import subprocess
import time
from pathlib import Path

from flask import Flask, jsonify, render_template, request

ROOT = Path(__file__).resolve().parent.parent
SOLVER_BIN = Path(os.environ.get("SOLVER_BIN", str(ROOT / "build" / "solver")))
SOLVER_TIMEOUT = float(os.environ.get("SOLVER_TIMEOUT", "30"))

app = Flask(__name__)
# 让 API 直接输出 UTF-8 中文（默认会转成 \uXXXX，前端 JSON 解析不受影响）
app.json.ensure_ascii = False

# 起止档字段的多套别名（与 C++ 求解器 scanRangeFromJson 保持一致）
RANGE_START_KEYS = (
    "gear_start", "gearStart", "start_gear", "startGear",
    "k_start", "kStart", "start_k", "startK",
    "gear0", "k0", "gear_lo", "k_lo", "lo", "start",
)
RANGE_END_KEYS = (
    "gear_end", "gearEnd", "end_gear", "endGear",
    "k_end", "kEnd", "end_k", "endK",
    "gear1", "k1", "gear_hi", "k_hi", "hi", "end",
)
RANGE_ARRAY_KEYS = (
    "gear_range", "gearRange", "k_range", "kRange",
    "scan_range", "scanRange", "gear_span", "gears", "range",
)


def _fail(code: str, message: str, http_status: int):
    return jsonify({"ok": False, "error": {"code": code, "message": message}}), http_status


def _extract_scan_range(data):
    """从请求体解析扫描起止档。

    返回 (start, end)；请求中没有任何范围字段时返回 None（走原有单档路径）。
    标量别名、二元数组、{start,end} 对象均接受；校验规则与 C++ 一致。
    """
    start = None
    end = None

    def read_scalar(keys, which, label):
        nonlocal start, end
        for key in keys:
            if key not in data:
                continue
            value = data[key]
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"{label}必须是数字")
            value = float(value)
            if not math.isfinite(value) or abs(value - round(value)) > 1e-9:
                raise ValueError(f"{label}必须是整数")
            iv = int(round(value))
            if not (0 <= iv <= 128):
                raise ValueError(f"{label}必须在 0～128 之间")
            if which == "start":
                start = iv
            else:
                end = iv
            return

    read_scalar(RANGE_START_KEYS, "start", "扫描起始档")
    read_scalar(RANGE_END_KEYS, "end", "扫描结束档")

    for key in RANGE_ARRAY_KEYS:
        if key not in data:
            continue
        spec = data[key]
        if isinstance(spec, (list, tuple)) and len(spec) == 2:
            a, b = spec
        elif isinstance(spec, dict) and "start" in spec and "end" in spec:
            a, b = spec["start"], spec["end"]
        else:
            raise ValueError(f"字段 {key} 必须是 [起始档, 结束档] 或 {{start,end}}")
        for label, value in (("起始档", a), ("结束档", b)):
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"{label}必须是数字")
            value = float(value)
            if not math.isfinite(value) or abs(value - round(value)) > 1e-9:
                raise ValueError(f"{label}必须是整数")
            iv = int(round(value))
            if not (0 <= iv <= 128):
                raise ValueError(f"{label}必须在 0～128 之间")
            if label == "起始档":
                start = iv
            else:
                end = iv
        break

    if start is None and end is None:
        return None
    if start is None:
        start = int(data.get("gear", 0)) if isinstance(data.get("gear"), (int, float)) and not isinstance(data.get("gear"), bool) else 0
    if end is None:
        end = 128
    if start > end:
        raise ValueError("扫描起始档不能大于结束档（0～128，含首尾）")
    return start, end


def _validate_payload(data):
    """返回 (request_dict, error_response)。校验规则与 C++ 求解器一致。

    不含范围字段时为原有单档请求（r1/r2/gear/samples）；含起止档时为整档
    扫描请求（r1/r2/samples + gear_start/gear_end）。
    """
    if not isinstance(data, dict):
        return None, _fail("BAD_REQUEST", "请求体必须是 JSON 对象", 400)

    def number(key, lo, hi, label, integer=False, required=True):
        if key not in data:
            if required:
                raise ValueError(f"缺少字段 {key}")
            return None
        value = data[key]
        # bool 是 int 的子类，显式拒绝
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{label}必须是数字")
        value = float(value)
        if not math.isfinite(value):
            raise ValueError(f"{label}必须是有限数字")
        if integer:
            if abs(value - round(value)) > 1e-9:
                raise ValueError(f"{label}必须是整数")
            value = int(round(value))
        if not (lo <= value <= hi):
            if integer:
                raise ValueError(f"{label}必须在 {lo:g}～{hi:g} 之间")
            raise ValueError(f"{label}必须在 {lo:g}～{hi:g} 之间")
        return value

    try:
        r1 = number("r1", 0.1, 0.9, "前片开口比 r1")
        r2 = number("r2", 0.1, 0.9, "后片开口比 r2")
        samples = number("samples", 64, 65536, "采样数 N", integer=True)
        if samples & (samples - 1) != 0:
            raise ValueError("采样数 N 必须是 2 的幂（64～65536）")

        scan = _extract_scan_range(data)
        if scan is not None:
            start, end = scan
            return {"r1": r1, "r2": r2, "samples": samples,
                    "gear_start": start, "gear_end": end}, None

        gear = number("gear", 0, 128, "间距档 k", integer=True)
    except ValueError as exc:
        return None, _fail("INVALID_PARAMETER", str(exc), 400)

    return {"r1": r1, "r2": r2, "gear": gear, "samples": samples}, None


@app.get("/")
def index():
    return render_template("index.html", solver_bin=str(SOLVER_BIN),
                           solver_exists=SOLVER_BIN.exists())


@app.get("/healthz")
def healthz():
    return jsonify({"ok": True, "service": "double-grating-trial",
                    "solver_bin": str(SOLVER_BIN), "solver_exists": SOLVER_BIN.exists()})


@app.post("/api/solve")
@app.post("/api/scan")
def api_solve():
    """POST /api/solve（及别名 /api/scan）。

    单档请求 {r1,r2,gear,samples} -> 原有 64 点曲线响应（格式不变）；
    整档扫描请求额外带 gear_start/gear_end（或别名）-> min_curve[64]、
    min_gears[64]、recommended[]、scan.drift_gears。
    求解器报告 POWER_DRIFT（含批量扫描的超限档列表）时返回 422 且不带
    曲线/最低功率，前端据此报错并撤下结果。
    """
    payload, error = _validate_payload(request.get_json(silent=True))
    if error is not None:
        return error

    if not SOLVER_BIN.exists():
        return _fail("SOLVER_MISSING",
                     f"C++ 求解器不存在：{SOLVER_BIN}（请先 make build 或检查镜像）", 500)

    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            [str(SOLVER_BIN)],
            input=json.dumps(payload, ensure_ascii=False),
            text=True,
            capture_output=True,
            timeout=SOLVER_TIMEOUT,
        )
    except subprocess.TimeoutExpired:
        return _fail("SOLVER_TIMEOUT", f"求解器超过 {SOLVER_TIMEOUT:.0f}s 未返回", 504)
    except OSError as exc:
        return _fail("SOLVER_SPAWN_FAILED", f"无法启动求解器：{exc}", 500)
    wall_ms = (time.perf_counter() - t0) * 1000.0

    try:
        result = json.loads(proc.stdout)
    except json.JSONDecodeError:
        app.logger.error("solver bad json rc=%s stderr=%s stdout=%s",
                         proc.returncode, proc.stderr[:500], proc.stdout[:500])
        return _fail("SOLVER_BAD_OUTPUT",
                     "C++ 求解器返回了无法解析的结果（详见服务日志）", 502)

    if not isinstance(result, dict) or "ok" not in result:
        return _fail("SOLVER_BAD_OUTPUT", "C++ 求解器结果结构异常", 502)

    timing = result.setdefault("timing", {})
    if isinstance(timing, dict):
        timing["wall_ms"] = round(wall_ms, 3)

    if not result.get("ok"):
        code = result.get("error", {}).get("code", "SOLVER_ERROR")
        message = result.get("error", {}).get("message", "求解失败")
        if code == "POWER_DRIFT":
            # 任务书：功率漂移超限 -> 报错并撤下曲线（响应中不含 curve）
            return jsonify(result), 422
        if code in ("INVALID_REQUEST",):
            return jsonify(result), 400
        return jsonify(result), 502

    return jsonify(result)


if __name__ == "__main__":
    # 本地直接运行：python -m web.app （需在仓库根、且已 make build）
    app.run(host="0.0.0.0", port=int(os.environ.get("PORT", "8000")), debug=False)
