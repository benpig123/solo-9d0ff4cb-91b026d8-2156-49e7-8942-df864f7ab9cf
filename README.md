# 双光栅装调 · 横移寻优 Flask 试算页

同周期双片光栅装调时，**第二片横移多少才能透过最多的光**？本项目用 Flask 提供中文试算页，
用 C++17（内置 radix-2 FFT）求解单周期一维近轴衍射，在一个周期内固定取 **64 个等距横移位置**，
输出透光曲线、**全部全局最高点**与求解耗时；功率一律以前片入射功率（单周期归一化为 1）为单位。

第二轮垫片任务新增**整档扫描**：选定起止档（`0～128`，含首尾）后，一次给出原有 64 个横移格
各自在所选档内的**最低功率** `min_curve[64]`、取得最小值的档 `min_gears[64]`，并标出其中
**最高的最低功率格（maximin 推荐格，按 1e-11 容差保留并列）**。任一档功率漂移超限时，
响应报出全部超限档 `scan.drift_gears` 并撤下最低功率与推荐格（HTTP 422）。

> 任务规定参数 **r₁=0.60、r₂=0.45、N=65536、k=0～128**：批量一轮（129 档）求解约
> **0.44 s**，改动前 129 次逐档求解的求解耗时合计约 **2.5～2.9 s**（比值约 **0.15～0.18**，
> 要求 ≤ 0.5）；64 格最低值与逐档参考最大相差 **≈2.6×10⁻¹³**（要求 ≤ 1e-10）；
> 推荐格为对称并列的 **j=21 与 j=53**（s=21/64≈0.3281、53/64≈0.8281），
> 保证最低功率 **≈0.2330945773**；批量进程 VmHWM ≈ **6.5 MiB**（限额 32 MiB）。

## 物理模型与约定

- 均匀平面波垂直入射；两片同周期 `d`，周期坐标归一化 `u = x/d ∈ [0,1)`。
- 开口比 `r1, r2 ∈ [0.1, 0.9]`（开口宽度占周期比例）；**零偏时两片开口左缘均在 `u=0`**。
- 间距档 `k ∈ [0,128]` 为整数，物理间距 `z = (k/128)·z_T`，完整自成像（Talbot）距离
  `z_T = 2d²/λ`。近轴下第 `m` 阶谐波传播相位：
  `p_m = exp(-i π λ z m²/d²) = exp(-i 2π k m²/128)`。
  - `k=0`：零距接触，`p_m=1`；
  - `k=64`：半自成像，`p_m=(-1)^m`，前片像平移半周期；
  - `k=32`：四分之一自成像，偶阶 `p=1`、奇阶 `p=-i`；
  - `k=128`：完整自成像，`p_m=1`（与 k=0 同相位，扫描仍按 129 档逐档计算并各自校验漂移）。
- 每周期用 `N`（采样数，2 的幂，64～65536）个等距网格点做 FFT 传播；横移点 `s_j = j/64`
  （`j=0…63`）。因 `64 | N`，每个横移恰好对应整数个网格循环移位
  `off_j = j·N/64 = j·M`（`M=N/64`）。
- 第 `j` 个横移的双片透射功率：
  `T_j(k) = (1/N) Σ_i |E_{z,k}[i]|² · g2[(i − off_j) mod N]`。
- **整档扫描量**：`min_curve[j] = min_{k∈[k₀,k₁]} T_j(k)`；
  `min_gears[j]` 为升序扫描中首次取得该最小值的档；推荐格集合
  `R = { j : min_curve[j] ≥ max_j min_curve[j] − 1e-11·max(1, best) }`。
  物理含义：垫片/间距在所选档内变化时，固定在推荐格横移可保证的最低透光最大。
- **功率漂移守卫**：无损传播满足 Parseval 守恒。比较前片出射功率 `P1 = Σ|g1|²/N`
  与到达后片平面的功率 `P_arr = Σ|E_z|²/N`，相对漂移 `δP = |P_arr−P1|/P1`；
  单档 `δP > 1e-9` 时返回 `ok:false / POWER_DRIFT`（不带曲线），Flask 返回 422，
  前端报错并**撤下曲线**。批量模式逐档检查，任一超限即返回 `POWER_DRIFT` 与
  `scan.drift_gears[]`（全部超限档），响应不含 `min_curve/recommended`，前端撤下最低功率与推荐格。

## 整轮扫描为什么快（且数值不变）

批量模式与逐档单算使用**同一 FFT 物理内核与同一 64 格定义**，三项工程优化：

1. **前片 FFT 全轮只做一次**：`F1 = FFT(g1)` 与档无关；每个档只做相位乘 + 一次逆 FFT
   （逐档原路径每档都重做一次前片正 FFT）。
2. **相位查表**：`p_k[m]` 只依赖 `m² mod 128`（k 为整数），预计算 `129×128` 个复相位
   （约 0.26 MiB），把每档 `N` 次 `cos/sin`（129×65536≈845 万次三角调用）降为查表。
3. **块折叠精确相关**：利用 `off_j=j·M`，把相关和按 64 个块重排为
   `T_j = (1/N) Σ_{b'} Σ_t e2[((b'+j) mod 64)·M + t] · g2[b'·M + t]`，
   与朴素循环是**同一组乘积项**（仅求和顺序按块重排）。对左缘矩形 `g2`，块多为全 0/全 1、
   至多一个前缀边缘块；热路径相关量从 `64·N` 次乘加降到 `O(N + 64·边缘块)`。
   内置自检在 N=65536（r=0.6/0.45，k=0/1/32/64/128）等场景证明折叠结果与朴素循环
   差值为 0（< 1e-12 断言）；`--selftest` 共 **53 项**检查。

单档 `/api/solve` 路径保持原算法与运算顺序（重构为等价 helper，输出曲线与改动前**逐位一致**，
三组样例指纹不变）。

## 目录结构

```
solver/solver.cpp        C++17 求解器（FFT、单档 JSON 协议、整档扫描、漂移守卫、--selftest 53 项）
web/app.py               Flask 后端（参数校验含范围别名、子进程调用、错误契约、/api/solve 与 /api/scan）
web/templates/index.html 中文试算页（单档/整轮双模式、起止档、任务 D 预设、柱图与明细表）
web/static/app.js        Canvas 单档曲线 / 扫描最低功率柱图、推荐标记、悬停读数、错误撤结果
web/static/style.css     样式（无外部 CDN，离线可用）
tools/selftest.py        端到端自测：RMSE / RSS / 十次复现 / 错误契约 / 整档扫描验收（含 129 档参考与提速比）
tools/batch_check.py     整档扫描专项闸门：1e-10 数值一致、≤0.5 提速、32 MiB RSS、{21,53} 推荐、漂移档
tools/web_check.py       Flask 路由与 POWER_DRIFT→422 契约冒烟（54 项断言，含批量漂移档 mock）
tools/asan_check.sh      ASan+UBSan+LSan 检查（内置自检 + 三样本 CLI + 批量扫描 CLI，带超时/膨胀守卫）
Makefile                 build / selftest / batchcheck / asan / webcheck / clean
Dockerfile               多阶段：builder（O3 编译+构建期 53 项自检与任务 D 断言）/ asan-check / runtime
docker-compose.yml       web 服务（8000）+ 可选 selftest / batchcheck 一次性服务（profile: test）
requirements.txt         Flask 3.1.3 + gunicorn 23.0.0
docs/REPORT.md           实现、实测数据与余项说明
docs/evidence/           自测报告、批量验收报告/日志、webcheck 与 ASan 日志原件
```

## 快速开始（Docker Compose，推荐）

```bash
docker compose up --build        # 启动后打开 http://localhost:8000
```

页面默认进入**整轮扫描模式**并自动运行任务 D（r₁=0.60、r₂=0.45、N=65536、档 0～128），
约半秒给出 64 格最低功率柱图、推荐格 **j=21/53** 与 64 行明细表；也可切换到「单档曲线」
复现原 64 点透光曲线，或点击样例 A/B/C。参数面板可任意修改开口比、采样数与起止档。

在容器内运行完整端到端自测（解析 RMSE / 32 MiB RSS / 三组交替十次复现 / 整档扫描条款）：

```bash
docker compose run --rm selftest
```

只跑本轮任务的专项闸门（129 次逐档参考对比 + 提速比 + RSS + 推荐并列）：

```bash
docker compose run --rm batchcheck
```

仅做 ASan/UBSan 求解器检查（构建专用目标）：

```bash
docker build --target asan-check -t dgrating-asan .
docker run --rm dgrating-asan      # 构建阶段已执行 asan_check.sh，CMD 亦会再跑
```

## 本地开发运行

需要 g++（C++17）与 Python 3.10+（webcheck 需 Flask；selftest/batch_check 纯标准库）：

```bash
make build                       # 生成 build/solver（-O3，零警告）
python3 -m pip install -r requirements.txt
SOLVER_BIN=$PWD/build/solver python3 -m web.app     # http://localhost:8000
# 或用容器同款 gunicorn：
gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app
```

## 求解器 / API 契约

### 单档（格式与初版完全一致）

请求：`POST /api/solve`（或 `/api/scan`）

```json
{"r1": 0.24, "r2": 0.22, "gear": 0, "samples": 2048}
```

响应（`ok:true`）含 `curve[64]`、`shift_fractions[64]`、`peaks[]`、`max_transmission`、
`power.relative_drift`、`timing.solve_ms`、`process.vm_hwm_kb` 等；求解器 CLI 同理
（stdin 读 JSON，stdout 输出 JSON）。

### 整档扫描（在同一 /api/solve 上扩展，旧请求不受影响）

请求在单档字段基础上增加起止档（任选一套别名）：

- 规范名：`"gear_start": 0, "gear_end": 128`
- 别名：`k_start/k_end`、`start_gear/end_gear`、`gearStart/gearEnd`、`start_k/end_k`、
  `start/end`；数组/对象形式 `"gear_range":[0,128]`、`"range":{"start":0,"end":128}`
- 只给一侧时：起档回退 `gear`（缺省 0），止档缺省 128。

```json
{"r1": 0.6, "r2": 0.45, "samples": 65536, "gear_start": 0, "gear_end": 128}
```

成功响应关键字段：

```json
{
  "ok": true, "mode": "gear_scan",
  "params": {"r1": 0.6, "r2": 0.45, "samples": 65536,
             "gear_start": 0, "gear_end": 128, "gears_scanned": 129, "shifts": 64},
  "shift_fractions": [0, 0.015625, "..."],
  "min_curve": [0.081621521081, "... 64 个 ..."],
  "min_gears": [0, "... 每个最低值首次出现的档 ..."],
  "recommended": [
    {"index": 21, "shift_fraction": 0.328125, "min_transmission": 0.233094577327312, "min_gear": 112},
    {"index": 53, "shift_fraction": 0.828125, "min_transmission": 0.233094577327312, "min_gear": 48}
  ],
  "best_min_transmission": 0.233094577327312, "n_recommended": 2,
  "scan": {"gear_start": 0, "gear_end": 128, "n_gears": 129, "drift_limit": 1e-9,
           "max_relative_drift": 1.30e-12, "drift_gears": []},
  "power": {"after_grating1": 0.6, "relative_drift": 1.30e-12, "drift_limit": 1e-9},
  "timing": {"solve_ms": 439.0},
  "process": {"peak_rss_kb": 13696, "vm_hwm_kb": 6672}
}
```

漂移超限（任一档 `δP>1e-9` 或非有限）：HTTP 422，body 为
`{"ok":false,"mode":"gear_scan","error":{"code":"POWER_DRIFT","message":"...档 k=[37,88]..."},
"scan":{"drift_gears":[37,88],...}, ...}`，**不含** `min_curve/recommended`；前端红条列出超限档并撤结果。
参数非法（越界、非整数、起>止、N 非 2 的幂等）返回 HTTP 400 `INVALID_PARAMETER`。

CLI：`build/solver --selftest` 运行 53 项内置检查；无参数时 stdin 读上述 JSON。

## 自测与验收

```bash
make selftest                    # 全套端到端（约 5 s；含整档扫描阶段与 129 档参考）
make batchcheck                  # 任务 D 专项（5 次批量计时取中位；报告 build/batch-report.json）
make webcheck                    # Flask 54 项断言（需已安装 Flask）
make asan                        # ASan/UBSan/LSan + 三样本 + 批量扫描
python3 tools/selftest.py --solver build/solver --rounds 10
python3 tools/batch_check.py --solver build/solver --repeats 5
```

## 自测结论（摘要，详见 docs/REPORT.md 与 docs/evidence/）

| 条款 | 结果 |
|---|---|
| **任务 D 数值一致性**（0.6/0.45，N=65536，0～128） | 批量 `min_curve` 对 129 次逐档参考最大差 **2.57e-13**（限 1e-10） |
| **任务 D 推荐格**（1e-11 并列） | **j={21,53}**，best min=0.2330945773273；与逐档参考并列集一致 |
| **提速**（同机同二进制） | 批量中位 solve 439 ms vs 逐档 solve 合计 2948 ms，比值 **0.149**（限 ≤0.5）；墙钟口径 0.134 |
| **批量进程 RSS** | VmHWM **6.5 MiB**、ru_maxrss 13.4 MiB（Python 驱动保守口径），均 ≤ 32 MiB |
| **全档功率漂移** | 最大 1.30e-12 < 1e-9，`drift_gears=[]`；守卫谓词有 5e-10/5e-9/NaN 合成断言 |
| 单档路径向后兼容 | 新二进制单档曲线与改动前二进制**逐位相同**；A/B/C 指纹不变（`9c7d4b03…/eac5c5b3…/39c0931e…`） |
| A/B 解析 RMSE（0.24/0.22，k=0 与 k=64） | N=64：8.575e-3；N=128：3.437e-3（比值 0.40，细档更小） |
| C 样例（0.25/0.25, k=32, N=65536） | 峰 j={0,32}，Tmax=0.125=1/8；VmHWM ≈ 5.0 MiB |
| 三组交替各 10 次（30 个独立进程） | 64 点曲线逐位一致（MD5 指纹不变），峰位一致 |
| C++ 内置自检 | **53/53** 通过（含块折叠 vs 朴素相关 N=65536 零差、N=256 批量对 129 朴素参考、子范围） |
| ASan+UBSan+LSan | 53/53 内置 + A/B/C CLI + N=256 批量 CLI 全部干净，无报告、无泄漏 |
| Flask 契约 | web_check **54 项**断言全过（含批量 200/别名/4 类范围 400/mock 批量 POWER_DRIFT→422 带 drift_gears 且无 min_curve）；Flask 与 gunicorn 实测启动正常 |
| Docker Compose | YAML 三服务校验通过；Dockerfile 构建期自检含任务 D 断言；本沙箱无 daemon，未实跑 `docker compose build`（等价命令均已本机实测） |

## 模型边界

本实现是**近轴标量衍射 + 周期单周期模型**：不含有限孔径、倾斜入射、偏振、
矢量衍射、光栅实际刻槽形状与材料吸收；`d` 与 `λ` 未作为输入，故所有输出以周期分数
（横移 `s=δ/d`）和 Talbot 档（间距）表达。实际装调需结合真实 `d、λ` 与光路复核。
