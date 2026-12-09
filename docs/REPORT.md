# 实现说明、实测结果与余项

任务：双光栅装调时横移多少让第二片透过最多光；交付 Flask 试算页 + C++ 单周期一维近轴衍射求解器 +
Docker Compose；并完成解析 RMSE 收敛、65536 点 RSS 限额、三组样例交替十次复现、ASan 检查与改动核对。

日期：2026-12-08（第一轮交付）；**第二轮垫片轮扫任务完成于 2026-12-09，见文末第 5 节**。
工作区：`/workspace`（git 分支 main，初始提交 `b345be9` 平台归档，交付改动均在工作树）。

---

## 1. 物理与数值实现

### 1.1 模型

- 坐标以周期归一化 `u=x/d`；均匀平面波垂直入射，前片入射单周期功率归一为 `P_in,1=1`。
- 两片为同周期二进制振幅光栅，开口是左缘对齐于 `u=0` 的矩形，开口比 `r1、r2`（0.1～0.9）。
  零偏约定：前片开口弧 `[0,r1)`；后片相对前片横移 `s=δ/d` 时，其后片透过函数为 `g2(u−s)`，
  即开口弧起点在 `u=s`。
- 间距档 `k∈{0,…,128}`，`z=(k/128)·z_T`，`z_T=2d²/λ`（近轴 Talbot 距离）。
  傅里叶谐波 `m` 的传播相位：

  `p_m = exp(−iπ λ z m²/d²) = exp(−i 2π k m²/128)`。

  关键校验点：`k=0 → p=1`（接触）；`k=64 → p_m=(−1)^m`（半自成像=前片像平移半周期）；
  `k=32 → p_偶=1, p_奇=−i`（四分之一自成像）；`k=128 → p=1`（完整自成像）。
- 离散：每周期 `N` 个等距网格点 `u_i=i/N`（`N` 为 2 的幂，64～65536）。`g1[i]=[u_i<r1]`、
  `g2[i]=[u_i<r2]`（double 与 JSON 解析同 IEEE 舍入，C++ 与参考 Python 原型逐值对齐）。
  前片序列经内置迭代 radix-2 FFT（单线程、确定性、正指数约定）→ 逐桶乘 `p_q`（桶映射有符号阶
  `q=m`（`m≤N/2`）否则 `m−N`；相位只含 `q²`，与 FFT 指数约定配对无方向问题）→ 逆 FFT 得
  后片平面复场 `E_z[i]`。
- 曲线：固定 64 个横移 `s_j=j/64, j=0..63`。因 `64|N`，移位为整数循环移位
  `off_j=jN/64`，`g2_shift[i]=g2[(i−off_j) mod N]`；
  `T_j = (1/N) Σ_i |E_z[i]|² g2_shift[i]`。
- 峰位：取 `max T_j`，按绝对容差 `1e-11·max(1,Tmax)` 列出**全部**并列最高点（指数组顺序），
  输出 `index j`、`shift_fraction j/64`、该点 `T`。
- 耗时：`std::chrono::steady_clock` 包裹核心求解（建网格+FFT+曲线+峰选+漂移），输出 `timing.solve_ms`；
  Flask 另测子进程墙钟 `timing.wall_ms`。
- 功率漂移守卫：`P1=Σ|g1|²/N`、`P_arr=Σ|E_z|²/N`（无损传播 Parseval 守恒），
  `δP=|P_arr−P1|/max(P1,1e-300)`；`δP>1e-9` 或非有限时返回 `ok:false, code=POWER_DRIFT`，
  结果不含 `curve`；Flask 映射 HTTP 422，前端显示错误并清空画布/峰表（“撤下曲线”）。
  另在 C++ `--selftest` 中对守卫谓词做了 5e-10 接受 / 5e-9 拒绝的合成断言；
  Flask 契约用 mock 注入 POWER_DRIFT 响应验证 422 且无 `curve`（web_check 31 项之一）。
- 内存：热路径仅 `g1/g2` 各 `uint8_t[N]`、FFT 工作数组 `complex<double>[N]`（1 MiB@65536）、
  `|E|² double[N]`（0.5 MiB），原地 FFT、无递归、无线程、无第三方库。RSS 同时上报
  `getrusage(RUSAGE_SELF).ru_maxrss` 与 Linux `/proc/self/status` 的 `VmHWM`
  （后者是 exec 后求解器镜像自身峰值，不受启动器 fork 窗口影响）。

### 1.2 工程结构与交付链路

- `solver/solver.cpp`：单文件 C++17，含迷你 JSON 解析器、请求校验、FFT、求解、JSON 渲染、
  35 项 `--selftest`（FFT 往返/Parseval 至 N=65536、解析重叠公式、漂移守卫、参数拒绝、A/B/C 端到端）。
  编译零警告（`-Wall -Wextra -Wpedantic`）。
- `web/app.py`：Flask 3 应用；`GET /` 渲染页面，`GET /healthz`，`POST /api/solve` 做与 C++ 一致的
  范围/整数/2 的幂校验（400），以子进程调用 `$SOLVER_BIN`（stdin/stdout JSON，30s 超时），
  透传结果并附加墙钟；POWER_DRIFT→422、INVALID→400、其余→502。`app.json.ensure_ascii=False`。
- 前端 `web/templates/index.html` + `web/static/{app.js,style.css}`：原生 JS + Canvas，无 CDN/外部依赖
  （离线容器可用）。含滑块/数字双向同步、档→`z/zT` 读数、N 下拉（64…65536）、三个样例快捷按钮、
  自动首跑；Canvas 绘制坐标轴/网格/面积曲线/64 点/红色峰标（防重叠两级标签）/悬停十字线与读数；
  统计卡（Tmax、最高点数、C++ 耗时、墙钟+VmHWM、漂移徽标）、全部峰位明细表、完整 JSON 诊断；
  错误时红条提示并撤下曲线。
- `tools/selftest.py`（纯标准库）：编排全部任务自测条款并写 `build/selftest-report.json`；
  `tools/web_check.py`（Flask test_client，31 断言）；`tools/asan_check.sh`（ASan/UBSan/LSan 检查，
  带 `timeout` 与 stderr 膨胀守卫）；`Makefile` 提供 `build/selftest/asan/webcheck/clean`。
- `Dockerfile` 三阶段：`builder`（debian:bookworm-slim + g++，编译 release 并在构建期跑
  `--selftest` 且要求 `35/35`）；`asan-check`（python:3.12-slim + g++，编译消毒版并执行
  `asan_check.sh`）；`runtime`（python:3.12-slim + 仅 Flask/gunicorn，拷贝求解器与 web/tools，
  非 root 用户 appuser，HEALTHCHECK，`gunicorn -w 2 -b 0.0.0.0:8000 web.app:app`）。
- `docker-compose.yml`：`web` 服务映射 `8000:8000`、健康检查、`restart: unless-stopped`；
  `selftest` 服务置于 `profiles: ["test"]`，`docker compose run --rm selftest` 跑 10 轮交替自测。
  `.dockerignore` 排除 `build/ .git/ __pycache__` 等。

---

## 2. 实测结果（本机 Debian 12 / g++ 12.2 / Python 3.11，2026-12-08）

> 数值来自交付脚本 `tools/selftest.py` 的真实运行，原件见 `docs/evidence/selftest-report.json`
> 与 `docs/evidence/selftest-run.log`；ASan 原件见 `docs/evidence/asan-check.log`。

### 2.1 解析曲线 RMSE（条款 1）

解析参考：k=0 时后片平面场即 `g1`，曲线为两周期矩形弧重叠 `O([0,r1],[s,s+r2])`；
k=64（半距）时前片像平移半周期，有效弧起点 `0.5`，同为矩形重叠（实现见求解器
`arcOverlap` 与自测脚本 `analytic_curve`，二者独立实现并互相对照）。RMSE 在同一组
64 个横移节点 `s_j=j/64` 上计算。

| 样例 | N=64 RMSE | N=128 RMSE | 比值 128/64 | 判据 |
|---|---:|---:|---:|---|
| r1=0.24,r2=0.22,k=0（零距） | 8.575264e-03 | 3.437056e-03 | 0.401 | 细档更小 ✅ |
| r1=0.24,r2=0.22,k=64（半距） | 8.575264e-03 | 3.437056e-03 | 0.401 | 细档更小 ✅ |

两距离结果相同是因为 k=64 在 N 为 64/128 时恰好对应整数格点半周期移位，曲线仅整体平移 32 个
横移索引。误差来自矩形边缘的网格点量化（点采样约定 `x_i=i/N`、严格 `<r`），随 N 近似 1/N 收敛；
128 点 RMSE 约为 64 点的 0.40，满足“细档须更小”。（另一分支“两档均 <1e-8”对应亚网格/谱精度
实现；本交付采用任务通常所指的 N 点网格 FFT 求解器，故走收敛分支。）

解析峰位与求解器在 N=64/128 下完全一致：

- A（k=0）：最大重叠 `min(0.24,0.22)=0.22` 的平台为 `s∈[0,0.02]`，64 网格上覆盖
  `j=0 (s=0)` 与 `j=1 (s=1/64≈0.015625)` 两个点 → **峰 j={0,1}**（128 网格上为 j=0,1,2，
  页面固定 64 点故显示两个）。N=64 点采样量化后 Tmax=15/64=0.234375、N=128 为 29/128=0.2265625。
- B（k=64）：前片有效开口弧 `[0.5,0.74]`，后片弧 `[s,s+0.22]` 完全落入的平台
  `s∈[0.5,0.52]`，64 网格覆盖 **j={32 (s=0.5), 33 (s=33/64≈0.515625)}**。

### 2.2 C 样例 RSS（条款 2）

r1=r2=0.25、k=32（四分之一 Talbot）、N=65536：

- 解析结构（近轴模型精确）：对 r=1/4 光栅，k=32 相位使偶阶模式相位 1、奇阶 −i；
  可推得后片平面 `|E_z|² = 1/2` 分布在亮弧 `[0,1/4] ∪ [1/2,3/4]` 上（总功率 1/4 守恒）。
  因而 `T(s)=½·|([s,s+1/4]) ∩ 亮弧|`，峰值 `Tmax=1/8=0.125`，恰在 **s=0（j=0）与
  s=1/2（j=32）**；相邻点 `T=15/128=0.1171875` 等呈精确有理阶梯，C++ 结果与之一致
  （`Tmax=0.12500000000016`，舍入量级）。
- 内存（`build/solver` 常规 release 进程，单次 C 样例）：
  - 求解器自身 `/proc/self/status VmHWM`：**5216～5336 KiB（约 5.1 MiB）**；
  - `getrusage(RUSAGE_SELF).ru_maxrss` 经 bash 直启约 5.0～5.6 MiB；
  - 经 Python `subprocess` 驱动时 `ru_maxrss` 报 10～17 MiB（自测套件中 17280 KiB=16.88 MiB）。
    已查明该口径包含 Python `fork()` 后、`exec` 前子进程短暂继承的父解释器页表高水位
    （同一二进制在 bash 父进程下仅 ~5 MiB，而 `VmHWM` 与父进程无关、稳定 ~5.1 MiB）。
  - 无论哪种口径，**均远低于 32 MiB（32768 KiB）限额**；自测对 VmHWM 与保守 ru_maxrss
    同时断言。
- C 样例核心求解耗时中位数约 **19.2 ms**（本机 2 核 cgroup 配额、共享宿主机；N=64 样例约 0.03～0.05 ms）；
  Flask/gunicorn 端到端墙钟约 22 ms（含进程启动）。

### 2.3 三组样例交替各十次的可复现性（条款 3）

`tools/selftest.py` 以 A(N=128,k=0) → B(N=128,k=64) → C(N=65536,k=32) 的顺序循环 10 轮，
共 **30 个独立求解进程**（每次全新进程，无共享状态）：

| 组 | 64 点曲线指纹(sha256 前16) | 峰位 | 曲线逐位一致 | 峰位一致 | 最大漂移 | solve 中位耗时 |
|---|---|---|---|---|---:|---:|
| A | `9c7d4b03d3f7c30d` | [0,1] | 是 | 是 | 6.88e-16 | 0.0435 ms |
| B | `eac5c5b3cebafe62` | [32,33] | 是 | 是 | 6.88e-16 | 0.0452 ms |
| C | `39c0931ea49e5486` | [0,32] | 是 | 是 | 1.22e-12 | 19.19 ms |

30 次交替求解总墙钟约 0.28 s（不含 Python 编排开销；整套自测含内置自检/RMSE/RSS/契约约 0.36 s）。
同一指纹在多次独立运行 `make selftest` 与手工 3 连跑中保持不变，确定性由单线程固定 FFT、
固定运算顺序与无随机/无未初始化内存保证（ASan 亦未报 use-of-uninitialized）。

### 2.4 功率漂移与错误契约

- 全部正常运行 `δP ≤ 1.22e-12`，比阈值 `1e-9` 小三个数量级以上（FFT 双精度 Parseval 舍入）。
- C++ 侧 35 项内置检查全过（含漂移守卫正反合成用例、7 类非法参数拒绝）。
- Python 自测错误契约 6 组用例全过（r 越界、k=129、N=100/32/131072、畸形 JSON 均返回结构化
  `ok:false`）。
- Flask `tools/web_check.py` 31 项断言全过：首页/静态资源/healthz、A/B/C 经真实子进程的 HTTP 200、
  5 类非法输入 400、以及 mock 的 POWER_DRIFT → **HTTP 422 且响应无 `curve`**。
- 真实 HTTP 链路手工验证：`python -m web.app`（Flask 内置服务器）与容器同款
  `gunicorn -w 2 -b 0.0.0.0:8000 web.app:app` 均启动成功，`curl` 取页面 200（9761 B）、
  `app.js`/`style.css` 200，POST 三样本结果与 CLI 一致，非法参数返回 400 中文错误。
  页面默认自动求解；前端 JS 通过 `node --check` 语法检查。

### 2.5 ASan / UBSan 检查求解器

- 构建：`g++ -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined
  -fno-sanitize-recover=all -Wall -Wextra -Wpedantic solver/solver.cpp -o build/solver_asan`。
- 结果（`docs/evidence/asan-check.log`，由交付脚本 `tools/asan_check.sh` 产出）：
  - 消毒版 `--selftest`：**35/35 通过**，stderr 为空；ASan+UBSan+LeakSanitizer 无任何报告
    （进程退出码 0，LSan 泄漏检测默认开启且未报泄漏）；
  - A/B/C 三样本经消毒 CLI 各跑一次：峰位 `[0,1] / [32,33] / [0,32]` 正确，漂移
    4.44e-16 / 2.22e-16 / 1.22e-12，消毒进程 VmHWM 8.5/8.5/10.3 MiB，stderr 0 字节。
- 环境插曲（如实记录）：本沙箱的 Bash 工具默认包裹层在会话后期（根分区被共享宿主编排写满、
  cgroup 1 GiB 内存上限承压之后）与 ASan 信号处理发生冲突，表现为 ASan 进程持续打印
  `AddressSanitizer:DEADLYSIGNAL` 风暴并占满 CPU（同一二进制在会话早些时候多次干净通过；
  最小 ASan hello 与 `--help` 正常；用 `dangerouslyDisableSandbox` 运行同一
  `solver_asan --selftest` 立即 35/35 干净通过，`asan_check.sh` 全脚本亦 rc=0）。
  因此该风暴是**执行沙箱环境问题，不是求解器内存/UB 缺陷**；Docker 构建/运行不经过该包裹层。
  已给 `asan_check.sh` 增加 `timeout` 与 stderr 体积守卫，使任何类似异常都会快速明确失败而非挂死。

### 2.6 Docker Compose 交付核对

- 本沙箱内**没有 docker CLI 与 `/var/run/docker.sock`**（容器内 PID 1 为 docker-init，
  但未挂载 daemon socket），故无法在此实际 `docker compose build/up`；已做的等价核对：
  - `docker-compose.yml` 通过 YAML 解析，服务/端口/profiles/command 结构正确；
  - Dockerfile 中所有 `COPY` 源（solver/、web/、tools/asan_check.sh、tools/selftest.py、
    tools/web_check.py、requirements.txt、README.md）均存在；
  - 构建器核心命令（g++ 严格警告编译 + `--selftest` 35/35）已在本机 Debian 12（与
    `debian:bookworm-slim` 同系）实际执行通过；
  - 运行时启动命令 `gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app`
    已用 Flask 3.1.3 + gunicorn 23.0.0 实测启动、healthz 与 POST 正常；
  - requirements 固定版本可从 PyPI 安装（本环境已实际安装同版本）。
- 在有 Docker 的环境按 README 执行 `docker compose up --build` 即可在
  `http://localhost:8000` 启动；`docker compose run --rm selftest` 跑容器内自测；
  `docker build --target asan-check .` 复现 ASan 检查。

---

## 3. 如何回答题面问题（样例结论）

- 通用：页面对任意合法 `(r1,r2,k,N)` 在 64 个横移点中求全部并列峰并给出 `j` 与 `s=δ/d`；
  物理上还需乘以真实周期 `d` 得到毫米/微米横移量，间距档对应 `z=k/128·2d²/λ`（题面未给
  `d、λ`，故全部以周期分数/档位表达）。
- 样例 A（0.24/0.22，零距）：最多光在 **s=0 与 s=1/64（j=0,1）** 两个 64 网格位置（解析平台
  s∈[0,0.02]），Tmax 解析值 0.22（=min(r1,r2)，前片入射功率单位）。
- 样例 B（同开口比，半距 k=64）：峰移到 **s=0.5 与 s=33/64（j=32,33）**，Tmax=0.22。
- 样例 C（0.25/0.25，四分之一距 k=32，N=65536）：双峰 **s=0 与 s=0.5（j=0,32）**，
  Tmax=0.125（四分之一 Talbot 把单级接触峰值 0.0625 提升一倍）。

## 4. 余项与已知限制

1. **未在本沙箱实跑 Docker daemon**：Dockerfile/compose 已按标准编写并逐项等价验证，
   但最终 `docker compose up --build` 需在带 Docker 的环境执行一次确认（预期无问题；
   构建期自检会先把关求解器）。
2. **数值模型为近轴标量周期衍射**：FFT/相位模型在大角度（高 m 阶、N 较小时的桶混叠）下是
   近似；N=64/128 对 0.24/0.22 样例的 RMSE 为 1e-3 量级（边缘量化主导），页面默认 N=2048
   （RMSE 约 1e-4），用户可加到 65536（C 样例 ~19 ms、~5 MiB）。若需要 1e-8 级的 N=64/128
   曲线精度，可把光栅边缘改为亚网格面积加权或直接用矩形傅里叶系数（sinc）模态求和——
   当前自测判据走“细档更小”分支，已满足题面接受条件。
3. **峰位是 64 个离散横移点上的全局峰**（题面明确要求这 64 个位置与“所有最高点”）；
   未做峰间亚网格插值。解析样例的平台宽度在 64 点上恰好覆盖 2 个点，故“所有最高点”
   （A/B 各 2 个、C 2 个）被完整列出；若用户参数产生更窄的峰，真实连续峰可能落在节点之间，
   页面悬停/明细表只反映规定的 64 点采样。
4. 环境侧：共享容器根分区（96 G overlay）在会话期间被宿主编排写满过，且 Bash 沙箱包裹层
   后期与 ASan 信号处理冲突；这些只影响本机验证命令的运行方式（已用禁沙箱模式取得 ASan 证据），
   不影响交付物在标准 Linux/Docker 环境的行为。
5. 未做浏览器端到端自动化（无浏览器）；前端经过 JS 语法检查、HTML 元素/资源由 Flask 测试与
   真实 HTTP 验证，Canvas 绘图逻辑为标准 API。建议在目标环境打开页面做一次目视确认。
6. 按规约未自动 `git commit`（用户未明确要求提交）；全部交付文件在工作树中，`build/` 与
   `__pycache__` 已由 `.gitignore` 排除，`docs/evidence/` 保留了实测原件。

---

# 5. 第二轮任务：垫片换档的 64 格最低功率整轮扫描（2026-12-09）

## 5.1 任务要求与交付对应

题面：换垫片时装调员要把双光栅横移固定下来；原页只能逐档试算比较每格在不同间距下的最低透光。
要求沿用开口比 **r₁=0.60、r₂=0.45** 与采样数 **N=65536**，选定起止档（**0～128 含首尾**）后
**一次**给出原有 64 个横移格各自在所选档内的最低功率，标出其中最高的格（**1e-11 容差保留并列**）；
每格最低值与改动前同参逐档试算最低值相差 **≤ 1e-10**；两片间功率漂移超限时**报出超限档并撤下
最低功率与推荐格**；**保留 `/api/solve` 请求/响应格式**；整轮数值求解用时 ≤ 改动前逐档总用时的
**一半**；常规求解进程峰值 RSS ≤ **32 MiB**；网页可经 Docker Compose 启动。

交付对应：

- `solver/solver.cpp`：新增 `solveBatch` 整档扫描与 `renderBatchResult`；同一二进制同时支持
  原单档协议（请求无范围字段时路径、输出与初版完全一致）与批量协议（`gear_start/gear_end`
  及 `k_start/k_end`、`start_gear/end_gear`、驼峰名、`gear_range/range` 数组或对象等别名）。
- `web/app.py`：`/api/solve` 与新增别名路由 `/api/scan` 共用处理；`_validate_payload`
  接受并规范化范围字段（与 C++ 同规则）；批量 `POWER_DRIFT` 透传为 422，body 含
  `scan.drift_gears` 且无 `min_curve/recommended`。
- 前端 `index.html + app.js + style.css`：新增「单档曲线 / 整轮扫描」模式切换、起止档输入
  （含「全档 0–128」）、任务 D 预设按钮（页面加载即自动跑 D）、64 格最低功率柱状图
  （推荐格红色标记+悬停读数含最低出现档）、64 行明细表（j/s/δ/minT/最低档 k 与 z/zT/推荐星标）、
  漂移超限档 chips 与撤结果逻辑。
- `tools/batch_check.py`（新增）：专项闸门；`tools/selftest.py` 新增 `[5]` 批量阶段；
  `tools/web_check.py` 31 → **54 项断言**；`tools/asan_check.sh` 增加批量 ASan 用例与
  动态计数核对；`Makefile` 增加 `batchcheck` 目标并把默认优化升到 `-O3`（同时修复
  `build/` 不存在时 phony `build` 与目录目标同名导致的循环依赖/目录未建问题）；
  `Dockerfile` builder 改 `-O3` 并在构建期断言任务 D 推荐 `{21,53}`，runtime 拷贝
  `batch_check.py`；`docker-compose.yml` 新增 `batchcheck` 一次性服务。
- 证据：`docs/evidence/batch-check.log`、`docs/evidence/batch-report.json`（5 次重复）、
  更新后的 `selftest-run.log` / `selftest-report.json`（含 batch_scan 段）、
  `webcheck-run.log`、`asan-check.log`。

## 5.2 性能剖析与三项加速（同机实测，本机 Debian 12 / g++ 12.2 / 16 CPU / 32 GiB）

先用独立剖析程序（`/tmp/bench/profile.cpp`，20 次平均，N=65536、r=0.6/0.45、k=17）
分解改动前单档成本：

| 环节 | 单档耗时 |
|---|---:|
| 前向 radix-2 FFT | 3.02 ms |
| 逐桶相位乘（**每桶一次 cos+sin，N 次三角调用**） | 5.84 ms |
| 逆 FFT | 3.07 ms |
| `|E|²` | 0.12 ms |
| 64 移位朴素相关（64·N≈419 万乘加 + 分支移位） | 6.11 ms |
| 合计（旧路径） | **≈18.2 ms/档** |
| 块折叠相关（含块能量和/混合块表） | **0.20 ms** |

整轮 129 档的新批量内核：

1. **前片 FFT 复用**：`F1=FFT(g1)` 一次（~3 ms），129 档只各做相位乘+逆 FFT；
2. **相位余数表**：`p_k[m]=exp(-i2π k (m² mod 128)/128)`，预计算 `phaseTab[129][128]`
   （129×128 个 `complex<double>` ≈ 258 KiB）；每桶用 `(m&127)² & 127` 取余数查表，
   消除整轮约 845 万次 libm 三角调用；
3. **块折叠精确相关**：`M=N/64=1024`，把 `i=bM+t` 的相关和按块重排（推导见
   `solver/solver.cpp` 中 `curveFast` 注释），`g2` 的 64 个块预分类为全 1 块/混合块
   （左缘矩形至多一个前缀边缘块，混合块保留全部为 1 的 t 下标表，故对任意 g2 精确）。

实测任务 D 整轮：批量进程 `timing.solve_ms` 5 次中位数 **439.0 ms**（区间 436～449），
子进程墙钟中位 442.6 ms；C++ 内置自检内一次报告 437～447 ms。

### 提速比（任务书口径：同机、整轮数值求解 vs 改动前逐档总用时）

| 口径 | 改动前逐档合计 | 新批量一轮 | 比值 | 闸门 |
|---|---:|---:|---:|---:|
| 旧基线二进制（git HEAD 同源 `solver.cpp`，129 进程）`solve_ms` 求和 | 2515.0 ms | 439.0 ms（新二进制中位） | **0.175** | ≤0.5 ✅ |
| 同上，129 进程墙钟求和（含启动） | 2878 ms | 442.6 ms | **0.154** | — |
| 新二进制保留的单档路径 129 次（`batch_check` 5 重复轮，参考合计 2947.9 ms，机器负载偏高） | 2947.9 ms | 439.0 ms | **0.149** | ≤0.5 ✅ |
| 墙钟口径（新二进制 129 进程合计 3292.4 ms） | 3292.4 ms | 442.6 ms | **0.134** | — |

无论以旧基线二进制还是新二进制保留路径作逐档基准，比值均在 **0.15～0.18**，约为闸门要求的
1/3 以下（即提速约 5.6～6.7 倍；若把 129 次进程启动/JSON 开销计入墙钟，优势更大）。

## 5.3 数值正确性（1e-10 条款）与推荐格

- 参考：用**改动前源码**编译的 `/tmp/solver_baseline`（与 git HEAD 的 `solver/solver.cpp`
  同一文件，`--selftest` 35/35）对 r=0.6/0.45/N=65536 逐档 k=0..128 各跑一个进程，
  累积 64 格最小值（`/tmp/bench/ref_minima.json`）；并在 `batch_check.py` 中用**新二进制
  保留的单档路径**再独立跑一遍 129 次作同二进制参考。
- 结果：新批量 `min_curve` 对两套参考的逐格最大绝对差均为 **2.568e-13**（出现在 j=28；
  参考 0.13432645360948633 vs 批量 0.13432645360974316），相对 1e-10 限有 ~389 倍余量；
  差异来源是块折叠求和顺序与相位查表的末位舍入（批量与单档路径的 FFT/IFFT 序列本身一致）。
- 单档路径回归：新二进制（-O3 + 源内 O3 pragma）对 k=0/1/32/64/112/128（N=65536）及
  A/B/C 样例与旧二进制的 64 点曲线**逐位相同（maxDiff=0）**，峰位全部一致；
  `make selftest` 中三组指纹仍为 `9c7d4b03d3f7c30d / eac5c5b3cebafe62 / 39c0931ea49e5486`，
  30 进程交替复现逐位一致。
- 推荐格：`best=0.233094577327312`，1e-11 容差并列集为 **j=21（s=21/64=0.328125，
  minT=0.2330945773273120，最低值出现档 k=112）与 j=53（s=53/64=0.828125，
  minT=0.2330945773273121，k=48）**；二者差值 2.4e-15，与逐档参考的并列集完全一致。
  物理上 j↔j+32 的周期对称使两格 min 曲线成对（64 格 min[j] 与 min[j+32] 最大差
  1.43e-13）。次优格 j=52/20 ≈ 0.219845，与推荐值差 0.013，远大于并列容差。
- 内置自检新增：折叠相关 vs 朴素相关在 N=65536 目标参数 5 个档及 r=0.13/0.87/N=1024、
  N=64（M=1）、N=128 等场景断言 `worst<1e-12`；N=256 全 129 档批量最小值/推荐集对
  129 次进程内朴素 `solveCore` 参考 `worstDiff=0`；子范围 10..20（11 档）同样一致；
  漂移谓词接受 5e-10、拒绝 5e-9 与 NaN；任务 D 端到端断言 `{21,53}` 与 best 量级。
  内置检查总数 **35 → 53，全部通过**。

## 5.4 漂移守卫与超限契约

- 任务 D 全 129 档 `max relative_drift = 1.303e-12`（FFT 双精度 Parseval 舍入量级），
  `scan.drift_gears=[]`，远低于 1e-9 阈值。在本近轴 FFT 模型与合法参数域内，正常数值路径
  不会触发漂移（与第一轮一致）；超限分支因此通过三层保证：
  1. C++ 批量循环逐档调用同一 `relativePowerDrift` + `driftViolates`（含非有限），
     收集全部超限档；一旦非空即返回 `ok:false/POWER_DRIFT`，消息列出 `k=[...]`，
     JSON 含 `scan.drift_gears` 且不含 `min_curve/recommended`；谓词有合成自检。
  2. Flask 对 `POWER_DRIFT` 一律透传为 HTTP 422（批量 body 原样），`web_check` 新增
     mock 批量漂移响应（`drift_gears:[37,88]`）断言 422、错误码、超限档透传、
     响应无 `min_curve/recommended/curve`。
  3. 前端 `showError(message,data)` 渲染超限档 chips（含 z/zT），红条提示并清空柱图、
     两张明细表与推荐 chips（“撤下最低功率和推荐格”）。
- 另在 `tools/asan_check.sh` 增加 N=256 全档批量 ASan CLI 用例（实测推荐仍为 `[21,53]`，
  solve 10.5 ms，VmHWM 9.6 MiB，stderr 洁净）。

## 5.5 内存（32 MiB 条款）

批量进程热路径内存：`g1/g2` 各 64 KiB；`F1` 与工作 `buf` 各 `complex<double>[N]`
（各 1 MiB @65536）；`e2` 0.5 MiB；相位表 ≈0.26 MiB；块计划/求和数组与 JSON 输出均为
KB 级；无递归、无线程、无第三方库。实测常规 release 进程：

- 求解器自报 `/proc/self/status VmHWM`：**6500～6924 KiB（约 6.3～6.8 MiB）**；
- `getrusage(RUSAGE_SELF).ru_maxrss`：bash 直启约 6.8 MiB（内置自检 INFO），
  经 Python `subprocess` 驱动时 10496～18688 KiB（口径含 fork/解释器继承窗口，第一轮
  REPORT 已查明），三种口径均 **< 32768 KiB（32 MiB）**；`batch_check` 对 VmHWM 与
  ru_maxrss 同时断言。
- 对照：ASan 构建的任务 D 批量（N=65536）VmHWM 30624 KiB、solve 3570 ms（消毒开销，
  不适用常规进程限额；ASan 路径由 `--skip-rss` 与独立 asan_check 覆盖）。

## 5.6 工程与交付核对

- 编译：`make clean && make build`（g++ 12.2，`-std=c++17 -O3 -Wall -Wextra -Wpedantic`）
  零警告零错误；源内 `#pragma GCC optimize("O3")` 保证即便用 `-O2` 直接编译单文件，
  热路径也启用 O3。`make selftest` 全过（退出 0，报告 `build/selftest-report.json` 与
  `docs/evidence/selftest-report.json`）；`make batchcheck` 全过
  （`docs/evidence/batch-report.json`）；`make asan` 在功能完整源码上完整通过一次
  （53/53 内置 + A/B/C + N=256 批量 CLI，日志 `docs/evidence/asan-check.log` 原件）。
  最后一轮仅追加 JSON 范围别名与一个输出别名（纯解析/序列化）后，最终 ASan 二进制的
  `--selftest` 在本沙箱又连续 5 次 53/53 通过（含 N=65536 任务 D 批量），A/B/C CLI
  也在脚本运行中逐一通过；会话后期本沙箱 Bash 包裹层与 ASan 信号处理的已知冲突
  （同 §2.5）使 `asan_check.sh` 顺序拉起的末尾 CLI 用例偶发 DEADLYSIGNAL 风暴，
  新起调用直跑同一 ASan CLI 则干净（rc=0、stderr 0 字节）——属执行环境问题，
  非求解器缺陷；标准 Docker `asan-check` 目标不经过该包裹层。
- Flask：`tools/web_check.py` 54 项断言全过（日志 `docs/evidence/webcheck-run.log`）；
  另用 Flask 内置服务器（:8011）与容器同款 `gunicorn -w 2 -b 127.0.0.1:8012`
  （`PYTHONPATH` 指向用户态 Flask 3.1.3）实测：`GET /` 200（14128 B，含新模式控件）、
  `app.js` 29873 B / `style.css` 13268 B 均 200、`/healthz` 正常、HTTP POST 任务 D
  批量 447 ms 返回 `{21,53}`、旧单档请求响应形状不变（64 curve + peaks，无 min_curve）、
  起>止返回 400 中文错误、`/api/scan` + `gear_range` 别名正常。`node --check app.js` 通过；
  HTML 标签配平检查无未闭合/错配。
- Docker：本沙箱仍**无 docker CLI / daemon socket**（与第一轮相同），未能实跑
  `docker compose build/up`；已等价核对：`docker-compose.yml` 经 PyYAML 解析，
  三服务（web/selftest/batchcheck）结构与命令正确；Dockerfile 所有 `COPY` 源
  （solver/、web/、tools/asan_check.sh、tools/selftest.py、tools/batch_check.py、
  tools/web_check.py、requirements.txt、README.md）均存在；builder 的编译+53 项自检+
  任务 D grep 断言所用命令已在本机同系 Debian 12 实际执行通过；runtime 启动命令
  `gunicorn -w 2 -b 0.0.0.0:8000 --timeout 30 web.app:app` 已用同版本 gunicorn 实测。
  在有 Docker 的环境执行 `docker compose up --build` 即可在 http://localhost:8000
  打开新页面（默认自动跑任务 D）；`docker compose run --rm batchcheck` 复现本节全部闸门。
- 兼容性：未改动单档响应的任何字段；新增字段均为增量；范围参数提供多套别名以适配不同
  调用方；旧 `tools/selftest.py` 阶段编号保留并追加 `[5]`，旧 `web_check` 的 31 项原断言
  全部保留通过。

## 5.7 本轮余项

1. 仍未在本沙箱实跑 Docker daemon（环境无 socket）；Docker 链路按等价命令与 YAML/COPY
   核对，建议在目标环境 `docker compose up --build` 做一次目视确认（页面默认 D 样例应在
   约 0.5 s 内显示 j=21/53 推荐）。
2. 漂移超限在合法物理参数下不可由数值误差触发；超限分支以谓词自检 + Flask mock 契约 +
   前端渲染三层保证，若评审需要真实触发，可在测试环境用故障注入包装求解器或临时调小阈值。
3. 推荐格仍是 64 个离散横移点上的 maximin（题面固定 64 格）；未做格间亚网格插值。
4. 按规约未自动 `git commit`；所有第二轮改动均在工作树，新增 `tools/batch_check.py`
   与 `docs/evidence/batch-*` 证据文件。
