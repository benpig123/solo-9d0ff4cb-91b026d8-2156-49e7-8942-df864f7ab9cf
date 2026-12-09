/* 双光栅试算页前端：
 *   - single 模式：原 /api/solve 单档请求，Canvas 64 点曲线 + 全部峰位（行为不变）；
 *   - scan  模式：/api/solve 携带 gear_start/gear_end 整轮扫描，绘制 64 格
 *     跨档最低功率柱状图、推荐格（1e-11 并列容差）与 64 行明细表；
 *   任何 ok=false（含批量 POWER_DRIFT 与 drift_gears）都清空结果并撤下。 */
(function () {
  "use strict";

  const SHIFT_N = 64;
  const DRIFT_LIMIT = 1e-9;
  const TIE_TOL = 1e-11;

  const $ = (id) => document.getElementById(id);
  const els = {
    r1Range: $("r1_range"), r1Num: $("r1_num"),
    r2Range: $("r2_range"), r2Num: $("r2_num"),
    gearRange: $("gear_range"), gearNum: $("gear_num"),
    ztFrac: $("zt_frac"), samples: $("samples"),
    gearField: $("gear_field"), rangeField: $("range_field"),
    startNum: $("gear_start_num"), endNum: $("gear_end_num"),
    rangeCount: $("range_count"), rangeZ0: $("range_z0"), rangeZ1: $("range_z1"),
    rangeFullBtn: $("range_full_btn"),
    btn: $("solve_btn"),
    errorBanner: $("error_banner"), errorMsg: $("error_msg"),
    errorGears: $("error_gears"), errorNote: $("error_note"),
    answerText: $("answer_text"), peakChips: $("peak_chips"),
    tmax: $("stat_tmax"), npeaks: $("stat_npeaks"), ms: $("stat_ms"),
    wall: $("stat_wall"), drift: $("stat_drift"),
    labelTmax: $("label_tmax"), labelNpeaks: $("label_npeaks"),
    labelDrift: $("label_drift"), subTmax: $("sub_tmax"),
    subNpeaks: $("sub_npeaks"), subDrift: $("sub_drift"),
    canvas: $("curve_canvas"), chartEmpty: $("chart_empty"),
    chartTitle: $("chart_title"), chartLegend: $("chart_legend"),
    chartAxisNote: $("chart_axis_note"),
    peaksBody: $("peaks_body"), peaksCard: $("peaks_card"),
    scanBody: $("scan_body"), scanCard: $("scan_card"),
    diag: $("diag_json"), diagScan: $("diag_json_scan"),
  };
  const modeButtons = document.querySelectorAll(".mode-btn");
  const presetButtons = document.querySelectorAll(".btn-preset");

  let mode = "scan";           // "single" | "scan"
  let lastData = null;
  let hoverIdx = -1;
  let tip = null;

  /* ---------------- 格式化 ---------------- */
  function fmt(x, n = 6) { return Number(x).toFixed(n); }
  function fmtSci(x) { return Number(x).toExponential(2); }
  function clampInt(v, lo, hi) {
    if (!Number.isFinite(v)) v = lo;
    return Math.min(hi, Math.max(lo, v | 0));
  }

  /* ---------------- 参数控件同步 ---------------- */
  function bindPair(rangeEl, numEl, onInput) {
    rangeEl.addEventListener("input", () => { numEl.value = rangeEl.value; onInput && onInput(); });
    numEl.addEventListener("input", () => {
      let v = parseFloat(numEl.value);
      if (Number.isFinite(v)) {
        v = Math.min(parseFloat(numEl.max), Math.max(parseFloat(numEl.min), v));
        rangeEl.value = v;
      }
      onInput && onInput();
    });
  }
  bindPair(els.r1Range, els.r1Num);
  bindPair(els.r2Range, els.r2Num);
  bindPair(els.gearRange, els.gearNum, updateZt);
  els.gearNum.addEventListener("input", updateZt);
  function updateZt() {
    const k = clampInt(parseInt(els.gearNum.value, 10), 0, 128);
    els.gearRange.value = k;
    els.ztFrac.textContent = `${k} / 128 = ${(k / 128).toFixed(3)}`;
  }

  function updateRangeReadout() {
    const s = clampInt(parseInt(els.startNum.value, 10), 0, 128);
    const e = clampInt(parseInt(els.endNum.value, 10), 0, 128);
    els.rangeCount.textContent = String(Math.max(0, e - s + 1));
    els.rangeZ0.textContent = (s / 128).toFixed(3);
    els.rangeZ1.textContent = (e / 128).toFixed(3);
  }
  [els.startNum, els.endNum].forEach((inp) => {
    inp.addEventListener("input", updateRangeReadout);
    inp.addEventListener("change", () => {
      inp.value = String(clampInt(parseInt(inp.value, 10), 0, 128));
      updateRangeReadout();
    });
  });
  els.rangeFullBtn.addEventListener("click", () => {
    els.startNum.value = "0";
    els.endNum.value = "128";
    updateRangeReadout();
  });

  /* ---------------- 模式切换与界面文案 ---------------- */
  const CHROME = {
    single: {
      labelTmax: `最大透光率 T<sub>max</sub>`,
      subTmax: "单位：前片入射功率 P<sub>in,1</sub> = 1",
      labelNpeaks: "全部最高点",
      subNpeaks: "64 个横移点中的并列全局峰",
      labelDrift: "两片功率相对漂移",
      subDrift: "阈值 1×10⁻⁹；超限即报错撤曲线",
      chartTitle: "透光曲线 T(s)",
      chartLegend: `<span class="legend-line"></span> 64 点透光率
        <span class="legend-dot"></span> 全局最高点`,
      axisNote: "横轴：后片相对前片的横移分数 s = δ/d（0～1 为一个周期，s=0 为零偏、开口左缘对齐）；纵轴：双片透射功率 / 前片入射功率。",
      btnLabel: "开始求解",
      empty: "尚无曲线：填写参数后点击「开始求解」",
    },
    scan: {
      labelTmax: `推荐格最低功率 min T<sub>j</sub>`,
      subTmax: "64 格跨档最低值中的最高者（maximin）",
      labelNpeaks: "推荐格（并列）",
      subNpeaks: `按 ${TIE_TOL} 容差保留并列格`,
      labelDrift: "全档最大功率漂移",
      subDrift: "阈值 1×10⁻⁹；超限报出档位并撤结果",
      chartTitle: "64 格跨档最低功率",
      chartLegend: `<span class="legend-bar"></span> 每格所选档内最低功率
        <span class="legend-dot"></span> 推荐格（最高的最低功率）`,
      axisNote: "横轴：64 个横移格 s_j = j/64（j=0…63）；纵轴：每格在所选起止档内的最低双片透射功率 / 前片入射功率。红柱/红点为推荐格。",
      btnLabel: "开始整轮扫描",
      empty: "尚无扫描结果：选择起止档后点击「开始整轮扫描」",
    },
  };

  function applyModeChrome() {
    const c = CHROME[mode];
    els.labelTmax.innerHTML = c.labelTmax;
    els.subTmax.innerHTML = c.subTmax;
    els.labelNpeaks.textContent = c.labelNpeaks;
    els.subNpeaks.textContent = c.subNpeaks;
    els.labelDrift.textContent = c.labelDrift;
    els.subDrift.textContent = c.subDrift;
    els.chartTitle.textContent = c.chartTitle;
    els.chartLegend.innerHTML = c.chartLegend;
    els.chartAxisNote.textContent = c.axisNote;
    els.chartEmpty.textContent = c.empty;
    els.gearField.hidden = mode !== "single";
    els.rangeField.hidden = mode !== "scan";
    els.peaksCard.hidden = mode !== "single";
    els.scanCard.hidden = mode !== "scan";
    const label = els.btn.querySelector(".btn-label");
    if (!els.btn.disabled) label.textContent = c.btnLabel;
  }

  function setMode(next) {
    mode = next === "scan" ? "scan" : "single";
    modeButtons.forEach((b) => {
      const on = b.dataset.mode === mode;
      b.classList.toggle("active", on);
      b.setAttribute("aria-selected", on ? "true" : "false");
    });
    updateZt();
    updateRangeReadout();
    applyModeChrome();
  }
  modeButtons.forEach((b) => b.addEventListener("click", () => setMode(b.dataset.mode)));

  /* ---------------- 样例 / 任务预设 ---------------- */
  const PRESETS = {
    A: { mode: "single", r1: 0.24, r2: 0.22, gear: 0, samples: 128 },
    B: { mode: "single", r1: 0.24, r2: 0.22, gear: 64, samples: 128 },
    C: { mode: "single", r1: 0.25, r2: 0.25, gear: 32, samples: 65536 },
    D: { mode: "scan", r1: 0.60, r2: 0.45, samples: 65536, gs: 0, ge: 128 },
  };

  function applyPreset(name) {
    const p = PRESETS[name];
    if (!p) return;
    setMode(p.mode);
    els.r1Num.value = String(p.r1); els.r1Range.value = String(p.r1);
    els.r2Num.value = String(p.r2); els.r2Range.value = String(p.r2);
    els.samples.value = String(p.samples);
    if (p.mode === "single") {
      els.gearNum.value = String(p.gear); els.gearRange.value = String(p.gear);
      updateZt();
    } else {
      els.startNum.value = String(p.gs); els.endNum.value = String(p.ge);
      updateRangeReadout();
    }
    presetButtons.forEach((b) => b.classList.toggle("active", b.dataset.preset === name));
    solve();
  }
  presetButtons.forEach((btn) => btn.addEventListener("click", () => applyPreset(btn.dataset.preset)));

  /* ---------------- 校验与请求 ---------------- */
  function readParams() {
    const r1 = parseFloat(els.r1Num.value);
    const r2 = parseFloat(els.r2Num.value);
    const samples = parseInt(els.samples.value, 10);
    if (!Number.isFinite(r1) || r1 < 0.1 || r1 > 0.9) throw new Error("前片开口比 r1 必须在 0.1～0.9 之间");
    if (!Number.isFinite(r2) || r2 < 0.1 || r2 > 0.9) throw new Error("后片开口比 r2 必须在 0.1～0.9 之间");
    if (!Number.isInteger(samples) || samples < 64 || samples > 65536 || (samples & (samples - 1)) !== 0)
      throw new Error("采样数 N 必须是 64～65536 之间的 2 的幂");
    if (mode === "single") {
      const gear = parseInt(els.gearNum.value, 10);
      if (!Number.isInteger(gear) || gear < 0 || gear > 128) throw new Error("间距档 k 必须是 0～128 的整数");
      return { r1, r2, gear, samples };
    }
    const gs = parseInt(els.startNum.value, 10);
    const ge = parseInt(els.endNum.value, 10);
    if (!Number.isInteger(gs) || gs < 0 || gs > 128) throw new Error("扫描起始档必须是 0～128 的整数（含首尾）");
    if (!Number.isInteger(ge) || ge < 0 || ge > 128) throw new Error("扫描结束档必须是 0～128 的整数（含首尾）");
    if (gs > ge) throw new Error("扫描起始档不能大于结束档");
    return { r1, r2, samples, gear_start: gs, gear_end: ge };
  }

  function setLoading(on) {
    els.btn.disabled = on;
    els.btn.classList.toggle("loading", on);
    els.btn.querySelector(".btn-label").textContent =
      on ? "求解中…" : CHROME[mode].btnLabel;
  }

  function showError(message, data) {
    els.errorMsg.textContent = message;
    els.errorBanner.hidden = false;
    const gears = data && data.scan && Array.isArray(data.scan.drift_gears) ? data.scan.drift_gears : [];
    if (gears.length) {
      els.errorGears.innerHTML =
        `<span class="error-gears-label">超限档（${gears.length}）：</span>` +
        gears.map((k) => `<span class="drift-gear-chip">k=${k} <small>(z/z<sub>T</sub>=${(k / 128).toFixed(3)})</small></span>`).join("");
      els.errorNote.textContent = "按约定已报出超限档，并撤下 64 格最低功率与推荐格；请调整参数或检查求解器。";
    } else {
      els.errorGears.innerHTML = "";
      els.errorNote.textContent = mode === "scan"
        ? "按约定已撤下 64 格最低功率与推荐格结果。"
        : "按约定已撤下透光曲线与最高点结果。";
    }
    els.chartEmpty.textContent = mode === "scan"
      ? "扫描结果已撤下：求解未通过（功率漂移超限或求解错误）"
      : "曲线已撤下：求解未通过（功率漂移超限或求解错误）";
    els.chartEmpty.classList.remove("hidden");
    els.answerText.textContent = mode === "scan"
      ? "本次整轮扫描未返回可用最低功率，请按提示调整参数或检查求解器。"
      : "本次求解未返回可用曲线，请按提示调整参数或检查求解器。";
    els.peakChips.innerHTML = "";
    els.peaksBody.innerHTML = '<tr><td colspan="4" class="muted">结果已撤下</td></tr>';
    els.scanBody.innerHTML = '<tr><td colspan="6" class="muted">最低功率与推荐格已撤下</td></tr>';
    els.tmax.textContent = "—"; els.npeaks.textContent = "—";
    els.ms.textContent = "—"; els.wall.textContent = "进程墙钟 —";
    els.drift.textContent = "—"; els.drift.className = "stat-value";
    els.diag.textContent = "（无成功结果）";
    if (els.diagScan) els.diagScan.textContent = "（无成功结果）";
    lastData = null;
    clearCanvas();
  }

  function clearCanvas() {
    const canvas = els.canvas;
    const ctx = canvas.getContext("2d");
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 800, H = canvas.clientHeight || 420;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    if (tip) tip.style.display = "none";
  }

  async function solve() {
    let params;
    try { params = readParams(); } catch (e) { showError(e.message); return; }
    setLoading(true);
    try {
      const resp = await fetch("/api/solve", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(params),
      });
      let data = null;
      try { data = await resp.json(); } catch (_) { /* ignore */ }
      if (!resp.ok || !data || data.ok !== true) {
        const msg = (data && data.error && data.error.message) ||
          `服务返回错误（HTTP ${resp.status}）`;
        const code = data && data.error && data.error.code ? ` [${data.error.code}]` : "";
        showError(msg + code, data);
        return;
      }
      renderResult(data);
    } catch (err) {
      showError("无法连接 Flask 服务：" + err.message);
    } finally {
      setLoading(false);
    }
  }

  els.btn.addEventListener("click", solve);
  // 回车提交（数字框内）
  document.querySelectorAll("input[type=number]").forEach((inp) => {
    inp.addEventListener("keydown", (e) => { if (e.key === "Enter") solve(); });
  });

  /* ---------------- 结果分发与公共统计 ---------------- */
  function isScan(d) { return d && (d.mode === "gear_scan" || Array.isArray(d.min_curve)); }

  function renderResult(d) {
    lastData = d;
    hoverIdx = -1;
    if (tip) tip.style.display = "none";
    els.errorBanner.hidden = true;
    els.errorGears.innerHTML = "";
    els.chartEmpty.classList.add("hidden");
    els.diag.textContent = JSON.stringify(d, null, 2);
    if (els.diagScan) els.diagScan.textContent = JSON.stringify(d, null, 2);
    if (isScan(d)) renderScan(d); else renderSingle(d);
  }

  function renderTimingAndDrift(d, driftValue) {
    els.ms.textContent = fmt(d.timing.solve_ms, 2) + " ms";
    const wall = d.timing.wall_ms;
    const vmhwm = d.process && d.process.vm_hwm_kb;
    els.wall.textContent = `进程墙钟 ${wall !== undefined ? fmt(wall, 1) : "—"} ms` +
      (vmhwm > 0 ? ` · 求解器 VmHWM ${(vmhwm / 1024).toFixed(1)} MiB` : "");
    els.drift.textContent = fmtSci(driftValue) + (driftValue < DRIFT_LIMIT ? " ✓" : " ✗");
    els.drift.className = "stat-value " + (driftValue < DRIFT_LIMIT ? "drift-ok" : "drift-bad");
  }

  /* ---------------- 单档结果渲染（原行为） ---------------- */
  function renderSingle(d) {
    applyModeChrome();  // 确保卡片文案与 single 模式一致
    const peaks = d.peaks || [];
    const maxT = d.max_transmission;
    els.tmax.textContent = fmt(maxT, 6);
    els.npeaks.textContent = String(d.n_peaks || peaks.length);
    renderTimingAndDrift(d, d.power.relative_drift);

    const peakDesc = peaks.map((p) => `s=${fmt(p.shift_fraction, 6)}（j=${p.index}）`).join("、");
    els.answerText.innerHTML =
      `在一周期 64 个等距横移位置中，共找到 <span class="peak-word">${peaks.length}</span> 个全局最高点：` +
      `最大透光率 <span class="big">${fmt(maxT, 6)}</span>（以前片入射功率为单位）。` +
      (peaks.length ? ` 对应横移 <b>${peakDesc}</b>；即后片相对前片横移 <span class="big">${fmt(peaks[0].shift_fraction, 4)} d</span>` +
        (peaks.length > 1 ? ` 等 ${peaks.length} 个等价/并列位置` : "") + `。` : "");

    els.peakChips.innerHTML = peaks.map((p) =>
      `<span class="peak-chip"><span class="j">j=${p.index}</span>s=${fmt(p.shift_fraction, 6)}` +
      `<span class="muted">δ=${fmt(p.shift_fraction, 4)}d</span></span>`).join("");

    els.peaksBody.innerHTML = peaks.map((p) => `
      <tr class="peak-row">
        <td>${p.index}</td>
        <td>${p.index}/${SHIFT_N} = ${fmt(p.shift_fraction, 6)}</td>
        <td>${fmt(p.shift_fraction, 6)} d</td>
        <td>${fmt(p.transmission, 12)}</td>
      </tr>`).join("");

    drawChart();
  }

  /* ---------------- 整轮扫描结果渲染 ---------------- */
  function renderScan(d) {
    applyModeChrome();
    const mins = d.min_curve || [];
    const rec = d.recommended || [];
    const best = d.best_min_transmission;
    const gs = d.params ? d.params.gear_start : (d.scan && d.scan.gear_start);
    const ge = d.params ? d.params.gear_end : (d.scan && d.scan.gear_end);
    const ng = d.params ? d.params.gears_scanned : (d.scan && d.scan.n_gears);
    const maxDrift = (d.scan && typeof d.scan.max_relative_drift === "number")
      ? d.scan.max_relative_drift : d.power.relative_drift;

    els.tmax.textContent = fmt(best, 9);
    els.npeaks.textContent = String(d.n_recommended || rec.length);
    renderTimingAndDrift(d, maxDrift);

    const recDesc = rec.map((p) =>
      `j=${p.index}（s=${fmt(p.shift_fraction, 6)}，δ=${fmt(p.shift_fraction, 4)}d，最低值出现档 k=${p.min_gear}）`
    ).join("、");
    els.answerText.innerHTML =
      `已扫完档 <b>${gs}～${ge}</b>（共 <b>${ng}</b> 档，含首尾）：对原有 64 个横移格逐格取跨档最低功率，` +
      `其中<b>最高的最低功率</b>（maximin，换垫片/间距漂移时仍能保证的透光）为 ` +
      `<span class="big">${fmt(best, 9)}</span>，对应推荐格 <span class="peak-word">${rec.length}</span> 个` +
      `（按 ${TIE_TOL} 容差保留并列）：<b>${recDesc}</b>。` +
      (rec.length ? ` 装调时可把双光栅横移固定在 <span class="big">${fmt(rec[0].shift_fraction, 4)} d</span>` +
        (rec.length > 1 ? ` 或其并列格 ${rec.slice(1).map((p) => `j=${p.index}`).join("、")}` : "") + `。` : "");

    els.peakChips.innerHTML = rec.map((p) =>
      `<span class="peak-chip"><span class="j">推荐 j=${p.index}</span>s=${fmt(p.shift_fraction, 6)}` +
      `<span class="muted">minT=${fmt(p.min_transmission, 9)} · k_min=${p.min_gear}</span></span>`).join("");

    const recSet = new Set(rec.map((p) => p.index));
    els.scanBody.innerHTML = mins.map((v, j) => {
      const isRec = recSet.has(j);
      const kg = Array.isArray(d.min_gears) ? d.min_gears[j] : null;
      return `
      <tr class="${isRec ? "rec-row" : ""}">
        <td>${j}</td>
        <td>${j}/${SHIFT_N} = ${fmt(j / SHIFT_N, 6)}</td>
        <td>${fmt(j / SHIFT_N, 6)} d</td>
        <td>${fmt(v, 12)}</td>
        <td>${kg === null || kg === undefined ? "—" : `${kg} <span class="muted">(z/z<sub>T</sub>=${fmt(kg / 128, 3)})</span>`}</td>
        <td>${isRec ? '<span class="rec-star">★ 推荐</span>' : ""}</td>
      </tr>`;
    }).join("");

    drawChart();
  }

  /* ---------------- Canvas 公共几何/刻度 ---------------- */
  function niceTicks(maxV, count) {
    if (!(maxV > 0)) return { max: 1, step: 0.2, ticks: [0, 0.2, 0.4, 0.6, 0.8, 1] };
    const raw = maxV / count;
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const norm = raw / mag;
    let step;
    if (norm <= 1) step = 1 * mag;
    else if (norm <= 2) step = 2 * mag;
    else if (norm <= 5) step = 5 * mag;
    else step = 10 * mag;
    const max = Math.ceil(maxV / step) * step;
    const ticks = [];
    for (let v = 0; v <= max + step * 0.5; v += step) ticks.push(Number(v.toFixed(12)));
    return { max, step, ticks };
  }

  function chartGeom() {
    const canvas = els.canvas;
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 800;
    const H = canvas.clientHeight || 420;
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const M = { l: 66, r: 22, t: 26, b: 52 };
    return { ctx, W, H, M, pw: W - M.l - M.r, ph: H - M.t - M.b };
  }

  function drawYGrid(ctx, M, pw, ph, W, H, yInfo, yTitle) {
    ctx.font = "12px " + getComputedStyle(document.body).fontFamily;
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    yInfo.ticks.forEach((v) => {
      const y = M.t + ph - (v / yInfo.max) * ph;
      ctx.strokeStyle = v === 0 ? "#c6cfdf" : "#edf1f8";
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(M.l, y); ctx.lineTo(W - M.r, y); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(v >= 0.01 ? v.toFixed(3).replace(/0+$/, "").replace(/\.$/, "") : v.toExponential(0),
        M.l - 8, y);
    });
    // x 刻度（每 1/8）
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (let k = 0; k <= 8; k++) {
      const s = k / 8;
      const x = M.l + s * pw;
      ctx.strokeStyle = "#edf1f8";
      ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
      ctx.fillStyle = "#7a8499";
      ctx.fillText(k === 0 ? "0" : (k === 8 ? "1" : s.toFixed(3).replace(/0+$/, "").replace(/\.$/, "")),
        x, M.t + ph + 9);
    }
    // 坐标轴
    ctx.strokeStyle = "#9aa5ba"; ctx.lineWidth = 1.4;
    ctx.beginPath(); ctx.moveTo(M.l, M.t); ctx.lineTo(M.l, M.t + ph); ctx.lineTo(W - M.r, M.t + ph); ctx.stroke();
    // 轴标题
    ctx.fillStyle = "#4a5568"; ctx.font = "13px sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText("横移分数 s = δ/d（一个周期内）", M.l + pw / 2, H - 8);
    ctx.save();
    ctx.translate(16, M.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = "middle";
    ctx.fillText(yTitle, 0, 0);
    ctx.restore();
  }

  function roundRect(ctx, x, y, w, h, r) {
    ctx.beginPath();
    ctx.moveTo(x + r, y);
    ctx.arcTo(x + w, y, x + w, y + h, r);
    ctx.arcTo(x + w, y + h, x, y + h, r);
    ctx.arcTo(x, y + h, x, y, r);
    ctx.arcTo(x, y, x + w, y, r);
    ctx.closePath();
  }

  function drawChart() {
    if (!lastData) { clearCanvas(); return; }
    if (isScan(lastData)) drawScanChart(lastData); else drawSingleChart(lastData);
  }

  /* ---------------- 单档 Canvas 曲线（原绘制） ---------------- */
  function drawSingleChart(d) {
    const { ctx, W, H, M, pw, ph } = chartGeom();
    ctx.clearRect(0, 0, W, H);
    const curve = d.curve;
    const peaks = d.peaks || [];
    const yInfo = niceTicks(d.max_transmission * 1.08 || 0.01, 5);
    const X = (s) => M.l + s * pw;
    const Y = (v) => M.t + ph - (v / yInfo.max) * ph;
    drawYGrid(ctx, M, pw, ph, W, H, yInfo, "透光率 T(s) / P_in,1");

    // 曲线下面积
    const grad = ctx.createLinearGradient(0, M.t, 0, M.t + ph);
    grad.addColorStop(0, "rgba(47,95,224,0.22)");
    grad.addColorStop(1, "rgba(47,95,224,0.01)");
    ctx.beginPath();
    ctx.moveTo(X(0), Y(0));
    curve.forEach((v, j) => ctx.lineTo(X(j / SHIFT_N), Y(v)));
    ctx.lineTo(X((SHIFT_N - 1) / SHIFT_N), Y(0));
    ctx.closePath();
    ctx.fillStyle = grad; ctx.fill();

    // 曲线
    ctx.beginPath();
    curve.forEach((v, j) => {
      const x = X(j / SHIFT_N), y = Y(v);
      if (j === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    });
    ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 2.4; ctx.lineJoin = "round"; ctx.stroke();

    // 普通采样点
    curve.forEach((v, j) => {
      const x = X(j / SHIFT_N), y = Y(v);
      ctx.beginPath(); ctx.arc(x, y, 2.4, 0, Math.PI * 2);
      ctx.fillStyle = "#fff"; ctx.fill();
      ctx.strokeStyle = "#2f5fe0"; ctx.lineWidth = 1.4; ctx.stroke();
    });

    drawHoverMarker(ctx, X, Y, curve[hoverIdx], hoverIdx >= 0, pw, M);

    // 最高点：红色大圆点 + 两级防重叠标签
    const labeled = [];
    peaks.forEach((p) => {
      const x = X(p.shift_fraction), y = Y(p.transmission);
      ctx.beginPath(); ctx.arc(x, y, 6, 0, Math.PI * 2);
      ctx.fillStyle = "#e23d57"; ctx.fill();
      ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
      let level = 0;
      while (labeled.some((q) => q.level === level && Math.abs(q.x - x) < 40)) level++;
      labeled.push({ x, level });
      const ly = y - 12 - level * 17;
      ctx.font = "bold 11.5px " + getComputedStyle(document.body).fontFamily;
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      const text = `峰 j=${p.index}`;
      const tw = ctx.measureText(text).width;
      ctx.fillStyle = "rgba(226,61,87,0.92)";
      roundRect(ctx, x - tw / 2 - 6, ly - 15, tw + 12, 18, 6); ctx.fill();
      ctx.fillStyle = "#fff";
      ctx.fillText(text, x, ly - 1);
    });

    els.canvas._geom = { X, Y, M, pw, ph, yInfo, kind: "single" };
  }

  /* ---------------- 扫描 Canvas：64 格最低功率柱图 ---------------- */
  function drawScanChart(d) {
    const { ctx, W, H, M, pw, ph } = chartGeom();
    ctx.clearRect(0, 0, W, H);
    const mins = d.min_curve;
    const rec = d.recommended || [];
    const recSet = new Set(rec.map((p) => p.index));
    const yInfo = niceTicks((d.best_min_transmission || 0.01) * 1.12, 5);
    const X = (s) => M.l + s * pw;
    const Y = (v) => M.t + ph - (v / yInfo.max) * ph;
    drawYGrid(ctx, M, pw, ph, W, H, yInfo, "跨档最低功率 min T_j / P_in,1");

    const cellW = pw / SHIFT_N;
    const barW = Math.max(2, cellW * 0.62);
    // 柱
    mins.forEach((v, j) => {
      const cx = X(j / SHIFT_N);
      const x = cx - barW / 2;
      const y = Y(v);
      const y0 = Y(0);
      ctx.fillStyle = recSet.has(j) ? "rgba(226,61,87,0.85)" : "rgba(47,95,224,0.55)";
      ctx.fillRect(x, y, barW, y0 - y);
    });
    // 柱顶连线
    ctx.beginPath();
    mins.forEach((v, j) => {
      const x = X(j / SHIFT_N), y = Y(v);
      if (j === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    });
    ctx.strokeStyle = "rgba(31,71,184,0.55)"; ctx.lineWidth = 1.2; ctx.stroke();

    drawHoverMarker(ctx, X, Y, mins[hoverIdx], hoverIdx >= 0, pw, M);

    // 推荐格：红色大圆点 + 标签避让
    const labeled = [];
    rec.forEach((p) => {
      const x = X(p.shift_fraction), y = Y(p.min_transmission);
      ctx.beginPath(); ctx.arc(x, y, 6.5, 0, Math.PI * 2);
      ctx.fillStyle = "#e23d57"; ctx.fill();
      ctx.lineWidth = 2.5; ctx.strokeStyle = "#fff"; ctx.stroke();
      let level = 0;
      while (labeled.some((q) => q.level === level && Math.abs(q.x - x) < 46)) level++;
      labeled.push({ x, level });
      const ly = y - 12 - level * 17;
      ctx.font = "bold 11.5px " + getComputedStyle(document.body).fontFamily;
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      const text = `推荐 j=${p.index}`;
      const tw = ctx.measureText(text).width;
      ctx.fillStyle = "rgba(226,61,87,0.92)";
      roundRect(ctx, x - tw / 2 - 6, ly - 15, tw + 12, 18, 6); ctx.fill();
      ctx.fillStyle = "#fff";
      ctx.fillText(text, x, ly - 1);
    });

    els.canvas._geom = { X, Y, M, pw, ph, yInfo, kind: "scan" };
  }

  function drawHoverMarker(ctx, X, Y, value, active, pw, M) {
    if (!active || value === undefined || !Number.isFinite(value)) return;
    const j = hoverIdx;
    const x = X(j / SHIFT_N), y = Y(value);
    ctx.setLineDash([4, 4]); ctx.strokeStyle = "rgba(23,32,51,0.35)"; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(x, M.t); ctx.lineTo(x, M.t + ph); ctx.stroke();
    ctx.setLineDash([]);
    ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2);
    ctx.fillStyle = "#172033"; ctx.fill();
    ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
  }

  /* ---------------- 悬停提示 ---------------- */
  function ensureTip() {
    if (tip) return tip;
    tip = document.createElement("div");
    tip.style.cssText = "position:absolute;pointer-events:none;background:#0f1730;color:#e8efff;" +
      "padding:7px 10px;border-radius:8px;font-size:12px;font-family:var(--mono);" +
      "display:none;z-index:5;box-shadow:0 6px 18px rgba(0,0,0,.25);white-space:nowrap;";
    els.canvas.parentElement.appendChild(tip);
    return tip;
  }

  function hoverValueAndHtml(j) {
    const d = lastData;
    if (isScan(d)) {
      const v = d.min_curve[j];
      const kg = Array.isArray(d.min_gears) ? d.min_gears[j] : null;
      const isRec = (d.recommended || []).some((p) => p.index === j);
      return {
        value: v,
        html: `j=${j}　s=${(j / SHIFT_N).toFixed(6)}<br>minT=${v.toFixed(12)}` +
          (kg !== null && kg !== undefined ? `　最低档 k=${kg}（${(kg / 128).toFixed(3)} z<sub>T</sub>）` : "") +
          (isRec ? `　<span style='color:#ff8fa0'>★ 推荐格</span>` : ""),
      };
    }
    const v = d.curve[j];
    const isPeak = (d.peaks || []).some((pk) => pk.index === j);
    return {
      value: v,
      html: `j=${j}　s=${(j / SHIFT_N).toFixed(6)}<br>T=${v.toFixed(12)}` +
        (isPeak ? `　<span style='color:#ff8fa0'>★ 最高点</span>` : ""),
    };
  }

  els.canvas.addEventListener("mousemove", (e) => {
    if (!lastData || !els.canvas._geom) return;
    const rect = els.canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const g = els.canvas._geom;
    const j = Math.round(((mx - g.M.l) / g.pw) * (SHIFT_N - 1));
    if (j < 0 || j >= SHIFT_N) { hoverIdx = -1; tip.style.display = "none"; drawChart(); return; }
    if (j !== hoverIdx) { hoverIdx = j; drawChart(); }
    const info = hoverValueAndHtml(j);
    const t = ensureTip();
    t.innerHTML = info.html;
    t.style.display = "block";
    const x = g.X(j / SHIFT_N);
    let left = x + 14;
    if (left + 230 > rect.width) left = x - 236;
    t.style.left = left + "px";
    t.style.top = Math.max(8, g.Y(info.value) - 46) + "px";
  });
  els.canvas.addEventListener("mouseleave", () => {
    hoverIdx = -1;
    if (tip) tip.style.display = "none";
    drawChart();
  });

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { if (lastData) drawChart(); else clearCanvas(); }, 120);
  });

  /* ---------------- 启动：默认进入整轮扫描并直接跑任务 D ---------------- */
  updateZt();
  updateRangeReadout();
  setMode("scan");
  applyPreset("D");
})();
