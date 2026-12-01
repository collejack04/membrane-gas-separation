// Membrane gas separation — browser solver, mirrors src/membrane.py exactly.
// Complete-mixing (Weller-Steiner) model, binary CO2 (A, fast) / N2 (B, slow).
const GPU_TO_SI = 3.35e-10;
const BAR_TO_PA = 1e5;

function residual(y, x, alpha, r) {
  const num = x - r * y;
  const den = (1 - x) - r * (1 - y);
  if (den <= 1e-12 || num <= 0) return num <= 0 ? Infinity : -Infinity;
  return y / (1 - y) - alpha * num / den;
}

function solveStage(xF, alpha, r, theta) {
  const yHi = Math.min(0.999999, xF / theta * 0.999999);
  const yLo = xF * 1.000001 + 1e-9;
  const f = (y) => {
    const x = (xF - theta * y) / (1 - theta);
    if (x <= 1e-12 || x >= 1 - 1e-12) return y > yLo ? Infinity : -Infinity;
    return residual(y, x, alpha, r);
  };
  // Scan for a sign change, then bisect.
  let prevY = yLo, prevF = f(prevY), bracket = null;
  for (let i = 1; i <= 200; i++) {
    const yy = yLo + (yHi - yLo) * i / 200;
    const ff = f(yy);
    if (ff === 0) { bracket = [yy, yy]; break; }
    if ((prevF < 0 && ff > 0) || (prevF > 0 && ff < 0)) { bracket = [prevY, yy]; break; }
    prevY = yy; prevF = ff;
  }
  if (!bracket) {
    const y = yHi, x = Math.max(0, (xF - theta * y) / (1 - theta));
    return [y, x];
  }
  let [lo, hi] = bracket, flo = f(lo);
  for (let k = 0; k < 100; k++) {
    const mid = 0.5 * (lo + hi), fm = f(mid);
    if (fm === 0 || hi - lo < 1e-10) { lo = hi = mid; break; }
    if ((flo < 0 && fm > 0) || (flo > 0 && fm < 0)) hi = mid;
    else { lo = mid; flo = fm; }
  }
  const y = 0.5 * (lo + hi);
  const x = Math.max(0, Math.min(1, (xF - theta * y) / (1 - theta)));
  return [y, x];
}

function evaluate(p) {
  const r = p.pP / p.pF;
  const [y, x] = solveStage(p.xF, p.alpha, r, p.theta);
  const permeanceGPU = p.permBarrer / p.thickUm;
  const qA = permeanceGPU * GPU_TO_SI;
  const qB = qA / p.alpha;
  const jA = qA * (p.pF * BAR_TO_PA * x - p.pP * BAR_TO_PA * y);
  const jB = qB * (p.pF * BAR_TO_PA * (1 - x) - p.pP * BAR_TO_PA * (1 - y));
  const jTot = jA + jB;
  const permFlow = p.theta * p.feedFlow;
  return {
    y, x, r, permeanceGPU, jA, jB, jTot,
    recovery: p.theta * y / p.xF,
    area: jTot > 0 ? permFlow / jTot : Infinity,
    permFlow, retFlow: p.feedFlow - permFlow
  };
}

// Two stages in series, same complete-mixing model per stage.
// Stage 1 permeate (recompressed to the feed pressure) feeds stage 2.
// With recycle on, the stage-2 retentate is sent back and mixed with the
// fresh feed, so the stage-1 feed depends on the recycle, which depends
// on the feed — solved by fixed-point iteration on the stage-2 retentate.
// Same defaults as the One stage tab; mirrors evaluate_two_stage() in
// src/membrane.py exactly. Verified numbers at those defaults:
//   no recycle: final purity 39.1%, overall recovery 65.2%, area 1205 m2
//   recycle:    final purity 34.9%, overall recovery 77.5%, area 1675 m2
function evaluateTwoStage(theta1, theta2, recycle) {
  const base = { xF: 0.15, alpha: 30, permBarrer: 100, thickUm: 0.1, pF: 5, pP: 1, feedFlow: 10 };
  let r2Flow = 0, x2 = 0, s1, s2;
  for (let k = 0; k < 500; k++) {
    const fMix = base.feedFlow + (recycle ? r2Flow : 0);
    const xfMix = (base.feedFlow * base.xF + (recycle ? r2Flow * x2 : 0)) / fMix;
    s1 = evaluate({ ...base, xF: xfMix, feedFlow: fMix, theta: theta1 });
    s2 = evaluate({ ...base, xF: s1.y, feedFlow: s1.permFlow, theta: theta2 });
    if (!recycle) break;
    const newR2 = s2.retFlow;
    if (Math.abs(newR2 - r2Flow) < 1e-10) { r2Flow = newR2; x2 = s2.x; break; }
    r2Flow = newR2; x2 = s2.x;
  }
  const fMix = base.feedFlow + (recycle ? r2Flow : 0);
  const xfMix = (base.feedFlow * base.xF + (recycle ? r2Flow * x2 : 0)) / fMix;
  s1 = evaluate({ ...base, xF: xfMix, feedFlow: fMix, theta: theta1 });
  s2 = evaluate({ ...base, xF: s1.y, feedFlow: s1.permFlow, theta: theta2 });
  // r2Flow/x2 always describe the stage-2 retentate stream — with
  // recycle off it is the stream being thrown away, not zero.
  r2Flow = s2.retFlow; x2 = s2.x;
  const co2In = base.feedFlow * base.xF;
  const co2Out = s2.permFlow * s2.y;
  return {
    y1: s1.y, y2: s2.y, x2: s2.x, r2Flow,
    x1: s1.x, r1Flow: s1.retFlow,
    overallRec: co2Out / co2In,
    area1: s1.area, area2: s2.area, areaTot: s1.area + s2.area,
    fMix, xfMix, p1Flow: s1.permFlow, p2Flow: s2.permFlow
  };
}

// Live chart for the Two-stage tab: final purity and overall recovery
// vs stage-2 stage cut, with recycle on (solid) and off (dashed), at the
// current stage-1 stage cut. Same solver as evaluateTwoStage.
function drawChart3(t1, rec) {
  const c = $("chart3"); if (!c) return;
  const ctx = c.getContext("2d");
  const W = c.width, H = c.height, pad = 46;
  ctx.clearRect(0, 0, W, H);
  const X = (th) => pad + th * (W - pad - 16);
  const Y = (v) => H - pad - v * (H - pad - 16);
  ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(pad, 14); ctx.lineTo(pad, H - pad); ctx.lineTo(W - 16, H - pad); ctx.stroke();
  ctx.fillStyle = "#64748b"; ctx.font = "12px system-ui";
  for (let t = 0; t <= 1.0001; t += 0.25) {
    ctx.fillText((t * 100).toFixed(0) + "%", X(t) - 10, H - pad + 18);
    ctx.fillText((t * 100).toFixed(0) + "%", 10, Y(t) + 4);
  }
  ctx.fillStyle = "#0f172a"; ctx.font = "bold 12px system-ui";
  ctx.fillText("Stage-2 stage cut θ₂ →", W / 2 - 60, H - 8);
  const sweep = (on) => {
    const out = [], n = 25;
    for (let i = 0; i < n; i++) {
      const th2 = 0.05 + (0.90 - 0.05) * i / (n - 1);
      const r = evaluateTwoStage(t1, th2, on);
      out.push({ th2, y: r.y2, rec: r.overallRec });
    }
    return out;
  };
  const line = (pts, key, color, dashed) => {
    ctx.strokeStyle = color; ctx.lineWidth = 3; ctx.setLineDash(dashed ? [6, 4] : []);
    ctx.beginPath();
    pts.forEach((pt, i) => { const px = X(pt.th2), py = Y(pt[key]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
    ctx.stroke(); ctx.setLineDash([]);
  };
  const on = sweep(true), off = sweep(false);
  line(off, "y", "#2563eb", true);
  line(off, "rec", "#16a34a", true);
  line(on, "y", "#2563eb", false);
  line(on, "rec", "#16a34a", false);
  const t2 = +$("tsTheta2").value / 100;
  const cur = evaluateTwoStage(t1, t2, rec);
  ctx.fillStyle = "#ea580c"; ctx.beginPath(); ctx.arc(X(t2), Y(cur.y2), 5, 0, Math.PI * 2); ctx.fill();
  ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
  ctx.font = "bold 12px system-ui";
  ctx.fillStyle = "#2563eb"; ctx.fillText("— Purity (recycle on)", pad + 8, 28);
  ctx.fillStyle = "#16a34a"; ctx.fillText("— Recovery (recycle on)", pad + 190, 28);
  ctx.fillStyle = "#64748b"; ctx.fillText("- - Recycle off", pad + 390, 28);
}

function updateTwoStage() {
  const t1 = +$("tsTheta1").value / 100, t2 = +$("tsTheta2").value / 100;
  const rec = $("tsRecycle").checked;
  $("tsTheta1Val").textContent = fmtPct(t1);
  $("tsTheta2Val").textContent = fmtPct(t2);
  const res = evaluateTwoStage(t1, t2, rec);
  $("tsY1").textContent = fmtPct(res.y1);
  $("tsY2").textContent = fmtPct(res.y2);
  $("tsRec").textContent = fmtPct(res.overallRec);
  $("tsArea").textContent = res.areaTot.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²";
  $("tsArea1").textContent = res.area1.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²";
  $("tsArea2").textContent = res.area2.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²";
  // SVG flow diagram — live numbers
  const setT = (id, v) => { const el = $(id); if (el) el.textContent = v; };
  setT("svgMix", res.fMix.toFixed(1) + " mol/s · " + fmtPct(res.xfMix) + " CO₂");
  setT("svgS1", res.area1.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²");
  setT("svgTh1", "θ₁ = " + fmtPct(t1));
  setT("svgP1", res.p1Flow.toFixed(1) + " mol/s · " + fmtPct(res.y1) + " CO₂");
  setT("svgS2", res.area2.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²");
  setT("svgTh2", "θ₂ = " + fmtPct(t2));
  setT("svgProd", res.p2Flow.toFixed(1) + " mol/s · " + fmtPct(res.y2) + " CO₂");
  setT("svgR1", res.r1Flow.toFixed(1) + " mol/s · " + fmtPct(res.x1) + " CO₂");
  setT("svgRecLabel", rec
    ? "Recycle: " + res.r2Flow.toFixed(1) + " mol/s · " + fmtPct(res.x2) + " CO₂ → back to stage 1"
    : "Recycle off: " + res.r2Flow.toFixed(1) + " mol/s · " + fmtPct(res.x2) + " CO₂ is thrown away");
  const rp = $("svgRecPath"); if (rp) rp.setAttribute("opacity", rec ? "1" : "0.3");
  drawChart3(t1, rec);
  $("tsExplain").textContent = rec
    ? `With recycle on, the stage-2 retentate (${res.r2Flow.toFixed(1)} mol/s at ${fmtPct(res.x2)} CO₂) goes back to the feed instead of being thrown away, so overall recovery rises to ${fmtPct(res.overallRec)} (from ${fmtPct(evaluateTwoStage(t1, t2, false).overallRec)} without it). It costs you a little purity — the recycled stream is leaner than fresh feed, so the mixed feed is only ${fmtPct(res.xfMix)} CO₂ and the final purity is ${fmtPct(res.y2)} instead of ${fmtPct(evaluateTwoStage(t1, t2, false).y2)} — and more area, ${res.areaTot.toLocaleString(undefined, { maximumFractionDigits: 0 })} m². Try dropping the stage-2 stage cut: at θ₂ = 20% the final purity climbs past 60%.`
    : `Without recycle, the stage-2 retentate (${res.r2Flow.toFixed(1)} mol/s at ${fmtPct(res.x2)} CO₂) is thrown away, so overall recovery falls to ${fmtPct(res.overallRec)} even though the final purity is ${fmtPct(res.y2)}. Tick the recycle box and that stream goes back to the feed — recovery climbs, at the cost of a little purity and more area.`;
}

function tradeoff(p, n = 60) {
  const r = p.pP / p.pF, out = [];
  for (let i = 0; i < n; i++) {
    const theta = 0.02 + (0.95 - 0.02) * i / (n - 1);
    const [y, x] = solveStage(p.xF, p.alpha, r, theta);
    out.push({ theta, y, x, recovery: theta * y / p.xF });
  }
  return out;
}

const $ = (id) => document.getElementById(id);
const inputs = ["xF", "alpha", "permBarrer", "thickUm", "pF", "pP", "theta", "feedFlow"];

function readParams() {
  return {
    xF: +$("xF").value / 100,
    alpha: +$("alpha").value,
    permBarrer: +$("permBarrer").value,
    thickUm: +$("thickUm").value,
    pF: +$("pF").value,
    pP: +$("pP").value,
    theta: +$("theta").value / 100,
    feedFlow: +$("feedFlow").value
  };
}

// Real-world presets — all CO2 as the fast gas, so labels stay correct.
// Values verified with src/membrane.py:
// Flue gas: 24.3% purity, 81.0% recovery, 857 m2
// Natural gas: 14.3% purity, 89.2% recovery, 92 m2
// Biogas: 66.9% purity, 83.6% recovery, 261 m2
const PRESETS = {
  flue: { label: "Flue gas — carbon capture", xF: 15, alpha: 30, permBarrer: 100, thickUm: 0.1, pF: 5, pP: 1.0, theta: 50, feedFlow: 10,
    story: "Power-plant flue gas: only 15% CO2, the rest mostly N2. The job is to catch CO2 before it goes up the stack, without boiling a solvent. Low feed CO2 is why one stage only gets to 24.3% purity here." },
  gas: { label: "Natural gas — sweetening", xF: 8, alpha: 20, permBarrer: 200, thickUm: 0.1, pF: 15, pP: 1.0, theta: 50, feedFlow: 10,
    story: "Pipeline gas: only 8% CO2, but at 15 bar, so the push is huge. Even with lower selectivity (α = 20) the high pressure drives recovery to 89.2% — and the area is tiny, 92 m², because flux is so high." },
  biogas: { label: "Biogas — upgrading", xF: 40, alpha: 35, permBarrer: 100, thickUm: 0.1, pF: 8, pP: 1.0, theta: 50, feedFlow: 10,
    story: "Farm biogas: 40% CO2, 60% methane. A rich feed is much easier to purify — same membrane, same stage cut, but purity jumps to 66.9%. The goal here is pipeline-grade methane, so the retentate is the product." },
};
function applyPreset(name) {
  const pr = PRESETS[name]; if (!pr) return;
  $("xF").value = pr.xF; $("alpha").value = pr.alpha; $("permBarrer").value = pr.permBarrer;
  $("thickUm").value = pr.thickUm; $("pF").value = pr.pF; $("pP").value = pr.pP;
  $("theta").value = pr.theta; $("feedFlow").value = pr.feedFlow;
  document.querySelectorAll(".preset").forEach(b => b.classList.toggle("active", b.dataset.preset === name));
  const s = $("presetStory"); if (s) s.textContent = pr.story;
  update();
}

function fmtPct(v) { return (v * 100).toFixed(1) + "%"; }

function drawChart(curve, current) {
  const c = $("chart"), ctx = c.getContext("2d");
  const W = c.width, H = c.height, pad = 46;
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = "#0f172a"; ctx.font = "12px system-ui";
  // axes: x = recovery 0-1, y = purity 0-1 (purity axis starts at 0)
  const X = (rec) => pad + rec * (W - pad - 16);
  const Y = (pur) => H - pad - pur * (H - pad - 16);
  ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(pad, 14); ctx.lineTo(pad, H - pad); ctx.lineTo(W - 16, H - pad); ctx.stroke();
  ctx.fillStyle = "#64748b";
  for (let t = 0; t <= 1.0001; t += 0.25) {
    ctx.fillText((t * 100).toFixed(0) + "%", X(t) - 10, H - pad + 18);
    ctx.fillText((t * 100).toFixed(0) + "%", 10, Y(t) + 4);
  }
  ctx.fillStyle = "#0f172a"; ctx.font = "bold 12px system-ui";
  ctx.fillText("Recovery of CO2 →", W / 2 - 50, H - 8);
  ctx.save(); ctx.translate(12, H / 2); ctx.rotate(-Math.PI / 2);
  ctx.fillText("Permeate purity (CO2) →", -70, 0); ctx.restore();
  // feed composition reference line
  const p = readParams();
  ctx.strokeStyle = "#e2e8f0"; ctx.setLineDash([4, 4]);
  ctx.beginPath(); ctx.moveTo(pad, Y(p.xF)); ctx.lineTo(W - 16, Y(p.xF)); ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle = "#64748b"; ctx.font = "11px system-ui";
  ctx.fillText("feed " + fmtPct(p.xF), W - 78, Y(p.xF) - 5);
  // 90% recovery marker (ChatGPT point 5 — accepted in part)
  ctx.strokeStyle = "#16a34a"; ctx.setLineDash([6, 4]);
  ctx.beginPath(); ctx.moveTo(X(0.90), 14); ctx.lineTo(X(0.90), H - pad); ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle = "#15803d"; ctx.font = "11px system-ui";
  ctx.fillText("90% recovery", X(0.90) - 44, 26);
  // curve — blue purity curve, with a light blue fill underneath so it pops
  ctx.strokeStyle = "#2563eb"; ctx.lineWidth = 3; ctx.beginPath();
  curve.forEach((pt, i) => { const px = X(pt.recovery), py = Y(pt.y); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
  ctx.stroke();
  ctx.lineTo(X(curve[curve.length - 1].recovery), Y(0)); ctx.lineTo(X(curve[0].recovery), Y(0)); ctx.closePath();
  ctx.fillStyle = "rgba(37,99,235,0.08)"; ctx.fill();
  // current point — amber, so it stands out from the blue curve
  ctx.fillStyle = "#ea580c"; ctx.beginPath();
  ctx.arc(X(current.recovery), Y(current.y), 6, 0, Math.PI * 2); ctx.fill();
  ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.stroke();
}

function drawChart2(p, res) {
  const c = $("chart2"); if (!c) return;
  const ctx = c.getContext("2d");
  const W = c.width, H = c.height, pad = 46;
  ctx.clearRect(0, 0, W, H);
  const X = (th) => pad + th * (W - pad - 16);
  const Y = (v) => H - pad - v * (H - pad - 16);
  ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(pad, 14); ctx.lineTo(pad, H - pad); ctx.lineTo(W - 16, H - pad); ctx.stroke();
  ctx.fillStyle = "#64748b"; ctx.font = "12px system-ui";
  for (let t = 0; t <= 1.0001; t += 0.25) {
    ctx.fillText((t * 100).toFixed(0) + "%", X(t) - 10, H - pad + 18);
    ctx.fillText((t * 100).toFixed(0) + "%", 10, Y(t) + 4);
  }
  ctx.fillStyle = "#0f172a"; ctx.font = "bold 12px system-ui";
  ctx.fillText("Stage cut θ →", W / 2 - 40, H - 8);
  const curve = tradeoff(p, 60);
  // recovery (green — matches the green recovery card)
  ctx.strokeStyle = "#16a34a"; ctx.lineWidth = 3; ctx.beginPath();
  curve.forEach((pt, i) => { const px = X(pt.theta), py = Y(pt.recovery); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
  ctx.stroke();
  // purity (blue — matches the blue purity card)
  ctx.strokeStyle = "#2563eb"; ctx.lineWidth = 3; ctx.beginPath();
  curve.forEach((pt, i) => { const px = X(pt.theta), py = Y(pt.y); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
  ctx.stroke();
  // current point
  ctx.fillStyle = "#ea580c"; ctx.beginPath(); ctx.arc(X(p.theta), Y(res.y), 5, 0, Math.PI * 2); ctx.fill();
  ctx.fillStyle = "#16a34a"; ctx.font = "bold 12px system-ui"; ctx.fillText("— Recovery", pad + 8, 28);
  ctx.fillStyle = "#2563eb"; ctx.fillText("— Purity", pad + 110, 28);
}

function update() {
  const p = readParams();
  $("xFVal").textContent = fmtPct(p.xF);
  $("alphaVal").textContent = "α = " + p.alpha.toFixed(0);
  $("permVal").textContent = p.permBarrer.toFixed(0) + " Barrer";
  $("thickVal").textContent = p.thickUm.toFixed(1) + " µm";
  $("pFVal").textContent = p.pF.toFixed(1) + " bar";
  const ppEl = $("pPVal"); if (ppEl) ppEl.textContent = p.pP.toFixed(1) + " bar  (r = " + (p.pP / p.pF).toFixed(2) + ")";
  $("thetaVal").textContent = fmtPct(p.theta);
  $("feedVal").textContent = p.feedFlow.toFixed(0) + " mol/s";
  const res = evaluate(p);
  $("outPurity").textContent = fmtPct(res.y);
  $("outRecovery").textContent = fmtPct(res.recovery);
  $("outRetentate").textContent = fmtPct(res.x);
  $("outArea").textContent = res.area.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²";
  $("outPermeance").textContent = res.permeanceGPU.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " GPU";
  $("outFlux").textContent = (res.jTot * 1000).toFixed(2) + " mmol/m²·s";
  const set = (id, v) => { const el = $(id); if (el) el.textContent = v; };
  set("cardPurity", fmtPct(res.y));
  set("cardRecovery", fmtPct(res.recovery));
  set("cardArea", res.area.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²");
  set("cardPermeance", res.permeanceGPU.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " GPU");
  set("dimline", "α = " + p.alpha.toFixed(0) + "  ·  r = " + (p.pP / p.pF).toFixed(2) + "  ·  θ = " + fmtPct(p.theta) + "  ·  xF = " + fmtPct(p.xF) + "  ·  Q = " + res.permeanceGPU.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " GPU  ·  pF = " + p.pF.toFixed(1) + " bar  ·  pP = " + p.pP.toFixed(1) + " bar");
  $("explain").textContent =
    `At stage cut ${(p.theta * 100).toFixed(0)}%, ${fmtPct(res.recovery)} of the CO2 in the feed ends up in the permeate, ` +
    `at ${fmtPct(res.y)} purity. The retentate still holds ${fmtPct(res.x)} CO2. ` +
    `Push the stage cut up and recovery rises but purity falls — that is the tradeoff. ` +
    `Raise selectivity or feed pressure, or pull a vacuum on the permeate (lower pP), and the whole curve moves up. ` +
    `Raise permeability (or thin the layer) and purity barely moves, but area falls: you need ${res.area.toLocaleString(undefined, { maximumFractionDigits: 0 })} m² here.`;
  // Flow diagram — live mass balance
  const setF = (id, v) => { const el = $(id); if (el) el.textContent = v; };
  setF("flowFeed", p.feedFlow.toFixed(0) + " mol/s · " + fmtPct(p.xF) + " CO₂");
  setF("flowPerm", res.permFlow.toFixed(1) + " mol/s · " + fmtPct(res.y) + " CO₂");
  setF("flowRet", res.retFlow.toFixed(1) + " mol/s · " + fmtPct(res.x) + " CO₂");
  setF("flowArea", res.area.toLocaleString(undefined, { maximumFractionDigits: 0 }) + " m²");
  // Target readout: stage cut needed for 90% recovery, and the purity you get there
  const curve = tradeoff(p);
  let best = curve[0];
  curve.forEach(pt => { if (Math.abs(pt.recovery - 0.90) < Math.abs(best.recovery - 0.90)) best = pt; });
  const t90 = $("target90");
  if (t90) t90.textContent = `Target: to reach 90% recovery you need θ ≈ ${(best.theta * 100).toFixed(0)}% — and purity falls to ${fmtPct(best.y)}.`;
  drawChart(curve, res);
  drawChart2(p, res);
}

inputs.forEach(id => $(id).addEventListener("input", update));
// Two-stage tab controls
["tsTheta1", "tsTheta2"].forEach(id => { const el = $(id); if (el) el.addEventListener("input", updateTwoStage); });
const tsRec = $("tsRecycle"); if (tsRec) tsRec.addEventListener("change", updateTwoStage);
$("resetBtn").addEventListener("click", () => { applyPreset("flue"); });
document.querySelectorAll(".preset").forEach(b => b.addEventListener("click", () => applyPreset(b.dataset.preset)));
const hp = $("btnHighPurity"); if (hp) hp.addEventListener("click", () => { $("theta").value = 5; update(); });
const hr = $("btnHighRecovery"); if (hr) hr.addEventListener("click", () => { $("theta").value = 90; update(); });
// Tabs, chetools style: One stage / Theory / Python / AI Project / Two-stage / Real world
function showTab(name) {
  document.querySelectorAll(".tab").forEach(b => b.classList.toggle("active", b.dataset.tab === name));
  document.querySelectorAll(".tabpanel").forEach(p => p.classList.toggle("active", p.id === "panel-" + name));
  const sidebar = $("sidebar");
  if (sidebar) sidebar.style.display = name === "app" ? "" : "none";
  if (name === "app") { const c = $("chart"); if (c) { const pp = readParams(); drawChart(tradeoff(pp), evaluate(pp)); drawChart2(pp, evaluate(pp)); } }
}
document.querySelectorAll(".tab").forEach(b => b.addEventListener("click", () => showTab(b.dataset.tab)));
// Python sub-tabs
function showPySub(name) {
  document.querySelectorAll(".subtab").forEach(b => b.classList.toggle("active", b.dataset.sub === name));
  document.querySelectorAll(".pysub").forEach(p => p.classList.toggle("active", p.id === "py-" + name));
}
document.querySelectorAll(".subtab").forEach(b => b.addEventListener("click", () => showPySub(b.dataset.sub)));
update();
if ($("tsTheta1")) updateTwoStage();
