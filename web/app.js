/**
 * Zero-dependency HTML5 Canvas UI for the nuosclab lightweight web PoC.
 */

import {
  DEFAULT_NSI,
  DEFAULT_PMNS,
  PRESETS,
  STORIES,
  THEMES,
  computeBiprobability,
  computeCurves,
  computeEtauDegeneracy,
  computeEtauProfile,
  marchingSquaresSegments,
} from "./physics.js";

const $ = (id) => document.getElementById(id);
const FLAVORS = ["e", "μ", "τ"];
const RANGE_IDS = [
  "sin2_th23",
  "abs_dm32",
  "delta_cp",
  "eps_emu",
  "delta_emu",
  "eps_etau",
  "delta_etau",
  "eps_mutau",
  "delta_mutau",
  "n_points",
];
const NSI_IDS = [
  "eps_emu",
  "delta_emu",
  "eps_etau",
  "delta_etau",
  "eps_mutau",
  "delta_mutau",
  "reset-nsi",
];

const tBoot = performance.now();
let activeTab = "summary";
let latestCurves = null;
let latestProfile = null;
let profileCacheKey = "";
let etauExperiment = "NOvA";
const hoverState = {};

// 9-stop Viridis LUT interpolated to 256 RGB entries (zero external dependencies)
const VIRIDIS_STOPS = [
  [68, 1, 84],
  [71, 44, 122],
  [59, 81, 139],
  [44, 113, 142],
  [33, 144, 141],
  [39, 173, 129],
  [92, 200, 99],
  [170, 220, 50],
  [253, 231, 37],
];
const VIRIDIS_LUT = (() => {
  const lut = new Uint8ClampedArray(256 * 3);
  const maxSeg = VIRIDIS_STOPS.length - 1;
  for (let i = 0; i < 256; i++) {
    const t = (i / 255) * maxSeg;
    const lo = Math.min(maxSeg - 1, Math.floor(t));
    const f = t - lo;
    const a = VIRIDIS_STOPS[lo];
    const b = VIRIDIS_STOPS[lo + 1];
    lut[i * 3] = Math.round(a[0] + (b[0] - a[0]) * f);
    lut[i * 3 + 1] = Math.round(a[1] + (b[1] - a[1]) * f);
    lut[i * 3 + 2] = Math.round(a[2] + (b[2] - a[2]) * f);
  }
  return lut;
})();

function transposeToXY(flat, nPhase, nEps) {
  // flat is [phase * nEps + eps]; return [eps * nPhase + phase] for marchingSquares(x=phase, y=eps)
  const out = new Float64Array(nEps * nPhase);
  for (let i = 0; i < nPhase; i++) {
    for (let j = 0; j < nEps; j++) {
      out[j * nPhase + i] = flat[i * nEps + j];
    }
  }
  return out;
}

function drawEtauProfile(canvas, pmap, tolerance, theme) {
  const dpr = window.devicePixelRatio || 1;
  const cssW = Math.max(300, canvas.clientWidth || 640);
  const cssH = Number(canvas.getAttribute("height")) || 330;
  if (canvas.width !== Math.round(cssW * dpr) || canvas.height !== Math.round(cssH * dpr)) {
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

  const pad = { l: 54, r: 66, t: 30, b: 36 };
  const pw = cssW - pad.l - pad.r;
  const ph = cssH - pad.t - pad.b;
  const epsMax = pmap.eps[pmap.nEps - 1];
  const mapX = (x) => pad.l + (x / 2.0) * pw;
  const mapY = (y) => pad.t + ph - (y / epsMax) * ph;

  ctx.fillStyle = theme.panelBg;
  ctx.fillRect(0, 0, cssW, cssH);

  // Offscreen heatmap image (rows top-to-bottom = high eps to low eps)
  const off = document.createElement("canvas");
  off.width = pmap.nPhase;
  off.height = pmap.nEps;
  const octx = off.getContext("2d");
  const img = octx.createImageData(pmap.nPhase, pmap.nEps);
  for (let j = 0; j < pmap.nEps; j++) {
    const py = pmap.nEps - 1 - j;
    for (let i = 0; i < pmap.nPhase; i++) {
      const m = Math.max(1e-3, pmap.mismatch[i * pmap.nEps + j]);
      const lv = Math.log10(m);
      const norm = Math.max(0, Math.min(1, (lv + 3.0) / 3.0));
      const cIdx = Math.round(norm * 255) * 3;
      const pIdx = (py * pmap.nPhase + i) * 4;
      img.data[pIdx] = VIRIDIS_LUT[cIdx];
      img.data[pIdx + 1] = VIRIDIS_LUT[cIdx + 1];
      img.data[pIdx + 2] = VIRIDIS_LUT[cIdx + 2];
      img.data[pIdx + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(off, pad.l, pad.t, pw, ph);

  // Tolerance contour
  const xPi = Array.from(pmap.phaseSum, (v) => v / Math.PI);
  const zXY = transposeToXY(pmap.mismatch, pmap.nPhase, pmap.nEps);
  const segs = marchingSquaresSegments(xPi, pmap.eps, zXY, tolerance);
  ctx.save();
  ctx.beginPath();
  ctx.rect(pad.l, pad.t, pw, ph);
  ctx.clip();
  ctx.strokeStyle = theme.isDark ? "#f8f8f2" : "#111827";
  ctx.lineWidth = 2.0;
  ctx.beginPath();
  for (const [x0, y0, x1, y1] of segs) {
    ctx.moveTo(mapX(x0), mapY(y0));
    ctx.lineTo(mapX(x1), mapY(y1));
  }
  ctx.stroke();
  ctx.restore();

  // Axes & ticks
  ctx.strokeStyle = theme.axis;
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, pw, ph);
  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.fillStyle = theme.muted;
  for (let i = 0; i <= 4; i++) {
    const xv = 0.5 * i;
    ctx.textAlign = "center";
    ctx.fillText(xv.toFixed(1), mapX(xv), pad.t + ph + 14);
    const yv = (epsMax * i) / 4;
    ctx.textAlign = "right";
    ctx.fillText(yv.toFixed(2), pad.l - 6, mapY(yv) + 4);
  }

  // Colorbar
  const cbX = pad.l + pw + 12;
  const cbW = 14;
  for (let y = 0; y < ph; y++) {
    const norm = 1.0 - y / Math.max(1, ph - 1);
    const cIdx = Math.round(norm * 255) * 3;
    ctx.fillStyle = `rgb(${VIRIDIS_LUT[cIdx]},${VIRIDIS_LUT[cIdx + 1]},${VIRIDIS_LUT[cIdx + 2]})`;
    ctx.fillRect(cbX, pad.t + y, cbW, 1.5);
  }
  ctx.strokeStyle = theme.axis;
  ctx.strokeRect(cbX, pad.t, cbW, ph);
  ctx.fillStyle = theme.muted;
  ctx.textAlign = "left";
  ctx.fillText("0", cbX + cbW + 4, pad.t + 8);
  ctx.fillText("-1.5", cbX + cbW + 4, pad.t + ph / 2 + 4);
  ctx.fillText("-3", cbX + cbW + 4, pad.t + ph);

  // Titles
  ctx.fillStyle = theme.text;
  ctx.font = "bold 12px system-ui, -apple-system, sans-serif";
  ctx.textAlign = "left";
  const ordering = $("ordering").value;
  ctx.fillText(
    `Profiled mismatch (log10) | ${pmap.preset.name} ${ordering} E=${pmap.energyGev.toFixed(2)} GeV | contour: ${Math.round(tolerance * 100)}%`,
    pad.l,
    19,
  );
  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText("δ_CP + φ_eτ (π)", pad.l + pw / 2, cssH - 6);
  ctx.save();
  ctx.translate(14, pad.t + ph / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText("|ε_eτ|", 0, 0);
  ctx.restore();
}

function drawEtauCurves(canvas, dmap, theme) {
  const dpr = window.devicePixelRatio || 1;
  const cssW = Math.max(300, canvas.clientWidth || 640);
  const cssH = Number(canvas.getAttribute("height")) || 310;
  if (canvas.width !== Math.round(cssW * dpr) || canvas.height !== Math.round(cssH * dpr)) {
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

  const pad = { l: 54, r: 66, t: 30, b: 36 };
  const pw = cssW - pad.l - pad.r;
  const ph = cssH - pad.t - pad.b;
  const epsMax = dmap.eps[dmap.nEps - 1];
  const mapX = (x) => pad.l + (x / 2.0) * pw;
  const mapY = (y) => pad.t + ph - (y / epsMax) * ph;

  ctx.fillStyle = theme.panelBg;
  ctx.fillRect(0, 0, cssW, cssH);
  ctx.fillStyle = theme.plotBg;
  ctx.fillRect(pad.l, pad.t, pw, ph);

  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.strokeStyle = theme.grid;
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const xv = 0.5 * i;
    ctx.beginPath(); ctx.moveTo(mapX(xv), pad.t); ctx.lineTo(mapX(xv), pad.t + ph); ctx.stroke();
    ctx.fillStyle = theme.muted; ctx.textAlign = "center";
    ctx.fillText(xv.toFixed(1), mapX(xv), pad.t + ph + 14);
    const yv = (epsMax * i) / 4;
    ctx.beginPath(); ctx.moveTo(pad.l, mapY(yv)); ctx.lineTo(pad.l + pw, mapY(yv)); ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText(yv.toFixed(2), pad.l - 6, mapY(yv) + 4);
  }

  const xPi = Array.from(dmap.phaseSum, (v) => v / Math.PI);
  const nuXY = transposeToXY(dmap.deltaNu, dmap.nPhase, dmap.nEps);
  const nbXY = transposeToXY(dmap.deltaNubar, dmap.nPhase, dmap.nEps);
  const nuSegs = marchingSquaresSegments(xPi, dmap.eps, nuXY, 0.0);
  const nbSegs = marchingSquaresSegments(xPi, dmap.eps, nbXY, 0.0);

  ctx.save();
  ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();
  ctx.strokeStyle = theme.liveNu;
  ctx.lineWidth = 2.3;
  ctx.setLineDash([]);
  ctx.beginPath();
  for (const [x0, y0, x1, y1] of nuSegs) { ctx.moveTo(mapX(x0), mapY(y0)); ctx.lineTo(mapX(x1), mapY(y1)); }
  ctx.stroke();

  ctx.strokeStyle = theme.liveNubar;
  ctx.lineWidth = 2.3;
  ctx.setLineDash([6, 4]);
  ctx.beginPath();
  for (const [x0, y0, x1, y1] of nbSegs) { ctx.moveTo(mapX(x0), mapY(y0)); ctx.lineTo(mapX(x1), mapY(y1)); }
  ctx.stroke();
  ctx.setLineDash([]);

  // Joint crossing dots
  ctx.fillStyle = theme.text;
  ctx.strokeStyle = theme.plotBg;
  ctx.lineWidth = 1.2;
  for (let i = 0; i < dmap.nPhase - 1; i++) {
    for (let j = 0; j < dmap.nEps - 1; j++) {
      const a = dmap.deltaNu[i * dmap.nEps + j];
      const b = dmap.deltaNu[(i + 1) * dmap.nEps + j];
      const c = dmap.deltaNu[i * dmap.nEps + j + 1];
      const d = dmap.deltaNu[(i + 1) * dmap.nEps + j + 1];
      const hasNu = Math.min(a, b, c, d) <= 0 && Math.max(a, b, c, d) >= 0;
      const e = dmap.deltaNubar[i * dmap.nEps + j];
      const f = dmap.deltaNubar[(i + 1) * dmap.nEps + j];
      const g = dmap.deltaNubar[i * dmap.nEps + j + 1];
      const h = dmap.deltaNubar[(i + 1) * dmap.nEps + j + 1];
      const hasNb = Math.min(e, f, g, h) <= 0 && Math.max(e, f, g, h) >= 0;
      if (hasNu && hasNb) {
        const cx = mapX(0.5 * (xPi[i] + xPi[i + 1]));
        const cy = mapY(0.5 * (dmap.eps[j] + dmap.eps[j + 1]));
        ctx.beginPath(); ctx.arc(cx, cy, 4.5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      }
    }
  }
  ctx.restore();

  ctx.strokeStyle = theme.axis;
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  ctx.fillStyle = theme.text;
  ctx.font = "bold 12px system-ui, -apple-system, sans-serif";
  ctx.textAlign = "left";
  ctx.fillText(
    `Fixed NSI δ_CP=${(dmap.deltaCpNsi / Math.PI).toFixed(2)}π (SM ${(dmap.deltaCpSm / Math.PI).toFixed(2)}π) | ν (solid) & ν̄ (dashed) zero contours`,
    pad.l,
    19,
  );
  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText("δ_CP + φ_eτ (π)", pad.l + pw / 2, cssH - 6);
  ctx.save();
  ctx.translate(14, pad.t + ph / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText("|ε_eτ|", 0, 0);
  ctx.restore();
}

// Build 3x3 canvases once
const gridWrap = $("grid-wrap");
const gridCanvases = [];
for (let beta = 0; beta < 3; beta++) {
  for (let alpha = 0; alpha < 3; alpha++) {
    const c = document.createElement("canvas");
    c.className = "plot";
    c.height = 190;
    c.id = `canvas-grid-${beta}-${alpha}`;
    gridWrap.appendChild(c);
    gridCanvases.push({ canvas: c, alpha, beta });
  }
}

// Build quick story buttons
const storyRow = $("stories");
for (const story of STORIES) {
  const btn = document.createElement("button");
  btn.type = "button";
  btn.className = "btn";
  btn.textContent = story.label;
  btn.addEventListener("click", () => applyStory(story));
  storyRow.appendChild(btn);
}

function readState() {
  const sin2 = Number($("sin2_th23").value);
  const absDm32 = Number($("abs_dm32").value) * 1e-3;
  const ordering = $("ordering").value;
  const dm31 = (ordering === "IO" ? -absDm32 : absDm32) + DEFAULT_PMNS.dm21;
  return {
    experiment: $("experiment").value,
    engine: $("engine").value,
    antineutrino: $("antineutrino").checked,
    ordering,
    theme: $("theme").value,
    nPoints: Number($("n_points").value),
    pmns: {
      ...DEFAULT_PMNS,
      th23: Math.asin(Math.sqrt(Math.max(0, Math.min(1, sin2)))),
      dm31,
      delta_cp: Number($("delta_cp").value),
    },
    nsi: {
      eps_emu: Number($("eps_emu").value),
      delta_emu: Number($("delta_emu").value),
      eps_etau: Number($("eps_etau").value),
      delta_etau: Number($("delta_etau").value),
      eps_mutau: Number($("eps_mutau").value),
      delta_mutau: Number($("delta_mutau").value),
    },
  };
}

function applyStory(story) {
  $("experiment").value = story.experiment;
  $("ordering").value = story.ordering;
  $("antineutrino").checked = story.antineutrino;
  $("sin2_th23").value = story.sin2_th23;
  $("abs_dm32").value = story.abs_dm32;
  $("delta_cp").value = story.delta_cp;
  $("engine").value = "js_exact";
  for (const [k, v] of Object.entries(story.nsi)) {
    $(k).value = v;
  }
  render();
}

function loadFromUrl() {
  const params = new URLSearchParams(window.location.search);
  const setIf = (id, key, isCheck = false) => {
    if (!params.has(key)) return;
    if (isCheck) $(id).checked = params.get(key) === "1";
    else $(id).value = params.get(key);
  };
  setIf("experiment", "exp");
  setIf("engine", "eng");
  setIf("ordering", "ord");
  setIf("antineutrino", "anti", true);
  setIf("theme", "theme");
  for (const id of RANGE_IDS) setIf(id, id);
}

function buildShareUrl() {
  const params = new URLSearchParams();
  params.set("exp", $("experiment").value);
  params.set("eng", $("engine").value);
  params.set("ord", $("ordering").value);
  if ($("antineutrino").checked) params.set("anti", "1");
  params.set("theme", $("theme").value);
  for (const id of RANGE_IDS) params.set(id, $(id).value);
  return `${window.location.origin}${window.location.pathname}?${params.toString()}`;
}

function applyThemeCss(theme, experiment) {
  const root = document.documentElement.style;
  root.setProperty("--page-bg", theme.pageBg);
  root.setProperty("--panel-bg", theme.panelBg);
  root.setProperty("--border", theme.border);
  root.setProperty("--text", theme.text);
  root.setProperty("--muted", theme.muted);
  root.setProperty("--accent", theme.experiments[experiment] || theme.liveNu);
}

function syncValueLabels() {
  for (const id of RANGE_IDS) {
    const el = $("val-" + id);
    if (!el) continue;
    const v = Number($(id).value);
    el.textContent = id === "n_points" ? String(v) : v.toFixed(id === "abs_dm32" ? 2 : 3);
  }
}

function drawLinePlot(canvas, cfg) {
  const dpr = window.devicePixelRatio || 1;
  const cssW = Math.max(240, canvas.clientWidth || 400);
  const cssH = Number(canvas.getAttribute("height")) || 280;
  if (canvas.width !== Math.round(cssW * dpr) || canvas.height !== Math.round(cssH * dpr)) {
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

  const { theme, title, xLabel, yLabel, xRange, yRange, series, vlines = [] } = cfg;
  const pad = { l: 54, r: 16, t: 30, b: 36 };
  const pw = cssW - pad.l - pad.r;
  const ph = cssH - pad.t - pad.b;

  const mapX = (x) => pad.l + ((x - xRange[0]) / (xRange[1] - xRange[0])) * pw;
  const mapY = (y) => pad.t + ph - ((y - yRange[0]) / (yRange[1] - yRange[0])) * ph;

  ctx.fillStyle = theme.panelBg;
  ctx.fillRect(0, 0, cssW, cssH);
  ctx.fillStyle = theme.plotBg;
  ctx.fillRect(pad.l, pad.t, pw, ph);

  // Grid & ticks
  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.strokeStyle = theme.grid;
  ctx.lineWidth = 1;
  const nTicks = 5;
  for (let i = 0; i <= nTicks; i++) {
    const xv = xRange[0] + ((xRange[1] - xRange[0]) * i) / nTicks;
    const x = mapX(xv);
    ctx.beginPath();
    ctx.moveTo(x, pad.t);
    ctx.lineTo(x, pad.t + ph);
    ctx.stroke();
    ctx.fillStyle = theme.muted;
    ctx.textAlign = "center";
    ctx.fillText(xv.toFixed(xRange[1] - xRange[0] < 2 ? 2 : 1), x, pad.t + ph + 14);

    const yv = yRange[0] + ((yRange[1] - yRange[0]) * i) / nTicks;
    const y = mapY(yv);
    ctx.beginPath();
    ctx.moveTo(pad.l, y);
    ctx.lineTo(pad.l + pw, y);
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText(yv.toFixed(2), pad.l - 6, y + 4);
  }

  // Reference vertical/horizontal lines
  for (const vl of vlines) {
    ctx.save();
    ctx.strokeStyle = vl.color || theme.peak;
    ctx.setLineDash(vl.dash || [3, 3]);
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    if (vl.axis === "y") {
      const y = mapY(vl.value);
      ctx.moveTo(pad.l, y);
      ctx.lineTo(pad.l + pw, y);
    } else {
      const x = mapX(vl.value);
      ctx.moveTo(x, pad.t);
      ctx.lineTo(x, pad.t + ph);
    }
    ctx.stroke();
    ctx.restore();
  }

  // Clip plot area and draw series
  ctx.save();
  ctx.beginPath();
  ctx.rect(pad.l, pad.t, pw, ph);
  ctx.clip();
  for (const s of series) {
    if (s.kind === "point") {
      ctx.fillStyle = s.color;
      ctx.beginPath();
      ctx.arc(mapX(s.x[0]), mapY(s.y[0]), s.radius || 5, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = theme.plotBg;
      ctx.lineWidth = 1.5;
      ctx.stroke();
      continue;
    }
    ctx.strokeStyle = s.color;
    ctx.lineWidth = s.width || 2;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    for (let i = 0; i < s.x.length; i++) {
      const px = mapX(s.x[i]);
      const py = mapY(s.y[i]);
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.stroke();
  }
  ctx.restore();

  // Frame
  ctx.strokeStyle = theme.axis;
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  // Title & labels
  ctx.fillStyle = theme.text;
  ctx.font = "bold 12px system-ui, -apple-system, sans-serif";
  ctx.textAlign = "left";
  ctx.fillText(title, pad.l, 19);

  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText(xLabel, pad.l + pw / 2, cssH - 6);

  ctx.save();
  ctx.translate(14, pad.t + ph / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(yLabel, 0, 0);
  ctx.restore();

  // Compact legend
  const legendItems = series.filter((s) => s.label);
  if (legendItems.length > 0) {
    let lx = pad.l + pw - 8;
    ctx.font = "11px system-ui, -apple-system, sans-serif";
    for (let i = legendItems.length - 1; i >= 0; i--) {
      const item = legendItems[i];
      const tw = ctx.measureText(item.label).width;
      lx -= tw;
      ctx.fillStyle = theme.text;
      ctx.textAlign = "left";
      ctx.fillText(item.label, lx, 19);
      ctx.strokeStyle = item.color;
      ctx.lineWidth = 2.4;
      ctx.setLineDash(item.dash || []);
      ctx.beginPath();
      ctx.moveTo(lx - 18, 15);
      ctx.lineTo(lx - 4, 15);
      ctx.stroke();
      ctx.setLineDash([]);
      lx -= 28;
    }
  }

  // Hover crosshair readout for continuous energy curves
  const h = hoverState[canvas.id];
  if (h && cfg.hoverSeries && h.x >= pad.l && h.x <= pad.l + pw) {
    const xv = xRange[0] + ((h.x - pad.l) / pw) * (xRange[1] - xRange[0]);
    const xs = cfg.hoverSeries.x;
    let best = 0;
    let bestDist = Infinity;
    for (let i = 0; i < xs.length; i++) {
      const d = Math.abs(xs[i] - xv);
      if (d < bestDist) {
        bestDist = d;
        best = i;
      }
    }
    const px = mapX(xs[best]);
    ctx.strokeStyle = theme.muted;
    ctx.setLineDash([2, 2]);
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(px, pad.t);
    ctx.lineTo(px, pad.t + ph);
    ctx.stroke();
    ctx.setLineDash([]);
    const txt = `E=${xs[best].toFixed(2)}  ${cfg.hoverSeries.label}=${cfg.hoverSeries.y[best].toFixed(4)}`;
    ctx.font = "11px ui-monospace, monospace";
    const tw = ctx.measureText(txt).width + 10;
    const bx = Math.min(pad.l + pw - tw - 2, Math.max(pad.l + 2, px + 6));
    ctx.fillStyle = theme.panelBg;
    ctx.fillRect(bx, pad.t + 4, tw, 18);
    ctx.strokeStyle = theme.border;
    ctx.strokeRect(bx, pad.t + 4, tw, 18);
    ctx.fillStyle = theme.text;
    ctx.textAlign = "left";
    ctx.fillText(txt, bx + 5, pad.t + 16);
  }
}

function render() {
  const t0 = performance.now();
  const st = readState();
  const theme = THEMES[st.theme];
  const isNufast = st.engine === "nufast";
  for (const id of NSI_IDS) $(id).disabled = isNufast;

  applyThemeCss(theme, st.experiment);
  syncValueLabels();

  const curves = computeCurves(st);
  latestCurves = curves;
  const preset = curves.preset;
  const E = curves.energies;
  const n = E.length;
  const extract = (arr, beta, alpha) => {
    const out = new Float64Array(n);
    const idx = beta * 3 + alpha;
    for (let i = 0; i < n; i++) out[i] = arr[i][idx];
    return out;
  };

  const pApp = extract(curves.live, 0, 1);
  const pAppStd = extract(curves.standard, 0, 1);
  const pAppNom = extract(curves.nominal, 0, 1);
  const pDis = extract(curves.live, 1, 1);
  const pDisStd = extract(curves.standard, 1, 1);
  const pDisNom = extract(curves.nominal, 1, 1);
  const expColor = theme.experiments[preset.name] || theme.liveNu;
  const modeLabel = st.antineutrino ? "ν̄" : "ν";

  // Logo & status
  $("experiment-logo").innerHTML =
    `<div class="name" style="color:${expColor}">${preset.name}</div>` +
    `<div class="sub">${preset.subtitle}</div>`;
  $("status-text").innerHTML =
    `<strong>${preset.name}</strong> &nbsp;|&nbsp; L = ${preset.L_km} km &nbsp;|&nbsp; ` +
    `ρ = ${preset.rho_gcc} g/cm³ &nbsp;|&nbsp; ${modeLabel} / ${st.ordering} &nbsp;|&nbsp; ` +
    `engine = <code>${st.engine}</code>` +
    (isNufast ? " &nbsp;|&nbsp; NSI off (engine)" : "");

  // Metrics
  let peakIdx = 0;
  let maxAppIdx = 0;
  let minDisIdx = 0;
  let maxAbsRes = 0;
  const resApp = new Float64Array(n);
  const resDis = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    if (Math.abs(E[i] - preset.E_peak) < Math.abs(E[peakIdx] - preset.E_peak)) peakIdx = i;
    if (pApp[i] > pApp[maxAppIdx]) maxAppIdx = i;
    if (pDis[i] < pDis[minDisIdx]) minDisIdx = i;
    resApp[i] = pApp[i] - pAppStd[i];
    resDis[i] = pDis[i] - pDisStd[i];
    maxAbsRes = Math.max(maxAbsRes, Math.abs(resApp[i]), Math.abs(resDis[i]));
  }
  const dpPeak = pApp[peakIdx] - pAppStd[peakIdx];
  $("metrics").innerHTML = [
    ["At flux peak", `${E[peakIdx].toFixed(2)} GeV`],
    ["P(app) @ peak", `${pApp[peakIdx].toFixed(4)} (${dpPeak >= 0 ? "+" : ""}${dpPeak.toFixed(4)})`],
    ["P(disapp) @ peak", pDis[peakIdx].toFixed(4)],
    ["Max P(app)", `${pApp[maxAppIdx].toFixed(4)} @ ${E[maxAppIdx].toFixed(2)} GeV`],
    ["Min P(disapp)", `${pDis[minDisIdx].toFixed(4)} @ ${E[minDisIdx].toFixed(2)} GeV`],
  ]
    .map(([l, v]) => `<div class="metric-card"><div class="label">${l}</div><div class="value">${v}</div></div>`)
    .join("");

  if (activeTab === "summary") {
    drawLinePlot($("canvas-app"), {
      theme,
      title: `Appearance: P(${modeLabel}μ → ${modeLabel}e)`,
      xLabel: "E (GeV)",
      yLabel: "Probability",
      xRange: preset.E_range,
      yRange: [-0.02, 1.05],
      vlines: [{ value: preset.E_peak }],
      hoverSeries: { x: E, y: pApp, label: "P" },
      series: [
        { x: E, y: pAppNom, color: theme.nominal, width: 1.5, dash: [2, 3], label: "Nominal" },
        { x: E, y: pAppStd, color: theme.reference, width: 1.7, dash: [5, 4], label: "NSI=0" },
        { x: E, y: pApp, color: expColor, width: 2.5, label: "Live" },
      ],
    });
    drawLinePlot($("canvas-disapp"), {
      theme,
      title: `Disappearance: P(${modeLabel}μ → ${modeLabel}μ)`,
      xLabel: "E (GeV)",
      yLabel: "Probability",
      xRange: preset.E_range,
      yRange: [-0.02, 1.05],
      vlines: [{ value: preset.E_peak }],
      hoverSeries: { x: E, y: pDis, label: "P" },
      series: [
        { x: E, y: pDisNom, color: theme.nominal, width: 1.5, dash: [2, 3], label: "Nominal" },
        { x: E, y: pDisStd, color: theme.reference, width: 1.7, dash: [5, 4], label: "NSI=0" },
        { x: E, y: pDis, color: expColor, width: 2.5, label: "Live" },
      ],
    });
    const half = Math.max(0.08, Math.min(1.05, 1.15 * maxAbsRes));
    drawLinePlot($("canvas-residual"), {
      theme,
      title: "Live − (NSI = 0) Residuals",
      xLabel: "E (GeV)",
      yLabel: "ΔP",
      xRange: preset.E_range,
      yRange: [-half, half],
      vlines: [{ axis: "y", value: 0, color: theme.axis, dash: [] }],
      hoverSeries: { x: E, y: resApp, label: "ΔP_app" },
      series: [
        { x: E, y: resApp, color: theme.liveNu, width: 2.2, label: "Appearance" },
        { x: E, y: resDis, color: theme.liveNubar, width: 2.2, label: "Disappearance" },
      ],
    });
  } else if (activeTab === "compare") {
    const compSeries = [];
    const peakLines = [];
    for (const [name, p] of Object.entries(PRESETS)) {
      const cc = computeCurves({ ...st, experiment: name });
      const y = new Float64Array(cc.energies.length);
      for (let i = 0; i < y.length; i++) y[i] = cc.live[i][1];
      compSeries.push({ x: cc.energies, y, color: theme.experiments[name], width: 2.3, label: name });
      peakLines.push({ value: p.E_peak, color: theme.experiments[name] });
    }
    drawLinePlot($("canvas-compare"), {
      theme,
      title: `Appearance Comparison: P(${modeLabel}μ → ${modeLabel}e)`,
      xLabel: "E (GeV)",
      yLabel: "Probability",
      xRange: [0.1, 10.0],
      yRange: [-0.01, 0.28],
      vlines: peakLines,
      series: compSeries,
    });
  } else if (activeTab === "biprob") {
    const bp = computeBiprobability({ experiment: st.experiment, pmns: st.pmns, nsi: st.nsi });
    const allNu = [...bp.no.nu, ...bp.io.nu, ...(bp.liveNsi ? bp.liveNsi.nu : [])];
    const allNb = [...bp.no.nubar, ...bp.io.nubar, ...(bp.liveNsi ? bp.liveNsi.nubar : [])];
    const maxV = Math.max(0.10, ...allNu, ...allNb) * 1.12;
    const series = [
      { x: bp.no.nu, y: bp.no.nubar, color: theme.liveNu, width: 2.3, label: "NO (NSI=0)" },
      { x: bp.io.nu, y: bp.io.nubar, color: theme.liveNubar, width: 2.3, label: "IO (NSI=0)" },
    ];
    if (bp.liveNsi) {
      series.push({
        x: bp.liveNsi.nu,
        y: bp.liveNsi.nubar,
        color: theme.text,
        width: 2.0,
        dash: [6, 4],
        label: `NSI (${st.ordering})`,
      });
    }
    series.push({
      kind: "point",
      x: [bp.current.nu],
      y: [bp.current.nubar],
      color: expColor,
      radius: 6,
      label: "Current δ_CP",
    });
    drawLinePlot($("canvas-biprob"), {
      theme,
      title: `Bi-probability Ellipse (${preset.name}, E = ${preset.E_peak} GeV)`,
      xLabel: "P(νμ → νe)",
      yLabel: "P(ν̄μ → ν̄e)",
      xRange: [0, maxV],
      yRange: [0, maxV],
      series,
    });
  } else if (activeTab === "etau") {
    const presetNow = PRESETS[st.experiment];
    if (etauExperiment !== st.experiment) {
      etauExperiment = st.experiment;
      const eSlider = $("etau-energy");
      eSlider.min = presetNow.E_range[0];
      eSlider.max = presetNow.E_range[1];
      eSlider.value = presetNow.E_peak;
      $("etau-sigma").value = (0.2 * presetNow.E_peak).toFixed(2);
    }
    const eVal = Number($("etau-energy").value);
    const tolPct = Number($("etau-tol").value);
    const avgMode = $("etau-average").value;
    const sigma = avgMode === "off" ? 0.0 : Number($("etau-sigma").value);
    const dcpNsi = Number($("etau-dcp").value);
    const isFine = $("etau-res").value === "fine";
    $("val-etau-energy").textContent = eVal.toFixed(2);
    $("val-etau-tol").textContent = `${tolPct}%`;
    $("val-etau-sigma").textContent = sigma.toFixed(2);
    $("val-etau-dcp").textContent = dcpNsi.toFixed(2);
    $("etau-sigma").disabled = avgMode === "off";

    const key = [
      st.experiment, st.ordering, $("sin2_th23").value, $("abs_dm32").value,
      $("delta_cp").value, eVal, avgMode, sigma, isFine ? "1" : "0",
    ].join("|");
    if (key !== profileCacheKey || !latestProfile) {
      profileCacheKey = key;
      latestProfile = computeEtauProfile({
        experiment: st.experiment,
        energyGev: eVal,
        pmns: st.pmns,
        nEps: isFine ? 80 : 48,
        nPhase: isFine ? 61 : 37,
        nDeltaCp: isFine ? 24 : 16,
        energySigma: sigma,
        nEnergy: isFine ? 9 : 5,
        average: avgMode === "spectrum" ? "spectrum" : "rate",
      });
    }
    drawEtauProfile($("canvas-etau-profile"), latestProfile, tolPct / 100.0, theme);

    const dmap = computeEtauDegeneracy({
      experiment: st.experiment,
      energyGev: eVal,
      pmns: st.pmns,
      deltaCpNsi: dcpNsi,
      nEps: isFine ? 90 : 56,
      nPhase: isFine ? 91 : 55,
      energySigma: sigma,
      nEnergy: isFine ? 9 : 5,
    });
    drawEtauCurves($("canvas-etau-curves"), dmap, theme);
  } else if (activeTab === "grid") {
    for (const { canvas, alpha, beta } of gridCanvases) {
      drawLinePlot(canvas, {
        theme,
        title: `P(${modeLabel}${FLAVORS[alpha]} → ${modeLabel}${FLAVORS[beta]})`,
        xLabel: beta === 2 ? "E (GeV)" : "",
        yLabel: alpha === 0 ? "P" : "",
        xRange: preset.E_range,
        yRange: [-0.02, 1.05],
        vlines: [{ value: preset.E_peak }],
        series: [
          { x: E, y: extract(curves.standard, beta, alpha), color: theme.reference, width: 1.3, dash: [4, 3] },
          { x: E, y: extract(curves.live, beta, alpha), color: expColor, width: 2.0 },
        ],
      });
    }
  }

  const dt = performance.now() - t0;
  const boot = performance.now() - tBoot;
  $("perf-badge").textContent = `render: ${dt.toFixed(1)} ms · boot: ${boot.toFixed(0)} ms`;
}

// Wire controls
for (const id of ["experiment", "engine", "ordering", "antineutrino", "theme", ...RANGE_IDS]) {
  $(id).addEventListener("input", render);
  $(id).addEventListener("change", render);
}

$("reset-pmns").addEventListener("click", () => {
  $("ordering").value = "NO";
  $("sin2_th23").value = 0.573;
  $("abs_dm32").value = 2.44;
  $("delta_cp").value = DEFAULT_PMNS.delta_cp;
  render();
});

$("reset-nsi").addEventListener("click", () => {
  for (const [k, v] of Object.entries(DEFAULT_NSI)) $(k).value = v;
  render();
});

$("export-csv").addEventListener("click", () => {
  if (!latestCurves) return;
  const c = latestCurves;
  const rows = ["E_GeV,P_app_live,P_app_standard,P_app_nominal,P_disapp_live,P_disapp_standard,P_disapp_nominal"];
  for (let i = 0; i < c.energies.length; i++) {
    rows.push(
      [
        c.energies[i].toPrecision(8),
        c.live[i][1].toPrecision(8),
        c.standard[i][1].toPrecision(8),
        c.nominal[i][1].toPrecision(8),
        c.live[i][4].toPrecision(8),
        c.standard[i][4].toPrecision(8),
        c.nominal[i][4].toPrecision(8),
      ].join(","),
    );
  }
  const blob = new Blob([rows.join("\n") + "\n"], { type: "text/csv" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = `nuosclab_${c.preset.name.toLowerCase()}_${c.antineutrino ? "nubar" : "nu"}.csv`;
  a.click();
  URL.revokeObjectURL(a.href);
});

$("copy-link").addEventListener("click", async () => {
  const url = buildShareUrl();
  try {
    await navigator.clipboard.writeText(url);
    $("copy-link").textContent = "Copied!";
    setTimeout(() => ($("copy-link").textContent = "Copy Link"), 1200);
  } catch {
    window.history.replaceState(null, "", url);
  }
});

for (const btn of document.querySelectorAll(".tab")) {
  btn.addEventListener("click", () => {
    activeTab = btn.dataset.tab;
    for (const b of document.querySelectorAll(".tab")) b.classList.toggle("active", b === btn);
    for (const p of document.querySelectorAll(".tab-panel")) {
      p.classList.toggle("active", p.id === `tab-${activeTab}`);
    }
    render();
  });
}

for (const id of ["canvas-app", "canvas-disapp", "canvas-residual"]) {
  const c = $(id);
  c.addEventListener("mousemove", (ev) => {
    const r = c.getBoundingClientRect();
    hoverState[id] = { x: ev.clientX - r.left, y: ev.clientY - r.top };
    render();
  });
  c.addEventListener("mouseleave", () => {
    delete hoverState[id];
    render();
  });
}

for (const id of ["etau-energy", "etau-tol", "etau-average", "etau-sigma", "etau-res", "etau-dcp"]) {
  $(id).addEventListener("input", render);
  $(id).addEventListener("change", render);
}

$("etau-nova").addEventListener("click", () => {
  $("experiment").value = "NOvA";
  $("ordering").value = "NO";
  $("sin2_th23").value = 0.57;
  $("abs_dm32").value = 2.41;
  $("delta_cp").value = (0.82 * Math.PI).toFixed(4);
  etauExperiment = "NOvA";
  $("etau-energy").min = PRESETS.NOvA.E_range[0];
  $("etau-energy").max = PRESETS.NOvA.E_range[1];
  $("etau-energy").value = 1.9;
  $("etau-dcp").value = (0.96 * Math.PI).toFixed(4);
  $("etau-average").value = "off";
  render();
});

$("canvas-etau-profile").addEventListener("click", (ev) => {
  if (!latestProfile) return;
  const c = ev.currentTarget;
  const r = c.getBoundingClientRect();
  const pad = { l: 54, r: 66, t: 30, b: 36 };
  const pw = r.width - pad.l - pad.r;
  const ph = r.height - pad.t - pad.b;
  const fx = (ev.clientX - r.left - pad.l) / pw;
  const fy = 1.0 - (ev.clientY - r.top - pad.t) / ph;
  if (fx < 0 || fx > 1 || fy < 0 || fy > 1) return;
  const i = Math.min(latestProfile.nPhase - 1, Math.max(0, Math.round(fx * (latestProfile.nPhase - 1))));
  const j = Math.min(latestProfile.nEps - 1, Math.max(0, Math.round(fy * (latestProfile.nEps - 1))));
  const best = latestProfile.bestDeltaCpNsi[i * latestProfile.nEps + j];
  const m = latestProfile.mismatch[i * latestProfile.nEps + j];
  $("etau-dcp").value = best.toFixed(4);
  $("etau-click-info").textContent =
    `Selected: δ_CP+φ=${(latestProfile.phaseSum[i] / Math.PI).toFixed(2)}π, ` +
    `|ε_eτ|=${latestProfile.eps[j].toFixed(2)}, mismatch=${(m * 100).toFixed(2)}%, ` +
    `best δ_CP^NSI=${(best / Math.PI).toFixed(2)}π`;
  render();
});

window.addEventListener("resize", render);
loadFromUrl();
render();
