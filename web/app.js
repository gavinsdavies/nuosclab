// nuosclab explorer: navigation, the Start tab and wiring. Each other tab lives in its own file.
import * as core from "./core.js";
import { col, describe, fit, flavorFill, onFlavor, readColors } from "./plot.js";
import { S, EXPS, SETS, bestFit, clearNsi, grid, loadFit, pct, point } from "./model.js";
import { $, slider, syncAll } from "./ui.js";
import two from "./tab-two.js";
import three, { setView } from "./tab-three.js";
import formulas from "./tab-formulas.js";
import nsi from "./tab-nsi.js";
import sterile from "./tab-sterile.js";
import { measurements, checks } from "./tab-data.js";

const hosted = !!window.claude || /claude/.test(location.hostname);
const H = { e: 2, x: 0, fly: 0 };
const LMAX = 1300;

// ---- Start: the river ----
function river() {
  const cv = $("river"), { g, w, h } = fit(cv), n = 420, site = { ...EXPS.NOvA }, ls = grid(0, LMAX, n);
  const q = point({ site, ord: "NO", p: bestFit("nufit60", "NO") }), q0 = { ...q, res: 0 };
  const maps = [0, 1].map((b) => core.oscillogram(q0, [H.e], ls, 1, b));
  const top = 34, bot = h - 34, hh = bot - top, X = (i) => (i / (n - 1)) * w;
  // Stacked bottom to top: muon, tau, electron, so the starting flavour is the ground
  const lay = [["mu", maps[1]], ["tau", maps[1].map((v, i) => 1 - v - maps[0][i])], ["e", maps[0]]];
  const base = new Float32Array(n);
  for (const [k, p] of lay) {
    g.beginPath();
    for (let i = 0; i < n; i++) g.lineTo(X(i), bot - base[i] * hh);
    for (let i = n; i--;) g.lineTo(X(i), bot - (base[i] + p[i]) * hh);
    flavorFill(g, k);
    g.lineWidth = 2; g.strokeStyle = col("bg"); g.stroke();
    for (let i = 0; i < n; i++) base[i] += p[i];
  }
  g.font = '600 14px "Archivo", system-ui, sans-serif';
  g.textBaseline = "middle";
  const pad = Math.max(16, w * 0.03);
  g.fillStyle = col("ink");
  g.textAlign = "left";
  g.fillText("Fermilab", pad, h - 15);
  for (const [name, L] of [["NOvA", 810], ["DUNE", 1284.9]]) {
    const x = (L / LMAX) * w;
    g.textAlign = L > 1000 ? "right" : "center";
    g.fillText(w < 620 ? name : `${name}, ${Math.round(L)} km`, L > 1000 ? w - pad : x, h - 15);
    g.fillRect(Math.round(x) - 1, bot, 2, 8);
  }
  const i = Math.round(H.x * (n - 1)), x = X(i), p = [maps[0][i], maps[1][i], 1 - maps[0][i] - maps[1][i]];
  g.fillStyle = col("ink"); g.fillRect(x - 1.5, top - 6, 3, hh + 12);
  // The travelling neutrino: a disc filled in proportion to its flavours
  const cy = top + hh * 0.5, R = 30, cx = Math.min(w - R - 4, Math.max(R + 4, x));
  g.beginPath(); g.arc(cx, cy, R + 5, 0, 7); g.fillStyle = col("bg"); g.fill();
  let a = -Math.PI / 2;
  [["mu", p[1]], ["tau", p[2]], ["e", p[0]]].forEach(([k, v]) => { g.beginPath(); g.moveTo(cx, cy); g.arc(cx, cy, R, a, a + v * 2 * Math.PI); g.closePath(); flavorFill(g, k); g.lineWidth = 1.5; g.strokeStyle = col("bg"); g.stroke(); a += v * 2 * Math.PI; });
  g.lineWidth = 2; g.strokeStyle = col("ink"); g.beginPath(); g.arc(cx, cy, R + 5, 0, 7); g.stroke();
  // Name each band where it is thickest, away from the marker
  g.font = '740 17px "Archivo", system-ui, sans-serif';
  const b2 = new Float32Array(n);
  for (const [k, pr] of lay) {
    let best = -1, bi = 0;
    for (let j = Math.round(n * 0.05); j < n * 0.95; j++) if (Math.abs(X(j) - cx) > 110 && pr[j] > best) { best = pr[j]; bi = j; }
    if (best * hh > 24) {
      const t = { mu: "muon", tau: "tau", e: "electron" }[k];
      g.textAlign = "center";
      const tx = Math.min(w - 50, Math.max(50, X(bi)));
      onFlavor(g, k, t, tx, bot - (b2[bi] + pr[bi] / 2) * hh);
    }
    for (let j = 0; j < n; j++) b2[j] += pr[j];
  }
  const km = Math.round(ls[i]), far = (b) => pct(b === 2 ? 1 - maps[0][n - 1] - maps[1][n - 1] : maps[b][n - 1], 0);
  describe(cv, `Stacked bands from 0 to ${LMAX} km at ${H.e.toFixed(2)} GeV. It starts as all muon. At ${LMAX} km it is ${far(1)} muon, ${far(2)} tau and ${far(0)} electron.`);
  $("river-out").textContent = `After ${km} km: ${pct(p[1], 0)} muon, ${pct(p[2], 0)} tau, ${pct(p[0], p[0] < 0.1 ? 1 : 0)} electron`;
}
function startTab() {
  slider($("river-ctl"), { id: "r-e", label: "Neutrino energy", min: 0.3, max: 6, log: true, get: () => H.e, set: (v) => { H.e = v; }, fmt: (v) => `${v.toFixed(2)} GeV` }, river);
  const cv = $("river"), at = (ev) => { cancelAnimationFrame(H.fly); H.x = Math.max(0, Math.min(1, (ev.clientX - cv.getBoundingClientRect().left) / cv.clientWidth)); river(); };
  cv.addEventListener("pointerdown", at);
  cv.addEventListener("pointermove", (e) => (e.pointerType === "mouse" || e.buttons) && at(e));
  cv.tabIndex = 0;
  cv.addEventListener("keydown", (e) => { const d = { ArrowLeft: -0.01, ArrowRight: 0.01 }[e.key]; if (d) { e.preventDefault(); H.x = Math.max(0, Math.min(1, H.x + d)); river(); } });
  $("fly").addEventListener("click", () => {
    cancelAnimationFrame(H.fly);
    if (matchMedia("(prefers-reduced-motion: reduce)").matches) { H.x = 0.623; return river(); }
    const t0 = performance.now(), run = (t) => { H.x = Math.min(1, (t - t0) / 6000); river(); if (H.x < 1) H.fly = requestAnimationFrame(run); };
    H.fly = requestAnimationFrame(run);
  });
  const doors = [["High school", "See flavor change, then measure it from made-up data.", "two-flavors"], ["Undergraduate", "Meet the two-flavor formula and build up to three.", "formulas"], ["Graduate", "Matter, CP violation, and approximation against exact.", "three-flavors"], ["Postdoc", "NSI degeneracies, 3+1 at two detectors, published fits.", "nsi"]];
  $("doors").innerHTML = doors.map(([t, d], i) => `<button data-l="${i + 1}" data-go="${doors[i][2]}"><b>${t}</b><span>${d}</span></button>`).join("");
  $("doors").addEventListener("click", (e) => { const b = e.target.closest("button"); if (b) { setLevel(+b.dataset.l); location.hash = b.dataset.go; } });
  $("quests").addEventListener("click", (e) => { const b = e.target.closest("button"); if (b) { QUESTS[b.dataset.i][3](); location.hash = QUESTS[b.dataset.i][2]; syncAll(); show(); } });
  new ResizeObserver(() => page === "start" && river()).observe(cv);
}

// [question, hint, tab, set-up, lowest level]
const plain = (exp, view = "spec") => { clearNsi(); loadFit("nufit60", "NO"); S.exp = exp; setView(view); };
const QUESTS = [
  ["Why is NOvA 810 km away?", "Find the distance where the muon neutrinos have almost all gone.", "three-flavors", () => plain("NOvA", "map"), 1],
  ["Can you measure a neutrino's mass difference?", "Use the simulated data at the bottom of the Two flavors tab.", "two-flavors", () => {}, 1],
  ["Do neutrinos and antineutrinos behave the same?", "Compare the solid and dashed curves, then move δ.", "three-flavors", () => plain("DUNE"), 1],
  ["Why can NOvA struggle to tell the mass ordering, when DUNE will not?", "Look at where the ellipses overlap, then change experiment.", "three-flavors", () => plain("NOvA", "bi"), 2],
  ["What did JUNO see?", "Slow and fast ripples in one spectrum. The fast ones carry the ordering.", "three-flavors", () => plain("JUNO"), 2],
  ["Which term carries CP violation?", "Switch the three terms of the appearance formula on and off.", "formulas", () => { setTimeout(() => $("f-appearance")?.scrollIntoView(), 60); }, 2],
  ["Could new physics fake the mass ordering?", "Press Hide the ordering, then hunt for any difference.", "nsi", () => { plain("DUNE"); }, 3],
  ["How much NSI could NOvA miss?", "Find the island near |ε<sub>eτ</sub>| = 1.5 on the degeneracy map.", "nsi", () => { plain("NOvA"); }, 3],
  ["Why fit both NOvA detectors at once for steriles?", "Raise Δm²₄₁ and watch the near detector stop being a clean reference.", "sterile", () => { plain("NOvA"); }, 2],
  ["How far have the global fits moved since JUNO?", "Compare NuFIT 5.1, 6.0 and 6.1 with JUNO's own result.", "measurements", () => {}, 2],
];
const quests = () => { $("quests").innerHTML = QUESTS.map((q, i) => (q[4] <= S.lv && (S.lv > 2 ? q[4] > 1 : true) ? `<li><button data-i="${i}"><b>${q[0]}</b><span>${q[1]}</span></button></li>` : "")).join(""); };

// ---- Navigation and level ----
const TABS = { start: { draw: river }, "two-flavors": two, "three-flavors": three, formulas, nsi, sterile, measurements, checks, cite: { draw() {} } };
let page = "start";
function show() {
  const id = location.hash.slice(1), step = id.startsWith("f-");
  const to = step ? "formulas" : TABS[id] ? id : "start";
  if (to !== page) TABS[page].leave?.();
  if (to !== page) { page = to; TABS[page].enter?.(); }
  for (const k in TABS) $(k).hidden = k !== page;
  for (const a of $("tabs").children) { const on = a.hash === "#" + page; on ? a.setAttribute("aria-current", "page") : a.removeAttribute("aria-current"); if (on) a.parentNode.scrollTo({ left: a.offsetLeft - a.parentNode.offsetLeft - 40 }); }
  syncAll();
  TABS[page].draw();
  if (step) $(id)?.scrollIntoView(); else scrollTo(0, 0);
}
function setLevel(v) {
  S.lv = v;
  $("level").value = v;
  for (const b of $("doors").children) b.setAttribute("aria-pressed", +b.dataset.l === v);
  try { localStorage.setItem("nuosclab-level", v); } catch { /* private mode */ }
  quests(); syncAll(); TABS[page].draw();
}

// ---- Light and dark: follow the device until the reader chooses ----
const system = matchMedia("(prefers-color-scheme: dark)");
const isDark = () => { const t = document.documentElement.dataset.theme; return t ? t === "dark" : system.matches; };
function recolor() {
  const b = $("theme"), next = isDark() ? "Light" : "Dark";
  b.lastElementChild.textContent = `${next} mode`;
  b.setAttribute("aria-label", `Switch to ${next.toLowerCase()} mode`);
  readColors();
  TABS[page].draw();
}
function themeButton() {
  $("theme").addEventListener("click", () => {
    const to = isDark() ? "light" : "dark";
    try { localStorage.setItem("nuosclab-theme", to); } catch { /* private mode */ }
    document.documentElement.dataset.theme = to;
  });
  system.addEventListener("change", recolor);
  new MutationObserver(recolor).observe(document.documentElement, { attributeFilter: ["data-theme"] });
}

// ---- Citation: copy, or select the text where the browser blocks copying ----
function citeButtons() {
  $("cite").addEventListener("click", async (e) => {
    const b = e.target.closest("[data-copy]");
    if (!b) return;
    const el = $(b.dataset.copy);
    try { await navigator.clipboard.writeText(el.textContent.trim()); $("cite-said").textContent = "Copied."; }
    catch { getSelection().selectAllChildren(el); $("cite-said").textContent = "Selected. Copy it with your keyboard or the browser's menu."; }
  });
}

// ---- Sharing: a query string on the public site; the frame on claude.ai has no usable URL ----
const share = () => { const u = new URL(location.href); u.search = new URLSearchParams({ s: JSON.stringify(pick()) }); u.hash = page; return u.href; };
const pick = () => ({ lv: S.lv, exp: S.exp, set: S.set, ord: S.ord, p: S.p, res: S.res, L: S.L, rho: S.rho, nsi: S.nsi, st: S.st });
function restore(o) {
  if (!o || typeof o !== "object") return;
  const num = (d, s) => { for (const k in d) if (typeof s?.[k] === "number" && isFinite(s[k])) d[k] = s[k]; };
  if (EXPS[o.exp]) S.exp = o.exp;
  loadFit(SETS.some((x) => x.key === o.set) ? o.set : S.set, o.ord === "IO" ? "IO" : "NO");
  num(S.p, o.p); num(S.nsi, o.nsi); num(S.st, o.st);
  for (const k of ["res", "L", "rho"]) if (typeof o[k] === "number") S[k] = o[k];
  if ([1, 2, 3, 4].includes(o.lv)) S.lv = o.lv;
}

async function boot(d) {
  await core.init();
  readColors();
  try { const l = +localStorage.getItem("nuosclab-level"); if (l >= 1 && l <= 4) S.lv = l; } catch { /* private mode */ }
  try { restore(JSON.parse(new URLSearchParams(location.search).get("s"))); } catch { /* bad link */ }
  restore(d?.s);
  startTab();
  for (const t of [two, three, formulas, nsi, sterile, measurements, checks]) t.init({ share, hosted });
  $("level").addEventListener("change", (e) => setLevel(+e.target.value));
  addEventListener("hashchange", show);
  if (hosted) { $("ex-link").remove(); $("classic").remove(); $("panel").remove(); }
  H.x = 0.623;
  setLevel(S.lv);
  show();
  themeButton();
  citeButtons();
  recolor();
  document.fonts?.ready.then(() => TABS[page].draw());
  window.claude?.hot?.snapshot?.(() => ({ s: pick() }));
}
const start = (d) => boot(d).catch((e) => {
  console.error(e);
  const p = document.createElement("p");
  p.className = "page";
  p.textContent = "The calculator could not start. It needs a browser with WebAssembly SIMD: Chrome or Edge 91, Firefox 89, Safari 16.4, or newer.";
  document.querySelector("main").replaceChildren(p);
});
const hot = window.claude?.hot;
hot?.ready ? hot.ready(start) : start(hot?.data);
