// Small canvas plotting layer: line charts, bands, points and heat maps with a hover readout.

let C = {};
export function readColors() {
  const s = getComputedStyle(document.documentElement), probe = document.createElement("i");
  document.body.append(probe);
  for (const k of ["bg", "ink", "soft", "line", "e", "mu", "tau", "s", "ref", "field"]) {
    probe.style.color = s.getPropertyValue("--" + k);
    C[k] = getComputedStyle(probe).color;
  }
  probe.remove();
  return C;
}
export const col = (k) => C[k] || k;

// Color is never the only cue. Each flavor also has a marker shape and an area texture, dashes mean
// antineutrinos, and gray dots are the reference curve.
const SHAPE = { e: "circle", mu: "square", tau: "triangle", s: "diamond" };
export function marker(g, shape, x, y, r) {
  g.beginPath();
  if (shape === "square") g.rect(x - r * 0.9, y - r * 0.9, r * 1.8, r * 1.8);
  else if (shape === "triangle") { g.moveTo(x, y - r * 1.25); g.lineTo(x + r * 1.15, y + r * 0.85); g.lineTo(x - r * 1.15, y + r * 0.85); g.closePath(); }
  else if (shape === "diamond") { g.moveTo(x, y - r * 1.3); g.lineTo(x + r * 1.3, y); g.lineTo(x, y + r * 1.3); g.lineTo(x - r * 1.3, y); g.closePath(); }
  else g.arc(x, y, r, 0, 7);
}
/** Fill the current path in a flavor's color and texture: electron plain, muon diagonal lines, tau dots. */
export function flavorFill(g, k) {
  g.fillStyle = col(k);
  g.fill();
  if (k !== "mu" && k !== "tau") return;
  const t = document.createElement("canvas"), d = g.getTransform().a, n = Math.round(12 * d), q = t.getContext("2d");
  t.width = t.height = n;
  q.strokeStyle = q.fillStyle = "rgba(255,255,255,.3)";
  q.lineWidth = 1.5 * d;
  if (k === "mu") { q.beginPath(); for (const o of [-n, 0, n]) { q.moveTo(o - d, n + d); q.lineTo(o + n + d, -d); } q.stroke(); }
  else { q.beginPath(); q.arc(n / 4, n / 4, 1.4 * d, 0, 7); q.arc(n * 0.75, n * 0.75, 1.4 * d, 0, 7); q.fill(); }
  const p = g.createPattern(t, "repeat");
  p.setTransform(new DOMMatrix().scale(1 / d));
  g.fillStyle = p;
  g.fill();
}
/** Text on a flavor fill: white on blue, black on the lighter two, on a patch without texture. */
export function onFlavor(g, k, t, x, y) {
  g.lineWidth = 8; g.lineJoin = "round"; g.strokeStyle = col(k); g.strokeText(t, x, y);
  g.fillStyle = k === "e" ? "#fff" : "#000"; g.fillText(t, x, y);
}
/** Alt text: the figure's fixed name from the page, then what it shows right now. */
export function describe(cv, text) {
  cv.dataset.name ??= cv.getAttribute("aria-label") || "Figure";
  cv.setAttribute("role", "img");
  cv.setAttribute("aria-label", `${cv.dataset.name}. ${text}`);
}
const KIND = { e: "blue, circles", mu: "vermillion, squares", tau: "green, triangles", s: "purple, diamonds", ref: "gray", ink: "dark line" };
function altText(o) {
  const fx = o.xf || fmt, fy = o.yf || fmt, out = [`${o.yl ? `Vertical axis: ${o.yl}, ${fy(o.y[0])} to ${fy(o.y[1])}. ` : ""}${o.xl ? `Horizontal axis: ${o.xl}, ${fx(o.x[0])} to ${fx(o.x[1])}.` : ""}`];
  for (const s of o.series || []) {
    let a = 0, b = 0;
    for (let i = 1; i < s.y.length; i++) { if (s.y[i] < s.y[a]) a = i; if (s.y[i] > s.y[b]) b = i; }
    const at = (i) => `${fy(+(+s.y[i]).toPrecision(3))} at ${fx(+s.x[i].toPrecision(3))}`;
    out.push(`${s.name || (s.c === "ref" ? "Reference" : "Curve")} (${KIND[s.c] || "line"}${s.dash?.[0] > 4 ? ", dashed" : ""}): lowest ${at(a)}, highest ${at(b)}.`);
  }
  for (const p of o.paths || []) out.push(`${p.name} (${KIND[p.c] || "line"}).`);
  for (const p of o.pts || []) if (p.name) out.push(`${p.name}: ${fx(+(+p.x).toPrecision(3))}, ${fy(+(+p.y).toPrecision(3))}.`);
  return out.join(" ");
}
const FONT = '"Archivo", system-ui, sans-serif';

export function fit(cv) {
  const w = cv.clientWidth || 300, h = cv.clientHeight || 240, d = Math.min(devicePixelRatio || 1, 2.5);
  if (cv.width !== Math.round(w * d) || cv.height !== Math.round(h * d)) {
    cv.width = Math.round(w * d);
    cv.height = Math.round(h * d);
  }
  const g = cv.getContext("2d");
  g.setTransform(d, 0, 0, d, 0, 0);
  g.clearRect(0, 0, w, h);
  return { g, w, h };
}

export function ticks(lo, hi, n) {
  const raw = (hi - lo) / n, p = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * p).find((s) => s >= raw * 0.999);
  const out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-6; v += step) out.push(+v.toPrecision(10));
  return out;
}
const fmt = (v) => (v === 0 ? "0" : Math.abs(v) < 1e-3 || Math.abs(v) >= 1e4 ? v.toExponential(0).replace("e", "e") : String(+v.toPrecision(4)));

/**
 * o = { x:[lo,hi], y:[lo,hi], logx, xl, yl, series:[{x,y,c,w,dash,name,at}], bands:[{x,lo,hi,c}],
 *       pts:[{x,y,e,c}], vl:[{x,name}], paths:[{x,y,c,dash,name}], read:(x)=>html }
 */
export function chart(cv, o) {
  cv._o = o;
  draw(cv);
  describe(cv, altText(o));
  if (!cv._bound) {
    cv._bound = true;
    cv.style.touchAction = "pan-y";
    const move = (ev) => {
      const r = cv.getBoundingClientRect();
      cv._hx = ev.clientX - r.left;
      cv._hy = ev.clientY - r.top;
      draw(cv);
    };
    cv.addEventListener("pointermove", move);
    cv.addEventListener("pointerdown", move);
    cv.addEventListener("pointerleave", () => { cv._hx = null; draw(cv); });
    new ResizeObserver(() => cv._o && cv.clientWidth && draw(cv)).observe(cv);
  }
}

function draw(cv) {
  const o = cv._o;
  if (!cv.clientWidth) return;
  const { g, w, h } = fit(cv);
  const m = { l: o.yl === "" ? 14 : 50, r: o.pr ?? 22, t: 16, b: 40, ...o.m };
  const [x0, x1] = o.x, [y0, y1] = o.y, W = w - m.l - m.r, H = h - m.t - m.b;
  const lx = o.logx ? (v) => Math.log(v) : (v) => v;
  const X = (v) => m.l + ((lx(v) - lx(x0)) / (lx(x1) - lx(x0))) * W;
  const Y = (v) => m.t + H - ((v - y0) / (y1 - y0)) * H;
  const inv = (p) => { const t = (p - m.l) / W; return o.logx ? Math.exp(lx(x0) + t * (lx(x1) - lx(x0))) : x0 + t * (x1 - x0); };
  cv._map = { X, Y, inv, invY: (p) => y0 + ((m.t + H - p) / H) * (y1 - y0), m, W, H };
  g.font = `13px ${FONT}`;
  g.lineWidth = 1;

  if (o.img) {
    g.imageSmoothingEnabled = true;
    g.drawImage(o.img, m.l, m.t, W, H);
  }
  g.strokeStyle = C.line;
  g.fillStyle = C.soft;
  const yt = o.yt || ticks(y0, y1, Math.max(2, Math.round(H / 56)));
  g.textAlign = "right";
  g.textBaseline = "middle";
  for (const v of yt) {
    if (!o.img) { g.beginPath(); g.moveTo(m.l, Y(v)); g.lineTo(m.l + W, Y(v)); g.stroke(); }
    if (o.yl !== "") g.fillText(o.yf ? o.yf(v) : fmt(v), m.l - 8, Y(v));
  }
  g.textAlign = "center";
  g.textBaseline = "top";
  let xt = o.xt || ticks(x0, x1, Math.max(3, Math.round(W / 84)));
  if (o.logx && !o.xt) {
    xt = [];
    for (let d = Math.floor(Math.log10(x0)); d <= Math.log10(x1); d++) for (const k of W > 380 ? [1, 2, 5] : [1]) {
      const v = +(k * 10 ** d).toPrecision(6);
      if (v >= x0 * 0.999 && v <= x1 * 1.001) xt.push(v);
    }
  }
  for (const v of xt) {
    g.beginPath(); g.moveTo(X(v), m.t + H); g.lineTo(X(v), m.t + H + 5); g.stroke();
    g.fillText(o.xf ? o.xf(v) : fmt(v), X(v), m.t + H + 8);
  }
  g.strokeStyle = C.ink;
  g.beginPath(); g.moveTo(m.l, m.t + H + 0.5); g.lineTo(m.l + W, m.t + H + 0.5); g.stroke();
  if (o.xl) { g.textAlign = "right"; g.textBaseline = "bottom"; g.fillText(o.xl, m.l + W, h - 1); }
  if (o.yl) { g.textAlign = "left"; g.textBaseline = "top"; g.fillText(o.yl, m.l + 2, 0); }

  g.save();
  g.beginPath(); g.rect(m.l, m.t - 1, W, H + 2); g.clip();
  for (const v of o.vl || []) {
    g.strokeStyle = C.soft; g.setLineDash([2, 4]);
    g.beginPath(); g.moveTo(X(v.x), m.t); g.lineTo(X(v.x), m.t + H); g.stroke();
    g.setLineDash([]);
  }
  for (const s of o.segs || []) {
    g.lineWidth = s.w || 2; g.setLineDash(s.dash || []); g.beginPath();
    for (const [a, b, c, d] of s.lines) { g.moveTo(X(a), Y(b)); g.lineTo(X(c), Y(d)); }
    if (s.halo) { g.strokeStyle = C.bg; g.lineWidth += 4; g.stroke(); g.lineWidth -= 4; }
    g.strokeStyle = col(s.c);
    g.stroke(); g.setLineDash([]);
  }
  for (const b of o.bands || []) {
    g.fillStyle = col(b.c); g.globalAlpha = 0.2;
    g.beginPath();
    for (let i = 0; i < b.x.length; i++) g.lineTo(X(b.x[i]), Y(b.hi[i]));
    for (let i = b.x.length; i--;) g.lineTo(X(b.x[i]), Y(b.lo[i]));
    g.fill(); g.globalAlpha = 1;
  }
  g.lineJoin = "round";
  const curves = [...(o.series || []), ...(o.paths || [])];
  for (const s of curves) {
    g.strokeStyle = col(s.c); g.lineWidth = s.w || 2.5; g.setLineDash(s.dash || (s.c === "ref" ? [2, 4] : []));
    g.beginPath();
    for (let i = 0; i < s.x.length; i++) g.lineTo(X(s.x[i]), Y(s.y[i]));
    g.stroke();
  }
  g.setLineDash([]);
  // Markers, evenly spaced in pixels and staggered so that curves that touch still show both shapes
  curves.forEach((s, k) => {
    if (!SHAPE[s.c]) return;
    const gap = Math.max(52, W / 9), r = W < 260 ? 3.5 : 5.2;
    let run = -gap * (0.35 + 0.31 * (k % 3)), px = X(s.x[0]), py = Y(s.y[0]);
    for (let i = 1; i < s.x.length; i++) {
      const qx = X(s.x[i]), qy = Y(s.y[i]);
      run += o.paths ? Math.hypot(qx - px, qy - py) : qx - px;
      px = qx; py = qy;
      if (run < 0) continue;
      run = -gap;
      marker(g, SHAPE[s.c], px, py, r);
      g.lineWidth = 2;
      g.fillStyle = s.dash?.[0] > 4 ? C.bg : col(s.c); g.strokeStyle = s.dash?.[0] > 4 ? col(s.c) : C.bg;
      g.fill(); g.stroke();
    }
  });
  for (const p of o.pts || []) {
    const px = X(p.x), py = Y(p.y);
    if (p.e) { g.strokeStyle = col(p.c); g.lineWidth = 1.5; g.beginPath(); g.moveTo(px, Y(p.y - p.e)); g.lineTo(px, Y(p.y + p.e)); g.stroke(); }
    g.fillStyle = col(p.c); g.strokeStyle = C.bg; g.lineWidth = 2;
    marker(g, SHAPE[p.c], px, py, p.r || 4.5); g.fill(); g.stroke();
  }
  g.restore();

  // Names sit on the curve they describe, with a halo of the background
  g.textBaseline = "middle"; g.lineWidth = 5; g.strokeStyle = C.bg; g.font = `600 13.5px ${FONT}`;
  for (const s of [...(o.series || []), ...(o.paths || [])]) {
    if (!s.name) continue;
    let i = Math.round((s.at ?? 0.9) * (s.x.length - 1));
    const px = Math.min(m.l + W - 4, Math.max(m.l + 4, X(s.x[i])));
    const py = Math.min(m.t + H - 9, Math.max(m.t + 9, Y(s.y[i]) + (s.dy ?? -13)));
    g.textAlign = px > m.l + W * 0.7 ? "right" : px < m.l + W * 0.12 ? "left" : "center";
    g.lineJoin = "round"; g.strokeText(s.name, px, py);
    g.fillStyle = C.ink; g.fillText(s.name, px, py);
  }
  for (const v of o.vl || []) if (v.name) {
    g.font = `500 13px ${FONT}`; g.textAlign = X(v.x) > m.l + W * 0.75 ? "right" : "left";
    const px = X(v.x) + (g.textAlign === "left" ? 6 : -6), py = m.t + (o.vy ?? 0.93) * H;
    g.strokeText(v.name, px, py); g.fillStyle = C.soft; g.fillText(v.name, px, py);
  }
  g.font = `600 13.5px ${FONT}`;
  for (const p of o.pts || []) if (p.name) {
    g.textAlign = X(p.x) > m.l + W * 0.7 ? "right" : "left";
    const px = X(p.x) + (g.textAlign === "left" ? 10 : -10);
    g.strokeText(p.name, px, Y(p.y)); g.fillStyle = C.ink; g.fillText(p.name, px, Y(p.y));
  }

  // Hover: crosshair plus a readout
  const hx = cv._hx;
  if (hx == null || hx < m.l || hx > m.l + W || !o.read) return;
  const v = inv(hx), lines = o.read(v, cv._map.invY(cv._hy));
  if (!lines) return;
  g.strokeStyle = C.ink; g.lineWidth = 1;
  g.beginPath(); g.moveTo(hx, m.t); g.lineTo(hx, m.t + H); g.stroke();
  for (const s of o.series || []) {
    const i = nearest(s.x, v);
    if (s.y[i] < y0 || s.y[i] > y1) continue;
    g.fillStyle = col(s.c); g.strokeStyle = C.bg; g.lineWidth = 2;
    g.beginPath(); g.arc(X(s.x[i]), Y(s.y[i]), 4.5, 0, 7); g.fill(); g.stroke();
  }
  g.font = `13px ${FONT}`;
  const tw = Math.max(...lines.map((t) => g.measureText(t).width)) + 20, th = lines.length * 18 + 12;
  const bx = hx + 12 + tw > w ? Math.max(0, hx - 12 - tw) : hx + 12, by = m.t + 6;
  g.fillStyle = C.ink; g.beginPath(); g.roundRect(bx, by, tw, th, 4); g.fill();
  g.fillStyle = C.bg; g.textAlign = "left"; g.textBaseline = "top";
  lines.forEach((t, i) => g.fillText(t, bx + 10, by + 8 + i * 18));
}

export function nearest(xs, v) {
  let lo = 0, hi = xs.length - 1;
  while (hi - lo > 1) { const k = (lo + hi) >> 1; if (xs[k] < v) lo = k; else hi = k; }
  return v - xs[lo] < xs[hi] - v ? lo : hi;
}

/** Marching-squares contour of z[j * nx + i] at one level, as [x0, y0, x1, y1] segments. */
export function contour(z, xs, ys, level) {
  const nx = xs.length, out = [], cut = (a, b, u, v) => u + ((level - a) / (b - a)) * (v - u);
  for (let j = 0; j < ys.length - 1; j++) for (let i = 0; i < nx - 1; i++) {
    const [a, b, c, d] = [z[j * nx + i], z[j * nx + i + 1], z[(j + 1) * nx + i + 1], z[(j + 1) * nx + i]], p = [];
    if (a < level !== b < level) p.push([cut(a, b, xs[i], xs[i + 1]), ys[j]]);
    if (b < level !== c < level) p.push([xs[i + 1], cut(b, c, ys[j], ys[j + 1])]);
    if (c < level !== d < level) p.push([cut(d, c, xs[i], xs[i + 1]), ys[j + 1]]);
    if (d < level !== a < level) p.push([xs[i], cut(a, d, ys[j], ys[j + 1])]);
    for (let k = 0; k + 1 < p.length; k += 2) out.push([...p[k], ...p[k + 1]]);
  }
  return out;
}

/** Turn a scalar grid (rows bottom to top) into an image using a colour ramp f(t) -> [r,g,b]. */
export function heat(z, nx, ny, f, lo, hi) {
  const cv = document.createElement("canvas");
  cv.width = nx; cv.height = ny;
  const g = cv.getContext("2d"), im = g.createImageData(nx, ny), lut = [];
  for (let i = 0; i < 256; i++) lut.push(f(i / 255));
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
    const t = Math.max(0, Math.min(255, Math.round(((z[j * nx + i] - lo) / (hi - lo)) * 255)));
    const k = ((ny - 1 - j) * nx + i) * 4, c = lut[t];
    im.data[k] = c[0]; im.data[k + 1] = c[1]; im.data[k + 2] = c[2]; im.data[k + 3] = 255;
  }
  g.putImageData(im, 0, 0);
  return cv;
}
export function rgb(c) {
  const v = col(c).match(/[\d.]+/g).map(Number);
  return /^color/.test(col(c)) ? v.slice(0, 3).map((n) => n * 255) : v.slice(0, 3);
}
export const ramp = (a, b) => { const p = rgb(a), q = rgb(b); return (t) => p.map((v, i) => v + (q[i] - v) * t); };
