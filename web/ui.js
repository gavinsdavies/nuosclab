// Controls and level handling.
import { S } from "./model.js";

export const $ = (id) => document.getElementById(id);
const items = [];

/** Does a level rule such as "2", "3+" or "1-2" include level lv? */
export function shows(rule, lv) {
  if (!rule) return true;
  if (rule.endsWith("+")) return lv >= +rule[0];
  const [a, b] = rule.split("-").map(Number);
  return lv >= a && lv <= (b || a);
}

/**
 * Add a slider. o = { id, label (string or fn(level)), min, max, step, get, set, fmt, lv, log, help }
 * `get` and `set` close over the state, so programmatic changes only need sync().
 */
export function slider(host, o, changed) {
  const w = document.createElement("label");
  if (o.lv) w.dataset.lv = o.lv;
  w.innerHTML = `<span><span></span><output></output></span><input type="range" id="${o.id}" min="${o.log ? 0 : o.min}" max="${o.log ? 1000 : o.max}" step="${o.log ? 1 : o.step}">${o.help ? `<span class="help">${o.help}</span>` : ""}`;
  const inp = w.querySelector("input"), out = w.querySelector("output"), name = w.querySelector("span span");
  const k = o.log ? Math.log(o.max / o.min) : 0;
  const sync = () => {
    const v = o.get();
    inp.value = o.log ? (1000 * Math.log(v / o.min)) / k : v;
    out.textContent = o.fmt ? o.fmt(v) : v;
    name.innerHTML = typeof o.label === "function" ? o.label(S.lv) : o.label;
    inp.setAttribute("aria-valuetext", out.textContent);
  };
  inp.addEventListener("input", () => {
    o.set(o.log ? +(o.min * Math.exp((k * inp.value) / 1000)).toPrecision(4) : +inp.value);
    sync();
    changed();
  });
  items.push(sync);
  host.append(w);
  return w;
}
export function select(host, o, changed) {
  const w = document.createElement("label");
  w.className = o.wide ? "wide-ctl" : "";
  if (o.lv) w.dataset.lv = o.lv;
  w.innerHTML = `<span>${o.label}</span><select id="${o.id}">${o.options.map(([v, t]) => `<option value="${v}">${t}</option>`).join("")}</select>`;
  const s = w.querySelector("select");
  s.addEventListener("change", () => { o.set(s.value); syncAll(); changed(); });
  items.push(() => { s.value = o.get(); });
  host.append(w);
}
export function check(host, o, changed) {
  const w = document.createElement("label");
  w.className = "check";
  if (o.lv) w.dataset.lv = o.lv;
  w.innerHTML = `<input type="checkbox" id="${o.id}">${o.label}`;
  const c = w.querySelector("input");
  c.addEventListener("change", () => { o.set(c.checked); changed(); });
  items.push(() => { c.checked = !!o.get(); });
  host.append(w);
}
export function group(host, title, lv) {
  const f = document.createElement("fieldset");
  if (lv) f.dataset.lv = lv;
  f.innerHTML = `<legend>${title}</legend>`;
  host.append(f);
  return f;
}
export function button(host, text, fn, lv) {
  const b = document.createElement("button");
  b.className = "btn"; b.type = "button"; b.innerHTML = text;
  if (lv) b.dataset.lv = lv;
  b.addEventListener("click", fn);
  host.append(b);
  return b;
}
/** Segmented buttons. */
export function seg(el, get, set) {
  const sync = () => { for (const b of el.children) b.setAttribute("aria-pressed", b.dataset.v === String(get())); };
  el.addEventListener("click", (e) => { const b = e.target.closest("button"); if (b) { set(b.dataset.v); sync(); } });
  items.push(sync);
}
export function syncAll() {
  for (const f of items) f();
  for (const el of document.querySelectorAll("[data-lv]")) el.hidden = !shows(el.dataset.lv, S.lv);
}
export const deg = (v) => `${Math.round(v)}°`;
export const f3 = (v) => v.toFixed(3);
/** Pick text by level: byLevel([hs, ug, grad, postdoc]); missing entries reuse the previous one. */
export const byLevel = (a) => { for (let i = S.lv - 1; i >= 0; i--) if (a[i]) return a[i]; return a.find(Boolean); };
