// A tiny TeX-to-MathML converter covering what the formulas tab needs. Browsers lay out MathML
// themselves, so there is no maths library to download.
//   \frac{}{} \sqrt{} _ ^ {} \text{} \t{name}{body} (a term that can be highlighted), greek, operators
const SYM = {
  alpha: "α", beta: "β", nu: "ν", mu: "μ", tau: "τ", theta: "θ", delta: "δ", Delta: "Δ", epsilon: "ε", lambda: "λ", rho: "ρ",
  phi: "φ", pi: "π", to: "→", approx: "≈", equiv: "≡", times: "×", cdot: "·", pm: "±", sum: "∑", le: "≤", dagger: "†", ne: "≠",
  gg: "≫", ll: "≪", infty: "∞", langle: "⟨", rangle: "⟩", ast: "*",
};
const FN = ["sin", "cos", "tan", "Re", "Im", "diag", "exp"];
const OPS = "=+-−→≈≡×·±∑≤≠≫≪()[]|,<>⟨⟩*/†";

export function tex(src, block = true) {
  let i = 0;
  const atom = () => {
    const c = src[i];
    if (c === "{") { i++; const r = row("}"); i++; return r; }
    if (c === "\\") {
      const m = /^\\([a-zA-Z]+|.)/.exec(src.slice(i));
      i += m[0].length;
      const k = m[1];
      if (k === "frac") return `<mfrac>${atom()}${atom()}</mfrac>`;
      if (k === "sqrt") return `<msqrt>${atom()}</msqrt>`;
      if (k === "bar") return `<mover accent="true">${atom()}<mo stretchy="false">¯</mo></mover>`;
      if (k === "tilde") return `<mover accent="true">${atom()}<mo stretchy="false">˜</mo></mover>`;
      if (k === "text") { const e = src.indexOf("}", i), t = src.slice(i + 1, e); i = e + 1; return `<mtext>${t}</mtext>`; }
      if (k === "t") { const e = src.indexOf("}", i), t = src.slice(i + 1, e); i = e + 1; return `<mrow class="term" data-term="${t}">${atom()}</mrow>`; }
      if (k === "matrix") {
        i++; const cells = []; let r = [];
        while (src[i] !== "}") {
          r.push(row("&;}"));
          if (src[i] !== "&") { cells.push(r); r = []; }
          if (src[i] !== "}") i++;
        }
        i++;
        return `<mrow><mo>(</mo><mtable>${cells.map((q) => `<mtr>${q.map((d) => `<mtd>${d}</mtd>`).join("")}</mtr>`).join("")}</mtable><mo>)</mo></mrow>`;
      }
      if (k === ",") return '<mspace width="0.2em"></mspace>';
      if (k === ";" || k === "quad") return '<mspace width="1em"></mspace>';
      if (FN.includes(k)) return `<mi>${k}</mi><mspace width="0.12em"></mspace>`;
      const s = SYM[k] || k;
      return OPS.includes(s) ? `<mo${s === "∑" ? ' movablelimits="false"' : "⟨⟩".includes(s) ? ' stretchy="false"' : ""}>${s}</mo>` : `<mi>${s}</mi>`;
    }
    i++;
    if (/[0-9.]/.test(c)) { let n = c; while (/[0-9.]/.test(src[i] || "")) n += src[i++]; return `<mn>${n}</mn>`; }
    if (OPS.includes(c)) return `<mo${"()[]|⟨⟩".includes(c) ? ' stretchy="false"' : ""}>${c === "-" ? "−" : c}</mo>`;
    return `<mi>${c}</mi>`;
  };
  const row = (stop) => {
    let out = "";
    while (i < src.length && !stop.includes(src[i])) {
      if (src[i] === " ") { i++; continue; }
      const big = src.startsWith("\\sum", i);
      let b = atom(), lo, hi;
      // A function name returns two nodes; scripts belong to the name
      const cut = b.startsWith("<mi>") && b.endsWith("</mspace>") ? b.indexOf("<mspace") : -1, tail = cut > 0 ? b.slice(cut) : "";
      if (cut > 0) b = b.slice(0, cut);
      while (src[i] === "_" || src[i] === "^") { const u = src[i++] === "^"; while (src[i] === " ") i++; if (u) hi = atom(); else lo = atom(); }
      if (lo && hi) b = big ? `<munderover>${b}${lo}${hi}</munderover>` : `<msubsup>${b}${lo}${hi}</msubsup>`;
      else if (lo) b = big ? `<munder>${b}${lo}</munder>` : `<msub>${b}${lo}</msub>`;
      else if (hi) b = `<msup>${b}${hi}</msup>`;
      out += b + tail;
    }
    return `<mrow>${out}</mrow>`;
  };
  return `<math${block ? ' display="block"' : ""}>${row("")}</math>`;
}
