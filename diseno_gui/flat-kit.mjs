// hojas planas autocontenidas (el kit iso de anatomy no está en este equipo); colores de Theme.cpp
import { writeFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
const HERE = dirname(fileURLToPath(import.meta.url));

const CSS = `
:root{--page:#0B0E14;--card:#12161F;--panel:#181D29;--raised:#1F2533;--line:#2b3347;--ink:#D6DAE3;--text:#97a0b4;--muted:#6f788d;
--accent:#4FC3F7;--amber:#F5A524;--green:#3DDC97;--red:#FF5C5C;--proton:#F06BB0;--new:#c79bff}
:root[data-theme=light]{--page:#f6e7da;--card:#fdf1e6;--panel:#fff7ef;--raised:#fffaf4;--line:#dcc3b0;--ink:#3b2a25;--text:#6b5448;--muted:#765f50;
--accent:#ad4413;--amber:#855307;--green:#1b7348;--red:#c0202f;--proton:#c2185b;--new:#6d28a8}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--text);font:13px/1.45 system-ui,"DejaVu Sans",sans-serif}
.sheet{width:1240px;margin:24px auto;background:var(--card);border:1px solid var(--line);padding:22px 26px}
.top{display:flex;justify-content:space-between;font:11px ui-monospace,monospace;letter-spacing:.12em;color:var(--muted)}
h1{color:var(--ink);font-size:21px;margin:18px 0 4px}
h2{color:var(--ink);font-size:16px;margin:30px 0 4px;border-top:1px solid var(--line);padding-top:16px}
h3{color:var(--ink);font-size:12px;letter-spacing:.1em;margin:0 0 8px;border-bottom:1px solid var(--line);padding-bottom:5px}
p{margin:0 0 10px}
.row{display:flex;gap:10px;align-items:stretch;margin-bottom:10px}
.c{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:11px 12px;min-width:0}
.tabs{display:flex;gap:4px;border-bottom:1px solid var(--line);margin:8px 0 10px}
.tabs span{padding:5px 14px;border:1px solid var(--line);border-bottom:0;border-radius:6px 6px 0 0;font-size:12px}
.tabs span.on{background:var(--raised);color:var(--accent);font-weight:700}
table{border-collapse:collapse;width:100%}
td,th{padding:4px 6px;text-align:left;vertical-align:top;border-bottom:1px solid var(--line)}
th{font-size:10px;letter-spacing:.08em;color:var(--muted);font-weight:600}
td.n,th.n{text-align:right;font-family:ui-monospace,monospace;white-space:nowrap}
td b,.k{color:var(--ink);font-weight:600}
.pill{display:inline-block;border:1px solid currentColor;border-radius:10px;padding:0 8px;font-size:11px;font-weight:700;white-space:nowrap}
.ok{color:var(--green)}.wait{color:var(--amber)}.bad{color:var(--red)}.na{color:var(--muted)}
.tag{display:inline-block;border-radius:3px;padding:0 4px;font:700 9px ui-monospace,monospace;vertical-align:1px;margin-left:4px;white-space:nowrap}
.tag.m{background:var(--new);color:var(--card)}.tag.g{border:1px solid var(--new);color:var(--new)}.tag.p{border:1px dashed var(--amber);color:var(--amber)}
.tag.i{border:1px solid var(--muted);color:var(--muted)}
.hero{font:600 25px ui-monospace,monospace;color:var(--accent)}
.cap{font-size:11px;color:var(--muted)}
.tip{background:var(--raised);border:1px solid var(--accent);border-radius:5px;padding:6px 9px;font-size:11.5px;color:var(--ink);margin-top:8px}
.tip:before{content:"ayuda al pasar el cursor";display:block;font-size:9px;letter-spacing:.1em;color:var(--muted)}
ul{margin:4px 0;padding-left:18px}li{margin-bottom:4px}
.btn{display:inline-block;border:1px solid var(--line);background:var(--raised);border-radius:5px;padding:3px 9px;font-size:11.5px;color:var(--ink);white-space:nowrap}
.btn.on{border-color:var(--accent);color:var(--accent);font-weight:700}
.field{display:inline-block;border:1px solid var(--line);background:var(--card);border-radius:4px;padding:2px 7px;font:11.5px ui-monospace,monospace;color:var(--ink);white-space:nowrap}
svg{display:block;overflow:visible}
svg text{font:10px ui-monospace,monospace;fill:var(--text)}
`;

export const tag = {
  m: '<span class="tag m">MOTOR</span>',     // dato que hoy no se escribe
  g: '<span class="tag g">GUI</span>',       // el dato existe, falta mostrarlo
  p: '<span class="tag p">PROPUESTO</span>', // umbral o regla que no existe
  i: '<span class="tag i">ILUSTRATIVO</span>',
};
export const pill = (s) => ({ ok: '<span class="pill ok">✓ Cumple</span>', wait: '<span class="pill wait">… Aún no</span>', bad: '<span class="pill bad">✕ No cumple</span>', na: '<span class="pill na">– Sin dato</span>' })[s];
export const card = (title, body, flex = 1, extra = "") => `<div class="c" style="flex:${flex};${extra}">${title ? `<h3>${title}</h3>` : ""}${body}</div>`;
export const row = (...c) => `<div class="row">${c.join("")}</div>`;
export const table = (head, rows, num = []) => `<table><tr>${head.map((h, i) => `<th${num.includes(i) ? ' class="n"' : ""}>${h}</th>`).join("")}</tr>${rows.map((r) => `<tr>${r.map((v, i) => `<td${num.includes(i) ? ' class="n"' : ""}>${v}</td>`).join("")}</tr>`).join("")}</table>`;

// gráfica de líneas; log: eje en décadas
export function chart({ w, h, series, log = false, ref, marks = [], band, xlabel, x, yfmt, lo, hi }) {
  const L = 46, R = 8, T = 16, B = 26;
  const tr = (v) => (log ? Math.log10(Math.max(v, 1e-16)) : v);
  const n = Math.max(...series.map((s) => s.v.length));
  const xs = x ?? Array.from({ length: n }, (_, i) => i + 1);
  const all = series.flatMap((s) => s.v.filter((v) => v !== null).map(tr)).concat(ref === undefined ? [] : [tr(ref)], band ? band.map(tr) : []);
  let a = lo ?? Math.min(...all), b = hi ?? Math.max(...all);
  if (log) { a = Math.floor(a); b = Math.ceil(b); } else { const m = (b - a) * 0.08 || 1; if (lo === undefined) a -= m; if (hi === undefined) b += m; }
  const X = (v) => L + ((v - xs[0]) / (xs[n - 1] - xs[0] || 1)) * (w - L - R);
  const Y = (v) => T + (1 - (tr(v) - a) / (b - a)) * (h - T - B);
  const Yt = (t) => T + (1 - (t - a) / (b - a)) * (h - T - B);
  let o = `<svg width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">`;
  const step = log ? Math.max(1, Math.round((b - a) / 5)) : (b - a) / 4;
  for (let t = a; t <= b + 1e-9; t += step) {
    const lab = log ? `1e${Math.round(t)}` : yfmt ? yfmt(t) : t.toPrecision(3);
    o += `<path d="M${L} ${Yt(t)}H${w - R}" stroke="var(--line)" stroke-width=".7"/><text x="${L - 4}" y="${Yt(t) + 3}" text-anchor="end">${lab}</text>`;
  }
  if (band) o += `<rect x="${L}" y="${Y(band[1])}" width="${w - L - R}" height="${Y(band[0]) - Y(band[1])}" fill="var(--accent)" opacity=".13"/>`;
  for (const m of marks) o += `<path d="M${X(m)} ${T}V${h - B}" stroke="var(--amber)" stroke-width=".8" stroke-dasharray="2 3"/>`;
  if (ref !== undefined) o += `<path d="M${L} ${Y(ref)}H${w - R}" stroke="var(--ink)" stroke-width="1.3" stroke-dasharray="6 4"/>`;
  series.forEach((s) => {
    const pts = s.v.map((v, i) => (v === null ? null : [X(xs[i]), Y(v)]));
    let d = "", pen = "M";
    pts.forEach((p) => { if (!p) { pen = "M"; return; } d += pen + p[0].toFixed(1) + " " + p[1].toFixed(1); pen = "L"; });
    o += `<path d="${d}" fill="none" stroke="${s.c}" stroke-width="1.7" ${s.dash ? 'stroke-dasharray="4 3"' : ""}/>`;
    if (n <= 12) pts.forEach((p) => p && (o += `<circle cx="${p[0]}" cy="${p[1]}" r="2.6" fill="${s.c}"/>`));
  });
  const k = n > 20 ? Math.ceil(n / 6) : 1;
  xs.forEach((v, i) => { if (i % k === 0) o += `<text x="${X(v)}" y="${h - B + 13}" text-anchor="middle">${+v.toFixed(2)}</text>`; });
  o += `<text x="${(L + w - R) / 2}" y="${h - 2}" text-anchor="middle">${xlabel}</text>`;
  let lx = L;
  series.forEach((s) => { if (!s.name) return; o += `<path d="M${lx} 7h14" stroke="${s.c}" stroke-width="2.5"/><text x="${lx + 18}" y="10">${s.name}</text>`; lx += 30 + s.name.length * 6.1; });
  return o + "</svg>";
}

export function emit(base, { fig, corner, title, lead, body }) {
  const theme = process.argv.includes("--light") ? "light" : "dark";
  const file = base + (theme === "light" ? "-light" : "") + ".html";
  writeFileSync(join(HERE, file), `<!doctype html><html lang="es" data-theme="${theme}"><head><meta charset="utf-8"><title>${title}</title><style>${CSS}</style></head><body><div class="sheet"><div class="top"><span>${fig}</span><span>${corner}</span></div><h1>${title}</h1><p>${lead}</p>${body}</div></body></html>`);
  console.log("wrote", file);
}
