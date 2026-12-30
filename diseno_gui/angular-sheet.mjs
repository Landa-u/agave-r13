// hoja Angular como tercer bloque de Properties (nota 14): magnitudes de StaticAnalysis.cpp, ejes y marcas de GuiRadial.cpp
import { emit, card, row, table, tag } from "./flat-kit.mjs";

const bt = (t, o = {}) => `<span class="btn${o.on ? " on" : ""}" style="${o.off ? "opacity:.4" : ""}">${t}</span>`;
const sel = (v, w = 90) => `<span class="field" style="min-width:${w}px">${v} ▾</span>`;
const line = (...x) => `<div style="margin:7px 0;display:flex;gap:8px;align-items:center;flex-wrap:wrap">${x.join("")}</div>`;
const sub = (t) => `<div class="k" style="margin:12px 0 3px">${t}</div>`;
const cap = (t) => `<div class="cap" style="margin:4px 0">${t}</div>`;
const say = (t) => `<p style="margin:0 0 6px;color:var(--ink)">${t}</p>`;
const eq = (t, c = "") => `<div style="background:var(--raised);border:1px solid var(--line);border-radius:6px;padding:7px 10px;margin:6px 0;text-align:center"><span style="font:italic 15px 'DejaVu Serif',serif;color:var(--ink)">${t}</span>${c ? `<div class="cap">${c}</div>` : ""}</div>`;
const na = '<span class="cap" style="font-size:14px">—</span>';
const bad = (t) => `<span class="bad">${t}</span>`;
// propiedad y valor
const pv = (rows) => `<table style="table-layout:fixed;margin:4px 0"><colgroup><col style="width:56%"><col></colgroup>${rows.map(([p, v, u = ""]) => `<tr><td>${p}</td><td class="n">${v}${u ? ` <span class="cap">${u}</span>` : ""}</td></tr>`).join("")}</table>`;
const f6 = (v) => (v !== 0 && (Math.abs(v) < 1e-3 || Math.abs(v) >= 1e6) ? v.toExponential(5) : v === 0 ? "0.00000" : v.toPrecision(6));
const why = (t) => `<p class="cap" style="border-left:3px solid var(--amber);padding-left:8px;margin:6px 0">${t}</p>`;

// ---- modelo ilustrativo (bohr): F clásico en el origen + 1 protón cuántico
const slater = (N, z) => (r) => (N * z ** 3 / Math.PI) * Math.exp(-2 * z * r);
const core = slater(2, 8.7), val = slater(8, 1.75);
const rhoE = (r) => core(r) + val(r);
const gauss = (r) => Math.exp(-((r - 1.73) ** 2) / (2 * 0.2 ** 2));
const H = 0.001, RMAX = 14;
let norm = 0; for (let r = H; r < RMAX; r += H) norm += 4 * Math.PI * r * r * gauss(r) * H;
const rhoP = (r) => gauss(r) / norm;
function stats(f) {
  let N = 0, m1 = 0, m2 = 0, mr = 0, rr = 0, ms = 0, rs = 0; const cum = [];
  for (let r = H; r < RMAX; r += H) {
    const s = 4 * Math.PI * r * r * f(r);
    N += s * H; m1 += s * r * H; m2 += s * r * r * H; cum.push(N);
    if (f(r) > mr) { mr = f(r); rr = r; }
    if (s > ms) { ms = s; rs = r; }
  }
  const mean = m1 / N, r2 = m2 / N;
  return { N, mean, r2, sig: Math.sqrt(r2 - mean * mean), r999: cum.findIndex((c) => c >= 0.999 * N) * H, rrho: rr <= 2 * H ? 0 : rr, rrad: rs };
}
const E = stats(rhoE), P = stats(rhoP);

// ---- gráfica: eje y lineal o en 8 décadas; marcas con letra, cada rótulo en su propio renglón
function plot({ f, st, title, unit, log, dist, color, spin }) {
  const w = 326, h = 196, L = 46, R = 8, T = 50, B = 30;
  const g = dist ? (r) => 4 * Math.PI * r * r * f(r) : f;
  const xmax = 1.25 * st.r999, xs = Array.from({ length: 241 }, (_, i) => Math.max(1e-4, (i / 240) * xmax));
  const hi = Math.max(...xs.map(g)), lo = hi * 1e-8;
  const X = (r) => L + (w - L - R) * r / xmax;
  const Y = (v) => T + (h - T - B) * (1 - Math.min(1, Math.max(0, log ? (Math.log10(Math.max(v, lo)) - Math.log10(lo)) / 8 : v / hi)));
  let o = `<svg width="${w}" height="${h}" viewBox="0 0 ${w} ${h}"><text x="2" y="10" style="fill:var(--ink)">${title} / ${unit}</text>`;
  for (let i = 0; i <= 4; i++) {
    const v = log ? lo * 10 ** (2 * i) : (hi * i) / 4, x = (xmax * i) / 4;
    o += `<path d="M${L} ${Y(v)}H${w - R}" stroke="var(--line)" stroke-width=".7"/><text x="${L - 4}" y="${Y(v) + 3}" text-anchor="end">${log ? v.toExponential(0).replace("e+", "e") : +v.toPrecision(3)}</text>`;
    o += `<text x="${X(x)}" y="${h - B + 13}" text-anchor="middle">${x.toPrecision(3)}</text>`;
  }
  [["⟨r⟩", st.mean], ["máx", dist ? st.rrad : st.rrho], ["r99.9", st.r999]].sort((a, b) => a[1] - b[1]).forEach(([t, r], i) => {
    const y = 22 + i * 9, right = X(r) > w - 60;
    o += `<path d="M${X(r)} ${y - 4}V${h - B}" stroke="var(--amber)" stroke-width=".9" stroke-dasharray="3 3"/><text x="${X(r) + (right ? -3 : 3)}" y="${y}" text-anchor="${right ? "end" : "start"}" style="fill:var(--amber)">${t}</text>`;
  });
  const path = (fn) => xs.map((r, i) => `${i ? "L" : "M"}${X(r).toFixed(1)} ${Y(fn(r)).toFixed(1)}`).join("");
  if (spin) o += `<path d="${path((r) => g(r) / 2)}" fill="none" stroke="var(--green)" stroke-width="1.1"/><path d="${path((r) => g(r) / 2)}" fill="none" stroke="var(--new)" stroke-width="1.1" stroke-dasharray="4 3"/>`;
  o += `<path d="${path(g)}" fill="none" stroke="var(--${color})" stroke-width="2"/>`;
  return o + `<text x="${(L + w - R) / 2}" y="${h - 3}" text-anchor="middle">r / bohr</text></svg>`;
}
const curves = (f, st, color, spin) => `<div style="display:flex;gap:6px;flex-wrap:wrap">${plot({ f, st, title: "ρ̄(r)", unit: "bohr⁻³", log: true, color, spin })}${plot({ f, st, title: "4πr²ρ̄(r)", unit: "bohr⁻¹", dist: true, color, spin })}</div>`
  + (spin ? cap('<span style="color:var(--accent)">━</span> total &nbsp; <span style="color:var(--green)">━</span> α &nbsp; <span style="color:var(--new)">┅</span> β (capa cerrada: α y β coinciden)') : "");
const radialValues = (st) => pv([
  ["Distancia radial media ⟨r⟩", f6(st.mean), "bohr"], ["Desviación estándar radial σ<sub>r</sub>", f6(st.sig), "bohr"],
  ["Radio de máxima densidad", f6(st.rrho), "bohr"], ["Radio de máxima densidad radial", f6(st.rrad), "bohr"], ["Radio del 99.9 % de la densidad", f6(st.r999), "bohr"]]);

// ---- barras
const LC = ["accent", "proton", "green", "amber", "new", "muted"], LN = ["s", "p", "d", "f", "g", "resto"];
const bar = (v, h = 14) => `<div style="display:flex;height:${h}px;border:1px solid var(--line);border-radius:4px;overflow:hidden;background:var(--card)">${v.map((x, i) => `<span style="width:${x}%;background:var(--${LC[i]})"></span>`).join("")}</div>`;
const legend = `<div class="cap" style="margin:4px 0">${LN.map((t, i) => `<span style="white-space:nowrap"><span style="display:inline-block;width:9px;height:9px;background:var(--${LC[i]})"></span> ${t}</span>`).join(" &nbsp; ")}</div>`;
const orbRows = (rows) => `<table style="table-layout:fixed;margin:4px 0"><colgroup><col style="width:26%"><col style="width:44%"><col></colgroup><tr><th>ORBITAL</th><th>PESO POR l</th><th>LECTURA</th></tr>${rows.map(([n, info, v, t]) => `<tr><td><b>${n}</b><div class="cap">${info}</div></td><td>${v ? bar(v) : na}</td><td>${t}</td></tr>`).join("")}</table>`;
// dos barras apiladas de la misma T
const split = (parts, total) => `<div style="display:flex;height:22px;border:1px solid var(--line);border-radius:4px;overflow:hidden;margin:3px 0">${parts.map(([n, v, c]) => `<span style="width:${(100 * v) / total}%;background:var(--${c});color:var(--card);font:700 11px system-ui;padding:3px 4px;white-space:nowrap;overflow:hidden">${(100 * v) / total > 12 ? n : ""}</span>`).join("")}</div>`;
const kinetic = (T, ang, rad, w, p) => cap("Por dirección del movimiento") + split([["angular", ang, "accent"], ["radial", rad, "green"]], T)
  + pv([["Energía cinética angular (componente física)", f6(ang), "Eh"], ["Energía cinética radial (total − angular)", f6(rad), "Eh"]])
  + cap("Por origen de la energía") + split(p === null ? [["Weizsäcker", w, "amber"]] : [["Weizsäcker", w, "amber"], ["Pauli", p, "new"]], T)
  + pv([["Energía cinética de Weizsäcker", f6(w), "Eh"], ["Energía cinética de Pauli/Fermi", p === null ? na : f6(p), p === null ? "" : "Eh"], ["<b>Energía cinética total T</b>", `<b>${f6(T)}</b>`, "Eh"]]);

const g = (n, q, body) => card(`${n} · ${q}`, body, "0 0 706px");
const side = (t, body) => card(t, body, 1);

// ---- 0. dónde está
const where = row(card("PROPERTIES · tres bloques plegables", ["▸ Energías de enlace", "▸ Correlación (MP2)", "▾ Estructura espacial (Angular)"].map((t) => `<div style="border:1px solid var(--line);border-radius:6px;margin:5px 0;padding:5px 9px;background:var(--raised);color:var(--ink);font-weight:700">${t}</div>`).join("") + cap("Angular deja de ser pestaña del constructor. Aquí no se eligen parámetros ni se listan pasos: lmax y tolerancias se fijan en MÉTODO; el avance se sigue en Telemetry, que no edita nada."), 1));

// ---- cabecera
const req = (ok, t) => `<div style="margin:2px 0"><span class="${ok ? "ok" : "bad"}">${ok ? "✓" : "✕"}</span> ${t}</div>`;
const head = (run, cancel) => line(bt("Calcular", { on: !run, off: run }), bt("Cancelar", { off: !cancel }));
const header = row(
  g("▾ ESTRUCTURA ESPACIAL (ANGULAR)", "cabecera " + tag.i,
    `<div style="font:700 17px system-ui;color:var(--ink);margin:2px 0 8px">¿Dónde está cada partícula y qué forma tiene?</div>`
    + `<div style="border:1px solid var(--line);border-radius:6px;padding:7px 10px"><div class="k">Requisito: un solo núcleo clásico (es el origen), más protones cuánticos</div>${req(true, "Núcleos clásicos: 1 (F)")}${req(true, "SCF convergido, no periódico, T = 0")}</div>`
    + line(bt("Calcular", { on: true }), bt("Cancelar", { off: true }), '<span class="cap">lmax 4 · tolerancia de malla 1.0e-5 (se fijan en MÉTODO)</span>')
    + line('<span class="k">Partícula</span>', sel("Electrones · ELECTRON_0", 190), '<span class="cap">un selector para los cinco grupos</span>')),
  side("ESTADOS", sub("Sin SCF") + req(false, "SCF convergido") + head(true) + cap("Sin grupos ni valores hasta calcular.")
    + sub("Sistema no admitido (H₂O con núcleos clásicos)") + req(false, "Núcleos clásicos: 3; se admite exactamente 1") + head(true)
    + sub("Calculando") + head(true, true) + cap("Malla principal → malla de control. La molécula se puede seguir rotando. El avance está en Telemetry.")));

// ---- 1. distancia
const dist = row(
  g("1", "¿A QUÉ DISTANCIA?", say("A qué distancia del núcleo está la partícula y cuánto se extiende.")
    + eq("ρ̄(r) = (1/4π) ∫ρ dΩ &nbsp;·&nbsp; ⟨r⟩ = (1/N) ∫ρ r dV &nbsp;·&nbsp; σ<sub>r</sub> = √(⟨r²⟩ − ⟨r⟩²)")
    + line('<span class="cap">☑ log ρ̄</span>', sel("bohr", 50)) + curves(rhoE, E, "accent", true)
    + cap("Izquierda: densidad a la distancia r (escala log, ocho décadas). Derecha: cuánta partícula hay en la capa de radio r; el área es N.") + radialValues(E)),
  side("SELECTOR EN PROTON_1", say("El protón está lejos del núcleo: la densidad radial tiene un pico fuera del origen.") + line('<span class="cap">☑ log ρ̄</span>', sel("bohr", 50))
    + plot({ f: rhoP, st: P, title: "4πr²ρ̄(r)", unit: "bohr⁻¹", dist: true, color: "proton" }) + radialValues(P)
    + why("Las distancias salen de la malla molecular y valen. La curva es un promedio sobre esferas centradas en el núcleo: si no integra a N, se marca en «¿Me puedo fiar?».")));

// ---- 2. forma
const lrow = (n, v, pct) => [n, `${f6(v)} <span class="cap">bohr⁻³ · ${pct}</span>`];
const shape = row(
  g("2", "¿QUÉ FORMA TIENEN LOS ORBITALES?", say("De qué tipo es cada orbital visto desde el núcleo: los pesos son fracciones de una partícula y suman 1.")
    + eq("w<sub>l</sub> = Σ<sub>m</sub> ∫ |⟨Y<sub>lm</sub>|φ⟩<sub>Ω</sub>|² r² dr", "resto = l &gt; lmax")
    + legend + orbRows([
      ["1", "ocupado · −26.2946 Eh · 2 e⁻", [100, 0, 0, 0, 0, 0], "1: 100 % s"],
      ["2", "ocupado · −1.60075 Eh · 2 e⁻", [89, 10, 0.8, 0.2, 0, 0], "2: 89 % s"],
      ["3", "ocupado · −0.768012 Eh · 2 e⁻", [3, 96, 0.7, 0.3, 0, 0], "3: 96 % p"],
      ["4–5", "HOMO, degenerado · −0.650344 Eh · 4 e⁻", [0, 99, 0.8, 0.2, 0, 0], "4–5: 99 % p"],
      ["6", "LUMO · 0.128450 Eh · 0 e⁻", [61, 31, 6, 1, 0, 1], "6: 61 % s, 31 % p"],
    ]) + cap("Degenerados en una fila con pesos promediados. La lectura nombra el l dominante; si no llega al 75 %, los dos mayores.")
    + sub("Composición l de la densidad") + say("Reparte ∫ρ² entre los armónicos esféricos. No cuenta electrones: ρ² pesa las zonas densas.")
    + eq("∫ρ² dV = Σ<sub>l</sub> w<sub>l</sub>[ρ] + resto") + bar([99.2, 0.55, 0.2, 0.04, 0.008, 0.002], 18)
    + pv([lrow("l = 0 (s)", 172.318, "99.20 %"), lrow("l = 1 (p)", 0.955410, "0.55 %"), lrow("l = 2 (d)", 0.347420, "0.20 %"), lrow("l = 3 (f)", 0.0694835, "0.04 %"), lrow("l = 4 (g)", 0.0138967, "0.008 %"), lrow("resto (l &gt; lmax)", 0.00347418, "0.002 %"), ["<b>∫ρ²</b>", `<b>${f6(173.708)}</b> <span class="cap">bohr⁻³</span>`]])
    + cap("▸ Por espín (α, β): los mismos l; no suman el total, falta el término cruzado 2∫ρ<sub>α</sub>ρ<sub>β</sub>.")),
  side("SELECTOR EN PROTON_1 · SIN Y<sub>lm</sub> FIABLE", say("Este protón no está en el núcleo: su forma vista desde ahí no se puede resolver.")
    + orbRows([["1", "HOMO · 1 p⁺", null, "1: —"], ["2", "LUMO · 0 p⁺", null, "2: —"]])
    + pv([["l = 0 (s)", na], ["l = 1 (p)", na], ["l = 2 (d)", na], ["l = 3 (f)", na], ["l = 4 (g)", na], ["resto (l &gt; lmax)", na], ["∫ρ²", na]])
    + why("La descomposición usa una sola malla centrada en el núcleo. Un protón localizado a 1.73 bohr es demasiado estrecho para ella: la malla no integra a N, así que los pesos no son Y<sub>lm</sub> fiables y no se muestra ningún número. No significa que valgan cero.")
    + cap("Falta una traslación exacta de la base al origen (método analítico, sin construir).")));

// ---- 3. movimiento
const mom = (L2, l2) => sub("Momento angular") + eq("⟨L²⟩ = Σ<sub>i</sub>⟨l<sub>i</sub>²⟩ + Σ<sub>σ,k</sub> Tr[(P<sup>σ</sup>A<sub>k</sub>)²]", "L total respecto al núcleo; 0 es puramente s")
  + pv([["⟨L²⟩ global", L2 === null ? na : f6(L2), L2 === null ? "" : "ħ²"], ["Suma de ⟨lᵢ²⟩ individuales", f6(l2), "ħ²"]]);
const move = row(
  g("3", "¿CÓMO SE MUEVE?", say("Cuánta energía de movimiento tiene, qué parte es de giro alrededor del núcleo y qué parte la impone la antisimetría.")
    + eq("T = T<sub>ang</sub> + T<sub>rad</sub> = T<sub>W</sub> + T<sub>P</sub>", "T<sub>ang</sub> = (1/2m) Σ P<sub>μν</sub> ∫(r×∇φ<sub>μ</sub>)·(r×∇φ<sub>ν</sub>)/r² dV &nbsp;·&nbsp; T<sub>W</sub> = ∫|∇ρ|²/(8mρ) dV")
    + kinetic(100.042, 7.61208, 92.4299, 89.3517, 10.6903) + mom(1.45210, 10.5823)),
  side("H CUÁNTICO (HARTREE) · HYDROGEN_1", say("Aquí faltan dos valores.") + kinetic(0.0150120, 0.00981200, 0.00520000, 0.0150120, null) + mom(null, 107.83)
    + why("Cada H cuántico es un bloque de una sola partícula en un producto de Hartree, sin antisimetría. La energía de Pauli no está definida para él, y la fórmula de ⟨L²⟩ es la de un determinante de Slater: el código no escribe ninguna de las dos.")
    + cap("Σ⟨lᵢ²⟩ grande no indica giro rápido: el H está lejos del origen.")));

// ---- 4. deformación
const qn = [-0.18, -0.18, 0.36], aniso = Math.hypot(...qn) / E.r2;
const q3 = `<table style="width:auto;margin:4px auto"><tr><th></th><th class="n">x</th><th class="n">y</th><th class="n">z</th></tr>${["x", "y", "z"].map((n, i) => `<tr><td><b>${n}</b></td>${[0, 1, 2].map((j) => `<td class="n" style="min-width:100px">${f6(i === j ? 10 * qn[i] : 0)}</td>`).join("")}</tr>`).join("")}</table>`;
const shapeD = row(
  g("4", "¿ESTÁ DEFORMADA?", say("Hacia dónde se desplaza la nube y cuánto se aparta de una esfera (sin carga; depende del origen, el núcleo).")
    + eq("d<sub>k</sub> = ∫ρ r<sub>k</sub> dV &nbsp;·&nbsp; Q<sub>kl</sub> = ∫ρ (3r<sub>k</sub>r<sub>l</sub> − r²δ<sub>kl</sub>) dV &nbsp;·&nbsp; a = √(Σ q<sub>kl</sub>²) / ⟨r²⟩, q = Q/N")
    + pv([["Dipolo &nbsp; x · y · z", `${f6(0)} · ${f6(0)} · ${f6(1.01247)}`, "bohr"]]) + cap("Cuadrupolo Q<sub>kl</sub> / bohr²") + q3
    + pv([["Anisotropía cuadrupolar a", f6(aniso), "sin unidad"]])),
  side("CÓMO SE LEE", pv([["a = 0", "esfera"], ["Q<sub>zz</sub> &gt; 0", "alargada en z"], ["Q<sub>zz</sub> &lt; 0", "achatada en z"], ["d<sub>z</sub> ≠ 0", "desplazada hacia +z o −z"]])
    + why("Un protón lejos del núcleo da un dipolo y un cuadrupolo grandes solo por su posición: se miden desde el núcleo, no desde el centro del protón.")));

// ---- 5. fiar
const fold = (t, open, body = "") => `<div style="border:1px solid var(--line);border-radius:6px;margin:6px 0"><div style="padding:6px 9px;background:var(--raised);color:var(--ink);font-weight:700">${open ? "▾" : "▸"} ${t}</div>${open ? `<div style="padding:8px 10px">${body}</div>` : ""}</div>`;
const fails = (rows) => table(["TÉRMINO QUE FALLA", "CAMBIO", "TOLERANCIA"], rows, [1, 2]);
const trust = row(
  g("5", "¿ME PUEDO FIAR?", fold('Electrones: <span class="ok">todos los términos pasan</span>', false)
    + cap("Plegado por defecto; el encabezado dice el veredicto. Al fallar algo, el encabezado cambia a ámbar y los valores afectados van en rojo en su grupo.")),
  side("DESPLEGADO · PROTON_1", say("Si la integración numérica es de fiar; no son resultados físicos.") + eq("cambio = |malla principal − malla de control| ≤ tolerancia")
    + fold(`${bad("Algunos términos no pasan")}`, true,
      pv([["N en la malla molecular", f6(1), "partículas"], [bad("Residuo de norma, un centro |∫4πr²ρ̄ dr − N|"), bad(f6(0.00312457)), "partículas"], ["T en la malla − T", f6(7.2e-9), "Eh"], ["Residuo radial + angular − T", f6(3.3e-9), "Eh"]])
      + fails([["Residuo de norma, un centro", "4.1e-4", "1.0e-5"], ["Radio de máxima densidad radial", "3.8e-2", "2.3e-2"], ["Peso Y<sub>lm</sub> l = 4", "2.7e-4", "1.0e-5"]])
      + cap("Cada fila con su propia tolerancia: la general, o el paso de malla en las posiciones (máximos y r99.9). Los dos residuos además deben ser menores que la general."))));

const missing = row(
  card("AÚN NO LO CALCULA O NO LO MUESTRA EL CÓDIGO", `<ul>
    <li>Requisito del núcleo antes de calcular: hoy solo se rechaza al pulsar Calcular ${tag.g}.</li>
    <li>Un selector de partícula para todo el bloque: hoy solo lo tiene la gráfica radial ${tag.g}.</li>
    <li>σ<sub>r</sub>, ⟨r⟩ y máximos bajo las curvas; densidad en log por defecto; rótulos en renglones separados (hoy dos renglones alternos) ${tag.g}.</li>
    <li>Barras s–g y su lectura en texto; barra y porcentajes de ∫ρ²; ∫ρ² está calculado, los porcentajes no ${tag.g}.</li>
    <li>«—» en los pesos por orbital del protón: hoy solo se oculta en la tabla de observables; la de orbitales enseña números en rojo ${tag.g}.</li>
    <li>Barras de T, fórmulas visibles, cuadrupolo 3×3, dipolo en una fila, 6 cifras, textos en español, grupo plegado con la lista de fallos ${tag.g}.</li>
    <li>⟨L²⟩ y T de Pauli del H cuántico: el motor no los escribe ${tag.m}.</li>
    <li>Y<sub>lm</sub> de una partícula fuera del núcleo: falta el método analítico ${tag.m}.</li></ul>`),
  card("FUERA DE LA HOJA", `<p class="cap">Contactos (α-β y entre especies): van con los campos de densidad; el código aún los pone en la tabla de Angular. «Átomo de origen» eliminado. ⟨r²⟩, T en malla y la estimación radial independiente quedan en el .csv. Los grupos de protones (ANGULAR_CLUSTERS, solo por .inp) no se dibujan.</p>
    <p>${tag.i} sistema F (núcleo clásico) + 1 protón cuántico; las cifras y curvas son un modelo, no salida de AGAVE. El caso HYDROGEN_1 es otro sistema.</p>`));

emit("angular-sheet", {
  fig: "Fig A1", corner: "CONSTRUCTOR · PROPERTIES · ANGULAR",
  title: "Angular: tercer bloque de Properties, ordenado por preguntas",
  lead: "Cada grupo abre con una frase y su fórmula; los valores van como propiedad y valor con 6 cifras. A la derecha, los casos en que algo cambia o no se puede calcular.",
  body: `<h2>Dónde está</h2>${where}<h2>El bloque</h2>${header}${dist}${shape}${move}${shapeD}${trust}<h2>Anotaciones</h2>${missing}`,
});
