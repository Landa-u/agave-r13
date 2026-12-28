import { emit, card, row, table, tag, chart, pill } from "./flat-kit.mjs";

// HOY: WinTDDFT.cpp (stub) y TDDFT.cpp (sin cálculo). Todo lo demás es propuesta. Kernel: ADFT::KernelMatrix (solo densidad)
const P = tag.p, I = tag.i;
const nm = (s) => `<span class="k">${s}</span>`;
const bt = (t, on) => `<span class="btn${on ? " on" : ""}">${t}</span>`;
const off = (t) => `<span style="opacity:.4">${bt(t)}</span>`;
const fl = (v) => `<span class="field">${v}</span>`;
const key = (k) => `<code style="font-size:10.5px">${k}</code>`;
const q = (t) => `<span title="${t}" style="display:inline-block;width:14px;height:14px;line-height:13px;text-align:center;border:1px solid var(--accent);color:var(--accent);border-radius:50%;font-size:10px;margin-left:5px;cursor:help">?</span>`;
const bar = (...b) => `<p style="display:flex;gap:6px;flex-wrap:wrap;margin:8px 0">${b.join("")}</p>`;
const sec = (t, open = true) => `<p class="cap" style="margin:10px 0 3px;letter-spacing:.1em;border-bottom:1px solid var(--line)">${open ? "▾" : "▸"} ${t}</p>`;
const tabs = `<div class="tabs" style="flex-wrap:wrap">${["SCF", "OPT", "MD", "Properties", "Post-SCF", "ADPT", "Frequencies", "RT-ADFT", "TD-DFT"].map((t) => `<span class="${t === "TD-DFT" ? "on" : ""}" style="padding:4px 7px">${t}</span>`).join("")}</div>`;
const ctl = (r) => table(["Control", "Valor", "Clave .inp " + P], r.map(([a, help, v, k]) => [nm(a) + q(help), fl(v), key(k)]));
const note = (s) => `<p class="cap" style="margin-top:8px">${s}</p>`;

// ---- ecuaciones (MathML), con nombre y número ----
const mi = (s) => `<mi>${s}</mi>`, mo = (s) => `<mo>${s}</mo>`, mn = (s) => `<mn>${s}</mn>`;
const r = (...a) => `<mrow>${a.join("")}</mrow>`;
const sub = (a, b) => `<msub>${a}${b}</msub>`, sup = (a, b) => `<msup>${a}${b}</msup>`, ss = (a, b, c) => `<msubsup>${a}${b}${c}</msubsup>`;
const frac = (a, b) => `<mfrac>${a}${b}</mfrac>`, sq = (a) => `<msqrt>${a}</msqrt>`;
const t = (s) => `<mtext>${s}</mtext>`;
const sum = (i) => `<munder><mo>∑</mo>${i}</munder>`;
const ia = r(mi("i"), mi("a")), jb = r(mi("j"), mi("b"));
const D = sub(mi("Δ"), ia), Dj = sub(mi("Δ"), jb), w = sub(mi("ω"), mi("n")), Z = sub(mi("Z"), r(jb, mo(","), mi("n")));
const eqs = {};
let ne = 0;
const eq = (id, name, ml, say) => {
  eqs[id] = ++ne;
  return `<div style="display:flex;gap:14px;align-items:center;border-bottom:1px solid var(--line);padding:7px 0"><div style="width:220px">${nm(name)}</div><div style="flex:1;color:var(--ink);font-size:15px"><math display="block">${r(...ml)}</math></div><div class="cap" style="width:390px">${say}</div><div style="width:36px;text-align:right;font-family:ui-monospace,monospace">(T.${ne})</div></div>`;
};
const equations = [
  eq("gap", "Diferencia orbital", [D, mo("="), sub(mi("ε"), mi("a")), mo("−"), sub(mi("ε"), mi("i"))],
    "i ocupado, a virtual, del SCF certificado. Es la excitación sin interacción: el punto de partida."),
  eq("casida", "Ecuación de Casida (singletes)", [sum(jb), mo("["), sub(mi("δ"), r(ia, mo(","), jb)), ss(mi("Δ"), ia, mn("2")), mo("+"), mn("4"), sq(D), sub(mi("K"), r(ia, mo(","), jb)), sq(Dj), mo("]"), Z, mo("="), ss(mi("ω"), mi("n"), mn("2")), sub(mi("Z"), r(ia, mo(","), mi("n")))],
    "Cada raíz ωₙ es una energía de excitación; Zₙ dice qué saltos i→a la forman. Capa cerrada."),
  eq("kern", "Acoplamiento ADFT", [sub(mi("K"), r(ia, mo(","), jb)), mo("="), sum(r(mi("k"), mi("l"))), mo("⟨"), ia, mo("|"), mi("k"), mo("⟩"), sub(r(mo("["), sup(mi("G"), r(mo("−"), mn("1"))), mo("+"), sup(mi("G"), r(mo("−"), mn("1"))), sup(mi("F"), mi("S")), sup(mi("G"), r(mo("−"), mn("1"))), mo("]")), r(mi("k"), mi("l"))), mo("⟨"), mi("l"), mo("|"), jb, mo("⟩")],
    "Primer término: Coulomb; segundo: intercambio-correlación (XC). k, l: funciones auxiliares; G: su métrica; F<sup>S</sup> = (f<sub>αα</sub>+f<sub>αβ</sub>)/2, la derivada del potencial XC. Triplete: solo el segundo término, con F<sup>T</sup> = (f<sub>αα</sub>−f<sub>αβ</sub>)/2."),
  eq("tda", "Aproximación de Tamm-Dancoff (TDA)", [sum(jb), mo("["), sub(mi("δ"), r(ia, mo(","), jb)), D, mo("+"), mn("2"), sub(mi("K"), r(ia, mo(","), jb)), mo("]"), sub(mi("X"), r(jb, mo(","), mi("n"))), mo("="), w, sub(mi("X"), r(ia, mo(","), mi("n")))],
    "Desprecia la desexcitación. Más estable con referencias casi inestables; las intensidades ya no cumplen la regla de suma."),
  eq("res", "Criterio de Davidson", [mo("‖"), mo("("), mi("Ω"), mo("−"), ss(mi("ω"), mi("n"), mn("2")), mo(")"), sub(mi("Z"), mi("n")), mo("‖"), mo("<"), mi("τ")],
    "Ω es la matriz de la ecuación de Casida (τ en Eh²; en TDA: matriz de (T.4), ωₙ sin cuadrado y τ en Eh). Davidson halla solo las raíces pedidas, sin guardar Ω."),
  eq("f", "Dipolo de transición y fuerza de oscilador", [sub(mi("f"), mi("n")), mo("="), frac(mn("2"), mn("3")), w, sup(r(mo("|"), sub(mi("d"), mi("n")), mo("|")), mn("2")), mo(","), mi("&#8195;"), sub(mi("d"), mi("n")), mo("="), sq(mn("2")), sum(ia), mo("⟨"), mi("i"), mo("|"), mi("r"), mo("|"), mi("a"), mo("⟩"), sq(frac(D, w)), sub(mi("Z"), r(ia, mo(","), mi("n")))],
    "f ≈ 0: transición prohibida (oscura). f grande: banda intensa. En TDA, d = √2 Σ⟨i|r|a⟩ X."),
  eq("spec", "Espectro ensanchado", [mi("S"), mo("("), mi("E"), mo(")"), mo("="), sum(mi("n")), sub(mi("f"), mi("n")), frac(r(mi("γ"), mo("/"), mi("π")), r(sup(r(mo("("), mi("E"), mo("−"), w, mo(")")), mn("2")), mo("+"), sup(mi("γ"), mn("2"))))],
    "γ es la semianchura lorentziana: solo dibujo, no cambia ωₙ ni fₙ."),
  eq("alpha", "Polarizabilidad media y regla de suma", [mi("α"), mo("("), mi("ω"), mo(")"), mo("="), sum(mi("n")), frac(sub(mi("f"), mi("n")), r(ss(mi("ω"), mi("n"), mn("2")), mo("−"), sup(mi("ω"), mn("2")))), mo(","), mi("&#8195;"), sum(mi("n")), sub(mi("f"), mi("n")), mo("="), mi("N")],
    "Valen con TODAS las raíces y Casida (N = electrones; la suma exige además base completa). α(0) se compara con (α<sub>xx</sub>+α<sub>yy</sub>+α<sub>zz</sub>)/3 de ADPT; con ajuste de densidad la suma N es aproximada."),
].join("");

// ---- 1. hoy ----
const hoy = card("LA PESTAÑA HOY (verificado en WinTDDFT.cpp)", tabs
  + `<div class="tabs"><span class="on">TD-DFT Energy</span></div>`
  + `<p class="cap" style="min-height:0">Lista: «TD-DFT is an interface placeholder in this baseline…»</p>`
  + bar(bt("Setup"), off("Step"), off("Start"), bt("Stop"), off("☐ Graphical TD-DFT"), off("G0 ▾"))
  + note("Setup solo muestra un aviso. TDDFT::Step() y States() no calculan nada. 2.6.7-rober tiene el mismo esqueleto: <b>no hay motor que migrar</b>."), 1);
const cambio = card(`QUÉ PASA CON CADA CONTROL ${P}`, table(["Hoy", "Propuesta", "Motivo"], [
  [nm("Setup · Step · Start"), "un solo botón «Calcular excitaciones»", "no hay pasos de tiempo: es un problema de valores propios"],
  [nm("Stop"), "«Detener»", "corta entre iteraciones de Davidson"],
  [nm("Graphical TD-DFT"), "se quita", "el espectro va a Telemetry; las densidades, a Visualización"],
  [nm("G0 · G0tAG0"), "se quita", "no hay nada programado detrás"],
  [nm("Subpestaña «TD-DFT Energy» y curva"), "salen de MÉTODO", "MÉTODO elige y fija criterios; Telemetry reporta"],
]), 1.4);

// ---- 2. propuesta en MÉTODO ----
const theory = sec("▣ TEORÍA") + ctl([
  ["Aproximación", "Casida: completa (T.2). TDA: Tamm-Dancoff (T.4).", "Casida ▾", "TD_APPROX"],
  ["Multiplicidad excitada", "Singletes: visibles en UV-Vis. Tripletes: f = 0 sin espín-órbita.", "Singlete ▾", "TD_SPIN"],
  ["Incluir en el .inp", "Con la casilla marcada, el batch también calcula las excitaciones. Cargar un .inp la marca.", "☑", "TDDFT ON"],
  ["Número de estados", "Cuántas excitaciones, desde la más baja.", "10", "TD_NSTATES"],
]);
const conv = sec("✓ CONVERGENCIA") + ctl([
  ["Residuo máximo τ", "Cuánto falta para que cada raíz cumpla su ecuación (T.5).", "1e−05", "TD_TOLERANCE"],
  ["Iteraciones máximas", "Tope de Davidson; al llegar, las raíces sin converger se marcan.", "100", "TD_MAX_ITER"],
]);
const cert = sec("◆ CERTIFICACIÓN") + table(["Criterio", "Umbral", "Clave .inp " + P], [
  [nm("Ortonormalidad de Zₙ") + q("Que los estados no se repitan ni se mezclen."), fl("1e−08"), key("TD_ORTHO_TOL")],
  [nm("Comprobación α(0) contra ADPT") + q("Solo si se piden todas las raíces (sistemas pequeños)."), fl("1e−04 relativo"), key("TD_ALPHA_TOL")],
]);
const full = card(`PESTAÑA PROPUESTA, desplegada ${P}`, tabs
  + `<p>${nm("TD-DFT · excitaciones por respuesta lineal")}${q("Cuánta energía de luz necesita la molécula para pasar a un estado excitado, y con qué intensidad. Los núcleos quedan fijos.")}<br><span class="cap">Parte del SCF actual: ADFT · Dirac-VWN (se elige en la pestaña SCF).</span></p>`
  + `<div class="tip"><b>Casida ▾</b>: resuelve la ecuación completa (T.2). <b>TDA</b>: versión simplificada (T.4).</div>`
  + theory + conv + cert
  + bar(bt("Calcular excitaciones", true), off("Detener"))
  + `<p class="cap">Listo. El avance y los resultados están en Telemetry → TD-DFT.</p>`
  + bar(bt("Guardar resultados")), 1.25);

const run = card(`MIENTRAS CALCULA ${P}`, sec("▣ TEORÍA", false) + sec("✓ CONVERGENCIA", false) + sec("◆ CERTIFICACIÓN", false)
  + bar(off("Calcular excitaciones"), bt("Detener", true))
  + `<p class="cap">Calculando… ver Telemetry.</p>` + bar(off("Guardar resultados"))
  + note("Las secciones se pliegan y la pestaña termina en el último control. El cálculo corre en un hilo aparte: se puede navegar por toda la aplicación (como se pidió para OPT). Solo se bloquea lo que cambiaría la referencia: geometría, base y SCF. «Detener» conserva lo calculado, marcado como <b>sin converger</b>.")
  + sec("ARCHIVOS AL GUARDAR")
  + table(["Archivo", "Contenido"], [[key("&lt;job&gt;_tddft_states.csv"), "n, E (eV), λ (nm), f, d<sub>x</sub>, d<sub>y</sub>, d<sub>z</sub>, residuo, saltos principales"], [key("&lt;job&gt;_tddft_spectrum.csv"), "E, S(E)"], [key("&lt;job&gt;_tddft_method.txt"), "referencia, opciones, criterios"]]), 1);

const rej = card(`CUÁNDO NO SE PUEDE ${P}`, table(["Situación", "Aviso en la pestaña (botón apagado)"], [
  [nm("Sin SCF certificado"), "Falta una referencia: corra el SCF."],
  [nm("Hartree-Fock o Hartree-None"), "TD-DFT requiere una referencia ADFT."],
  [nm("Capa abierta"), "Por ahora solo capa cerrada."],
  [nm("Ocupaciones fraccionarias (Mermin)"), "No admite ocupaciones fraccionarias."],
  [nm("Protón o positrón cuántico"), "Por ahora solo electrones."],
  [nm("GGA o híbrido"), "El kernel programado usa solo la densidad (LDA)."],
  [nm("Más estados que pares i→a"), "Se calculan los que existen y se avisa."],
]) + note("Hoy HF en RT-ADFT falla en silencio (solo consola). Aquí el motivo se escribe en la pestaña."), 1);

// ---- 4. Telemetry ----
const ref = card("REFERENCIA USADA", table(["Dato", "Valor " + I], [
  [nm("Método SCF"), "ADFT · Dirac-VWN · capa cerrada"], [nm("Base · base auxiliar"), "DZVP · GEN-A2"],
  [nm("Malla"), "99x590"], [nm("Solver de G⁻¹"), "el elegido en SCF"], [nm("Algoritmo SCF"), "DIIS + amortiguamiento"],
  [nm("Corte del kernel ρmin") + q("Bajo esta densidad el kernel XC se suaviza, igual que en ADPT."), "el de ADPT"],
  [nm("Problema resuelto"), "Casida · singletes · 10 de 190 pares"],
]), 1);
const davidson = card(`CONVERGENCIA (Davidson) ${I}`, chart({
  w: 310, h: 190, log: true, ref: 1e-5, xlabel: "iteración",
  series: [{ name: "residuo máximo", c: "var(--accent)", v: [0.31, 0.072, 0.019, 4.1e-3, 8.8e-4, 1.6e-4, 3.2e-5, 6.4e-6] }],
}) + `<p class="cap">Línea discontinua: τ (T.${eqs.res}). Iteración 8 · 10 de 10 raíces · subespacio 80.</p>`, 1);
const certT = card(`CERTIFICACIÓN ${I}`, table(["Criterio", "Mide", "Umbral", "Valor", "Estado"], [
  [nm("Referencia SCF"), "SCF certificado", "sí", "sí", pill("ok")],
  [nm("Residuo"), "peor raíz, (T." + eqs.res + ")", "1e−05", "6.4e−06", pill("ok")],
  [nm("Ortonormalidad"), "‖ZᵀZ − 1‖", "1e−08", "3e−12", pill("ok")],
  [nm("Estabilidad"), "menor ω²", "&gt; 0", "0.023 Eh²", pill("ok")],
  [nm("Bajo ionización"), "ωₙ &lt; −ε<sub>HOMO</sub>", "aviso", "7 de 10", '<span class="pill wait">! Aviso</span>'],
  [nm("α(0) vs ADPT"), "(T." + eqs.alpha + ")", "1e−04", "faltan raíces", pill("na")],
], [2, 3]) + note("Si una raíz no llega a τ, el residuo dice ✕ No cumple, la fila del estado se marca y no entra al espectro."), 1.5);

const states = [[4.12, 0.000], [4.87, 0.021], [5.66, 0.314], [6.30, 0.002], [7.05, 0.118]];
const jumps = ["HOMO→LUMO 0.97", "HOMO−1→LUMO 0.88", "HOMO→LUMO+1 0.91", "HOMO−2→LUMO 0.66 · HOMO→LUMO+2 0.27", "HOMO−1→LUMO+1 0.74"];
const stT = card(`ESTADOS ${I}`, table(["n", "E (eV)", "λ (nm)", "f", "Saltos (peso Z²)", ""], states.map(([e, f], i) => [i + 1, e.toFixed(2), (1239.84 / e).toFixed(0), f.toFixed(3), jumps[i], f < 0.001 ? '<span class="pill na">oscura</span>' : e > 6.9 ? '<span class="pill wait">sobre ionización</span>' : ""]), [0, 1, 2, 3])
  + note("Primeros 5 de 10. Con tripletes f = 0: hay tabla pero no espectro. Los saltos dicen de qué orbital sale el electrón y a cuál llega. Un clic en una fila marca su línea en el espectro."), 1.15);

function spectrum(wd, h) {
  const L = 46, R = 10, T = 14, B = 30, a = 3, b = 8, g = 0.2;
  const S = (E) => states.reduce((s, [e, f]) => s + (f * g) / Math.PI / ((E - e) ** 2 + g * g), 0);
  const ys = Array.from({ length: 401 }, (_, i) => S(a + ((b - a) * i) / 400)), top = 1.1 * Math.max(...ys);
  const X = (v) => L + ((v - a) / (b - a)) * (wd - L - R), Y = (v) => h - B - (v / top) * (h - T - B);
  let o = `<svg width="${wd}" height="${h}"><rect x="${L}" y="${T}" width="${wd - L - R}" height="${h - T - B}" fill="none" stroke="var(--line)"/>`;
  for (let x = a; x <= b; x++) o += `<text x="${X(x)}" y="${h - B + 13}" text-anchor="middle">${x}</text>`;
  states.forEach(([e, f], i) => { o += `<path d="M${X(e)} ${h - B}V${Math.min(h - B - 5, Y((f / 0.314) * top * 0.8))}" stroke="var(--amber)" stroke-width="1.5"/><text x="${X(e)}" y="${T + 11}" text-anchor="middle">${i + 1}</text>`; });
  o += `<path d="${ys.map((v, i) => (i ? "L" : "M") + X(a + ((b - a) * i) / 400).toFixed(1) + " " + Y(v).toFixed(1)).join("")}" fill="none" stroke="var(--accent)" stroke-width="1.8"/>`;
  o += `<text x="${(L + wd - R) / 2}" y="${h - 3}" text-anchor="middle">energía (eV)</text><text transform="translate(12 ${h / 2}) rotate(-90)" text-anchor="middle">S(E) (eV⁻¹)</text><text x="${L - 4}" y="${T + 9}" text-anchor="end">${top.toFixed(2)}</text><text x="${L - 4}" y="${h - B}" text-anchor="end">0</text></svg>`;
  return o;
}
const spT = card(`ESPECTRO DE ABSORCIÓN ${I}`, spectrum(500, 210)
  + bar(fl("semianchura γ: 0.20 eV"), fl("eje: eV ▾"), bt("Guardar PNG"))
  + `<p class="cap">Curva: (T.${eqs.spec}). Barras: fₙ en escala relativa. El ancho es de dibujo, no físico.</p>`, 1);

// ---- 5 y 6 ----
const vis = card(`VISUALIZACIÓN · segunda entrega ${P}`, table(["Campo nuevo", "Qué muestra"], [
  [nm("Densidad de transición ρ₀ₙ(r)"), "dónde oscila la carga al absorber; dos signos"],
  [nm("Diferencia de densidad Δρₙ(r)") + q("Con TDDFT es la aproximación sin relajación orbital."), "de dónde sale y adónde va el electrón (sin relajar)"],
  [nm("Flecha del dipolo de transición dₙ"), "dirección de la polarización de la luz que la excita"],
]) + note("Se elige el estado n en la sección de campos; el resto de Visualización no cambia."), 1);
const val = card("CÓMO SE COMPROBARÁ (H₂ R = 0.7414 Å, DZVP, Dirac-VWN)", table(["Cantidad", "Referencia ya medida", "Origen (cap. 6 del informe)"], [
  [nm("1.ª excitación z"), "0.51693 Eh", "RT-ADFT de AGAVE"], [nm("1.ª excitación z"), "0.51656 Eh", "pyscf TDLDA (otro ajuste)"],
  [nm("1.ª excitación x"), "1.50098 · 1.51309 Eh", "RT-ADFT · pyscf"], [nm("α<sub>zz</sub>(0)"), "6.6019 a.u.", "ADPT de AGAVE"],
]) + note("Son metas de validación, <b>no resultados de TD-DFT</b>."), 1);

const limits = card("LÍMITES DEL MÉTODO (van en la ayuda «?» de la pestaña)", `<ul>
  <li><b>Transferencia de carga</b> y <b>estados Rydberg</b>: con LDA salen demasiado bajos.</li>
  <li><b>Dobles excitaciones</b>: el kernel adiabático no las da.</li>
  <li>Sobre −ε<sub>HOMO</sub> los estados dependen de la base, no son físicos como estados ligados.</li>
  <li>Excitación <b>vertical</b>: sin estructura vibracional ni disolvente.</li></ul>`, 1);
const help = card("PARA QUIEN EMPIEZA (textos de «?»)", table(["Palabra", "Ayuda"], [
  [nm("Excitación"), "un electrón pasa a un estado de más energía al absorber luz"],
  [nm("Fuerza de oscilador f"), "qué tan intensa es la absorción; sin unidades"],
  [nm("Singlete / triplete"), "el electrón excitado conserva o invierte su espín"],
  [nm("HOMO / LUMO"), "último orbital ocupado / primero vacío"],
  [nm("Casida / TDA"), "ecuación completa / versión simplificada de la misma"],
  [nm("Oscura"), "estado que existe pero casi no absorbe luz"],
  [nm("Sobre ionización"), "tiene energía para arrancar el electrón; su valor depende de la base"],
  [nm("Raíz"), "una solución de la ecuación: un estado excitado"],
  [nm("Kernel XC"), "cómo cambia el potencial XC cuando cambia la densidad"],
]), 1);

emit("tddft-sheet", {
  fig: "Fig T1", corner: "MÉTODO · TD-DFT",
  title: "TD-DFT: excitaciones por respuesta lineal",
  lead: `<b>Propuesta: hoy no existe el cálculo</b>; la pestaña es un esqueleto. ${P} marca lo que habría que programar, umbrales y claves incluidos; ${I} números inventados para mostrar el formato. Alcance de la primera entrega: electrones, ADFT-LDA, capa cerrada.`,
  body: `<h2>1 · Hoy</h2>${row(hoy, cambio)}<h2>2 · Constructor de input → MÉTODO → TD-DFT</h2>${row(full, run, rej)}<h2>3 · Ecuaciones</h2>${row(card("", equations))}<h2>4 · Telemetry → TD-DFT (solo lectura)</h2>${row(ref, davidson, certT)}${row(spT, stT)}<h2>5 · Densidades y validación</h2>${row(vis, val)}<h2>6 · Ayuda y límites</h2>${row(help, limits)}`,
});
