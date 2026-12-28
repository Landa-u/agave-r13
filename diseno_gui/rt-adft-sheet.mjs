import { emit, card, row, table, chart, pill } from "./flat-kit.mjs";

// labels de WinRT.cpp, GuiCriteria.cpp e i18n_es.tsv; motor de RTADFT.cpp; fallos de informe_metodos/cap_6_rt_tddft.py
const EX = '<span class="tag g" style="border-color:var(--green);color:var(--green)">EXISTE</span>';
const PG = '<span class="tag p">PROPUESTO · GUI</span>';
const PM = '<span class="tag m">PROPUESTO · MOTOR</span>';
const IL = '<span class="tag i">ILUSTRATIVO</span>';
const nm = (s) => `<span class="k">${s}</span>`;
const fl = (v) => `<span class="field">${v}</span>`;
const bt = (t, on) => `<span class="btn${on ? " on" : ""}">${t}</span>`;
const dim = (s) => `<span style="opacity:.45">${s}</span>`;
const q = (n) => `<span style="display:inline-block;width:15px;height:15px;line-height:13px;text-align:center;border:1px solid var(--accent);border-radius:50%;color:var(--accent);font:700 10px ui-monospace,monospace;vertical-align:1px">?</span><sup style="color:var(--accent);font-size:9px">${n}</sup>`;
const open = (t, body, extra = "") => `<div style="border:1px solid var(--line);border-radius:6px;margin-bottom:6px"><div style="background:var(--raised);padding:5px 9px;border-radius:6px 6px 0 0;color:var(--ink);font-weight:700;font-size:11.5px;letter-spacing:.06em">▾ ${t} ${extra}</div><div style="padding:8px 9px">${body}</div></div>`;
const shut = (t, sum, extra = "") => `<div style="border:1px solid var(--line);border-radius:6px;margin-bottom:6px;background:var(--raised);padding:5px 9px;font-size:11.5px"><b style="color:var(--ink);letter-spacing:.06em">▸ ${t}</b> ${extra} <span class="cap">${sum}</span></div>`;
const f = (label, val, help) => `<div style="display:flex;justify-content:space-between;gap:8px;margin:3px 0"><span>${label}${help ? " " + help : ""}</span>${val}</div>`;

// ecuaciones: MathML, numeradas
const mi = (x) => `<mi>${x}</mi>`, mo = (x) => `<mo>${x}</mo>`, mn = (x) => `<mn>${x}</mn>`, mt = (x) => `<mtext>${x}</mtext>`;
const r = (...x) => `<mrow>${x.join("")}</mrow>`;
const sub = (a, b) => `<msub>${a}${b}</msub>`, sup = (a, b) => `<msup>${a}${b}</msup>`, fr = (a, b) => `<mfrac>${a}${b}</mfrac>`;
const vb = (x) => `<mi mathvariant="normal" style="font-weight:700">${x}</mi>`;
const par = (...x) => r(mo("("), ...x, mo(")"));
const abs = (...x) => r(mo("|"), ...x, mo("|"));
const P = mi("P"), F = mi("F"), t = mi("t"), dt = r(mi("Δ"), t), E = vb("E"), mu = vb("μ");
const Fm = sub(F, mt("mid"));
const exp = (s) => r(mi("exp"), par(s));
let N = 0;
const NUM = {};
const eq = (key, name, ...lines) => {
  NUM[key] = ++N;
  return `<div style="margin:8px 0;border-left:2px solid var(--accent);padding-left:9px"><div class="cap">${name}</div>${lines.map((l, i) => `<div style="display:flex;justify-content:space-between;align-items:center;color:var(--ink);font-size:14px"><math display="inline">${l}</math>${i === 0 ? `<span class="cap">(${NUM[key]})</span>` : ""}</div>`).join("")}</div>`;
};

const eFock = eq("fock", "Fock adiabático + campo (gauge de longitud)", r(F, par(t), mo("="), mi("h"), mo("+"), mi("J"), mo("["), mi("ρ"), par(t), mo("]"), mo("+"), sub(mi("V"), mt("xc")), mo("["), mi("ρ"), par(t), mo("]"), mo("+"), E, par(t), mo("·"), vb("D")));
const eGau = eq("gau", "Pulso gaussiano", r(E, par(t), mo("="), sub(E, mn("0")), exp(r(mo("−"), fr(sup(par(r(t, mo("−"), sub(t, mn("0")))), mn("2")), r(mn("2"), sup(mi("σ"), mn("2")))))), mi("cos"), par(r(mi("ω"), par(r(t, mo("−"), sub(t, mn("0"))))))));
const eKick = eq("kick", "Impulso (KICK): campo solo en el primer paso", r(mi("κ"), mo("="), sub(mi("E"), mn("0")), dt));
const eRes = eq("res", "Resolución y alcance del espectro", r(mi("Δ"), mi("ω"), mo("≈"), fr(r(mn("2"), mi("π")), mi("T")), mt("&#160;,&#160;"), sub(mi("ω"), mt("máx")), mo("="), fr(mi("π"), dt)));
const eSpec = eq("spec", "Espectro de absorción (componente zz)", r(sub(mi("S"), mi("zz")), par(mi("ω")), mo("="), fr(r(mn("2"), mi("ω")), r(mi("π"), mi("κ"))), `<msubsup><mo>∫</mo><mn>0</mn><mi>T</mi></msubsup>`, mi("Δ"), sub(mi("μ"), mi("z")), par(t), mi("sin"), par(r(mi("ω"), t)), sup(mi("e"), r(mo("−"), mi("γ"), t)), mi("d"), t));
const eLvn = eq("lvn", "Ecuación de movimiento (von Neumann)", r(mi("i"), fr(r(mi("∂"), P), r(mi("∂"), t)), mo("="), F, par(t), P, par(t), mo("−"), P, par(t), F, par(t)));
const eMag = eq("mag", "Propagador de Magnus de punto medio", r(mi("U"), mo("="), exp(r(mo("−"), mi("i"), Fm, dt))), r(P, par(r(t, mo("+"), dt)), mo("="), mi("U"), P, par(t), sup(mi("U"), mo("†"))));
const eMid = eq("mid", "Predictor-corrector", r(sup(Fm, par(r(mi("k"), mo("+"), mn("1")))), mo("="), fr(mn("1"), mn("2")), mo("["), F, par(t), mo("+"), sup(F, par(mi("k"))), par(r(t, mo("+"), dt)), mo("]")));
const eCrit = eq("crit", "Criterio del bucle interno (k ≥ 2): deben cumplirse los dos", r(mi("RMS"), par(r(sup(Fm, par(r(mi("k"), mo("+"), mn("1")))), mo("−"), sup(Fm, par(mi("k"))))), mo("<"), sub(mi("τ"), mi("F"))), r(abs(r(sup(mi("E"), par(mi("k"))), mo("−"), sup(mi("E"), par(r(mi("k"), mo("−"), mn("1")))))), mo("<"), sub(mi("τ"), mi("E"))));
const eCons = eq("cons", "Conservación (la evolución es unitaria)", r(sub(mi("N"), mt("e")), mo("="), mi("Tr"), par(r(P, mi("S"))), mo("="), mt("cte")), r(P, mi("S"), P, mo("="), P, mt("&#160;(cada bloque de espín)")), r(P, mo("="), sup(P, mo("†"))));
const eDrift = eq("drift", "Deriva de la energía (solo pasos sin campo)", r(mi("δ"), mi("E"), mo("="), sub(mi("max"), mt("pasos sin campo")), abs(r(mi("E"), par(t), mo("−"), mi("E"), par(sub(t, mn("1")))))));
function munderSum() { return `<msub><mo>∑</mo><mi>A</mi></msub>`; }
const eDip = eq("dip", "Dipolo y dipolo inducido", r(mu, par(t), mo("="), munderSum(), sub(mi("Z"), mi("A")), sub(vb("R"), mi("A")), mo("−"), mi("Tr"), par(r(mi("Re"), P, par(t), vb("D")))), r(mi("Δ"), mu, par(t), mo("="), mu, par(t), mo("−"), mu, par(mn("0"))));
const eEne = eq("ene", "Energía reportada", r(mi("E"), par(t), mo("="), sub(mi("E"), mt("ADFT")), mo("["), P, par(t), mo("]"), mo("−"), E, par(t), mo("·"), mu, par(t)));
const eRho = eq("rho", "Densidad inducida (campo del visor)", r(mi("Δ"), mi("ρ"), par(r(vb("r"), mo(","), t)), mo("="), mi("ρ"), par(r(vb("r"), mo(","), t)), mo("−"), mi("ρ"), par(r(vb("r"), mo(","), mn("0")))));
const ref = (k) => `ec. (${NUM[k]})`;

/* 1 · hoy */
const today = card(`PANTALLA ACTUAL ${EX}`, table(["Dónde", "Qué hay"], [
  [nm("MÉTODO → RT-ADFT"), "Texto del propagador · PROPAGACIÓN (Paso de tiempo / as, Pasos por Start) · CONVERGENCIA (Máximo interno, Tolerancia RMS de Fmid, Tolerancia interna de energía / Eh) · CAMPO (NONE, KICK, GAUSSIAN; Ex Ey Ez, centro, sigma, omega) · CERTIFICACIÓN (solo una frase) · Setup, Step, Start, Stop, RT gráfico · Save results"],
  [nm("Telemetry → RT"), "Selector «Observable de la gráfica» (8 curvas en inglés), una curva y una lista de líneas «105: t(as)=… N=… Fz=… inner=… OK»"],
  [nm("Archivos"), "<code>.agvchk</code> (tabla <code>rtadft</code>: 23 columnas por paso), <code>_rtadft_method.txt</code>, <code>.energy.csv</code>"],
  [nm("Alcance del motor"), "Solo electrones, solo ADFT, núcleos fijos, sin Mermin, un propagador (MAGNUS2)"],
]), 1.4) + card(`QUÉ FALLA HOY ${EX} → CÓMO LO CUBRE ESTA HOJA`, table(["Fallo", "Arreglo"], [
  [nm("El visor 3D queda congelado en t = 0"), `${PM} el paso RT marca la densidad como nueva (§4)`],
  [nm("Un segundo Setup parte de la densidad ya propagada"), `${PM} Reiniciar restaura la densidad del SCF certificado (§2)`],
  [nm("Sin SCF o tras HF, Setup no dice nada"), `${PG} lista de requisitos con el motivo (§2)`],
  [nm("El .inp guardado no lleva RTADFT ON"), `${PG} al guardar se escribe RTADFT ON y RT_STEPS (§2)`],
  [nm("La intensidad del KICK cambia con Δt"), `${PG} se pide κ; E₀ = κ/Δt se calcula solo (§2)`],
  [nm("No hay espectro"), `${PG} espectro y tabla de picos en Telemetry (§3)`],
  [nm("Con KICK, «Field» sale siempre en cero"), `${PG} marca del impulso en la gráfica de campo (§3)`],
  [nm("«Pasos por Start» en realidad es el total"), `${PG} se renombra «Pasos totales»`],
  [nm("La ventana solo responde entre pasos"), `${PM} propagación en hilo aparte, como el SCF`],
]), 1);

/* 2 · MÉTODO */
const panel = card(`MÉTODO → RT-ADFT ${PG}`,
  `<div style="border:1px solid var(--green);border-radius:6px;padding:7px 9px;margin-bottom:6px"><span class="ok"><b>✓ Listo para propagar</b></span> ${PG}<br><span class="cap">✓ Método ADFT · ✓ SCF certificado · ✓ Solo electrones · ✓ Ocupaciones enteras<br>Estado inicial: densidad del SCF certificado (Dirac-VWN, 75×302)</span></div>`
  + `<div style="border:1px dashed var(--red);border-radius:6px;padding:5px 9px;margin-bottom:6px" class="cap">Así se ve si falta algo: <span class="bad"><b>✕ Falta un SCF certificado</b></span> ${bt("Ir a SCF")} (Propagar apagado)</div>`
  + open("CAMPO ELÉCTRICO", f("Forma del campo", fl("Impulso (KICK) ▾"), q(1)) + f("Dirección", `<span>${bt("x")} ${bt("y")} ${bt("z", 1)} ${bt("otra…")}</span>`) + f("Intensidad κ / a.u.", fl("0.001"), q(2)) + `<p class="cap" style="margin:2px 0 0">Campo aplicado E₀ = κ/Δt = 0.0048 a.u. · Para espectro, κ pequeño. En H₂, z = eje del enlace. «otra…» abre Ex, Ey, Ez.<br>Con pulso gaussiano aparecen en su lugar: Ex Ey Ez / a.u., centro t₀ / as, ancho σ / as, frecuencia ω / a.u. (con su valor en eV).</p>`, EX)
  + open("PROPAGACIÓN", f("Paso de tiempo / as", fl("5"), q(3)) + f("Pasos totales", fl("240")) + `<p class="cap" style="margin:2px 0 0">${PG} T = 1.20 fs · resolución ≈ 3.4 eV · energía máxima ≈ 413 eV ${q(4)}<br>Propagador: MAGNUS2, predictor-corrector de punto medio ${q(5)}</p>`, EX)
  + open("CONVERGENCIA (bucle interno)", f("Máximo interno", fl("50"), q(6)) + f("Tolerancia RMS de Fmid", fl("1e-8")) + f("Tolerancia interna de energía / Eh", fl("1e-7")), EX)
  + open("CERTIFICACIÓN", f("Conservación de electrones y de P", fl("1e-10"), q(7)) + f("Deriva de la energía / Eh", fl("1e-8")), PG)
  + open("ESPECTRO", f("Amortiguamiento γ / Eh", fl("0.036"), q(8)), PG)
  + `<p style="display:flex;gap:6px;flex-wrap:wrap;margin:8px 0 4px">${bt("▶ Propagar", 1)}${bt("Un paso")}${dim(bt("Detener"))}${bt("Reiniciar (t = 0)")}</p><p class="cap" style="margin:0 0 6px">Propagar prepara solo y, tras Detener, continúa. Los resultados salen en Telemetry → RT.</p><p style="margin:0 0 6px">☑ Actualizar la densidad cada ${fl("5")} pasos ${PM}</p><p style="margin:0">${bt("Guardar resultados")} ${bt("Guardar .inp")}</p>`, 0, "width:430px;flex:0 0 430px");

const help1 = card(`AYUDA ${q("")} · qué se abre en cada icono`,
  `<p style="margin:0">${q(1)} ${nm("Forma del campo")}: <b>Sin campo</b> = prueba de control, nada debe moverse. <b>Impulso</b> = golpea y deja oscilar; excita a la vez todas las frecuencias de esa dirección (para espectros). <b>Pulso gaussiano</b> = una sola «nota» ω alrededor de t₀ con duración σ (Δt ≪ σ).</p>` + eFock + eGau
  + `<p style="margin:0">${q(2)} ${nm("κ")}: es lo que de verdad recibe la molécula. Si cambia Δt, E₀ se recalcula y κ se queda.</p>` + eKick
  + `<p style="margin:0">${q(3)} ${nm("Paso de tiempo")}: menor que el periodo más rápido de interés (100 eV ⇒ 41 as). 1 a.u. = 24.19 as.</p>`
  + `<p style="margin:6px 0 0">${q(4)} ${nm("Duración")}: T = pasos × Δt. Más largo = picos más finos.</p>` + eRes
  + `<p style="margin:0">${q(8)} ${nm("Espectro")}: Fourier del dipolo; γ solo ensancha las líneas.</p>` + eSpec
  + `<p class="cap">Palabras: <b>ADFT</b>, DFT con densidad auxiliar ajustada · <b>P</b>, matriz de densidad (dónde están los electrones) · <b>F</b>, matriz de Kohn-Sham (la energía que sienten) · <b>S</b>, solapamiento de la base · <b>as</b>, attosegundo (10⁻¹⁸ s) · <b>a.u.</b>, unidades atómicas · <b>Eh</b>, hartree = 27.211 eV. Los núcleos no se mueven.</p>`, 1);

const help2 = card(`AYUDA ${q("")} · motor y criterios`,
  `<p style="margin:0">${q(5)} ${nm("Propagación")}: electrones que responden en el tiempo; no se diagonaliza para ocupar orbitales, no hay DIIS ni mezcla.</p>` + eLvn + eMag
  + `<p style="margin:0">${q(6)} ${nm("Bucle interno")}: F del punto medio depende del futuro, así que se adivina y se corrige. Si no cumple en el máximo de iteraciones, el paso se descarta y la corrida se detiene.</p>` + eMid + eCrit
  + `<p style="margin:0">${q(7)} ${nm("Certificación")}: comprueba que la corrida es físicamente válida.</p>` + eCons + eDrift, 1);

/* 3 · Telemetry */
const n = 121, ts = Array.from({ length: n }, (_, i) => i * 10);
const au = (as) => as / 24.18884;
const dz = ts.map((v) => 0.0034 * Math.sin(0.5169 * au(v)) + 0.00022 * Math.sin(1.307 * au(v)));
const dx0 = ts.map(() => 0);
const ene = ts.map((v, i) => 1.1 * Math.sin(i * 1.7) * Math.cos(i * 0.31));
const ws = Array.from({ length: 141 }, (_, i) => +(5 + i * 0.3).toFixed(1));
const lor = (w, w0, h) => h / (1 + ((w - w0) / 1.7) ** 2);
const spec = ws.map((w) => lor(w, 14.01, 1) + lor(w, 35.4, 0.22));

const status = `<div style="display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-bottom:8px"><span class="pill ok">✓ Terminada · 240 de 240 pasos</span><span class="cap">t = 1200 as · impulso z, κ = 0.001 · Dirac-VWN · base DZVP · auxiliar GEN-A2 · malla 75×302 · MAGNUS2, Δt 5 as</span></div><p class="cap" style="margin:0 0 8px">Otros estados: ${'<span class="pill na">– Sin preparar</span>'} <span class="pill wait">… Propagando 105/240</span> <span class="pill bad">✕ Paso 37 no convergió (RMS 3e-6, 50 iteraciones): se conserva el paso 36</span></p>`;
const cert = card(`CERTIFICACIÓN · solo lectura`, table(["Criterio", "Qué mide", "Peor valor", "Umbral", "Estado"], [
  [nm("Bucle interno: Fmid"), ref("crit"), "8.1e-10", "1e-8 " + EX, pill("ok")],
  [nm("Bucle interno: energía"), ref("crit"), "3.0e-9", "1e-7 " + EX, pill("ok")],
  [nm("Iteraciones por paso"), "máximo usado", "4", "50 " + EX, pill("ok")],
  [nm("Electrones |Nₑ − 2|"), ref("cons"), "2.0e-13", "1e-10 " + PG, pill("ok")],
  [nm("Idempotencia"), ref("cons"), "1.2e-13", "1e-10 " + PG, pill("ok")],
  [nm("Hermiticidad"), ref("cons"), "4e-15", "1e-10 " + PG, pill("ok")],
  [nm("Traza imaginaria"), "Nₑ real", "2e-16", "1e-10 " + PG, pill("ok")],
  [nm("Deriva de E sin campo"), ref("drift") + "; con pulso: no aplica", "1.2e-14 Eh", "1e-8 " + PG, pill("ok")],
], [2]) + `<p class="cap" style="margin-top:6px">Las columnas ya están en la tabla <code>rtadft</code> ${EX}; falta mostrarlas ${PG}. Los valores son ${IL} (orden de magnitud de la prueba del motor).</p>`);

const g1 = card(`DIPOLO INDUCIDO Δμ(t) ${q("")} ${ref("dip")}`, `<p style="margin:0 0 4px">${bt("x", 1)} ${bt("y", 1)} ${bt("z", 1)} <span class="cap">casillas, varias curvas a la vez ${PG}</span></p>` + chart({ w: 560, h: 190, x: ts, series: [{ name: "x", v: dx0, c: "var(--amber)" }, { name: "z", v: dz, c: "var(--accent)" }], xlabel: "t / as", yfmt: (v) => v.toExponential(1) }) + `<p class="cap">Dipolo = cuánto se ha desplazado la carga. Oscila: cada frecuencia es una excitación permitida. ${IL}</p>`, 1);
const g2 = card(`ENERGÍA E(t) − E(0) ${ref("ene")}`, `<p class="cap" style="margin:0 0 4px">Sin campo externo debe ser plana. El eje se resta de E(0) para que se lea ${PG}.</p>` + chart({ w: 560, h: 190, x: ts, series: [{ v: ene, c: "var(--green)" }], xlabel: "t / as · eje vertical en 1e-13 Eh", yfmt: (v) => v.toFixed(1), lo: -5, hi: 5 }) + `<p class="cap">Ruido de 1e-13 Eh: conservada. ${IL}</p>`, 1);
const g3 = card(`CAMPO APLICADO E(t)`, chart({ w: 560, h: 110, x: ts, series: [{ name: "Ez", v: ts.map((v) => (v === 0 ? 0.0048 : 0)), c: "var(--amber)" }], marks: [0], xlabel: "t / as", yfmt: (v) => v.toExponential(1) }) + `<p class="cap">Impulso en t = 0, un solo paso: E₀ = 0.0048 a.u., κ = 0.001 ${PG}. Con pulso gaussiano se ve la envolvente ${EX}.</p>`, 1);
const g4 = card(`ESPECTRO S(ω) ${ref("spec")} ${PG}`, chart({ w: 560, h: 150, x: ws, series: [{ v: spec, c: "var(--accent)" }], xlabel: "energía / eV · vertical: intensidad relativa", yfmt: (v) => v.toFixed(2), lo: 0, hi: 1.1 }) + table(["Pico", "ω / eV", "ω / Eh", "Eje"], [["1", "14.0", "0.515", "z"], ["2", "35.4", "1.300", "z"]], [1, 2]) + `<p class="cap">${IL} H₂ (cifras del informe, obtenidas fuera de AGAVE). Aparece solo con impulso y pide un eje por corrida; para una molécula sin orientar, promediar x, y, z.</p>`, 1);
const steps = card("", shut("PASOS (tabla)", "paso · t / as · Nₑ · iteraciones · RMS Fmid · ΔE · estado", PG) + `<p class="cap" style="margin:0">Sustituye a la línea «N= … Fz= … inner= … OK». No hay botones ni campos en Telemetry.</p>`);

/* 4 · Visualización */
const viz = card(`VISUALIZACIÓN ${PG}`, open("CAMPOS", f("Densidad electrónica ρ(r,t)", bt("Agregar capa")) + f("Densidad inducida Δρ(r,t)", bt("Agregar capa", 1), q("")) , PM) + shut("PARÁMETROS", "isovalor, transparencia") + shut("FORMA", "malla, caja") + shut("COLOR", "signo: + acumula, − se vacía"), 0, "flex:0 0 360px")
  + card(`VISOR PRINCIPAL`, `<svg width="360" height="170" viewBox="0 0 360 170"><ellipse cx="180" cy="42" rx="62" ry="30" fill="var(--accent)" opacity=".35"/><ellipse cx="180" cy="128" rx="62" ry="30" fill="var(--red)" opacity=".35"/><path d="M180 55V115" stroke="var(--line)" stroke-width="6"/><circle cx="180" cy="55" r="13" fill="var(--ink)"/><circle cx="180" cy="115" r="13" fill="var(--ink)"/><path d="M290 120V55m-7 12l7-12 7 12" stroke="var(--amber)" stroke-width="3" fill="none"/><text x="300" y="92">Δμ(t)</text><text x="6" y="160">t = 75 as · paso 15</text></svg><p class="cap">La superficie se redibuja cada N pasos; la flecha muestra Δμ. ${PM} (densidad) ${PG} (flecha, reloj). ${IL}</p>`, 1)
  + card("", eDipRef() + eRho, 1);
function eDipRef() { return eDip + eEne; }

/* 5 · usuario nuevo y decisiones */
const flow = card("RECORRIDO DE UN USUARIO NUEVO (H₂, z)", table(["#", "Hace", "Ve"], [
  ["1", "SCF ADFT en la pestaña SCF", "en RT-ADFT: «✓ Listo para propagar»; si falta algo, qué falta y dónde"],
  ["2", "Impulso z, κ = 0.001, 5 as, 240 pasos → ▶ Propagar", "Telemetry → RT: avance, Δμz oscilando, certificación"],
  ["3", "Abre Espectro y, si quiere, Δρ en el visor", "picos en eV y la nube que va y viene"],
]) + `<p class="cap" style="margin-top:8px">Mientras propaga: se puede navegar por todo; geometría, base y SCF quedan bloqueados con el aviso «hay una propagación en curso» ${PM}.<br>TD-DFT (respuesta lineal, Casida) no está programado y no entra en esta hoja.</p>`, 1.2);
const dec = card("DECISIONES QUE DEBE APROBAR EL USUARIO", table(["", "Propuesta"], [
  ["D1", "Pedir κ y calcular E₀ = κ/Δt (el .inp sigue guardando E₀)"],
  ["D2", "«Reiniciar» y la primera propagación parten siempre de la densidad del SCF certificado; «Propagar» continúa si se detuvo"],
  ["D3", "Botones: Propagar · Un paso · Detener · Reiniciar (sustituyen Setup/Step/Start/Stop)"],
  ["D4", "Certificación de conservación con umbral 1e-10 (deriva 1e-8), informativa: no detiene la corrida"],
  ["D5", "Espectro dentro de Telemetry, calculado por la GUI (γ se elige en MÉTODO)"],
  ["D6", "Cambios de motor: Δρ, visor vivo, hilo aparte, reinicio de densidad"],
]), 1);

emit("rt-adft-sheet", {
  fig: "Fig RT1", corner: "MÉTODO · RT-ADFT",
  title: "RT-ADFT: los electrones respondiendo en el tiempo a un campo eléctrico",
  lead: `Se prepara en <b>MÉTODO</b>, se sigue y certifica en <b>Telemetry</b> (solo lectura) y se mira en el <b>visor</b>. ${EX} está programado hoy · ${PG} se hace con datos que ya existen · ${PM} exige cambiar el motor · ${IL} cifra o dibujo de ejemplo.`,
  body: `<h2>1 · Hoy</h2>${row(today)}<h2>2 · Entrada: MÉTODO → RT-ADFT</h2>${row(panel, help1, help2)}<h2>3 · Lectura: Telemetry → RT</h2>${status}${row(cert)}${row(g1, g2)}${row(g3, g4)}${row(steps)}<h2>4 · La densidad en el visor</h2>${row(viz)}<h2>5 · Recorrido y decisiones</h2>${row(flow, dec)}`,
});
