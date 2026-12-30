// hoja Properties (notas 14-15): etiquetas y orden de WinProp.cpp, GuiPropagator.cpp, WinAngular.cpp y GuiRadial.cpp
import { emit, card, row, table, chart, tag } from "./flat-kit.mjs";

const bt = (t, o = {}) => `<span class="btn${o.on ? " on" : ""}" style="${o.off ? "opacity:.4" : ""}">${t}</span>`;
const fl = (v, w = 70) => `<span class="field" style="min-width:${w}px">${v}</span>`;
const sel = (v, w = 90) => fl(`${v} ▾`, w);
const chk = (on) => (on ? "☑" : "☐");
const tabs = (items, on) => `<div class="tabs">${items.map((t) => `<span class="${t === on ? "on" : ""}">${t}</span>`).join("")}</div>`;
const eq = (t, cap) => `<div style="background:var(--raised);border:1px solid var(--line);border-radius:6px;padding:8px 12px;margin:6px 0;text-align:center"><span style="font:italic 17px 'DejaVu Serif',serif;color:var(--ink)">${t}</span><div class="cap">${cap}</div></div>`;
const lab = (t) => `<span class="cap" style="display:inline-block;min-width:74px">${t}</span>`;
const line = (...x) => `<div style="margin:7px 0;display:flex;gap:8px;align-items:center;flex-wrap:wrap">${x.join("")}</div>`;
const fold = (t, open, body = "") => `<div style="border:1px solid var(--line);border-radius:6px;margin:6px 0"><div style="padding:5px 9px;background:var(--raised);color:var(--ink);font-weight:700">${open ? "▾" : "▸"} ${t}</div>${open ? `<div style="padding:8px 10px">${body}</div>` : ""}</div>`;
const block = (title, body, flex = 1) => card(title, body, flex);
const ro = (t) => `<p class="cap" style="border-left:3px solid var(--new);padding-left:8px">${t}</p>`;
const na = '<span class="cap">—</span>';

// ---- 1. la página ----
const page = row(card("PROPERTIES · tres bloques plegables, en este orden", `
  ${fold("Energías de enlace", true, `<span class="cap">dos subpestañas: Funciones de Green (diagonal) | Propagador protónico (exacto)</span>`)}
  ${fold("Correlación (MP2)", false)}
  ${fold("Estructura espacial (Angular)", false)}
  <p class="cap">Cada bloque: ecuación, partícula, Calcular, resultado. La pestaña <b>Angular</b> desaparece de la barra del constructor. Umbrales y parámetros de Angular se fijan en MÉTODO; Telemetry solo lee.</p>`, 1));

// ---- 2. funciones de Green ----
const yes = '<span class="pill ok">Calcula hoy</span>', no = '<span class="pill bad">No implementado</span>';
const GD = "Funciones de Green (diagonal)", PX = "Propagador protónico (exacto)";
const stab = (on) => tabs([GD, PX], on);
const frozen = (relax, freeze) => `<table style="margin:6px 0;table-layout:fixed"><tr><th>QUÉ RELAJA</th><th>QUÉ CONGELA</th></tr><tr><td>${relax}</td><td>${freeze}</td></tr></table>`;
const EB = ["Partícula", "Espín", "Orbital", "Método", "Energía / eV", "Certificación"];
const picker = (on) => line(lab("Método"), ...["Koopmans", "G1PP-2", "G1PP-P3", "G1PP-3", "G1PP-P4"].map((m) => bt(m, { on: m === on })));
const diag = (m, rows) => `${stab(GD)}${m === "Koopmans" ? eq("I<sub>i</sub> ≈ −ε<sub>i</sub>", "Teorema de Koopmans") : eq("ω = ε<sub>i</sub> + Σ<sub>ii</sub>(ω)", "Polo del propagador diagonal · se resuelve por iteración")}
  ${m === "Koopmans" ? frozen("Nada: es la energía del orbital SCF.", "Todos los orbitales, de todas las especies. Sin correlación.") : frozen("La respuesta del orbital i al quitar o añadir la partícula, por perturbación (Σ<sub>ii</sub>), dentro de su propia especie.", "Los orbitales SCF, las demás especies y los términos fuera de la diagonal de Σ.")}
  ${picker(m)}
  ${line(lab("Partícula"), sel("Electron"), sel("Alpha", 60), lab("Orbital"), fl("5 ▴▾", 50), '<span class="cap">HOMO por defecto</span>', bt("Calcular", { on: true }))}
  ${table(EB, rows ?? [[`<span class="cap">Sin resultados. Converge un SCF y pulsa Calcular.</span>`, "", "", "", "", ""]], [2, 4])}`;
const ebRows = [
  ["Electron", "Alpha", "5", "Koopmans", "13.875", "−ε del SCF"],
  ["Electron", "Alpha", "5", "G1PP-2", "11.402", '<span class="wait">sin certificación</span>'],
  ["Electron", "Alpha", "5", "G1PP-P3", "12.618", '<span class="wait">sin certificación</span>'],
  ["Electron", "Alpha", "5", "G1PP-3", "13.104", '<span class="wait">sin certificación</span>'],
  ["Electron", "Alpha", "5", "G1PP-P4", na, '<span class="bad">no convergió / polo singular</span>'],
];
const energies = row(block("ENERGÍAS DE ENLACE " + tag.i, diag("G1PP-3", ebRows), 7),
  block("CON KOOPMANS, ANTES DE CALCULAR", diag("Koopmans", null), 5))
  + row(card("LAS DOS SUBPESTAÑAS · por qué no son redundantes", table(["", "Diagonal", "Exacto protónico"], [
    ["Magnitud", "Polo de la función de Green de una partícula", "Los mismos polos, con su intensidad"],
    ["Aproximación", "Autoenergía diagonal de orden bajo", "Exacto dentro del espacio activo"],
    ["Partícula", "Cualquiera", "Solo protón"],
    ["Resultado", "Un número por orbital, sin certificación", "Espectro completo, Certified / Warning / Failed"],
  ]) + `<p class="cap">G1PP-1 se quita: no calcula autoenergía, es Koopmans. Se quitan G2PP, «Particle binding energies» y la segunda fila de selectores.</p>`, 1));

// ---- 3. propagador exacto ----
const opt = (name, on, state, text) => `<div style="border:1px solid var(--${on ? "accent" : "line"});border-radius:7px;padding:8px 10px;margin:6px 0;display:flex;gap:10px;align-items:flex-start"><span style="color:var(--${on ? "accent" : "muted"});font-size:15px">${on ? "◉" : "○"}</span><div style="flex:1"><div><b style="color:var(--ink)">${name}</b> &nbsp; ${state}</div><div class="cap">${text}</div></div></div>`;
const step = (n, t) => `<h3 style="margin-top:14px">${n} · ${t}</h3>`;
const kv = (rows) => table(["Parámetro", "Valor", "Qué decide"], rows.map(([k, c, v, d]) => [`<span class="k">${k}</span><br><code style="font-size:10px">${c}</code>`, v, `<span class="cap">${d}</span>`]));
const orbitals = Array.from({ length: 3 }, (_, i) => `<span class="field" style="min-width:58px;text-align:center">${i + 1} ↑ ↓</span>`).join(" ");
const exact = `${stab(PX)}
  ${eq("ω = E<sub>n</sub>(N±1) − E<sub>0</sub>(N) · intensidad |⟨n,N±1| b<sup>†</sup>, b |0,N⟩|²", "Representación de Lehmann: se diagonalizan los sectores con N−1, N y N+1 protones " + tag.p)}
  ${frozen("Los protones: todas las configuraciones dentro del espacio activo, para N y N±1.", "Los electrones (densidad HF) y los orbitales, comunes a N y N±1. Fuera del espacio activo no hay excitaciones.")}
  ${line(lab("Partícula"), '<span class="k">PROTON</span>', bt("Propagador activado: SÍ", { on: true }), '<span class="cap">antes «G1PP ON» (clave ENABLE; el .inp lo corre en batch)</span>')}
  ${step(1, "Cómo se construyen los polos (METHOD)")}
  ${opt("Lehmann exacto en espacio activo", true, yes, "EXACT_LEHMANN_ACTIVE_SPACE · diagonaliza los sectores; exacto dentro de los orbitales elegidos.")}
  ${opt("Propagador de 2.º orden (PP2)", false, no, "PROPAGATOR_PP2 · resolvería ω con una autoenergía Σ de 2.º orden (canales protón-protón PP y protón-electrón PE). Más barato, aproximado.")}
  ${step(2, "Cómo se tratan los electrones (CI_LEVEL)")}
  ${opt("Electrones congelados · PROTON_CI", true, yes + ' <span class="cap">defecto nuevo</span>', "Un solo determinante electrónico (el HF); la CI es solo de protones.")}
  ${opt("CI multicomponente · MC_CASCI", false, no, "Los electrones también se correlacionarían en un espacio activo, con orbitales fijos.")}
  ${opt("CI con orbitales optimizados · MC_CASSCF", false, no, "Como MC_CASCI, optimizando además los orbitales.")}
  ${step(3, "Qué estados (Espacio de Fock)")}
  ${line(lab("Orbitales espaciales"), fl("3 ▴▾", 40), bt("Addition", { on: true }), bt("Removal"), bt("Both"), bt("Clear"))}${line(orbitals)}
  <div class="cap">Addition: añade un protón (N → N+1). Removal: lo quita (N → N−1). Cada orbital admite ↑ y ↓.</div>
  ${step(4, "Modelo de partida")}
  ${kv([["Protones iniciales", "INITIAL_PARTICLES", fl("2"), "N del estado de partida"], ["Etiqueta", "MOLECULE", fl("MOL"), "Nombre en los identificadores de estado"], ["Referencia", "REFERENCE_METHOD", sel("HF"), "HF calcula. ADFT <span class='bad'>no implementado</span>: h = F − G solo es exacto en HF"], ["Orbitales", "ORBITAL_POLICY", sel("COMMON", 110), "COMMON calcula. BIORTHOGONAL <span class='bad'>no implementado</span>"], ["Estados iniciales", "INITIAL_STATE_SOURCE", sel("MULTIPLET", 110), "Solo MULTIPLET disponible"], ["Máx. determinantes", "FOCK_MAX_DETERMINANTS", fl("20000"), "Sectores mayores se listan sin expandir"], ["Polos", "POLE_SOLVER", sel("DIRECT"), "DIRECT calcula. DYSON_ROOT es de PP2: <span class='bad'>no implementado</span>"]])}
  ${fold("Espectro, barridos y unidades", false)}
  ${line(bt("Calcular", { on: true }), bt("Detener", { off: true }), bt("Guardar resultados", { off: true }))}
  <div class="cap">Resultado aquí: estado (Certified / Warning / Failed); los polos en Telemetry.</div>`;
const blocked = `${opt("Propagador de 2.º orden (PP2)", true, no, "Se puede elegir y guardar en el .inp.")}
  <p class="bad">METHOD PROPAGATOR_PP2 is phase E (not available in this build)</p>
  ${line(bt("Calcular", { off: true }))}<hr style="border-color:var(--line)">
  ${opt("CI multicomponente · MC_CASCI", true, no, "Hoy es el valor por defecto del código: sin cambiarlo, la corrida no calcula.")}
  <p class="bad">CI_LEVEL MC_CASCI is not available in this build; use PROTON_CI</p>
  ${line(bt("Calcular", { off: true }), bt("Usar PROTON_CI", { on: true }))}
  <p class="cap">Regla: lo no implementado se ve, se explica y apaga «Calcular» con el motivo del motor. MC_CASSCF, igual («not operational»).</p>`;
const prop = row(block("ENERGÍAS DE ENLACE · subpestaña exacta", exact, 7),
  `<div style="flex:4;display:flex;flex-direction:column;gap:10px">${block("AL ELEGIR ALGO NO IMPLEMENTADO", blocked, "0")}
  ${block("ESPECTRO, BARRIDOS Y UNIDADES · desplegado", kv([["Ventana de ω", "OMEGA_MIN / MAX", fl("-20.0 / 20.0 eV"), "Rango dibujado"], ["Puntos", "OMEGA_POINTS", fl("4001"), "Resolución del dibujo"], ["Ensanchamiento", "ETA", fl("0.02 eV"), "Ancho de línea; no mueve polos"], ["Barrido de ETA", "ETA_SCAN", chk(false), "Comprueba que los picos no se mueven"], ["Barrido de espacio activo", "ACTIVE_SPACE_SCAN", chk(false), "Repite con menos orbitales: ¿convergió?"], ["Unidades", "OUTPUT_UNITS", fl("EV KCAL_MOL HARTREE"), "Unidades del reporte"]]), "0")}
  ${block("FUERA DE AQUÍ", `<p class="cap"><b>Sin editor (sin efecto hoy):</b> SPIN_ADAPTATION, ACTIVE_ELECTRON_ORBITALS, ORBITAL_SOURCE, NROOTS_INITIAL, NROOTS_FINAL, EIGENSOLVER, ROOT_ENERGY_WINDOW, SELF_ENERGY_CHANNELS, STORE_*, PRINT_*.</p><p class="cap"><b>En MÉTODO:</b> SPIN_CONTAMINATION_MAX, POLE_TOL, RESIDUE_CUTOFF, METRIC_THRESHOLD, HERMITICITY_TOL, SUM_RULE_ABS_TOL, SUM_RULE_REL_TOL, ETA_SHIFT_TOL, ACTIVE_SPACE_SHIFT_TOL.</p>`, "0")}</div>`);

// ---- 4. MP2 ----
const mp2Form = (on, state, result, running = false) => `${eq("E<sub>2</sub> = ¼ Σ<sub>ij∈oc</sub> Σ<sub>ab∈vir</sub> |⟨ij‖ab⟩|² / (ε<sub>i</sub>+ε<sub>j</sub>−ε<sub>a</sub>−ε<sub>b</sub>)", "E<sub>MP2</sub> = E<sub>HF</sub> + E<sub>2</sub> · Energía de correlación de segundo orden")}
  <p class="cap">${state}</p>
  ${line(lab("Partícula"), '<span class="k">todas las del sistema, por sectores</span> <span class="cap">(sin selector)</span>')}
  ${line(lab("Extensión"), bt(on ? "MP2 SÍ" : "MP2 NO", { on }))}
  ${line(lab("Núcleo"), `<span style="${on ? "" : "opacity:.4"}">${sel("TODOS LOS ELECTRONES", 170)}</span>`)}
  ${line(bt("Calcular", { on: on && !running, off: !on || running }), bt("Cancelar", { off: !running }))}
  ${result}`;
const mp2Res = table(["Resultado", "Valor"], [["E(MP2) / Eh", "-76.2000000000"], ["E correlación / Eh", "-0.2000000000"], ["Referencia y resultados", "guardados en mp2_result"]], [1]);
const mp2 = row(
  block("CORRELACIÓN (MP2) · terminado " + tag.i, mp2Form(true, "MP2 terminado; resultados guardados.", mp2Res), 1),
  block("DESACTIVADO", mp2Form(false, "MP2 desactivado.", ""), 1),
  block("EN EJECUCIÓN", mp2Form(true, "MP2 en ejecución.", ro("«Calcular» pide el nombre base y guarda (es el actual «Ejecutar MP2 y guardar resultados»). El botón «Criterios MP2» desaparece: sus nueve valores van a MÉTODO. «Referencia HF» sale del bloque: se elige en MÉTODO, antes del SCF."), true), 1));

// ---- 5. Angular ----
const sub = (on) => tabs(["Observables", "Orbitales", "Radial"], on);
const head = (run = false, cancel = false) => line(bt("Calcular", { on: !run, off: run }), bt("Cancelar con seguridad", { off: !cancel }));
const bad = (t) => `<span class="bad">${t}</span>`;
const say = (t) => `<p style="margin:0 0 6px">${t}</p>`;
const fixed = (cols, widths, rows, num = []) => `<table style="table-layout:fixed"><colgroup>${widths.map((w) => `<col${w ? ` style="width:${w}"` : ""}>`).join("")}</colgroup><tr>${cols.map((h, i) => `<th${num.includes(i) ? ' class="n"' : ""}>${h}</th>`).join("")}</tr>${rows.map((r) => `<tr>${r.map((v, i) => `<td${num.includes(i) ? ' class="n"' : ""}>${v}</td>`).join("")}</tr>`).join("")}</table>`;
const obs = (rows) => fixed(["Magnitud", "Valor", "Unidad", "Tolerancia", "Ecuación"], ["23%", "24%", "7%", "10%", ""], rows, [1, 3]);
const T5 = "1.0e-5";
const kinetic = fold("Cinética", true, say("Cuánta energía de movimiento tiene, y qué parte es de giro alrededor del núcleo.") + obs([
  ["Energía cinética T", "1.09053", "Eh", T5, "T = Tr(PT) = T<sub>rad</sub> + T<sub>ang</sub>"],
  ["· angular (componente física)", "0.184402", "Eh", T5, "T<sub>ang</sub> = (1/2m) Σ P<sub>μν</sub> ∫(r×∇φ<sub>μ</sub>)·(r×∇φ<sub>ν</sub>)/r² dV"],
  ["· radial (total − angular)", "0.906130", "Eh", T5, "T<sub>rad</sub> = T − T<sub>ang</sub>"],
  ["Weizsäcker", "0.712004", "Eh", T5, "T<sub>W</sub> = ∫|∇ρ|²/(8mρ) dV"],
  ["Pauli/Fermi", "0.378528", "Eh", T5, "T<sub>P</sub> = T − T<sub>W</sub>"],
]));
const momentum = fold("Momento angular", true, say("Si la densidad de cada partícula gira: 0 es puramente s.") + obs([
  ["⟨L²⟩ global", "1.01853", "ħ²", T5, "Σ<sub>i</sub>⟨l<sub>i</sub>²⟩ + Σ<sub>σ,k</sub> Tr[(P<sup>σ</sup>A<sub>k</sub>)²]"],
  ["Suma de ⟨lᵢ²⟩ individuales", "1.20411", "ħ²", T5, "Σ<sub>i</sub>⟨l<sub>i</sub>²⟩"],
]));
const radialG = fold("Radial", true, say("A qué distancia del núcleo está la partícula y cuánto se extiende.") + obs([
  ["Distancia radial media", "0.991205", "bohr", T5, "⟨r⟩ = (1/N) ∫ρ r dV"],
  ["Desviación estándar radial", "0.780112", "bohr", T5, "σ<sub>r</sub> = √(⟨r²⟩ − ⟨r⟩²)"],
  ["Radio de máxima densidad", "0.000000", "bohr", "2.31e-2", "máx ρ̄(r) · tolerancia = paso de malla"],
  ["Radio de máxima densidad radial", "0.800000", "bohr", "2.31e-2", "máx 4πr²ρ̄(r) · ídem"],
  [bad("Radio del 99.9 % de la densidad"), bad("4.33014"), bad("bohr"), bad(T5), "∫<sub>r&lt;r99.9</sub> ρ dV ≥ 0.999 N"],
]));
const mat = (h, rows) => `<table style="width:auto;margin:4px 0"><tr><th></th>${h.map((x) => `<th class="n">${x}</th>`).join("")}</tr>${rows.map(([n, ...v]) => `<tr><td><b>${n}</b></td>${v.map((x) => `<td class="n" style="min-width:90px">${x}</td>`).join("")}</tr>`).join("")}</table>`;
const multi = fold("Multipolos", true, say("Hacia dónde se desplaza y cómo se deforma respecto a una esfera (sin carga; dependen del origen).")
  + obs([["Dipolo  x · y · z", "0.00000 · 0.00000 · 0.21433", "bohr", T5, "d<sub>k</sub> = ∫ρ r<sub>k</sub> dV"], ["Anisotropía cuadrupolar", "0.041200", "—", T5, "√(Σ q<sub>kl</sub>²) / ⟨r²⟩, q = Q/N"]])
  + `<div class="cap" style="margin-top:6px">Cuadrupolo Q<sub>kl</sub> = ∫ρ (3r<sub>k</sub>r<sub>l</sub> − r²δ<sub>kl</sub>) dV · bohr² · tolerancia 1.0e-5 por elemento</div>`
  + mat(["x", "y", "z"], [["x", "-0.0512340", "0.00000", "0.00000"], ["y", "0.00000", "-0.0512340", "0.00000"], ["z", "0.00000", "0.00000", "0.102468"]]));
const ylm = fold("Composición l", true, say("Reparte ∫ρ² entre los armónicos esféricos (unidades bohr⁻³). No cuenta electrones: ρ² pesa las zonas densas.")
  + mat(["total", "α", "β"], [["l = 0 (s)", "0.117830", "0.0294575", "0.0294575"], ["l = 1 (p)", "0.0295970", "0.00739925", "0.00739925"], ["l = 2 (d)", "0.0118330", "0.00295825", "0.00295825"], ["l = 3 (f)", "0.000412000", "0.000103000", "0.000103000"], ["l = 4 (g)", "0.000139000", "0.0000347500", "0.0000347500"], ["resto (l > lmax)", "0.000139000", "0.0000347500", "0.0000347500"], ["∫ρ²", "0.159950", "0.0399875", "0.0399875"]])
  + `<div class="cap">α + β no suman el total: falta el término cruzado 2∫ρ<sub>α</sub>ρ<sub>β</sub>. ${tag.g} hoy son filas sueltas.</div>`
);
const control = fold("Control de malla · 41 de 42 términos pasan", true, say("Si la integración numérica es de fiar; no son resultados físicos.") + obs([
  ["N en la malla", "2.00000", "partículas", T5, "N = ∫ρ dV"],
  ["T en la malla − T", "7.20000e-9", "Eh", T5, "(1/2m) Σ P ∫∇φ·∇φ dV − T"],
  ["Residuo radial + angular − T", "3.30000e-9", "Eh", T5, "|T<sub>rad</sub><sup>malla</sup> + T<sub>ang</sub> − T|"],
  ["Residuo de norma, un centro", "7.80000e-16", "—", T5, "|∫4πr²ρ̄ dr − N|"],
]));
const angular = row(block("ESTRUCTURA ESPACIAL (ANGULAR) · Observables " + tag.i,
  head() + sub("Observables")
  + `<div style="border-left:5px solid var(--amber);padding:6px 10px;background:var(--raised)"><span class="pill wait">41 de 42 pasan</span> En rojo: cambia más que su tolerancia entre la malla principal y la de control.</div>`
  + fold("ELECTRON_0 · electrones", true, kinetic + momentum + radialG + multi + ylm + control)
  + fold("PROTON_1 · protones cuánticos (los mismos seis grupos)", false), 1));

const audit = row(card("AUDITORÍA DE COMPRENSIÓN · qué cambia", table(["Hoy", "Problema", "Propuesta"], [
  ["Una tabla plana con todas las especies", "No se sabe qué leer primero", "Por especie, seis grupos plegables con una frase cada uno"],
  ["Columna «Cambio de malla»", "No dice con qué se compara", "Tolerancia real de la fila; la que falla, en rojo (el cambio va en el globo)"],
  ["Columna «Ecuación» con solo un nombre", "No es una ecuación", "La fórmula"],
  ["T analítica y T en malla como dos observables", "Son la misma magnitud", "Una sola T; la diferencia, en Control de malla"],
  ["13 cifras", "Ruido", "6 cifras"],
  ["3 filas de dipolo y 9 de cuadrupolo", "Componentes sueltas", "Dipolo en una fila, cuadrupolo 3×3"],
  ["Pesos Ylm como filas sueltas", "Parecen electrones", "Matriz l × (total, α, β) de ∫ρ² en bohr⁻³"],
  ["Contactos (α-β y entre especies)", "Son de la densidad en el espacio", "Fuera: van con los campos de densidad (Visualización)"],
  ["⟨r²⟩ suelto", "Intermedio de σ<sub>r</sub>", "Solo en el .csv"],
  ["«Átomo de origen», «Guardar», párrafo inicial, parámetros", "Sin efecto, duplicados o criterios", "Fuera o a MÉTODO"],
]), 1));

const bar = (parts) => `<div style="display:flex;height:16px;border:1px solid var(--line);border-radius:4px;overflow:hidden;min-width:150px">${parts.map(([w, c]) => `<span style="width:${w}%;background:var(--${c})"></span>`).join("")}</div>`;
const LC = ["accent", "proton", "green", "amber", "new", "muted"];
const lbar = (v) => bar(v.map((x, i) => [x, LC[i]]));
const legend = ["s", "p", "d", "f", "g", "resto"].map((t, i) => `<span style="white-space:nowrap"><span style="display:inline-block;width:9px;height:9px;background:var(--${LC[i]})"></span> ${t}</span>`).join(" &nbsp;");
const orb = table(["Orbital", "Energía (Eh)", "Ocupación", "Carácter (s p d f g resto)", "Lectura"], [
  ["1 alpha (occupied)", "-20.5421", "1", lbar([99.9, 0.1, 0, 0, 0, 0]), "99.9 % s"],
  ["2 alpha (occupied)", "-1.35120", "1", lbar([87.4, 11.9, 0.6, 0.1, 0, 0]), "87.4 % s, 11.9 % p"],
  ["3–4 alpha (HOMO), degenerate", "-0.710300", "2", lbar([0, 96.2, 3.5, 0.3, 0, 0]), "96.2 % p"],
  ["5 alpha (LUMO)", "0.0821000", "0", lbar([62, 30, 6, 1, 0, 1]), "62.0 % s, 30.0 % p"],
], [1, 2]);
const R = Array.from({ length: 25 }, (_, i) => i * 0.2);
const g = (label, f) => chart({ w: 390, h: 150, lo: 0, x: R, marks: [1.0, 4.4], xlabel: "r / bohr", series: [{ name: label, c: "var(--accent)", v: R.map(f) }] });
const radial = row(
  block("ORBITALES " + tag.i, sub("Orbitales") + say("De qué tipo es cada orbital visto desde el núcleo; aquí los pesos son fracciones de una partícula y suman 1.") + `<p class="cap">${legend}</p>` + orb + `<p class="cap">Degenerados en una fila con pesos promediados. «resto» es l &gt; lmax. El globo da los seis números.</p>`, 6),
  block("RADIAL " + tag.i, sub("Radial") + line(sel("ELECTRON_0", 110), `<span class="cap">${chk(false)} log ρ̄</span>`, sel("bohr", 50), '<span class="pill ok">GRID CHECK PASSED</span>')
    + `<div class="cap">Densidad a distancia r (promedio esférico)</div>` + g("ρ̄(r) / bohr⁻³", (r) => 2.9 * Math.exp(-2.3 * r))
    + `<div class="cap">Cuánta partícula hay en la capa de radio r (el área es N)</div>` + g("4πr²ρ̄(r) / bohr⁻¹", (r) => 4 * Math.PI * r * r * 2.9 * Math.exp(-2.3 * r))
    + `<div class="cap">Líneas ámbar: ⟨r⟩ y r 99.9 %. ∫4πr²ρ̄ dr − N = 7.8e-16</div>`, "0 0 430px"));

// ---- 6. estados ----
const states = row(
  block("SIN SCF", head(true) + `<p class="cap">Needs a converged SCF. «Calcular» apagado y sin tablas.</p>`),
  block("CALCULANDO", head(true, true) + `<div class="field" style="width:100%;padding:0"><div style="width:50%;background:var(--accent);color:var(--card);padding:2px 7px">Independent check grid</div></div><p class="cap">El análisis angular corre en segundo plano. Puedes seguir inspeccionando y rotando la molécula.</p>`),
  block("SISTEMA NO ADMITIDO (H₂O)", `<p class="bad">Angular analysis supports exactly one classical nucleus plus quantum protons; found 3 classical atoms.</p><p class="cap">Se avisa antes de calcular: SCF convergido, no periódico, T = 0, un solo núcleo clásico.</p>`));

const notes = row(
  card("QUÉ REQUIERE CÓDIGO", `<ul><li>WinQM.cpp: Angular deja de ser pestaña; WinProp.cpp: tres bloques.</li>
    <li>Energías de enlace: subpestañas renombradas, texto «relaja / congela», fuera G1PP-1, G2PP, propBox y la segunda fila (G1PP solo usa la primera selección).</li>
    <li>No implementado: apagar «Calcular» y mostrar el motivo antes de correr; CI_LEVEL por defecto PROTON_CI (también batch).</li>
    <li>WinAngular.cpp: grupos, matrices, fórmulas, 6 cifras y tolerancia por fila (StaticObservable no la lleva: añadirla; ya está en static_analysis.csv).</li>
    <li>${tag.g} MÉTODO: parámetros de Angular, umbrales MP2 y del propagador.</li></ul>`),
  card("SOBRE ESTA HOJA", `<p>${tag.i} energías, observables, orbitales y curvas son ilustrativos, no salida de AGAVE. ${tag.p} la ecuación del nivel exacto no está en EquationTable.inc. Los mensajes en inglés son los del motor (PropagatorRun.cpp, StaticAnalysis.cpp).</p>`));

emit("properties-sheet", {
  fig: "Fig P1", corner: "CONSTRUCTOR · PROPERTIES",
  title: "Properties: energías de enlace, correlación y estructura espacial",
  lead: "Tres bloques con la misma forma: ecuación, partícula, Calcular y resultado. Lo no implementado se ve y se explica; los umbrales se fijan en MÉTODO y Telemetry solo los lee.",
  body: `<h2>1 · La página</h2>${page}<h2>2 · Energías de enlace · Funciones de Green (diagonal)</h2>${energies}<h2>3 · Energías de enlace · Propagador protónico (exacto)</h2>${prop}<h2>4 · Correlación (MP2)</h2>${mp2}<h2>5 · Estructura espacial (Angular)</h2>${angular}${audit}${radial}<h2>6 · Estados de Angular</h2>${states}<h2>Anotaciones</h2>${notes}`,
});
