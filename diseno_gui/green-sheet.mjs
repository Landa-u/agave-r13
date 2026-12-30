import { emit, card, row, table, tag, pill } from "./flat-kit.mjs";

// HOY: WinProp.cpp (pestaña) y GAPP.cpp (autoenergía diagonal), árbol del 2026-12-29 con el hilo propio aún sin commit
const P = tag.p, I = tag.i, G = tag.g;
const nm = (s) => `<span class="k">${s}</span>`;
const bt = (t, on) => `<span class="btn${on ? " on" : ""}">${t}</span>`;
const off = (t) => `<span style="opacity:.4">${bt(t)}</span>`;
const fl = (v, o = "") => `<span class="field" style="${o}">${v}</span>`;
const code = (k) => `<code style="font-size:10.5px">${k}</code>`;
const q = (t) => `<span title="${t}" style="display:inline-block;width:14px;height:14px;line-height:13px;text-align:center;border:1px solid var(--accent);color:var(--accent);border-radius:50%;font-size:10px;margin-left:5px;cursor:help">?</span>`;
const bar = (...b) => `<p style="display:flex;gap:6px;flex-wrap:wrap;margin:8px 0">${b.join("")}</p>`;
const note = (s) => `<p class="cap" style="margin-top:8px">${s}</p>`;
const tabs = `<div class="tabs"><span class="on">Orbital energy (Green)</span><span>Proton propagator</span></div>`;
const sel = (label, help, value, grow = 1) => `<div style="flex:${grow};min-width:0"><div class="cap">${label}${q(help)}</div>${fl(value + " ▾", "display:block")}</div>`;
const line = (...s) => `<div style="display:flex;gap:8px;margin:7px 0">${s.join("")}</div>`;
const listbox = (...l) => `<div style="border:1px solid var(--line);background:var(--card);border-radius:4px;padding:5px 8px;color:var(--ink);font-size:12px">${l.join("<br>")}</div>`;
const warn = (s) => `<div style="border-left:3px solid var(--amber);padding:3px 8px;margin:7px 0;font-size:11.5px;color:var(--ink)">${s}</div>`;

// ---- MathML ----
const mi = (s) => `<mi>${s}</mi>`, mo = (s) => `<mo>${s}</mo>`, mn = (s) => `<mn>${s}</mn>`;
const r = (...a) => `<mrow>${a.join("")}</mrow>`;
const sub = (a, b) => `<msub>${a}${b}</msub>`, sup = (a, b) => `<msup>${a}${b}</msup>`, ss = (a, b, c) => `<msubsup>${a}${b}${c}</msubsup>`;
const frac = (a, b) => `<mfrac>${a}${b}</mfrac>`;
const sum = (i) => `<munder><mo>∑</mo>${i}</munder>`;
const t = (s) => `<mtext>${s}</mtext>`;
const math = (...a) => `<math display="block" style="color:var(--ink);font-size:14px;margin:5px 0">${r(...a)}</math>`;
const w = mi("ω"), eps = (i) => sub(mi("ε"), mi(i)), S = (n) => ss(mi("Σ"), r(mi("p"), mi("p")), r(mo("("), mn(n), mo(")")));
const Sw = (n) => r(S(n), mo("("), w, mo(")"));
const Sinf = r(ss(mi("Σ"), r(mi("p"), mi("p")), r(mo("("), mn("3"), mo(")"))), mo("("), mi("∞"), mo(")"));
const dag = (a) => sup(mi(a), mo("†"));
const D = r(mi("D"), mo("("), w, mo(")"));
const vDu = r(dag("v"), D, mi("u")), uDv = r(dag("u"), D, mi("v")), vDVDv = r(dag("v"), D, mi("V"), D, mi("v"));
const pole = (...s) => math(w, mo("="), eps("p"), ...s);
const asym = (a, b) => r(mo("⟨"), t(a), mo("‖"), t(b), mo("⟩"));
const den = (...x) => r(...x);

// ---- 1. hoy ----
const hoy = card("LA PESTAÑA HOY (verificado en WinProp.cpp)", tabs
  + `<p>${nm("Energías de enlace · Koopmans y G1PP")}${q("Koopmans: negativo de la energía del orbital SCF. G1PP: polo del propagador diagonal.")}</p>`
  + `<p class="cap">[ una sola ecuación ]</p>`
  + line(fl("Particle binding energies ▾"), fl("SCF ▾"), bt("Evaluate"))
  + line(fl("Electron ▾"), fl("Alpha ▾"), fl("5 ▴▾"))
  + listbox("Particle binding energies(SCF) = 13.816 eV")
  + note("Seis controles sin etiqueta. G1PP-2, P3, 3 y P4 muestran la misma ecuación ω = ε + Σ(ω) (UpdateEquation, WinProp.cpp). El hilo propio y «Detener» ya están en el árbol, sin commit."), 1);
const cambio = card(`LOS SELECTORES ${P}`, table(["Hoy (orden del código)", "Propuesta", "Qué decide", "Opciones"], [
  [nm("combo «Particle binding energies»"), "se quita: queda el título", "solo tiene una opción", "—"],
  [nm("combo de teoría"), "«Método»", "qué autoenergía corrige al orbital; cambia la ecuación", "Koopmans (SCF) · G1PP-2 · G1PP-P3 · G1PP-3 · G1PP-P4"],
  [nm("Evaluate"), "«Calcular»", "resuelve para un solo orbital", "—"],
  [nm("combo de especie"), "«Partícula»", "de qué especie es el orbital", "Electrón · Positrón · Protón (apagar las que el sistema no tiene)"],
  [nm("combo de espín"), "«Espín»", "bloque α o β de orbitales", "Alfa · Beta"],
  [nm("número"), "«Orbital n.º»", "cuál, contado desde el más bajo, empieza en 1; por omisión el HOMO", "marca al lado: HOMO, HOMO−1, LUMO…"],
]), 2.1);

// ---- 2. propuesta ----
const form = (method, extra = "") => line(sel("Método", "Cuánta correlación entra en la corrección del orbital. Koopmans: ninguna.", method))
  + line(sel("Partícula", "Especie cuyo orbital se corrige.", "Electrón"), sel("Espín", "Orbitales alfa o beta.", "Alfa"),
    `<div style="flex:1"><div class="cap">Orbital n.º${q("Contado desde el de menor energía, empieza en 1. Al abrir: el último ocupado (HOMO).")}</div>${fl("5 ▴▾")} <span class="pill na">HOMO</span></div>`)
  + extra;
const head = `<p>${nm("Energías de enlace · Koopmans y G1PP")}${q("Energía necesaria para quitar (orbital ocupado) o ganada al añadir (virtual) una partícula en el orbital elegido.")}</p>`;
const full = card(`PESTAÑA PROPUESTA, resultado ${P}`, tabs + head + form("G1PP-P3")
  + `<p class="cap" style="margin-bottom:0">Ecuación que se resuelve (cambia con «Método», ver 3):</p>`
  + pole(mo("+"), Sw("2"), mo("+"), sup(mi("v"), mo("†")), D, mi("u"), mo("+"), vDVDv, mo(","), mi("&#8195;"), mi("I"), mo("="), mo("−"), w)
  + bar(bt("Calcular", true))
  + listbox(`${nm("HOMO α · G1PP-P3")} &#8195; <span class="hero" style="font-size:18px">12.44 eV</span> ${I}`, `Koopmans 13.82 eV · corrección −1.38 eV ${P}`, `Convergió en 4 ciclos · 3 s ${P}`)
  + warn("Resultado <b>diagonal</b>: corrige solo este orbital, sin mezclarlo con otros. No da el espectro de polos IP/EA ni está certificado.")
  + note("Orbital virtual: la línea dice «afinidad» (−ω) en vez de «energía de enlace»."), 1.2);
const calc = card(`CALCULANDO ${G}`, '<div style="opacity:.4">' + form("G1PP-P3") + "</div>"
  + bar(off("Calcular"), bt("Detener", true))
  + listbox("Calculando G1PP-P3: ciclo 2 · 14 s")
  + note("Texto y botón tal como están en el árbol. Corre en hilo propio y bloquea selectores, MP2, Angular, geometría, gráficas y tareas SCF. Máximo 30 ciclos de Newton; no hay porcentaje.")
  + note(`${P} En el ciclo 0 de G1PP-3 y P4 escribir la etapa: «Calculando G1PP-3: autoenergía constante · 8 s».`)
  + `<p class="cap" style="margin-top:8px">Al pulsar Detener:</p>` + listbox("Deteniendo al terminar el ciclo en curso…")
  + `<p class="cap" style="margin-top:8px">Después:</p>` + listbox("■ Detenido: no se reporta energía de enlace.")
  + note("El corte es entre ciclos; un ciclo grande o la autoenergía constante no se interrumpen."), 1);
const bad = card("ERROR, NO CONVERGIDO, NO SE PUEDE", table(["Situación", "Mensaje (literal del código)"], [
  [nm("No converge en 30 ciclos o polo singular"), `${pill("bad")}<br>«✕ El propagador diagonal no convergió.» y aviso «…no convergió o tiene un polo singular; no se reporta energía de enlace.»`],
  [nm("Sin SCF convergido, especie u orbital inexistente"), "«Se requiere una referencia convergida y especies/orbitales disponibles.»"],
  [nm("Ocupaciones fraccionarias (SMEAR) con G1PP"), "«El propagador diagonal necesita ocupaciones enteras; SMEAR dejó fraccionarias.»"],
  [nm("Referencia que no es Hartree–Fock con G1PP") + P, "Hoy no se comprueba. Propuesto: «G1PP requiere una referencia Hartree–Fock.»"],
]) + note("Nunca se muestra un número de una corrida no convergida o detenida."), 1.1);

// ---- 3. ecuación por método ----
const mcard = (name, eqs, say, flex = 1) => card(name, eqs + note(say), flex);
const m1 = mcard("KOOPMANS (SCF) = G1PP-1", pole() + math(mi("I"), mo("="), mo("−"), eps("p")),
  "Sin autoenergía: la energía del orbital SCF con los demás congelados. WinProp.cpp (rama «SCF»); GAPP.cpp:165 y 803.");
const m2 = mcard("G1PP-2", pole(mo("+"), Sw("2")) + math(S("2"), mo("="), dag("v"), D, mi("v")),
  "Segundo orden completo (2hp y 2ph). GAPP.cpp:240.");
const mp3 = mcard("G1PP-P3", `<p class="cap" style="margin:0">Solo electrones</p>` + pole(mo("+"), Sw("2"), mo("+"), sub(r(mo("["), vDu, mo("+"), vDVDv, mo("]")), t("2hp")))
  + `<p class="cap" style="margin:0">Con protón o positrón en el sistema (multiespecie)</p>` + pole(mo("+"), Sw("2"), mo("+"), sub(r(mo("["), vDu, mo("+"), vDVDv, mo("]")), t("2hp+2ph"))),
  "Sin término constante, una vez v†Du. La primera coincide con la forma P3 de Ortiz (1996); la segunda no es el P3 de libro. GAPP.cpp:204, 228, 248–255.", 1.3);
const m3 = mcard("G1PP-3", pole(mo("+"), Sinf, mo("+"), Sw("2")) + math(mo("+"), vDu, mo("+"), uDv, mo("+"), vDVDv),
  "Tercer orden completo (2hp y 2ph) más la parte sin dependencia de ω. GAPP.cpp:808 (constante), 252 + 262 (v†Du dos veces), 254.");
const m4 = mcard("G1PP-P4", pole(mo("+"), Sinf, mo("+"), Sw("2"), mo("+"), vDu, mo("+"), uDv, mo("+"), vDVDv)
  + math(mo("+"), r(dag("u"), D, mi("u")), mo("+"), r(dag("u"), D, mi("V"), D, mi("v")), mo("+"), r(dag("v"), D, mi("V"), D, mi("u")), mo("+"), r(dag("v"), D, mi("V"), D, mi("V"), D, mi("v"))),
  "G1PP-3 más cuatro términos de cuarto orden (GAPP.cpp:269–271). No es el cuarto orden completo: la constante sigue en tercer orden. El código cita la tesis de Tamayo, ec. (5.1); no la comprobé contra la tesis.", 1.5);

const def = (name, ml, where) => `<div style="display:flex;gap:12px;align-items:center;border-bottom:1px solid var(--line);padding:6px 0"><div style="width:190px">${nm(name)}</div><div style="flex:1">${ml}</div><div class="cap" style="width:250px">${where}</div></div>`;
const hp = den(w, mo("+"), eps("a"), mo("−"), eps("i"), mo("−"), eps("j"));
const ph = den(w, mo("+"), eps("i"), mo("−"), eps("a"), mo("−"), eps("b"));
const defs = [
  def("Σ⁽²⁾ escrita entera", math(S("2"), mo("="), frac(mn("1"), mn("2")), sum(r(mi("a"), mi("i"), mi("j"))), frac(sup(r(mo("|"), asym("pa", "ij"), mo("|")), mn("2")), hp), mo("+"), frac(mn("1"), mn("2")), sum(r(mi("i"), mi("a"), mi("b"))), frac(sup(r(mo("|"), asym("pi", "ab"), mo("|")), mn("2")), ph)),
    "i, j ocupados; a, b virtuales; espín-orbitales de todas las especies."),
  def("v (primer orden)", math(sub(mi("v"), r(mi("i"), mi("j"), mi("a"))), mo("="), frac(asym("pa", "ij"), t("√2")), mo(","), mi("&#8195;"), sub(mi("v"), r(mi("a"), mi("b"), mi("i"))), mo("="), frac(asym("pi", "ab"), t("√2"))),
    "FVA, GAPP.cpp:463; índices «2hp» (ija) y «2ph» (abi)."),
  def("D(ω) (denominadores)", math(sub(mi("D"), r(mi("i"), mi("j"), mi("a"))), mo("="), frac(mn("1"), hp), mo(","), mi("&#8195;"), sub(mi("D"), r(mi("a"), mi("b"), mi("i"))), mo("="), frac(mn("1"), ph)),
    "FFF, GAPP.cpp:281. Si el denominador es ≈ 0 el término se omite sin avisar (línea 290)."),
  def("u (segundo orden), 2hp", math(sub(mi("u"), r(mi("i"), mi("j"), mi("a"))), mo("="), frac(mn("1"), t("√2")), mo("["), frac(mn("1"), mn("2")), sum(r(mi("b"), mi("c"))), frac(r(asym("pa", "bc"), asym("ij", "bc")), den(eps("i"), mo("+"), eps("j"), mo("−"), eps("b"), mo("−"), eps("c"))), mo("−"), mn("2"), sum(r(mi("b"), mi("k"))), frac(r(asym("pk", "jb"), asym("ik", "ab")), den(eps("i"), mo("+"), eps("k"), mo("−"), eps("a"), mo("−"), eps("b"))), mo("]")),
    "FVA2, GAPP.cpp:526. El factor 2 hace la antisimetrización en i, j."),
  def("u (segundo orden), 2ph", math(sub(mi("u"), r(mi("a"), mi("b"), mi("i"))), mo("="), frac(mn("1"), t("√2")), mo("["), frac(mn("1"), mn("2")), sum(r(mi("j"), mi("k"))), frac(r(asym("pi", "jk"), asym("ab", "jk")), den(eps("j"), mo("+"), eps("k"), mo("−"), eps("a"), mo("−"), eps("b"))), mo("−"), mn("2"), sum(r(mi("c"), mi("j"))), frac(r(asym("pc", "bj"), asym("ac", "ij")), den(eps("i"), mo("+"), eps("j"), mo("−"), eps("a"), mo("−"), eps("c"))), mo("]")),
    "FVA2, segunda mitad. P3 solo de electrones no la usa."),
  def("V sobre un vector x, 2hp", math(sub(r(mo("("), mi("V"), mi("x"), mo(")")), r(mi("i"), mi("j"), mi("a"))), mo("="), mo("−"), frac(mn("1"), mn("2")), sum(r(mi("k"), mi("l"))), asym("ij", "kl"), sub(mi("x"), r(mi("k"), mi("l"), mi("a"))), mo("+"), mn("2"), sum(r(mi("l"), mi("b"))), asym("ib", "al"), sub(mi("x"), r(mi("j"), mi("l"), mi("b")))),
    "FVF, GAPP.cpp:621."),
  def("V sobre un vector x, 2ph", math(sub(r(mo("("), mi("V"), mi("x"), mo(")")), r(mi("a"), mi("b"), mi("i"))), mo("="), frac(mn("1"), mn("2")), sum(r(mi("c"), mi("d"))), asym("ab", "cd"), sub(mi("x"), r(mi("c"), mi("d"), mi("i"))), mo("−"), mn("2"), sum(r(mi("j"), mi("d"))), asym("aj", "id"), sub(mi("x"), r(mi("b"), mi("d"), mi("j")))),
    "FVF, segunda mitad."),
  def("Σ⁽³⁾(∞), constante", math(Sinf, mo("="), sum(r(mi("q"), mi("r"))), asym("pq", "pr"), ss(mi("γ"), r(mi("r"), mi("q")), r(mo("("), mn("2"), mo(")")))),
    "AVA3, GAPP.cpp:820. Contracción con la densidad de segundo orden γ (bloques oo, ov, vv). Solo G1PP-3 y P4."),
  def("Cómo se resuelve", math(mi("Z"), mo("="), frac(mn("1"), r(mn("1"), mo("−"), sup(mi("Σ"), mo("′")), mo("("), w, mo(")"))), mo(","), mi("&#8195;"), t("|Δω| &lt; 0.001 eV, máximo 30 ciclos")),
    "Newton–Raphson, GAPP.cpp:102–139. Z (intensidad del polo) se calcula y no se muestra."),
].join("");

// ---- 4. código contra libro ----
const diff = card("DONDE EL CÓDIGO NO COINCIDE O PIDE CUIDADO (lectura del código, sin prueba numérica)", table(["Hallazgo", "Efecto", "Dónde"], [
  [nm("P4: falta un término de la derivada") + "<br>−2 (Du)·(V D² v)", "La energía convergida no cambia (el punto fijo es el mismo); Newton puede tardar más y Z sale mal.", "GAPP.cpp:272–275"],
  [nm("P3 con protón o positrón en el sistema"), "No es el P3 de libro: incluye también 2ph en u y en V. La pantalla debe decir «P3 multiespecie (incluye 2ph)».", "GAPP.cpp:204, 228, 250"],
  [nm("Varias especies: desfase de índices") + " (confirmado por lectura; efecto numérico sin probar)", "El «break» solo sale del ciclo de espín; para una partícula que no es de la última especie, el desplazamiento de sus integrales suma las especies siguientes. Con solo electrones no afecta.", "GAPP.cpp:385 (SOERI)"],
  [nm("Referencia no Hartree–Fock"), "G1PP sobre Kohn–Sham cuenta dos veces la correlación; no se impide.", "WinProp.cpp, Evaluate"],
]), 1);

// ---- criterios ----
const crit = card("CRITERIOS DE LA RAÍZ", table(["Criterio", "Qué mide", "Umbral", "Valor", "Estado"], [
  [nm("Paso de Newton |Δω|"), "cuánto cambió ω en el último ciclo", "&lt; 0.001 eV (111, 130)", `2e−05 eV ${I} ${P}`, pill("ok")],
  [nm("Ciclos"), "cuántos pasos hicieron falta", "máx 30 (112)", `4 ${I} ${G}`, pill("ok")],
  [nm("Denominador de Newton |1−Σ′|"), "si el paso se puede calcular", "≥ 1e−12 (124)", `1.11 ${I} ${P}`, pill("ok")],
  [nm("Σ, Σ′ y ω finitas"), "que no haya desbordamiento", "finitas (124, 128)", `sí ${I} ${P}`, pill("ok")],
  [nm("Residuo |ω−ω₀−Σ|"), "cuánto falta para cumplir la ecuación", "≤ 0.001 eV (133–134); solo cambia el signo de Z", `3e−05 eV ${I} ${P}`, pill("ok") + P],
  [nm("Intensidad del polo Z"), "1/(1−Σ′): peso del orbital en el polo", "sin umbral (126)", `0.90 ${I} ${P}`, pill("na")],
  [nm("Denominadores omitidos"), "términos de Σ descartados por |ω+Δ| ≈ 0", "≤ 1e−14 Eh (TOLNUM, 290)", `sin dato ${P}`, pill("na")],
]) + note("Entre paréntesis, línea de GAPP.cpp. Hoy el motor solo entrega convergido o no y el número de ciclo; Z se imprime en consola (GAPP.cpp:95–97). El resto es PROPUESTO.")
  + note("<b>Signo de Z</b> (133–134): al cumplirse |Δω|, se comprueba |ω−ω₀−Σ| con la Σ del ciclo anterior. Si excede 0.001 eV, el código invierte el signo de Z como marca de residuo alto y aun así devuelve «convergido». Un Z negativo no es una intensidad negativa.")
  + note("<b>Denominadores omitidos</b> (290): el término se pone en cero sin avisar ni contar, así que Σ puede estar incompleta justo cerca de un polo."), 1);

// ---- ayudas ----
const helps = card(`AYUDAS «?» ${P}`, table(["Control u opción", "Texto (una línea)"], [
  [nm("Método · Koopmans (SCF)"), "Sin correlación: la energía del orbital SCF cambiada de signo."],
  [nm("Método · G1PP-2"), "Segundo orden: primera corrección por correlación y relajación."],
  [nm("Método · G1PP-P3"), "Tercer orden parcial; con solo electrones omite los términos 2ph."],
  [nm("Método · G1PP-3"), "Tercer orden completo; cuesta más que P3."],
  [nm("Método · G1PP-P4"), "G1PP-3 más cuatro términos de cuarto orden; no es el cuarto orden completo."],
  [nm("Partícula"), "De quién es el orbital; la autoenergía suma todas las especies del sistema."],
  [nm("Espín"), "Orbitales alfa o beta; en una especie restringida son los mismos."],
  [nm("Orbital n.º"), "Virtual = afinidad. Al abrir sigue al HOMO; en cuanto usted elige, deja de seguirlo."],
]), 1);

// ---- batch y relación ----
const batch = card(`EN BATCH (.inp) ${G}`, table(["Clave", "Valores", "Por omisión"], [
  [code("DIAGONAL_G1PP"), "ON · OFF", "OFF"],
  [code("DIAGONAL_G1PP_METHOD"), "G1PP-1 · G1PP-2 · G1PP-P3 · G1PP-3 · G1PP-P4", "G1PP-2"],
  [code("DIAGONAL_G1PP_SPIN"), "ALPHA · BETA", "ALPHA"],
  [code("DIAGONAL_G1PP_ORBITAL"), "HOMO · número desde 1", "HOMO"],
]) + note("El batch <b>solo calcula el protón</b> (una especie protónica cuántica); por omisión G1PP-2, alfa, HOMO. Claves: JobManager.cpp:966–983; valores por omisión: JobManager.h:76–77; elección del protón: DeltaSCF.cpp:225. Sale en &lt;job&gt;_proton_affinity.csv y en el .agvchk como G1PP_DIAGONAL."), 1);
const rel = card("RELACIÓN CON «PROTON PROPAGATOR»", table(["", "Orbital energy (Green), G1PP diagonal", "Proton propagator (G1PP)"], [
  [nm("Alcance"), "un orbital; electrón, positrón o protón", "protón; estados elegidos en el espacio de Fock"],
  [nm("Motor"), "GAPP::Diagonal", "RunPropagator (bloque PROPAGATOR del .inp)"],
  [nm("Certificación"), "ninguna", "reglas de suma y certificación por ruta"],
  [nm("En la tabla de afinidad"), "G1PP_DIAGONAL · NOT CERTIFIED", "G1PP · CERTIFIED, PARTIAL o NOT CERTIFIED"],
]) + note("Comparten el nombre G1PP, pero no el cálculo; mientras corre uno, el otro queda bloqueado.")
  + note(`<b>¿Sale rotulado sin certificación?</b> Sí. En la pestaña: «Estado: resultado G1PP diagonal; sin polos IP/EA completos ni certificación espectral.» En batch: NOT CERTIFIED y «diagonal approximation, no certification». El resultado de la pestaña solo se lista en pantalla: Evaluate no lo guarda en el .agvchk.`), 1.2);

// ---- 5. decisiones ----
const dec = card(`DECISIONES POR APROBAR ${P}`, table(["n.º", "Decisión"], [
  [1, "<b>Varias especies</b> (desfase en GAPP.cpp:385, confirmado por lectura, efecto numérico sin probar): bloquear G1PP para una partícula que no sea la última especie (recomendado), o dejarlo correr con aviso."],
  [2, "Quitar el combo «Particle binding energies» (una sola opción)."],
  [3, "Textos en español: Método, Partícula, Espín, Orbital n.º, Calcular. Cambiar «SCF» por «Koopmans (SCF)» sin cambiar los nombres internos."],
  [4, "Ecuación debajo de los selectores, una por método y dos para P3 (imágenes en tools/render_equations.py, forma compacta de la sección 3; las definiciones de v, u, V, D en el «?»)."],
  [5, "Mostrar Koopmans, corrección, criterios, ciclos y segundos junto al resultado (requiere que el motor entregue Z y residuo)."],
  [6, "Impedir G1PP si la referencia no es Hartree–Fock."],
  [7, "Corregir en el motor el término que falta en la derivada de P4."],
]), 1);

emit("green-sheet", {
  fig: "Fig G1", corner: "PROPERTIES · ORBITAL ENERGY (GREEN)",
  title: "Energía de un orbital con funciones de Green",
  lead: `${G} ya existe en el código o en el árbol de trabajo; ${P} por programar; ${I} número inventado para mostrar el formato. La autoenergía de cada método está transcrita de GAPP.cpp.`,
  body: `<h2>1 · Hoy</h2>${row(hoy, cambio)}<h2>2 · La pestaña y sus estados</h2>${row(full, calc, bad)}<h2>3 · La ecuación que cambia con el método</h2>${row(m1, m2, mp3)}${row(m3, m4)}<h2>4 · Qué es cada símbolo</h2>${row(card("", defs))}<h2>5 · Criterios y ayudas</h2>${row(crit)}${row(helps)}<h2>6 · Batch y la pestaña vecina</h2>${row(batch, rel)}<h2>7 · Código contra libro y decisiones</h2>${row(diff)}${row(dec)}`,
});
