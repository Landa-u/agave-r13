#!/usr/bin/env python3
"""Renderiza las ecuaciones de la GUI (mathtext de matplotlib) a PNG negro sobre transparente;
la GUI las recolorea con el tema. Genera src/equations/*.png, src/EquationTable.inc y el bloque /eq de src/agave.qrc.
Uso: ~/.local/eqvenv/bin/python tools/render_equations.py"""
import os, re
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["mathtext.fontset"]="cm"
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "src", "equations")

# clave, nombre (español), latex
EQ = [
 # DFT conceptual, en el orden de la jerarquía de derivadas de E[N,v(r)] (Geerlings 2003, Esquema 4, p. 1799): μ, η, f(r); ω derivado
 ("cdft_potencial", "Potencial químico y energías de ionización y afinidad", r"\mu=\left(\frac{\partial E}{\partial N}\right)_v=-\frac{I+A}{2},\quad I=E(N-1)-E(N),\quad A=E(N)-E(N+1)"),
 ("cdft_koopmans", "I y A por Koopmans (orbitales congelados)", r"I\approx-\varepsilon_{\mathrm{HOMO}},\quad A\approx-\varepsilon_{\mathrm{LUMO}},\quad \mu\approx\frac{\varepsilon_{\mathrm{HOMO}}+\varepsilon_{\mathrm{LUMO}}}{2}"),
 ("cdft_adpt_ia", "I y A en ADPT (con relajación)", r"I=-\varepsilon_{H}+\frac{1}{2}\frac{\partial\varepsilon_{H}}{\partial n_{H}},\qquad A=-\varepsilon_{L}-\frac{1}{2}\frac{\partial\varepsilon_{L}}{\partial n_{L}}"),
 ("cdft_dureza", "Dureza y blandura globales", r"\eta=\frac{1}{2}\left(\frac{\partial^2 E}{\partial N^2}\right)_v=\frac{I-A}{2},\qquad S=\frac{1}{2\eta}"),
 ("cdft_locales", "Función de Fukui y blandura local", r"f^{\pm}(\mathbf{r})=\left(\frac{\partial\rho(\mathbf{r})}{\partial N}\right)^{\pm}_v,\qquad s^{\pm}(\mathbf{r})=S\,f^{\pm}(\mathbf{r})"),
 ("cdft_electro", "Electrofilicidad y transferencia máxima", r"\omega=\frac{\mu^2}{4\eta},\qquad \Delta N_{\max}=-\frac{\mu}{2\eta}"),
 ("cdft_gran", "Conjunto gran canónico", r"\Omega=E-\mu N,\quad N=-\left(\frac{\partial\Omega}{\partial\mu}\right)_v,\quad S=\left(\frac{\partial N}{\partial\mu}\right)_v=\frac{1}{2\eta},\quad s=S\,f"),
 # ADPT
 ("adpt_respuesta", "Respuesta de la densidad auxiliar", r"\left(\frac{1}{2}\mathbf{G}-\mathbf{A}\,\mathbf{M}\right)\mathbf{x}^{(\lambda)}=\mathbf{b}^{(\lambda)}"),
 ("adpt_nucleo", "Núcleo de intercambio-correlación", r"\mathbf{M}=\mathbf{1}+\mathbf{G}^{-1}\mathbf{f}_{xc}"),
 ("adpt_acople", "Matriz de acoplamiento de Coulomb", r"A_{kl}=\sum_{i\in\mathrm{oc}}\sum_{a\in\mathrm{vir}}\frac{(k\|ia)\,(ia\|l)}{\varepsilon_i-\varepsilon_a}"),
 ("adpt_fukui", "Respuesta de la densidad al número de electrones", r"\frac{\partial P}{\partial N}=P^{F}+P^{R},\qquad \mathbf{b}=\frac{1}{2}\,\mathbf{J}(P^{F})"),
 ("adpt_orbital", "Energía de remoción de un orbital", r"I_i=-\varepsilon_i+\frac{1}{2}\frac{\partial\varepsilon_i}{\partial n_i},\qquad \frac{\partial\varepsilon_i}{\partial n_i}=\langle\varphi_i|F^{(1)}|\varphi_i\rangle"),
 ("adpt_polar", "Polarizabilidad dipolar estática", r"\alpha_{ij}=-\frac{\partial^2 E}{\partial F_i\,\partial F_j}=\sum_s q_s\,\mathrm{Tr}\left(P^{(1)}_{j}\,D_i\right)"),
 # Properties
 ("koopmans", "Teorema de Koopmans", r"I_i\approx-\varepsilon_i"),
 ("propagador", "Polo del propagador diagonal", r"\omega=\varepsilon_i+\Sigma_{ii}(\omega)"),
 ("g1pp2", "Autoenergía diagonal de segundo orden", r"\omega=\varepsilon_p+\Sigma^{(2)}(\omega),\quad\Sigma^{(2)}=v^\dagger D v"),
 ("g1pp3p", "P3, solo electrones", r"\omega=\varepsilon_p+\Sigma^{(2)};;\qquad+\left[v^\dagger Du+v^\dagger DVDv\right]_{2hp}"),
 ("g1pp3p_multi", "P3 multiespecie (incluye 2ph)", r"\omega=\varepsilon_p+\Sigma^{(2)};;\qquad+\left[v^\dagger Du+v^\dagger DVDv\right]_{2hp+2ph}"),
 ("g1pp3", "Tercer orden", r"\omega=\varepsilon_p+\Sigma^{(3)}(\infty)+\Sigma^{(2)};;\qquad+v^\dagger Du+u^\dagger Dv+v^\dagger DVDv"),
 ("g1pp4", "Cuarto orden parcial", r"\omega=\varepsilon_p+\Sigma_{G1PP-3};;\qquad+u^\dagger Du+u^\dagger DVDv;;\qquad+v^\dagger DVDu+v^\dagger DVDVDv"),
 ("lehmann", "Polos exactos en el espacio activo", r"\omega_n^{+}=E_n(N+1)-E_0(N);;\omega_n^{-}=E_0(N)-E_n(N-1);;Z_n=|\langle n,N\pm1|b^{(\dagger)}|0,N\rangle|^2"),
 ("mp2", "Energía de correlación de segundo orden", r"E_2=\frac{1}{4}\sum_{i,j\in\mathrm{oc}}\;\sum_{a,b\in\mathrm{vir}}\frac{|\langle ij\|ab\rangle|^2}{\varepsilon_i+\varepsilon_j-\varepsilon_a-\varepsilon_b},\qquad E_{\mathrm{MP2}}=E_{\mathrm{HF}}+E_2"),
 # Angular
 ("ang_N", "Número de partículas", r"N=\int\rho\,dV,\qquad \rho=\sum_{\mu\nu}P_{\mu\nu}\,\varphi_\mu\varphi_\nu"),
 ("ang_r", "Distancia radial media", r"\langle r\rangle=\frac{1}{N}\int\rho\,r\,dV"),
 ("ang_r2", "Segundo momento radial", r"\langle r^2\rangle=\frac{1}{N}\int\rho\,r^2\,dV"),
 ("ang_sigma", "Desviación estándar radial", r"\sigma_r=\sqrt{\langle r^2\rangle-\langle r\rangle^2}"),
 ("ang_dipolo", "Dipolo (sin carga, depende del origen)", r"d_k=\int\rho\,r_k\,dV"),
 ("ang_cuadru", "Cuadrupolo", r"Q_{kl}=\int\rho\,(3\,r_k r_l-r^2\delta_{kl})\,dV"),
 ("ang_aniso", "Anisotropía cuadrupolar", r"\frac{\sqrt{\sum_{kl}q_{kl}^2}}{\langle r^2\rangle},\qquad q_{kl}=\frac{Q_{kl}}{N}"),
 ("ang_Tgrid", "Energía cinética en la malla", r"T=\frac{1}{2m}\sum_{\mu\nu}P_{\mu\nu}\int\nabla\varphi_\mu\cdot\nabla\varphi_\nu\,dV"),
 ("ang_Tw", "Energía cinética de Weizsäcker", r"T_W=\int\frac{|\nabla\rho|^2}{8\,m\,\rho}\,dV"),
 ("ang_Tp", "Energía cinética de Pauli", r"T_P=T-T_W"),
 ("ang_Tang", "Energía cinética angular", r"T_{ang}=\frac{1}{2m}\sum_{\mu\nu}P_{\mu\nu}\int\frac{(\mathbf{r}\times\nabla\varphi_\mu)\cdot(\mathbf{r}\times\nabla\varphi_\nu)}{r^2}\,dV"),
 ("ang_Trad", "Energía cinética radial", r"T_{rad}=T-T_{ang},\qquad T_{rad}^{malla}=\frac{1}{2m}\sum_{\mu\nu}P_{\mu\nu}\int\partial_r\varphi_\mu\,\partial_r\varphi_\nu\,dV"),
 ("ang_resid", "Residuo del balance radial-angular", r"\left|T_{rad}^{malla}+T_{ang}-T\right|"),
 ("ang_l2", "Suma de momentos angulares individuales", r"\sum_i\langle l_i^2\rangle=\sum_{\mu\nu}P_{\mu\nu}\int(\mathbf{r}\times\nabla\varphi_\mu)\cdot(\mathbf{r}\times\nabla\varphi_\nu)\,dV"),
 ("ang_L2", "Momento angular total", r"\langle L^2\rangle=\sum_i\langle l_i^2\rangle+\sum_{\sigma,k}\mathrm{Tr}\left[(P^{\sigma}A_k)^2\right],\quad A_k=\langle\varphi|(\mathbf{r}\times\nabla)_k|\varphi\rangle"),
 ("ang_contacto", "Contacto entre especies o espines", r"C_{st}=\int\rho_s\,\rho_t\,dV"),
 ("ang_ylm", "Peso de cada armónico esférico", r"w_l=\sum_m\int|\rho_{lm}(r)|^2\,r^2\,dr,\qquad \rho=\sum_{lm}\rho_{lm}(r)\,Y_{lm}"),
 ("ang_rho2", "Integral de ρ² y resto más allá de lmax", r"\int\rho^2\,dV,\qquad w_{>l_{\max}}=\int\rho^2\,dV-\sum_{l\leq l_{\max}}w_l"),
 ("ang_r999", "Radio con el 99.9 % de la densidad", r"\int_{r<r_{99.9}}\rho\,dV\geq 0.999\,N"),
 ("ang_rmax", "Máximos radiales", r"\max_r\,\bar\rho(r),\qquad \max_r\,4\pi r^2\bar\rho(r)"),
 ("ang_norma", "Residuo de normalización en la malla de un centro", r"\left|\int\rho\,dV-\mathrm{Tr}(PS)\right|"),
 # TD-DFT, en el orden de la hoja
 ("tddft_gap", "Diferencia orbital", r"\Delta_{ia}=\varepsilon_a-\varepsilon_i"),
 ("tddft_casida", "Ecuación de Casida (singletes)", r"\sum_{jb}\left[\delta_{ia,jb}\,\Delta_{ia}^2+4\sqrt{\Delta_{ia}}\,K_{ia,jb}\,\sqrt{\Delta_{jb}}\right]Z_{jb,n}=\omega_n^2\,Z_{ia,n}"),
 ("tddft_kernel", "Acoplamiento ADFT", r"K_{ia,jb}=\sum_{kl}\langle ia|k\rangle\left[G^{-1}+G^{-1}F^{S}G^{-1}\right]_{kl}\langle l|jb\rangle"),
 ("tddft_tda", "Aproximación de Tamm-Dancoff (TDA)", r"\sum_{jb}\left[\delta_{ia,jb}\,\Delta_{ia}+2K_{ia,jb}\right]X_{jb,n}=\omega_n\,X_{ia,n}"),
 ("tddft_davidson", "Criterio de Davidson", r"\|(\Omega-\omega_n^2)\,Z_n\|<\tau"),
 ("tddft_f", "Dipolo de transición y fuerza de oscilador", r"f_n=\frac{2}{3}\,\omega_n\,|d_n|^2,\qquad d_n=\sqrt{2}\sum_{ia}\langle i|r|a\rangle\sqrt{\frac{\Delta_{ia}}{\omega_n}}\,Z_{ia,n}"),
 ("tddft_spectrum", "Espectro ensanchado", r"S(E)=\sum_n f_n\,\frac{\gamma/\pi}{(E-\omega_n)^2+\gamma^2}"),
 ("tddft_alpha", "Polarizabilidad media y regla de suma", r"\alpha(\omega)=\sum_n\frac{f_n}{\omega_n^2-\omega^2},\qquad \sum_n f_n=N"),
]

os.makedirs(OUT, exist_ok=True)
for key, name, tex in EQ:
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, "\n".join(f"${t}$" for t in tex.split(";;")), fontsize=15, color="black", linespacing=1.5)
    fig.savefig(os.path.join(OUT, key + ".png"), dpi=220, transparent=True, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

with open(os.path.join(ROOT, "src", "EquationTable.inc"), "w") as f:
    f.write("// generado por tools/render_equations.py: clave, número, nombre\n")
    for n, (key, name, _) in enumerate(EQ, 1):
        f.write(f'{{"{key}",{n},"{name}"}},\n')

qrc = os.path.join(ROOT, "src", "agave.qrc")
txt = open(qrc).read()
txt = re.sub(r'<qresource prefix="/eq">.*?</qresource>\n?', "", txt, flags=re.S)
block = '<qresource prefix="/eq">\n' + "".join(f'  <file alias="{k}.png">equations/{k}.png</file>\n' for k, _, _ in EQ) + "</qresource>\n"
txt = txt.replace("</RCC>", block + "</RCC>")
open(qrc, "w").write(txt)
print(len(EQ), "ecuaciones")
