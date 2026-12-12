#!/usr/bin/env python3
"""A verificacao do transiente do modelo (iii) com o CODE_BRIGHT (Secao 11 do relatorio).

O caso: o f50 a 36 mm/h (24 h de chuva, ate 48 h), com o van Genuchten equivalente ao Fredlund-Xing nos dois programas,
a mesma malha, o mesmo estado inicial e os mesmos contornos (Rahardjo2007/codebright/gera_cb.py e README.md).
Le, em ~/projects/runs/codebright_rahardjo (ou CB_RUNS):
  cb_iii_vg/   a rodada do CODE_BRIGHT: root.dat, nos.csv, <raiz>.flavia.res, <raiz>_gen.dat, <raiz>_gen.out
  neopz_vg/    a rodada do NeoPZ com retencao=vg: <pre>_campo_<t>h.csv, <pre>_fs.csv, log.txt
e a rodada do relatorio (Fredlund-Xing) em ~/projects/runs/rahardjo2007/fermi/f50_I36 (o nivel d'agua).
Grava figs/cb_perfis.pdf, figs/cb_diferenca.pdf, tab/cb_erros.tex, tab/cb_parametros.tex e numeros_cb.tex.
Uso: python3 codebright.py
"""
import glob
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
FIGS, TABS = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
RUNS = os.environ.get("CB_RUNS", os.path.expanduser("~/projects/runs/codebright_rahardjo"))
PCB, PNZ = os.path.join(RUNS, "cb_iii_vg"), os.path.join(RUNS, "neopz_vg")
PFX = os.path.expanduser("~/projects/runs/rahardjo2007/fermi/f50_I36")
PRE_NZ = "nz_f50_36_vg"
AVG, NVG = 0.04386, 1.2653  # o van Genuchten do f50 (hidraulica.py), o mesmo nos dois programas
VGS = {"f10": (0.17225, 1.3246), "f50": (AVG, NVG), "f100": (0.02639, 1.2190)}  # os van Genuchten dos tres solos
XFIM = 70.  # as laterais do dominio: x = 0 e x = XFIM


def sat_ar(pw, pa, solo="f50"):
    """S_a do van Genuchten do solo, com p_c = p_a - p_w"""
    a, n = VGS[solo]
    return 1. - (1. + (a * np.maximum(pa - pw, 0.)) ** n) ** (-(1. - 1. / n))


def ar_livre(x, pw, pa, solo="f50"):
    """os nos com ar livre, o criterio do PaLivre do Rahardjo2007: S_a >= 0,1 % (na zona saturada o p_a e so a variavel
    do sistema) e fora das laterais (no topo do trecho com p_w fixa, a p_w presa ao nivel inicial deixa p_a > p_w sem
    que haja ar ali)"""
    return (sat_ar(pw, pa, solo) >= 1.e-3) & (x > 1.e-6) & (x < XFIM - 1.e-6)
PG = 0.1  # MPa
XCR, XPE = 30., 40.
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
if not (os.path.isdir(PCB) and os.path.isdir(PNZ)):
    print("codebright.py: sem", PCB, "ou", PNZ, ": nada a fazer")
    raise SystemExit(0)
NUM = {}


def vg(x, fmt):
    t = (fmt % x).replace(".", "{,}")
    return "$-$" + t[1:] if t.startswith("-") else t


# um numero do .flavia.res: o Fortran cola o numero do no num valor negativo ("1870-0.52358E-04")
NUMERO = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")


def le_flavia(arq):
    """{nome: {t: valores por no}} dos blocos escalares do .flavia.res do CODE_BRIGHT"""
    res, nome, t, vals = {}, None, None, []
    with open(arq) as f:
        for linha in f:
            p = linha.split()
            if not p:
                continue
            if not (p[0][0].isdigit() or p[0][0] in "-+."):  # cabecalho: nome (pode ter espacos) e 5 campos
                if nome is not None:
                    res.setdefault(nome, {})[t] = np.array(vals)
                nome, t, vals = " ".join(p[:-5]), float(p[-4]), []
                continue
            vals.append(float(NUMERO.findall(linha)[1].upper().replace("D", "E")))
    if nome is not None:
        res.setdefault(nome, {})[t] = np.array(vals)
    return res


def le_campo(arq):
    """triangulos (coordenadas) e p_w (kPa) nos vertices de um campo do NeoPZ"""
    d = np.loadtxt(arq, delimiter=",", skiprows=1)
    return d[:, [0, 1, 3, 4, 6, 7]], d[:, [2, 5, 8]]


def nivel(xs, ys, pw, x0):
    """o topo da zona saturada que vem da base na coluna x0 (subindo, o primeiro p_w < 0), como o do NeoPZ"""
    m = np.abs(xs - x0) < 1.e-6
    o = np.argsort(ys[m])
    y, p = ys[m][o], pw[m][o]
    for i in range(1, len(y)):
        if p[i] < 0. <= p[i - 1]:
            return y[i - 1] + p[i - 1] / (p[i - 1] - p[i]) * (y[i] - y[i - 1])
    return y[-1] if p[-1] >= 0. else np.nan


def eixo(ax):
    ax.grid(True, color=GRADE, lw=0.7)
    ax.tick_params(labelsize=7.5, colors=TINTA2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


# ------------------------------------------------------------------ 1. as duas rodadas nos mesmos nos
raiz = open(os.path.join(PCB, "root.dat")).read().split()[0]
nos = np.loadtxt(os.path.join(PCB, "nos.csv"), delimiter=",", skiprows=1)
xs, ys = nos[:, 1], nos[:, 2]
chave = {(round(x, 6), round(y, 6)): k for k, (x, y) in enumerate(zip(xs, ys))}
res = le_flavia(os.path.join(PCB, raiz + ".flavia.res"))
pl, sl = res["Liq.Pres."], res["Liq. Sat."]
tempos = [t for t in sorted(pl) if t > 0.5 and os.path.exists(os.path.join(PNZ, f"{PRE_NZ}_campo_{t:g}h.csv"))]
PCBk, PNZk, TRI = {}, {}, None
for t in tempos:
    tri, pv = le_campo(os.path.join(PNZ, f"{PRE_NZ}_campo_{t:g}h.csv"))
    p = np.full(len(xs), np.nan)
    idx = np.array([[chave[(round(tri[e, 2 * k], 6), round(tri[e, 2 * k + 1], 6))] for k in range(3)]
                    for e in range(len(tri))])
    p[idx.ravel()] = pv.ravel()
    PNZk[t], PCBk[t] = p, (pl[t] - PG) * 1000.
    TRI = idx
NUM["cbNos"], NUM["cbTri"] = str(len(xs)), str(len(TRI))

# a superficie (para a face de percolacao)
sup = ((xs <= XCR + 1e-6) & (np.abs(ys - 30.) < 1e-6)) | ((xs >= XCR - 1e-6) & (xs <= XPE + 1e-6) &
                                                            (np.abs(xs - XCR + ys - 30.) < 1e-6)) | \
      ((xs >= XPE - 1e-6) & (np.abs(ys - 20.) < 1e-6))
fsnz = np.genfromtxt(os.path.join(PNZ, f"{PRE_NZ}_fs.csv"), delimiter=",", names=True)
face_nz = dict(zip(fsnz["t_h"], fsnz["nos_face"]))

# o nivel d'agua da rodada do relatorio (Fredlund-Xing), na crista e no meio da face
NFX = {}
arq = os.path.join(PFX, "rah_f50_36_nivel.csv")
if os.path.exists(arq):
    d = np.genfromtxt(arq, delimiter=",", names=True)
    for t, x, y in zip(d["t_h"], d["x"], d["y_nivel"]):
        NFX[(round(t, 6), round(x, 6))] = y

# ------------------------------------------------------------------ 2. as diferencas por instante
linhas, dmax, dfx, sobre = [], (0., None), 0., 0.
m_ = 1. - 1. / NVG
erro_ret = 0.
for t in tempos:
    pc, pn = PCBk[t], PNZk[t]
    d = pc - pn
    k = int(np.nanargmax(np.abs(d)))
    rms = np.sqrt(np.nanmean(d ** 2))
    if abs(d[k]) > dmax[0]:
        dmax = (abs(d[k]), t, xs[k], ys[k], rms)
    s = np.maximum(PG - pl[t], 0.) * 1000.
    erro_ret = max(erro_ret, np.abs(sl[t] - (1. + (AVG * s) ** NVG) ** (-m_)).max())
    face_cb = int(np.sum(sup & (pc >= 0.)))
    sobre = max(sobre, pc[sup].max())
    niv = []
    for x0 in (XCR, 0.5 * (XCR + XPE)):
        a, b = nivel(xs, ys, pc, x0), nivel(xs, ys, pn, x0)
        c = NFX.get((round(t, 6), round(x0, 6)), np.nan)
        niv.append((a, b, c))
        if np.isfinite(c):
            dfx = max(dfx, abs(b - c))
    linhas.append(f"{t:g} & {vg(np.abs(d).max(), '%.2f')} & ({vg(xs[k], '%.0f')}; {vg(ys[k], '%.1f')}) & "
                  f"{vg(rms, '%.3f')} & {face_cb} / {int(face_nz.get(t, -1))} & "
                  + " & ".join(f"{vg(a, '%.2f')} / {vg(b, '%.2f')} / {vg(c, '%.2f')}" for a, b, c in niv) + "\\\\")
    print(f"t = {t:4g} h: max |dp_w| = {np.abs(d).max():.3f} kPa em ({xs[k]:.1f}, {ys[k]:.2f}), rms {rms:.3f} kPa; "
          f"nos na face CB {face_cb}, NZ {int(face_nz.get(t, -1))}; nivel crista {niv[0][0]:.2f}/{niv[0][1]:.2f}/"
          f"{niv[0][2]:.2f}, meio {niv[1][0]:.2f}/{niv[1][1]:.2f}/{niv[1][2]:.2f}")
os.makedirs(TABS, exist_ok=True)
with open(os.path.join(TABS, "cb_erros.tex"), "w") as f:
    f.write("\\begin{tabular}{rrcrc|cc}\n\\toprule\n")
    f.write(" & \\multicolumn{3}{c}{$p_w$ (CODE\\_BRIGHT $-$ NeoPZ)} & nós na face & \\multicolumn{2}{c}{nível d'água "
            "(m): CB / NeoPZ / NeoPZ-FX}\\\\\n")
    f.write("$t$ (h) & maior (kPa) & onde ($x$; $y$) & rms (kPa) & CB / NeoPZ & crista & meio da face\\\\\n"
            "\\midrule\n")
    f.write("\n".join(linhas) + "\n\\bottomrule\n\\end{tabular}\n")
NUM["cbMax"], NUM["cbMaxT"] = vg(dmax[0], "%.1f"), "%g" % dmax[1]
NUM["cbMaxX"], NUM["cbMaxY"] = vg(dmax[2], "%.0f"), vg(dmax[3], "%.1f")
NUM["cbRmsMax"] = vg(max(np.sqrt(np.nanmean((PCBk[t] - PNZk[t]) ** 2)) for t in tempos), "%.2f")
pw_all = np.concatenate([PNZk[t] for t in tempos])
NUM["cbPwMin"], NUM["cbPwMax"] = vg(np.nanmin(pw_all), "%.0f"), vg(np.nanmax(pw_all), "%.0f")
NUM["cbPct"] = vg(100. * dmax[0] / (np.nanmax(pw_all) - np.nanmin(pw_all)), "%.1f")
NUM["cbRet"] = vg(erro_ret * 1.e4, "%.0f")  # x 1e-4
NUM["cbSobre"] = vg(sobre, "%.3f")
NUM["cbNivelFX"] = vg(dfx, "%.2f")
niv_cb = [abs(nivel(xs, ys, PCBk[t], x0) - nivel(xs, ys, PNZk[t], x0)) for t in tempos for x0 in (XCR, 35., XPE)]
NUM["cbNivel"] = "%.0f" % (100. * np.nanmax(niv_cb))
print(f"retencao: |S_l - VG| <= {erro_ret:.2e}; maior p_w na superficie (CB) {sobre:.4f} kPa; nivel FX x VG ate "
      f"{dfx:.2f} m")

# o custo das duas rodadas
gout = open(os.path.join(PCB, raiz + "_gen.out"), errors="replace").read()
passos = int(re.findall(r"Total number of time steps \(int\)\s*:\s*(\d+)", gout)[-1])
newton = int(re.findall(r"Total number of N-R iterations \(ntiter\):\s*(\d+)", gout)[-1])
cpu = float(re.findall(r"Total accumulated cputime:\s*([0-9.E+-]+)", gout)[-1])
cortes = len(re.findall(r"Time step is reduced", gout))
log = open(os.path.join(PNZ, "log.txt")).read()
snz = float(re.findall(r"transiente ([0-9.]+) s", log)[-1])
neq = re.findall(r"(\d+) equacoes", log)[-1]
NUM.update(cbPassos=str(passos), cbNewton=vg(newton / passos, "%.1f"), cbCpu="%.0f" % cpu, cbCortes=str(cortes),
           nzSeg="%.0f" % snz, nzEq=f"{int(neq):,}".replace(",", "\\,"))
print(f"CODE_BRIGHT: {passos} passos, {newton / passos:.2f} Newton por passo, {cpu:.1f} s, {cortes} cortes de passo; "
      f"NeoPZ: {snz:.0f} s, {neq} equacoes")

# ------------------------------------------------------------------ 3. os parametros do CODE_BRIGHT (lidos do _gen.dat)
gen = [l.rstrip("\r\n") for l in open(os.path.join(PCB, raiz + "_gen.dat"))]
LEI = {}
for i, l in enumerate(gen):
    p = l.split()
    if len(p) == 3 and p[0].isdigit() and p[2].isdigit() and int(p[0]) in (6, 7, 14, 15, 16) and int(p[0]) not in LEI:
        v = []
        for j in range(1, 6):
            q = gen[i + j].split()
            v.append((float(q[1]), float(q[3])))
        LEI[int(p[0])] = [a for a, _ in v] + [b for _, b in v]  # P1..P5, P6..P10
FLUXO = []
for i, l in enumerate(gen):
    if l.strip().startswith("-j_l(Kg-s)") and len(FLUXO) < 2:
        jl = float(l.split()[1])
        pl0 = float(gen[i + 1].split()[1])
        gam = float(gen[i + 2].split()[1])
        ind = float(gen[i + 11].split()[1])
        FLUXO.append((jl, pl0, gam, ind))
(jsup, plsup, gsup, isup), (_, _, glat, ilat) = FLUXO[0], FLUXO[1]
r6, r7, r14, r15, r16 = LEI[6], LEI[7], LEI[14], LEI[15], LEI[16]


def ex(v, d=3):
    """v em notacao cientifica do LaTeX"""
    m, e = (f"%.{d}e" % v).split("e")
    return f"${m.replace('.', '{,}')} \\times 10^{{{int(e)}}}$"


tabela = [
    ("Retenção (ICL 6, ITYCL 1: van Genuchten)", f"$P_0$ = {vg(r6[0], '%.4f')}~MPa", f"$= 1/\\alpha$, $\\alpha$ = "
     f"{vg(AVG, '%.5f')}~kPa$^{{-1}}$"),
    ("", f"$\\lambda$ = {vg(r6[2], '%.4f')}", f"$= 1 - 1/n$, $n$ = {vg(NVG, '%.4f')}"),
    ("", f"$\\sigma_0$ = {vg(r6[1], '%.5f')}~N/m", "a tensão superficial a 20~°C: $P = P_0$"),
    ("", f"$S_{{rl}}$ = {vg(r6[3], '%g')}, $S_{{ls}}$ = {vg(r6[4], '%g')}", "$S_e = S_w$, como no NeoPZ ($S_{wr} = 0$)"),
    ("Permeabilidade intrínseca (ICL 7, ITYCL 1)", f"$k$ = {ex(r7[0])}~m$^2$", "$= k_s\\,\\mu/(\\rho g)$, "
     "$k_s = 10^{-5}$~m/s; $\\phi_0 = 0$: constante"),
    ("Permeabilidade relativa da água (ICL 14, ITYCL 6)", f"$A$ = {vg(r14[1], '%g')}, $\\lambda$ = {vg(r14[2], '%g')}",
     "$k_r = S_e^4$ (o $k_s \\Theta^4$ do artigo)"),
    ("Densidade da água (ICL 15, ITYCL 1)", f"$\\rho_0$ = {r15[0]:.0f}~kg/m$^3$, $\\beta$ = {ex(r15[1])}~MPa$^{{-1}}$",
     "$\\beta = 1/K_w$, $K_w = 2{,}2$~GPa; $\\alpha_T \\approx 0$"),
    ("Viscosidade da água (ICL 16, ITYCL 1)", f"$A$ = {ex(r16[0], 0)}~MPa\\,s, $B$ = 0", "$\\mu = 10^{-3}$~Pa\\,s constante"),
    ("Superfície (índice 2: por metro de contorno)", f"$j_l$ = {vg(jsup, '%g')}~kg/(m\\,s), $P_l$ = "
     f"{vg(plsup, '%g')}~MPa", "$j_l = \\rho I_r$ até 24~h e 0 depois"),
    ("", f"$\\gamma_l$ = {ex(gsup, 0)}~kg/(m\\,s\\,MPa)", "negativo: só saída (a face de percolação)"),
    ("Laterais abaixo do nível (índice 1: nodal)", f"$\\gamma_l$ = {ex(glat, 0)}~kg/(s\\,MPa)",
     "um tipo por nó, $P_l = 0{,}1 + \\gamma_w(\\text{nível} - y)$"),
]
with open(os.path.join(TABS, "cb_parametros.tex"), "w") as f:
    f.write("\\begin{tabular}{p{4.6cm}p{4.8cm}p{5.4cm}}\n\\toprule\nlei ou contorno & no CODE\\_BRIGHT & de onde vem\\\\\n"
            "\\midrule\n")
    f.write("\n".join(f"{a} & {b} & {c}\\\\" for a, b, c in tabela) + "\n\\bottomrule\n\\end{tabular}\n")
NUM["cbGamaSup"] = ex(abs(gsup), 0)
NUM["cbSobreLim"] = vg(jsup / abs(gsup) * 1000., "%.3f")  # kPa: j / gamma

# ------------------------------------------------------------------ 4. as figuras
os.makedirs(FIGS, exist_ok=True)
cols = [20., 30., 35., 50.]
mostra = [t for t in (6., 12., 24., 36., 48.) if t in PCBk]
cores = dict(zip(mostra, plt.cm.viridis(np.linspace(0., 0.85, len(mostra)))))
fig, axs = plt.subplots(1, len(cols), figsize=(7.9, 3.9))
for ax, x0 in zip(axs, cols):
    mm = np.abs(xs - x0) < 1.e-6
    o = np.argsort(ys[mm])
    for t in mostra:
        ax.plot(PNZk[t][mm][o], ys[mm][o], color=cores[t], lw=1.5, label=f"{t:g} h")
        ax.plot(PCBk[t][mm][o][::2], ys[mm][o][::2], ls="none", marker="o", ms=2.6, mfc="none", mec=cores[t],
                mew=0.7)
    ax.axvline(0., color=TINTA2, lw=0.6)
    tit = {30.: "crista", 35.: "meio da face"}.get(x0, "")
    ax.set_title(f"$x$ = {x0:g} m" + (f" ({tit})" if tit else ""), fontsize=8, loc="left", color=TINTA)
    ax.set_xlabel("$p_w$ (kPa)", fontsize=8)
    eixo(ax)
axs[0].set_ylabel("$y$ (m)", fontsize=8)
axs[0].legend(fontsize=6.5, frameon=False, loc="lower left")
fig.text(0.99, 0.01, "linhas: NeoPZ; círculos: CODE_BRIGHT (um nó sim, um não)", fontsize=7, color=TINTA2, ha="right")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(FIGS, "cb_perfis.pdf"))
fig.savefig(os.path.join(FIGS, "cb_perfis.png"), dpi=110)
plt.close(fig)

# o campo e a diferenca no instante da maior diferenca
t = dmax[1]
tr = mtri.Triangulation(xs, ys, TRI)
fig, axs = plt.subplots(2, 1, figsize=(7.6, 5.6), sharex=True)
c = axs[0].tricontourf(tr, PNZk[t], levels=np.arange(-80., 221., 20.), cmap="viridis")
axs[0].tricontour(tr, PNZk[t], levels=[0.], colors="white", linewidths=1.4)
axs[0].tricontour(tr, PCBk[t], levels=[0.], colors="#e34948", linewidths=1.0, linestyles="--")
cb = fig.colorbar(c, ax=axs[0], pad=0.01)
cb.set_label("$p_w$ do NeoPZ (kPa)", fontsize=8)
cb.ax.tick_params(labelsize=7)
axs[0].set_title(f"$t$ = {t:g} h: $p_w$ (branca: $p_w = 0$ no NeoPZ; vermelha tracejada: no CODE_BRIGHT)",
                 fontsize=8, loc="left", color=TINTA)
lim = np.ceil(dmax[0] * 10.) / 10.
c2 = axs[1].tripcolor(tr, PCBk[t] - PNZk[t], cmap="RdBu_r", vmin=-lim, vmax=lim, shading="gouraud")
cb2 = fig.colorbar(c2, ax=axs[1], pad=0.01)
cb2.set_label("CODE_BRIGHT $-$ NeoPZ (kPa)", fontsize=8)
cb2.ax.tick_params(labelsize=7)
axs[1].set_title(f"$t$ = {t:g} h: a diferença de $p_w$", fontsize=8, loc="left", color=TINTA)
for ax in axs:
    ax.set_aspect("equal")
    ax.tick_params(labelsize=7.5, colors=TINTA2)
    ax.set_ylabel("$y$ (m)", fontsize=8)
axs[1].set_xlabel("$x$ (m)", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "cb_diferenca.pdf"))
fig.savefig(os.path.join(FIGS, "cb_diferenca.png"), dpi=110)
plt.close(fig)

# ------------------------------------------------------------------ 4b. o ar ativo (modelo i) no f50 a 36 mm/h
# o CODE_BRIGHT (fig8/i_f50_I36: agua e ar, esqueleto rigido, k_ra de Mualem, ar dissolvido) contra o NeoPZ (modelo=i
# E=2e7 kra=mualem retencao=vg; neopz_i_vg): os campos de p_w e p_a nos nos, a maior p_a e o FS de 6 em 6 h nos dois
# modelos (o do CODE_BRIGHT pelo externo= do Rahardjo2007: fs_f50_36/), com os da rodada do relatorio ao lado
CBI, NZI, FSD = os.path.join(RUNS, "fig8", "i_f50_I36"), os.path.join(RUNS, "neopz_i_vg"), os.path.join(RUNS, "fs_f50_36")
REL = os.path.expanduser("~/projects/runs/rahardjo2007")


def fs_csv(arq):
    if not os.path.exists(arq):
        return {}
    d = np.genfromtxt(arq, delimiter=",", names=True)
    pa = d["pa_max"] if "pa_max" in d.dtype.names else np.zeros(len(np.atleast_1d(d["t_h"])))
    return {round(float(t), 6): (float(f), float(a)) for t, f, a in zip(np.atleast_1d(d["t_h"]), np.atleast_1d(d["FS"]),
                                                                       np.atleast_1d(pa))}


if os.path.exists(os.path.join(CBI, "fim")) and os.path.exists(os.path.join(NZI, "nz_i_f50_36_vg_fs.csv")):
    nos_i = np.loadtxt(os.path.join(CBI, "nos.csv"), delimiter=",", skiprows=1)
    pref = nos_i[0, 4]
    xi, yi = nos_i[:, 1], nos_i[:, 2]
    chave_i = {(round(x, 6), round(y, 6)): k for k, (x, y) in enumerate(zip(xi, yi))}
    res_i = le_flavia(os.path.join(CBI, "f50_I36.flavia.res"))
    CPW, CPA, NPW, NPA, linhas_ar = {}, {}, {}, {}, []
    for t in tempos:
        arq = os.path.join(NZI, f"nz_i_f50_36_vg_campo_{t:g}h.csv")
        if not os.path.exists(arq) or t not in res_i["Liq.Pres."]:
            continue
        d = np.loadtxt(arq, delimiter=",", skiprows=1)
        pw_n, pa_n = np.full(len(xi), np.nan), np.full(len(xi), np.nan)
        for linha in d:
            for k in range(3):
                j = chave_i[(round(linha[3 * k], 6), round(linha[3 * k + 1], 6))]
                pw_n[j], pa_n[j] = linha[3 * k + 2], linha[9 + k]
        NPW[t], NPA[t] = pw_n, pa_n
        CPW[t] = (res_i["Liq.Pres."][t] - pref) * 1000.
        CPA[t] = (res_i["Gas Pres."][t] - pref) * 1000.
        dw, da = CPW[t] - pw_n, CPA[t] - pa_n
        # ar livre: ar_livre(); sem ar (S_a < 0,1 %), o p_a de cada programa e so a variavel do sistema: o NeoPZ o
        # espalha pelo piso de k_ra e o CODE_BRIGHT o liga ao ar dissolvido (Henry)
        ln, lc = ar_livre(xi, pw_n, pa_n), ar_livre(xi, CPW[t], CPA[t])
        ns, sat = ln & lc, (sat_ar(pw_n, pa_n) < 1.e-3) & (sat_ar(CPW[t], CPA[t]) < 1.e-3)
        pln = pa_n[ln].max() if ln.any() else 0.
        plc = CPA[t][lc].max() if lc.any() else 0.
        linhas_ar.append((t, np.abs(dw).max(), np.sqrt(np.mean(dw ** 2)), np.abs(da[ns]).max() if ns.any() else 0.,
                          np.sqrt(np.mean(da[ns] ** 2)) if ns.any() else 0., np.abs(da[sat]).max(), pln, plc,
                          int(ns.sum()), int(sat.sum()), int((~ns & ~sat).sum())))
        print(f"(i) t = {t:4g} h: max |dp_w| = {np.abs(dw).max():.3f} (rms {np.sqrt(np.mean(dw ** 2)):.3f}) kPa; "
              f"|dp_a| com ar livre nos dois {linhas_ar[-1][3]:.2f} (rms {linhas_ar[-1][4]:.3f}, "
              f"{ns.sum()} nos), sem ar nos dois {np.abs(da[sat]).max():.2f} ({sat.sum()} nos), "
              f"{(~ns & ~sat).sum()} nos no resto; maior p_a com ar livre NZ {pln:.2f}, CB {plc:.2f}")
    with open(os.path.join(TABS, "cb_ar_campos.tex"), "w") as f:
        f.write("\\begin{tabular}{rrr|rrr|rr}\n\\toprule\n")
        f.write(" & \\multicolumn{2}{c|}{$p_w$: CB $-$ NeoPZ} & \\multicolumn{3}{c|}{$p_a$: CB $-$ NeoPZ} & "
                "\\multicolumn{2}{c}{maior $p_a$ com ar livre}\\\\\n")
        f.write(" & \\multicolumn{2}{c|}{todos os nós} & \\multicolumn{2}{c}{ar livre nos dois} & sem ar & "
                "\\multicolumn{2}{c}{}\\\\\n")
        f.write("$t$ (h) & maior & rms & maior & rms & maior & NeoPZ & CB\\\\\n\\midrule\n")
        for t, a, b, c, d, e, g, h, *_ in linhas_ar:
            f.write(f"{t:g} & {vg(a, '%.2f')} & {vg(b, '%.3f')} & {vg(c, '%.2f')} & {vg(d, '%.3f')} & {vg(e, '%.1f')} & "
                    f"{vg(g, '%.1f')} & {vg(h, '%.1f')}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    if linhas_ar:
        NUM["arPwMax"] = vg(max(l[1] for l in linhas_ar), "%.1f")
        NUM["arPwRms"] = vg(max(l[2] for l in linhas_ar), "%.2f")
        NUM["arPaMax"] = vg(max(l[3] for l in linhas_ar), "%.1f")
        NUM["arPaRms"] = vg(max(l[4] for l in linhas_ar), "%.2f")
        NUM["arPaSat"] = vg(max(l[5] for l in linhas_ar), "%.1f")
        NUM["arPaDif"] = vg(max(abs(l[6] - l[7]) for l in linhas_ar), "%.1f")  # a maior p_a com ar livre: NZ x CB
        fim = max(linhas_ar, key=lambda l: l[0])
        # no fim, a maior p_a no dominio todo (sem o criterio do ar livre)
        NUM["arDomFimNz"], NUM["arDomFimCb"] = vg(np.nanmax(NPA[fim[0]]), "%.1f"), vg(CPA[fim[0]].max(), "%.1f")
        NUM["arPaFimT"], NUM["arPaFimNz"], NUM["arPaFimCb"] = f"{fim[0]:g}", vg(fim[6], "%.1f"), vg(fim[7], "%.1f")
        NUM["arPaPicoNz"], NUM["arPaPicoCb"] = vg(max(l[6] for l in linhas_ar), "%.1f"), vg(max(l[7] for l in linhas_ar),
                                                                                           "%.1f")
        NUM["arResto"] = str(max(l[10] for l in linhas_ar))
    # o FS de 6 em 6 h: (iii) e (i), NeoPZ e CODE_BRIGHT, e a rodada do relatorio
    f3n, f3c = fs_csv(os.path.join(FSD, "fs_f50_36_nz_fs.csv")), fs_csv(os.path.join(FSD, "fs_f50_36_cb_fs.csv"))
    f1n, f1c = fs_csv(os.path.join(NZI, "nz_i_f50_36_vg_fs.csv")), fs_csv(os.path.join(FSD, "fs_i_f50_36_cb_fs.csv"))
    r3 = fs_csv(os.path.join(REL, "fermi", "f50_I36", "rah_f50_36_fs.csv"))
    r1 = fs_csv(os.path.join(REL, "fermi_i", "f50_I36", "rah_i_f50_36_fs.csv"))
    lin, d3, d1 = [], [], []
    for t in [0.] + tempos:
        k = round(t, 6)
        c = [f3n.get(k), f3c.get(k), r3.get(k), f1n.get(k), f1c.get(k), r1.get(k)]
        if c[0] and c[1]:
            d3.append(abs(c[0][0] - c[1][0]))
        if c[3] and c[4]:
            d1.append(abs(c[3][0] - c[4][0]))
        lin.append(f"{t:g} & " + " & ".join(vg(v[0], "%.3f") if v else "--" for v in c) + "\\\\")
    with open(os.path.join(TABS, "cb_ar_fs.tex"), "w") as f:
        f.write("\\begin{tabular}{r|ccc|ccc}\n\\toprule\n & \\multicolumn{3}{c|}{FS, modelo (iii)} & "
                "\\multicolumn{3}{c}{FS, modelo (i)}\\\\\n$t$ (h) & NeoPZ & CB & relatório & NeoPZ & CB & relatório"
                "\\\\\n\\midrule\n")
        f.write("\n".join(lin) + "\n\\bottomrule\n\\end{tabular}\n")
    if d3:
        NUM["arFsTres"] = vg(max(d3), "%.3f")
    if d1:
        NUM["arFsUm"] = vg(max(d1), "%.3f")
    # quanto as hipoteses do CODE_BRIGHT mudam o FS do NeoPZ em relacao a rodada do relatorio
    h3 = [abs(f3n[k][0] - r3[k][0]) for k in f3n if k in r3]
    h1 = [abs(f1n[k][0] - r1[k][0]) for k in f1n if k in r1]
    if h3:
        NUM["arHipTres"] = vg(max(h3), "%.2f")
    if h1:
        NUM["arHipUm"] = vg(max(h1), "%.2f")
    print(f"FS f50 36: |CB - NeoPZ| ate {max(d3) if d3 else float('nan'):.4f} (iii), {max(d1) if d1 else float('nan'):.4f} (i)")
    # a figura: p_w e p_a em tres verticais, (i)
    if NPW:
        cols = [20., 30., 35.]
        mostra = [t for t in (6., 12., 24., 36., 48.) if t in NPW]
        cores = dict(zip(mostra, plt.cm.viridis(np.linspace(0., 0.85, len(mostra)))))
        fig, axs = plt.subplots(2, len(cols), figsize=(7.6, 7.0), sharey="col")
        for j, x0 in enumerate(cols):
            mm = np.abs(xi - x0) < 1.e-6
            o = np.argsort(yi[mm])
            for t in mostra:
                for i, (N, C, rot) in enumerate(((NPW, CPW, "$p_w$"), (NPA, CPA, "$p_a$"))):
                    ax = axs[i, j]
                    n, c = N[t][mm][o].copy(), C[t][mm][o].copy()
                    if i == 1:  # p_a so onde ha ar livre em cada programa
                        xx = xi[mm][o]
                        n[~ar_livre(xx, NPW[t][mm][o], n)], c[~ar_livre(xx, CPW[t][mm][o], c)] = np.nan, np.nan
                    ax.plot(n, yi[mm][o], color=cores[t], lw=1.5, label=f"{t:g} h")
                    ax.plot(c[::2], yi[mm][o][::2], ls="none", marker="o", ms=2.6, mfc="none", mec=cores[t], mew=0.7)
            tit = {30.: "crista", 35.: "meio da face"}.get(x0, "")
            for i, rot in enumerate(("$p_w$ (kPa)", "$p_a$ (kPa)")):
                ax = axs[i, j]
                ax.set_title(f"$x$ = {x0:g} m" + (f" ({tit})" if tit else ""), fontsize=8, loc="left", color=TINTA)
                ax.set_xlabel(rot, fontsize=8)
                ax.axvline(0., color=TINTA2, lw=0.6)
                eixo(ax)
        axs[0, 0].set_ylabel("$y$ (m)", fontsize=8)
        axs[1, 0].set_ylabel("$y$ (m)", fontsize=8)
        axs[0, 0].legend(fontsize=6.5, frameon=False, loc="lower left")
        fig.text(0.99, 0.005, "modelo (i): linhas, NeoPZ; círculos, CODE_BRIGHT (um nó sim, um não); "
                 "$p_a$ só onde há ar livre ($S_a \\geq$ 0,1 %)", fontsize=7, color=TINTA2, ha="right")
        fig.tight_layout(rect=(0, 0.02, 1, 1))
        fig.savefig(os.path.join(FIGS, "cb_ar_perfis.pdf"))
        fig.savefig(os.path.join(FIGS, "cb_ar_perfis.png"), dpi=110)
        plt.close(fig)
        print("figura: cb_ar_perfis")

    # o piso de k_ra do NeoPZ (o padrao e 1e-4): o modelo (i) com kramin = 1e-5 e 1e-6, so o transiente (teste_kramin/).
    # O piso so mexe no p_a onde nao ha ar: a maior p_a com ar livre e o p_w nao mudam; a maior p_a do dominio muda
    def campo_nz(arq):
        """x, p_w e p_a nos vertices dos triangulos de um <pre>_campo_<t>h.csv do NeoPZ"""
        d = np.loadtxt(arq, delimiter=",", skiprows=1)
        return np.r_[d[:, 0], d[:, 3], d[:, 6]], np.r_[d[:, 2], d[:, 5], d[:, 8]], np.r_[d[:, 9], d[:, 10], d[:, 11]]

    def maior_livre(x, pw, pa):
        ok = ar_livre(x, pw, pa)
        return pa[ok].max() if ok.any() else 0.

    # os pisos 1e-3 (teste_tolp/, o usado nas rodadas do (i) da Fig. 8 refeitas) e 1e-5 (teste_kramin/) contra o 1e-4
    TK, T3 = os.path.join(RUNS, "teste_kramin"), os.path.join(RUNS, "teste_tolp")
    lin_k, dpw5, dpw3, dpa3 = [], [], [], []
    for t in [t for t in tempos if t in CPA]:
        a4 = os.path.join(NZI, f"nz_i_f50_36_vg_campo_{t:g}h.csv")
        if not os.path.exists(a4):
            continue
        x4, w4, p4 = campo_nz(a4)
        v = {}
        for nome, arq in (("3", os.path.join(T3, f"k3_i_f50_36_kra0.001_vg_campo_{t:g}h.csv")),
                          ("5", os.path.join(TK, f"nz_i_f50_36_kra1e-05_vg_campo_{t:g}h.csv"))):
            if os.path.exists(arq):
                x, w, p = campo_nz(arq)
                if np.allclose(x, x4):  # a mesma malha, na mesma ordem
                    (dpw3 if nome == "3" else dpw5).append(np.abs(w - w4).max())
                    if nome == "3":
                        ok = ar_livre(x4, w4, p4) & ar_livre(x, w, p)
                        dpa3.append(np.abs(p - p4)[ok].max() if ok.any() else 0.)
                v[nome] = (maior_livre(x, w, p), p.max())
        if not v:
            continue
        lc = ar_livre(xi, CPW[t], CPA[t])
        lin_k.append((t, v.get("3", (None, None))[0], maior_livre(x4, w4, p4), v.get("5", (None, None))[0],
                      CPA[t][lc].max() if lc.any() else 0., v.get("3", (None, None))[1], p4.max(),
                      v.get("5", (None, None))[1], CPA[t].max()))
    if lin_k:
        with open(os.path.join(TABS, "cb_ar_kramin.tex"), "w") as f:
            f.write("\\begin{tabular}{r|cccc|cccc}\n\\toprule\n & \\multicolumn{4}{c|}{maior $p_a$ com ar livre} & "
                    "\\multicolumn{4}{c}{maior $p_a$ no domínio}\\\\\n & \\multicolumn{3}{c}{NeoPZ, $k_{ra}^{\\min}$} & & "
                    "\\multicolumn{3}{c}{NeoPZ, $k_{ra}^{\\min}$} & \\\\\n$t$ (h) & $10^{-3}$ & $10^{-4}$ & $10^{-5}$ & CB & "
                    "$10^{-3}$ & $10^{-4}$ & $10^{-5}$ & CB\\\\\n\\midrule\n")
            for t, *v in lin_k:
                f.write(f"{t:g} & " + " & ".join("--" if x is None else vg(x, '%.1f') for x in v) + "\\\\\n")
            f.write("\\bottomrule\n\\end{tabular}\n")
        c5 = [l for l in lin_k if l[3] is not None]
        if c5:
            NUM["arKraLivre"] = vg(max(abs(l[3] - l[2]) for l in c5), "%.2f")
            t0 = c5[0]
            NUM["arKraT"], NUM["arKraDomA"], NUM["arKraDomB"] = f"{t0[0]:g}", vg(t0[6], "%.1f"), vg(t0[7], "%.1f")
        if dpw5:
            NUM["arKraPw"] = vg(max(dpw5), "%.2f")
        if dpw3:
            NUM["arKraTresPw"], NUM["arKraTresPa"] = vg(max(dpw3), "%.2f"), vg(max(dpa3), "%.2f")
        print("piso de k_ra (1e-3, 1e-4, 1e-5, CB): maior p_a com ar livre:",
              "; ".join(f"{l[0]:g} h " + " ".join("--" if x is None else f"{x:.2f}" for x in l[1:5]) for l in lin_k),
              f"; |dp_w| 1e-3: {max(dpw3) if dpw3 else float('nan'):.3f}, 1e-5: {max(dpw5) if dpw5 else float('nan'):.3f} kPa;"
              f" |dp_a| com ar livre 1e-3: {max(dpa3) if dpa3 else float('nan'):.3f} kPa")
    for k, nome in (("1e-5", "Cinco"), ("1e-6", "Seis")):  # onde as rodadas com piso menor pararam
        arq = os.path.join(TK, f"log_{k}.txt")
        m = re.search(r"parou em ([0-9.]+) h", open(arq).read()) if os.path.exists(arq) else None
        if m:
            NUM["arKraPara" + nome] = vg(float(m.group(1)), "%.1f")

# ------------------------------------------------------------------ 5. a Fig. 8 com o CODE_BRIGHT
# o FS e a maior p_a das 21 rodadas da Fig. 5: as linhas sao o NeoPZ com as hipoteses do CODE_BRIGHT (van Genuchten
# equivalente; no (i), k_ra de Mualem e esqueleto rigido; FS de hora em hora; casos_cb_vg.txt) e os pontos sao o FS do
# NeoPZ com as pressoes do CODE_BRIGHT, de 6 em 6 h (externo=; casos_cb_ext.txt). Em ~/projects/runs/rahardjo2007/
# fermi_cb (baixar.sh cb); a rodada do relatorio (Fredlund-Xing, Brooks-Corey, E = 20 MPa) em fermi e fermi_i
FCB = os.path.join(os.path.expanduser("~/projects/runs/rahardjo2007"), "fermi_cb")
F5I = {"f10": [9, 18, 36, 90, 180, 360, 900], "f50": [3.6, 9, 18, 36, 54, 90, 180],
       "f100": [0.9, 1.8, 3.6, 5.4, 9, 18, 36]}
KSMM = {"f10": 360., "f50": 36., "f100": 3.6}
NOMES = {"f10": "$f_{10,-4}$", "f50": "$f_{50,-5}$", "f100": "$f_{100,-6}$"}


def le_fs(pasta, arq):
    """o <pre>_<rotulo>_fs.csv de uma rodada terminada; as refeitas com kramin= tem <pre>_kra<piso>_<rotulo>_fs.csv:
    vale o mais novo"""
    pre, rot = arq.rsplit("_", 2)[0], "_".join(arq.rsplit("_", 2)[1:])
    achados = [f for f in (os.path.join(FCB, pasta, arq),) if os.path.exists(f)]
    achados += glob.glob(os.path.join(FCB, pasta, f"{pre}_kra*_{rot}"))
    if not achados or not os.path.exists(os.path.join(FCB, pasta, "fim")):
        return None
    f = max(achados, key=os.path.getmtime)
    d = np.genfromtxt(f, delimiter=",", names=True)
    return {k: np.atleast_1d(d[k]) for k in d.dtype.names}


# a bateria do CODE_BRIGHT (codebright/roda_cb.sh): quantas rodadas chegaram a 48 h e quanto levaram
BAT = os.path.join(RUNS, "fig8")


def pa_ar(d, pasta=None):
    """a maior p_a com ar livre (ar_livre()): a coluna pa_livre ou, nas rodadas do CODE_BRIGHT sem ela, os campos
    exportados (fig8/<pasta>/campo_<t>h.csv, <pasta> = i_<solo>_I<I>); sem os dois, pa_max"""
    if "pa_livre" in d:
        return d["pa_livre"]
    if pasta is not None:
        out = []
        for t in d["t_h"]:
            f = os.path.join(BAT, pasta, f"campo_{t:g}h.csv")
            if not os.path.exists(f):
                break
            c = np.loadtxt(f, delimiter=",", skiprows=1)
            livre = ar_livre(c[:, 0], c[:, 2], c[:, 3], pasta.split("_")[1])
            out.append(c[livre, 3].max() if livre.any() else 0.)
        else:
            return np.array(out)
    return d["pa_max"]

if os.path.isdir(BAT):
    feitas, tempo = {"iii": [], "i": []}, {"iii": [], "i": []}
    for d in sorted(os.listdir(BAT)):
        f = os.path.join(BAT, d, "fim")
        if not os.path.exists(f):
            continue
        p = open(f).read().split()
        m = d.split("_")[0]
        if len(p) == 3 and p[0] == "0" and abs(float(p[1].replace("E", "e")) - 172800.) < 1.:
            feitas[m].append(d)
            tempo[m].append(float(p[2]))
    for m, nome in (("iii", "Tres"), ("i", "Um")):
        NUM["batN" + nome] = str(len(feitas[m]))
        if tempo[m]:
            NUM["batMin" + nome], NUM["batMax" + nome] = "%.0f" % (min(tempo[m]) / 60.), "%.0f" % (max(tempo[m]) / 60.)
    print(f"bateria do CODE_BRIGHT: {len(feitas['iii'])} (iii) e {len(feitas['i'])} (i) ate 48 h")

if os.path.isdir(FCB):
    fig, axs = plt.subplots(3, 2, figsize=(7.6, 10.), sharex=True, gridspec_kw=dict(width_ratios=[1.45, 1.]))
    DFS, DPA, n_ok = {"iii": [], "i": []}, [], 0
    falta_vg, falta_cb = 0, 0  # as linhas do NeoPZ e os pontos do CODE_BRIGHT que ainda nao chegaram
    for k, s in enumerate(["f10", "f50", "f100"]):
        a1, a2 = axs[k]
        eixo(a1), eixo(a2)
        cores = plt.cm.viridis(np.linspace(0.0, 0.88, len(F5I[s])))
        for I, c in zip(F5I[s], cores):
            for m, ls, lw, mk in (("iii", (0, (2.5, 1.5)), 0.9, "s"), ("i", "-", 1.6, "o")):
                pre = f"rah_{'i_' if m == 'i' else ''}{s}_{I:g}"
                v = le_fs(f"vg_{m}_{s}_I{I:g}", pre + "_vg_fs.csv")
                e = le_fs(f"cb_{m}_{s}_I{I:g}", pre + "_cb_fs.csv")
                falta_vg += v is None
                falta_cb += e is None
                pv = pa_ar(v) if v is not None else None
                pe = pa_ar(e, f"i_{s}_I{I:g}") if e is not None else None
                if v is not None:
                    ok = v["FS"] > 0
                    a1.plot(v["t_h"][ok], v["FS"][ok], color=c, lw=lw, ls=ls, zorder=3)
                    if m == "i":
                        a2.plot(v["t_h"], pv, color=c, lw=1.6)
                if e is not None:
                    ok = e["FS"] > 0
                    a1.plot(e["t_h"][ok], e["FS"][ok], ls="none", marker=mk, ms=4.2 if m == "i" else 3.8, color=c,
                            mfc=c if m == "i" else "none", mew=0.9, zorder=5)
                    if m == "i":
                        a2.plot(e["t_h"], pe, ls="none", marker="o", ms=4.2, color=c, zorder=5)
                    n_ok += 1
                if v is not None and e is not None:
                    for t, fs, pa in zip(e["t_h"], e["FS"], pe):
                        j = np.nonzero(np.abs(v["t_h"] - t) < 1e-6)[0]
                        if len(j) and fs > 0 and v["FS"][j[0]] > 0:
                            k, n = j[0], len(v["t_h"])
                            a, b = max(k - 1, 0), min(k + 1, n - 1)
                            der = (v["FS"][b] - v["FS"][a]) / (v["t_h"][b] - v["t_h"][a])  # dFS/dt (1/h) do NeoPZ
                            DFS[m].append((abs(fs - v["FS"][j[0]]), s, I, t, der))
                            if m == "i":
                                DPA.append((abs(pa - pv[j[0]]), s, I, t))
            a1.plot([], [], color=c, lw=1.6, label=f"{I:g} mm/h ({I / KSMM[s]:g} $k_s$)".replace(".", ","))
        for ax in (a1, a2):
            ax.axvline(24, color=TINTA2, lw=0.8, ls=(0, (4, 3)))
            ax.set_xlim(0, 48.5), ax.set_xticks(range(0, 49, 6))
        a1.axhline(1., color=TINTA2, lw=0.6)
        a1.set_ylim(0.4, 2.25), a2.set_ylim(0., 14.)
        a1.set_ylabel("FS", fontsize=9, color=TINTA)
        a2.set_ylabel("maior $p_a$ com ar livre (kPa)", fontsize=9, color=TINTA)
        a1.set_title(f"{NOMES[s]}, $k_s$ = {KSMM[s]:g} mm/h: o FS".replace(".", ","), fontsize=9, loc="left",
                     color=TINTA)
        a2.set_title("a pressão do ar, modelo (i)", fontsize=9, loc="left", color=TINTA)
        a1.legend(fontsize=6.5, frameon=False, loc="lower left", ncol=2)
    axs[-1][0].set_xlabel("t (h)  (chuva até 24 h)", fontsize=9, color=TINTA)
    axs[-1][1].set_xlabel("t (h)", fontsize=9, color=TINTA)
    fig.text(0.99, 0.005, "linhas: NeoPZ ((i) cheias, (iii) tracejadas); pontos: CODE_BRIGHT de 6 em 6 h "
             "((i) círculos cheios, (iii) quadrados vazados)", fontsize=6.8, color=TINTA2, ha="right")
    fig.tight_layout(rect=(0, 0.01, 1, 1))
    fig.savefig(os.path.join(FIGS, "cb_fig8.pdf"))
    fig.savefig(os.path.join(FIGS, "cb_fig8.png"), dpi=100)
    plt.close(fig)
    for m, nome in (("iii", "Tres"), ("i", "Um")):
        if DFS[m]:
            d = max(DFS[m])
            NUM["cbFsMax" + nome] = vg(d[0], "%.3f")
            NUM["cbFsMaxCaso" + nome] = f"{NOMES[d[1]]} a {vg(d[2], '%g')}~mm/h, em {d[3]:g}~h"
            NUM["cbFsMed" + nome] = vg(np.mean([x[0] for x in DFS[m]]), "%.3f")
            NUM["cbFsDer" + nome] = vg(abs(d[4]), "%.2f")  # o quanto o FS cai por hora onde a diferenca e maior
            if abs(d[4]) > 0.:  # a diferenca como um atraso da frente (min)
                NUM["cbFsAtraso" + nome] = "%.0f" % (60. * d[0] / abs(d[4]))
            lentos = [x[0] for x in DFS[m] if abs(x[4]) < 0.02]
            if lentos:  # fora das quedas rapidas (|dFS/dt| < 0,02 por hora)
                NUM["cbFsLento" + nome] = vg(max(lentos), "%.3f")
            NUM["cbFsN" + nome] = str(len(DFS[m]))
            print(f"Fig. 8 ({m}): |FS CB - FS NeoPZ| ate {d[0]:.4f} ({d[1]} {d[2]:g} mm/h, {d[3]:g} h), media "
                  f"{np.mean([x[0] for x in DFS[m]]):.4f} em {len(DFS[m])} instantes")
    if DPA:
        d = max(DPA)
        NUM["cbPaMax"], NUM["cbPaMaxCaso"] = vg(d[0], "%.1f"), f"{NOMES[d[1]]} a {vg(d[2], '%g')}~mm/h, em {d[3]:g}~h"
        print(f"Fig. 8 (i): |p_a max CB - NeoPZ| ate {d[0]:.2f} kPa ({d[1]} {d[2]:g} mm/h, {d[3]:g} h)")
    NUM["cbFigOk"] = str(n_ok)
    NUM["cbFaltaVg"], NUM["cbFaltaCb"] = str(falta_vg), str(falta_cb)
    print("figura: cb_fig8;", n_ok, "rodadas do CODE_BRIGHT com FS")

with open(os.path.join(AQUI, "numeros_cb.tex"), "w") as f:
    for k, v in NUM.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("figuras: cb_perfis, cb_diferenca; tabelas: cb_erros, cb_parametros;", len(NUM), "macros em numeros_cb.tex")
