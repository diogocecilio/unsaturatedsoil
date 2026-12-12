#!/usr/bin/env python3
"""Os parametros de van Genuchten equivalentes aos solos do artigo e as permeabilidades que vem com eles.

Para cada solo (Fredlund-Xing com C = 1, n = m = 1, a = 10, 50 e 100 kPa), ajusta van Genuchten (S_wr = 0) por minimos
quadrados em S_w na faixa de succao das rodadas (0 a 75 kPa) e compara: a retencao, o k_rw (k_s S^4 do artigo contra
Mualem com o n ajustado) e o k_ra (Brooks-Corey com lambda = 3 contra Mualem do ar). Grava figs/hidraulica_vg.pdf (e
.png) e tab/hidraulica_vg.tex. Uso: python3 hidraulica.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

AQUI = os.path.dirname(os.path.abspath(__file__))
FIGS, TABS = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
COR = {10: "#e34948", 50: "#2a78d6", 100: "#3a9a5b"}
NOME = {10: "$f_{10,-4}$", 50: "$f_{50,-5}$", 100: "$f_{100,-6}$"}


def fx(s, a):
    return 1. / np.log(np.e + np.maximum(s, 0.) / a)


def vg(s, al, n):
    return (1. + (al * np.maximum(s, 0.)) ** n) ** (-(1. - 1. / n))


def mualem_w(S, n):
    m = 1. - 1. / n
    S = np.clip(S, 1e-12, 1. - 1e-15)
    return np.sqrt(S) * (1. - (1. - S ** (1. / m)) ** m) ** 2


def mualem_a(S, n):
    m = 1. - 1. / n
    S = np.clip(S, 0., 1.)
    return np.sqrt(1. - S) * (1. - S ** (1. / m)) ** (2. * m)


def bc_a(S, lam=3.):
    return np.maximum((1. - S) ** 2 * (1. - S ** ((2. + lam) / lam)), 1e-4)


s_aj = np.linspace(0.05, 75., 600)
AJ = {}
for a in (10, 50, 100):
    r = least_squares(lambda p: vg(s_aj, p[0], p[1]) - fx(s_aj, a), x0=[1. / a, 1.5], bounds=([1e-5, 1.01], [10., 10.]))
    AJ[a] = (r.x[0], r.x[1], np.abs(r.fun).max())
    print(f"a = {a:3d} kPa: alpha = {r.x[0]:.5f} 1/kPa (1/alpha = {1 / r.x[0]:.2f} kPa), n = {r.x[1]:.4f}, "
          f"erro maximo em S_w = {np.abs(r.fun).max():.4f} (0 a 75 kPa)")

os.makedirs(TABS, exist_ok=True)
with open(os.path.join(TABS, "hidraulica_vg.tex"), "w") as f:
    f.write("\\begin{tabular}{lrrrrrrr}\n\\toprule\n")
    f.write("solo & $\\alpha$ (1/kPa) & $n$ & erro em $S_w$ & \\multicolumn{2}{c}{$k_{rw}$ em 10 / 75 kPa} & "
            "\\multicolumn{2}{c}{$k_{ra}$ em 10 / 75 kPa}\\\\\n")
    f.write(" & & & (0--75 kPa) & $S^4$ & Mualem & Brooks--Corey & Mualem\\\\\n\\midrule\n")
    for a in (10, 50, 100):
        al, n, e = AJ[a]
        v = lambda x: ("%.3g" % x).replace(".", "{,}")
        kw = [fx(s, a) ** 4 for s in (10, 75)]
        km = [mualem_w(vg(s, al, n), n) for s in (10, 75)]
        ka = [bc_a(fx(s, a)) for s in (10, 75)]
        kam = [mualem_a(vg(s, al, n), n) for s in (10, 75)]
        f.write(f"{NOME[a]} & {v(al)} & {v(n)} & {v(e)} & {v(kw[0])} / {v(kw[1])} & {v(km[0])} / {v(km[1])} & "
                f"{v(ka[0])} / {v(ka[1])} & {v(kam[0])} / {v(kam[1])}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

s = np.logspace(-2, 3, 400)
fig, axs = plt.subplots(1, 3, figsize=(7.8, 2.9))
for a in (10, 50, 100):
    al, n, _ = AJ[a]
    c = COR[a]
    axs[0].semilogx(s, fx(s, a), color=c, lw=1.5, label=f"{NOME[a]}: Fredlund–Xing")
    axs[0].semilogx(s, vg(s, al, n), color=c, lw=1.0, ls="--", label=f"van Genuchten ($n$ = {n:.2f})".replace(".", ","))
    axs[1].loglog(s, fx(s, a) ** 4, color=c, lw=1.5)
    axs[1].loglog(s, mualem_w(vg(s, al, n), n), color=c, lw=1.0, ls="--")
    axs[2].loglog(s, bc_a(fx(s, a)), color=c, lw=1.5)
    axs[2].loglog(s, np.maximum(mualem_a(vg(s, al, n), n), 1e-4), color=c, lw=1.0, ls="--")
for ax in axs:
    ax.axvspan(0.01, 75., color="#f4f3ef", zorder=0)
    ax.set_xlabel("sucção (kPa)", fontsize=8)
    ax.grid(True, color=GRADE, lw=0.7)
    ax.tick_params(labelsize=7, colors=TINTA2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axs[0].set_ylabel("$S_w$", fontsize=8.5)
axs[1].set_ylabel("$k_{rw}$: $S^4$ (cheio), Mualem (tracejado)", fontsize=7.5)
axs[2].set_ylabel("$k_{ra}$: Brooks–Corey (cheio), Mualem", fontsize=7.5)
axs[1].set_ylim(1e-6, 2), axs[2].set_ylim(5e-5, 2)
axs[0].legend(fontsize=5.6, frameon=False, loc="lower left")
fig.tight_layout()
os.makedirs(FIGS, exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIGS, f"hidraulica_vg.{ext}"), dpi=110)
print("figura:", os.path.join(FIGS, "hidraulica_vg.pdf"))
