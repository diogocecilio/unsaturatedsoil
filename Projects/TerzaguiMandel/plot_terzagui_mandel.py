#!/usr/bin/env python3
"""Figura do TerzaguiMandel: malhas de 8 nos e p_w contra as solucoes analiticas.

Le resultados/terzaghi.csv, mandel_perfis.csv e mandel_centro.csv (./TerzaguiMandel) e grava
resultados/terzagui_mandel.pdf e .png.  Uso: python3 plot_terzagui_mandel.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "resultados")
TINTA, TINTA2, GRADE, AGUA = "#0b0b0b", "#5c5c58", "#e4e3df", "#2a78d6"
NUU, NU = 0.499738, 0.3  # nu nao drenado (Mandel) e drenado


def terzaghi(z, T):
    mu = (2 * np.arange(200) + 1) * np.pi / 2
    return 2 * np.sum(np.sin(np.outer(z, mu)) / mu * np.exp(-mu ** 2 * T), axis=1)


def raizes(c, n=100):
    """raizes de tan(x) = c x, uma em cada intervalo ((i-1) pi, (i-1/2) pi)"""
    r = []
    for i in range(1, n + 1):
        lo, hi = (i - 1) * np.pi + 1e-9, (i - 0.5) * np.pi - 1e-12
        f = lambda x: np.sin(x) - c * x * np.cos(x)
        for _ in range(100):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if (f(lo) < 0) == (f(m) < 0) else (lo, m)
        r.append(0.5 * (lo + hi))
    return np.array(r)


AL = raizes((1 - NU) / (NUU - NU))


def mandel(x, T):
    c = np.sin(AL) / (AL - np.sin(AL) * np.cos(AL))
    return 2 * np.sum(c * (np.cos(np.outer(x, AL)) - np.cos(AL)) * np.exp(-AL ** 2 * T), axis=1)


def tons(n):
    return [plt.cm.viridis(v) for v in np.linspace(0.05, 0.85, n)]


def estilo(ax, titulo):
    ax.grid(True, color=GRADE, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TINTA2)
    ax.tick_params(labelsize=8, colors=TINTA2)
    ax.set_title(titulo, fontsize=9, loc="left", color=TINTA)


def malha(ax, xs, ys, titulo, escala=1.):
    """os elementos, os 8 nos de cada um (u) e os vertices, que tem tambem p_w; escala so alarga o desenho em x"""
    for x0, x1 in zip(xs[:-1], xs[1:]):
        for y0, y1 in zip(ys[:-1], ys[1:]):
            a, b = escala * x0, escala * x1
            ax.add_patch(plt.Rectangle((a, y0), b - a, y1 - y0, fc="#f1f0ec", ec=TINTA2, lw=0.9))
            xm, ym = (a + b) / 2, (y0 + y1) / 2
            ax.plot([xm, b, xm, a], [y0, ym, y1, ym], "o", ms=3.5, color=TINTA, zorder=4, clip_on=False)
            ax.plot([a, b, b, a], [y0, y0, y1, y1], "o", ms=6, mfc="white", mec=AGUA, mew=1.5, zorder=4, clip_on=False)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(titulo, fontsize=9, loc="left", color=TINTA)


tz, mp, mc = (pd.read_csv(os.path.join(RES, f + ".csv")) for f in ("terzaghi", "mandel_perfis", "mandel_centro"))
# a solucao desta figura contra a do C++
dif = [abs(terzaghi(1 - g.y_m.values, T) - g.ref).max() for T, g in tz.groupby("T")]
dif += [abs(mandel(g.x_m.values, T) - g.ref).max() for T, g in mp.groupby("T")]
print(f"solucoes analiticas: Python menos C++ = {max(dif):.1e}")

fig = plt.figure(figsize=(10, 7))
gs = fig.add_gridspec(2, 3, width_ratios=[0.85, 1, 1], wspace=0.28, hspace=0.38)

ys = np.sort(tz.y_m.unique())
ax = fig.add_subplot(gs[0, 0])
malha(ax, [0, 1], ys, f"(a) Terzaghi: {len(ys) - 1} elementos", escala=0.1)
ax.text(0.17, 0.97, "carga $q$, $p_w=0$", fontsize=8, color=TINTA, va="center")
ax.text(0.17, 0.5, "$u_x=0$\nsem fluxo", fontsize=8, color=TINTA, va="center")
ax.text(0.17, 0.0, "$u_x=u_y=0$\nsem fluxo", fontsize=8, color=TINTA, va="center")
ax.plot([], [], "o", ms=6, mfc="white", mec=AGUA, mew=1.5, label="$\\mathbf{u}$ e $p_w$")
ax.plot([], [], "o", ms=3.5, color=TINTA, label="só $\\mathbf{u}$")
ax.legend(fontsize=8, frameon=False, loc="center right", bbox_to_anchor=(0.12, 0.5), title="nós", title_fontsize=8)
ax.set_xlim(-0.6, 0.6), ax.set_ylim(-0.05, 1.05)

ax = fig.add_subplot(gs[0, 1:])
zz = np.linspace(0, 1, 301)
for (T, g), cor in zip(tz.groupby("T"), tons(4)):
    ax.plot(terzaghi(1 - zz, T), zz, color=cor, lw=1.6, label=f"{T:g}")
    ax.plot(g.p_p0, g.y_m, "o", ms=6, mfc="white", mec=cor, mew=1.5, clip_on=False, zorder=3)
ax.set_xlim(0, 1.05), ax.set_ylim(0, 1)
ax.set_xlabel("$p_w/p_0$", fontsize=9), ax.set_ylabel("$y/H$", fontsize=9)
ax.legend(title="$T=ct/H^2$", fontsize=8, title_fontsize=8, frameon=False, loc="lower left")
estilo(ax, "(b) Terzaghi: $p_w$ na coluna (linha: solução analítica; círculos: NeoPZ)")

xs = np.sort(mp.x_m.unique())
ax = fig.add_subplot(gs[1, 0])
malha(ax, xs, [0, 1], f"(c) Mandel: {len(xs) - 1} elementos")
ax.add_patch(plt.Rectangle((0, 1.06), 1, 0.06, fc=TINTA2, ec="none"))
ax.text(0.5, 1.16, "placa rígida e lisa, força $\\sigma_0 a$", fontsize=8, color=TINTA, ha="center")
ax.text(0.5, -0.17, "$u_y=0$, sem fluxo", fontsize=8, color=TINTA, ha="center")
ax.text(-0.07, 0.5, "$u_x=0$, sem fluxo", fontsize=8, color=TINTA, ha="center", va="center", rotation=90)
ax.text(1.07, 0.5, "$p_w=0$, livre", fontsize=8, color=TINTA, ha="center", va="center", rotation=270)
ax.set_xlim(-0.15, 1.15), ax.set_ylim(-0.2, 1.25)

ax = fig.add_subplot(gs[1, 1])
for (T, g), cor in zip(mp.groupby("T"), tons(5)):
    ax.plot(zz, mandel(zz, T), color=cor, lw=1.6, label=f"{T:g}")
    ax.plot(g.x_m, g.p_p0, "o", ms=6, mfc="white", mec=cor, mew=1.5, clip_on=False, zorder=3)
ax.set_xlim(0, 1), ax.set_ylim(0, 1.45)
ax.set_xlabel("$x/a$", fontsize=9), ax.set_ylabel("$p_w/p_0$", fontsize=9)
ax.legend(title="$ct/a^2$", fontsize=8, title_fontsize=8, frameon=False, loc="upper center", ncol=5,
          handlelength=1., columnspacing=0.8, handletextpad=0.4)
estilo(ax, "(d) Mandel: $p_w$ em $y=0$")

ax = fig.add_subplot(gs[1, 2])
TT = np.linspace(1e-3, 0.6, 400)
ax.plot(TT, [mandel([0.], T)[0] for T in TT], color=TINTA, lw=1.6, label="solução analítica")
g = mc.iloc[4::15]
ax.plot(g["T"], g.p_p0, "o", ms=6, mfc="white", mec=TINTA, mew=1.5, label="NeoPZ", zorder=3)
ax.set_xlim(0, 0.6), ax.set_ylim(0, 1.45)
ax.set_xlabel("$ct/a^2$", fontsize=9), ax.set_ylabel("$p_w/p_0$", fontsize=9)
ax.legend(fontsize=8, frameon=False, loc="lower left")
estilo(ax, "(e) Mandel: $p_w$ em $x=0$")

for ext in ("pdf", "png"):
    fig.savefig(os.path.join(RES, "terzagui_mandel." + ext), bbox_inches="tight", dpi=130)
print(os.path.join(RES, "terzagui_mandel.pdf"))
