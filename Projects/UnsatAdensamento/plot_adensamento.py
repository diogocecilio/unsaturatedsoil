#!/usr/bin/env python3
"""Figuras do teste 5 (UnsatAdensamento): perfis de p_w e p_a, recalque no tempo e convergencia.

Le resultados/5b_perfis.csv, 5c_perfis.csv, 5b_topo.csv, 5c_topo.csv (testes 5b e 5c) e resultados/convergencia.csv
(teste 5d) e grava resultados/adensamento.pdf e .png.  Uso: python3 plot_adensamento.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
AGUA, AR = "#2a78d6", "#e34948"
TEMPOS = [0.005, 0.02, 0.1, 0.5]  # T = t / Tslow dos perfis
# um tom por instante (claro -> escuro): sequencial, o mesmo para a agua e o ar
TONS = ["#9ec5f0", "#5a9be0", "#2a6fc0", "#123f78"]
TONS_AR = ["#f2a9a8", "#e8706f", "#c63a39", "#7d1f1e"]


def estilo(ax):
    ax.grid(True, color=GRADE, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TINTA2)
    ax.tick_params(labelsize=8, colors=TINTA2)


def perfis(ax, caso, titulo):
    d = pd.read_csv(os.path.join(RES, f"{caso}_perfis.csv"))
    for k, T in enumerate(TEMPOS):
        g = d[np.isclose(d["T"], T)].sort_values("y")
        if g.empty:
            continue
        ax.plot(g.pw_ref, g.y, color=TONS[k], lw=1.4)
        ax.plot(g.pa_ref, g.y, color=TONS_AR[k], lw=1.4, ls=(0, (4, 2)))
        s = g.iloc[::4]  # um vertice a cada 4 (N = 80)
        ax.plot(s.pw_ef, s.y, "o", ms=3.2, mfc="none", mec=TONS[k], mew=0.9)
        ax.plot(s.pa_ef, s.y, "s", ms=3.2, mfc="none", mec=TONS_AR[k], mew=0.9)
        # rotulo do instante na curva da agua, na base
        ax.annotate(f"T = {T:g}", (g.pw_ref.iloc[0], 0.02), fontsize=6.5, color=TONS[k], ha="center",
                    va="bottom", rotation=90)
    ax.set_xlabel(r"$\Delta p/\Delta\sigma$", fontsize=8.5, color=TINTA)
    ax.set_ylabel("y (m)", fontsize=8.5, color=TINTA)
    ax.set_title(titulo, fontsize=8, loc="left", color=TINTA)
    ax.set_ylim(0, 1.0)
    estilo(ax)


def recalque(ax):
    for caso, cor, nome in (("5b", AGUA, "5b"), ("5c", AR, "5c")):
        d = pd.read_csv(os.path.join(RES, f"{caso}_topo.csv"))
        d = d[d["T"] > 0]
        u0, uf = d.u_ref.iloc[0], d.u_ref.iloc[-1]
        # a parcela do adensamento, de 0 (nao drenado) a 1 (fim): grau de adensamento
        U = lambda u: (u - u0) / (uf - u0)
        ax.semilogx(d["T"], U(d.u_ref), color=cor, lw=1.4, label=f"{nome}: exata")
        s = d.iloc[:: max(len(d) // 40, 1)]
        ax.semilogx(s["T"], U(s.u_ef), "o", ms=3, mfc="none", mec=cor, mew=0.9, label=f"{nome}: MEF")
    ax.set_xlabel(r"$T = t\,c_2/H^2$", fontsize=8.5, color=TINTA)
    ax.set_ylabel("grau de adensamento (recalque)", fontsize=8.5, color=TINTA)
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    estilo(ax)


def convergencia(ax):
    f = os.path.join(RES, "convergencia.csv")
    if not os.path.exists(f):
        ax.text(0.5, 0.5, "rode o teste 5d", ha="center", transform=ax.transAxes)
        return
    d = pd.read_csv(f)
    for caso, cor in (("5b", AGUA), ("5c", AR)):
        h = d[(d.caso == caso) & (d.estudo == "h")]
        t = d[(d.caso == caso) & (d.estudo == "dt")]
        e = lambda g: np.maximum(g.erro_pw, g.erro_pa)
        ax.loglog(1.0 / h.N, e(h), "o-", color=cor, lw=1.2, ms=3.5, label=f"{caso}: h (dt/32)")
        ax.loglog(2.0 ** -t.nivel_dt * 0.1, e(t), "s--", color=cor, lw=1.2, ms=3.5, mfc="none",
                  label=f"{caso}: dt (N = 160)")
    x = np.array([0.0125, 0.1])
    ax.loglog(x, 0.02 * (x / 0.1), color=TINTA2, lw=0.8, ls=":")
    ax.text(0.04, 0.02 * 0.4 * 0.75, "ordem 1", fontsize=6.5, color=TINTA2)
    ax.loglog(x, 0.012 * (x / 0.1) ** 2, color=TINTA2, lw=0.8, ls="-.")
    ax.text(0.03, 0.012 * 0.09 * 0.7, "ordem 2", fontsize=6.5, color=TINTA2)
    ax.set_xlabel("h/H  ou  0,1 dt/dt$_0$", fontsize=8.5, color=TINTA)
    ax.set_ylabel(r"max $|\Delta p - \Delta p_{ref}|/\Delta p_0$", fontsize=8.5, color=TINTA)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    estilo(ax)


fig, axs = plt.subplots(2, 2, figsize=(8.0, 7.0))
perfis(axs[0, 0], "5b", "(a) 5b: chuva, $\\chi = 1$, E = 20 MPa (círculos: água; quadrados: ar)")
perfis(axs[0, 1], "5c", "(b) 5c: $\\chi = S_w$, E = 1 MPa")
recalque(axs[1, 0])
axs[1, 0].set_title("(c) recalque do topo", fontsize=8, loc="left", color=TINTA)
convergencia(axs[1, 1])
axs[1, 1].set_title("(d) convergência", fontsize=8, loc="left", color=TINTA)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(RES, f"adensamento.{ext}"), dpi=150)
print("gravado:", os.path.join(RES, "adensamento.pdf"))
