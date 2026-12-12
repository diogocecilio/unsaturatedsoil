#!/usr/bin/env python3
"""As hipoteses do artigo testadas no PC: f50 a 36 mm/h, FS de 6 em 6 h ate 48 h (pc_hipoteses/roda.sh).

Compara cada teste com a rodada base do fermi (f50_I36 no modelo iii e no i, FS de hora em hora). Grava
figs/hipoteses.pdf (e .png), tab/hipoteses.tex e imprime a tabela. Uso: python3 hipoteses.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = os.environ.get("RAH_RUNS", os.path.expanduser("~/projects/runs/rahardjo2007"))
PC = os.path.join(R, "pc_hipoteses")
AQUI = os.path.dirname(os.path.abspath(__file__))
FIGS, TABS = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"

# (rotulo, modelo, o que muda)
TESTES = [
    ("vg_pot", "iii", "retenção de van Genuchten ajustada, $k_{rw} = S_e^4$"),
    ("vg_mualem", "iii", "van Genuchten e Mualem ($k_{rw}$)"),
    ("chi_sw", "iii", "$\\chi = S_w$ (no lugar de $\\chi = 1$)"),
    ("phib15", "iii", "$\\phi^b = 15°$ ($\\chi = 0{,}55$)"),
    ("gama_mistura", "iii", "peso da mistura, $(1 - n)\\gamma_s + nS_w\\gamma_w$"),
    ("chuva_vertical", "iii", "chuva por metro de projeção horizontal"),
    ("vg_kra_mualem", "i", "van Genuchten, $k_{rw} = S_e^4$ e Mualem no ar"),
    ("vg_mualem", "i", "van Genuchten e Mualem (água e ar)"),
]


def le(arq):
    if not os.path.exists(arq):
        return None
    d = np.genfromtxt(arq, delimiter=",", names=True, dtype=None, encoding=None)
    return {k: np.atleast_1d(d[k]) for k in d.dtype.names}


def base(mod):
    pasta = os.path.join(R, "fermi_i" if mod == "i" else "fermi", "f50_I36")
    return le(os.path.join(pasta, f"rah_{'i_' if mod == 'i' else ''}f50_36_fs.csv"))


def teste(rot, mod):
    return le(os.path.join(PC, f"rah_{'i_' if mod == 'i' else ''}f50_36_{rot}_fs.csv"))


def em(d, t):
    i = np.where(np.isclose(d["t_h"].astype(float), t))[0]
    return float(d["FS"][i[0]]) if len(i) else np.nan


def minimo(d):
    f = d["FS"].astype(float)
    ok = f > 0
    i = np.argmin(np.where(ok, f, np.inf))
    return f[i], float(d["t_h"][i])


B = {m: base(m) for m in ("iii", "i")}
linhas, dados = [], []
print(f"{'teste':>16} {'mod':>4} {'FS(0)':>7} {'FS(24)':>7} {'FS(48)':>7} {'FS min':>7} {'t min':>5} | "
      f"{'base min':>8} {'dif':>7}  infiltrado em 24 h (m3/m): teste e base")
for rot, mod, oque in TESTES:
    d = teste(rot, mod)
    b = B[mod]
    if d is None or b is None:
        continue
    t = d["t_h"].astype(float)
    feito = t.max() >= 48 - 1e-9
    fm, tm = minimo(d)
    # a base so nos instantes do teste (de 6 em 6 h), para o minimo ser comparavel
    bm = min(em(b, x) for x in t if em(b, x) > 0)
    inf_t = float(d["infiltrado_m3m"][np.isclose(t, 24)][0]) if np.any(np.isclose(t, 24)) else np.nan
    inf_b = float(b["infiltrado_m3m"][np.isclose(b["t_h"].astype(float), 24)][0])
    print(f"{rot:>16} {mod:>4} {em(d, 0):7.4f} {em(d, 24):7.4f} {em(d, 48):7.4f} {fm:7.4f} {tm:5.0f} | "
          f"{bm:8.4f} {fm - bm:+7.4f}  {inf_t:6.2f} {inf_b:6.2f}{'' if feito else '  (rodando)'}")
    dados.append((rot, mod, oque, d))
    v = lambda x: ("%.3f" % x).replace(".", "{,}") if np.isfinite(x) else "--"
    dif = ("%+.3f" % (fm - bm)).replace(".", "{,}").replace("-", "$-$")
    linhas.append(f"{oque} & ({mod}) & {v(em(d, 0))} & {v(em(d, 24))} & {v(fm)} & {v(bm)} & {dif}"
                  f"{'' if feito else ' (parcial)'}\\\\")
os.makedirs(TABS, exist_ok=True)
with open(os.path.join(TABS, "hipoteses.tex"), "w") as f:
    f.write("\\begin{tabular}{p{6.2cm}crrrrr}\n\\toprule\n")
    f.write("o que muda & modelo & FS(0) & FS(24 h) & FS mín. & base & diferença\\\\\n\\midrule\n")
    f.write("\n".join(linhas) + "\n\\bottomrule\n\\end{tabular}\n")

if dados:
    fig, axs = plt.subplots(1, 2, figsize=(7.8, 3.6), sharey=True)
    cores = plt.cm.tab10(np.linspace(0, 1, 10))
    for ax, mod in zip(axs, ("iii", "i")):
        b = B[mod]
        ok = b["FS"].astype(float) > 0
        ax.plot(b["t_h"][ok], b["FS"][ok], color=TINTA, lw=2.0, label="base (o artigo)")
        k = 0
        for rot, m, oque, d in dados:
            if m != mod:
                continue
            ok = d["FS"].astype(float) > 0
            ax.plot(d["t_h"][ok], d["FS"][ok], "o-", color=cores[k], lw=1.1, ms=3, label=oque)
            k += 1
        ax.axvline(24, color=TINTA2, lw=0.8, ls=(0, (4, 3)))
        ax.set_xlim(0, 48.5), ax.set_xticks(range(0, 49, 6))
        ax.set_xlabel("t (h)", fontsize=8.5)
        ax.set_title(f"$f_{{50,-5}}$ a 36 mm/h, modelo ({mod})", fontsize=8.5, loc="left")
        ax.grid(True, color=GRADE, lw=0.7)
        ax.tick_params(labelsize=7.5, colors=TINTA2)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.legend(fontsize=6.2, frameon=False, loc="upper right")
    axs[0].set_ylabel("FS", fontsize=8.5)
    fig.tight_layout()
    os.makedirs(FIGS, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIGS, f"hipoteses.{ext}"), dpi=110)
    print("figura:", os.path.join(FIGS, "hipoteses.pdf"))
