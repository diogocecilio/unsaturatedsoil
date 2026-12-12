#!/usr/bin/env python3
"""Compara o p_w do CODE_BRIGHT (gera_cb.py) com o do NeoPZ (Rahardjo2007 so_transiente=1 campos=...) no mesmo problema.

Le <cb>/<raiz>.flavia.res (blocos 'Liq.Pres.' e 'Liq. Sat.' por instante, P_l absoluta em MPa) e <cb>/nos.csv (a numeracao
do CODE_BRIGHT), e os <nz>/<pre>_campo_<t>h.csv do NeoPZ (p_w em kPa nos vertices de cada triangulo). Os nos sao os
mesmos (a malha do transiente do NeoPZ): casam pelas coordenadas.
Imprime, em cada instante, a maior diferenca e a media quadratica, confere a retencao do CODE_BRIGHT (S_l contra o van
Genuchten da sua P_l) e grava a figura dos perfis verticais e do nivel d'agua.
Uso: python3 compara.py <pasta_cb> <pasta_nz> <prefixo_nz> [avg=0.04386] [nvg=1.2653] [saida=compara]
"""
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PG = 0.1
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"


# um numero do .flavia.res: o Fortran cola o numero do no num valor negativo ("1870-0.52358E-04")
NUMERO = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")


def le_flavia(arq):
    """{nome: {t: vetor por no (numeracao 1..n)}} dos blocos escalares do .flavia.res"""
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
    """{(x, y) arredondado: p_w (kPa)} de um campo do NeoPZ"""
    d = np.loadtxt(arq, delimiter=",", skiprows=1)
    out = {}
    for linha in d:
        for k in range(3):
            out[(round(linha[3 * k], 6), round(linha[3 * k + 1], 6))] = linha[3 * k + 2]
    return out


def nivel(xs, ys, pw, x0):
    """o topo da zona saturada que vem da base na coluna x0 (subindo, o primeiro p_w < 0; interpolado)"""
    m = np.abs(xs - x0) < 1.e-6
    y, p = ys[m], pw[m]
    o = np.argsort(y)
    y, p = y[o], p[o]
    for i in range(1, len(y)):
        if p[i] < 0. <= p[i - 1]:
            return y[i - 1] + p[i - 1] / (p[i - 1] - p[i]) * (y[i] - y[i - 1])
    return y[-1] if p[-1] >= 0. else np.nan


def main():
    pcb, pnz, pre = sys.argv[1], sys.argv[2], sys.argv[3]
    op = {"avg": 0.04386, "nvg": 1.2653, "saida": "compara"}
    for a in sys.argv[4:]:
        k, v = a.split("=", 1)
        op[k] = v if k == "saida" else float(v)
    raiz = open(os.path.join(pcb, "root.dat")).read().split()[0]
    nos = np.loadtxt(os.path.join(pcb, "nos.csv"), delimiter=",", skiprows=1)
    xs, ys = nos[:, 1], nos[:, 2]
    res = le_flavia(os.path.join(pcb, raiz + ".flavia.res"))
    pl, sl = res["Liq.Pres."], res["Liq. Sat."]
    tempos = sorted(t for t in pl if t > 0.5)

    # a retencao do CODE_BRIGHT contra o van Genuchten (o mesmo do NeoPZ): S = [1 + (alpha s)^n]^(-m)
    m = 1. - 1. / op["nvg"]
    erro_ret = 0.
    for t in tempos:
        s = np.maximum(PG - pl[t], 0.) * 1000.  # kPa
        erro_ret = max(erro_ret, np.abs(sl[t] - (1. + (op["avg"] * s) ** op["nvg"]) ** (-m)).max())
    print(f"retencao: maior |S_l(CODE_BRIGHT) - VG(P_l)| = {erro_ret:.2e}")

    print(f"{'t (h)':>6} {'max|dp| kPa':>12} {'rms kPa':>9} {'onde (x, y)':>16} {'pw (CB, NZ)':>18} "
          f"{'nivel crista CB/NZ':>20} {'meio':>13} {'pe':>13}")
    linhas = []
    for t in tempos:
        arq = os.path.join(pnz, f"{pre}_campo_{t:g}h.csv")
        if not os.path.exists(arq):
            continue
        nz = le_campo(arq)
        pnz_ = np.array([nz[(round(x, 6), round(y, 6))] for x, y in zip(xs, ys)])
        pcb_ = (pl[t] - PG) * 1000.
        d = pcb_ - pnz_
        k = int(np.argmax(np.abs(d)))
        niv = [(nivel(xs, ys, pcb_, x0), nivel(xs, ys, pnz_, x0)) for x0 in (30., 35., 40.)]
        print(f"{t:6g} {np.abs(d).max():12.3f} {np.sqrt(np.mean(d ** 2)):9.3f} ({xs[k]:5.1f}, {ys[k]:6.2f}) "
              f"{pcb_[k]:8.2f} {pnz_[k]:8.2f} " + " ".join(f"{a:6.2f}/{b:6.2f}" for a, b in niv))
        linhas.append((t, pcb_, pnz_))

    # figura: perfis verticais em x = 20, 30 (crista), 35 (meio da face) e 50, em 6, 12, 24, 36 e 48 h
    cols = [20., 30., 35., 50.]
    cores = dict(zip([6., 12., 24., 36., 48.], plt.cm.viridis(np.linspace(0., 0.85, 5))))
    fig, axs = plt.subplots(1, len(cols), figsize=(9.6, 4.4), sharey=False)
    for ax, x0 in zip(axs, cols):
        mm = np.abs(xs - x0) < 1.e-6
        o = np.argsort(ys[mm])
        for t, pc, pn in linhas:
            if t not in cores:
                continue
            ax.plot(pn[mm][o], ys[mm][o], color=cores[t], lw=1.6, label=f"{t:g} h")
            ax.plot(pc[mm][o], ys[mm][o], color=cores[t], lw=0., marker="o", ms=2.2, mfc="none")
        ax.axvline(0., color=TINTA2, lw=0.6)
        ax.set_title(f"x = {x0:g} m", fontsize=9, loc="left", color=TINTA)
        ax.set_xlabel("$p_w$ (kPa)", fontsize=8.5)
        ax.grid(True, color=GRADE, lw=0.7)
        ax.tick_params(labelsize=7.5, colors=TINTA2)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("y (m)", fontsize=8.5)
    axs[0].legend(fontsize=7, frameon=False, loc="lower left")
    fig.text(0.99, 0.01, "linhas: NeoPZ; círculos: CODE_BRIGHT (os nós da mesma malha)", fontsize=7.5, color=TINTA2,
             ha="right")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(op["saida"] + "_perfis.png", dpi=110)
    fig.savefig(op["saida"] + "_perfis.pdf")
    print("figura:", op["saida"] + "_perfis.png")


if __name__ == "__main__":
    main()
