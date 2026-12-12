#!/usr/bin/env python3
"""Etapa 2: o piso de k_ra, a duracao da chuva (6 a 144 h) e os 9 solos da grade a x k_s.

Le ~/projects/runs/rahardjo2007/fermi_etapa2 (baixar.sh etapa2) e, para a chuva de 24 h dos 3 solos do artigo, fermi
(iii) e fermi_i (i). Grava figs/etapa2_*.pdf (e .png), tab/etapa2_*.tex e numeros_etapa2.tex (as macros do texto), e
imprime as tabelas. Uso: python3 etapa2.py
"""
import os
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D
from scipy.optimize import curve_fit

R = os.environ.get("RAH_RUNS", os.path.expanduser("~/projects/runs/rahardjo2007"))
E2, F24, F24I = os.path.join(R, "fermi_etapa2"), os.path.join(R, "fermi"), os.path.join(R, "fermi_i")
AQUI = os.path.dirname(os.path.abspath(__file__))
FIGS, TABS = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
if not os.path.isdir(E2):
    print("etapa2.py: sem", E2, "(baixar.sh etapa2): nada a fazer")
    raise SystemExit(0)
os.makedirs(FIGS, exist_ok=True)
os.makedirs(TABS, exist_ok=True)
NUM = {}  # as macros do texto (numeros_etapa2.tex)


def vg(x, fmt):
    """numero com virgula; o sinal de menos vira $-$ (texto e tabelas)"""
    t = (fmt % x).replace(".", "{,}")
    return "$-$" + t[1:] if t.startswith("-") else t


TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
SOLOS = ["f10", "f50", "f100"]
ASOLO = {"f10": 10, "f50": 50, "f100": 100}
KS = {"f10": 1e-4, "f50": 1e-5, "f100": 1e-6}
NOME = {"f10": "$f_{10,-4}$", "f50": "$f_{50,-5}$", "f100": "$f_{100,-6}$"}
INT = {"f10": [0.9, 1.8, 3.6, 9, 18, 36, 90, 180, 360, 900],
       "f50": [0.9, 1.8, 3.6, 9, 18, 36, 45, 54, 90, 180],
       "f100": [0.36, 0.9, 1.8, 3.6, 5.4, 9, 18, 36]}
DUR = [6, 12, 24, 48, 72, 144]
KSMM = {"f10": 360., "f50": 36., "f100": 3.6}  # k_s em mm/h
PSOLO = {"f10": "Dez", "f50": "Cinq", "f100": "Cem"}
PMOD = {"iii": "Tres", "i": "Um"}
PDUR = {6: "Seis", 12: "Doze", 24: "Vinte", 48: "Quarenta", 72: "Setenta", 144: "Cento"}
# a grade a x k_s (os 3 da diagonal sao os solos do artigo) e as intensidades dos 6 solos novos, em multiplos de k_s
AGRADE, KSGRADE = [10, 50, 100], [1e-4, 1e-5, 1e-6]
DIAG = {(10, 1e-4): "f10", (50, 1e-5): "f50", (100, 1e-6): "f100"}
REL = [0.025, 0.05, 0.1, 0.25, 0.5, 1, 1.5, 2.5, 5, 10]
PA = {10: "Dez", 50: "Cinq", 100: "Cem"}
PK = {1e-4: "Quatro", 1e-5: "Cinco", 1e-6: "Seis"}
CORKS = {1e-4: "#e34948", 1e-5: "#2a78d6", 1e-6: "#3a9a5b"}  # as cores dos solos do artigo, pela sua k_s
MARCA = {10: "o", 50: "s", 100: "^"}
# o deficit de umidade inicial: theta_s [1 - Theta(75 kPa)], Fredlund-Xing com C = 1, n = m = 1 (o limite de succao)
TETAS, S0 = 0.45, 75.


def dteta(a):
    return TETAS * (1. - 1. / np.log(np.e + S0 / a))


def Ls(a, ks, D):
    """a profundidade que uma frente a k_s encheria em D horas, com o deficit inicial (m)"""
    return ks * D * 3600. / dteta(a)


# a Eq. 6 do artigo (Fig. 7; data/fig7_eq6.csv): as sementes dos ajustes (A e o patamar de baixo, D < 0)
EQ6_ARTIGO = {}
with open(os.path.join(AQUI, "..", "data", "fig7_eq6.csv")) as f:
    linhas = [l.strip() for l in f if l.strip() and not l.startswith("#")]
cab = linhas[0].split(",")
for l in linhas[1:]:
    v = dict(zip(cab, l.split(",")))
    EQ6_ARTIGO[v["solo"]] = tuple(float(v[k]) for k in "ABCD")
CFIXO = EQ6_ARTIGO["f10"][2]  # o C do f10 (-118 mm/h), fixo em todos os solos de k_s = 1e-4 m/s


def le(arq):
    """t, FS e a maior p_a (zeros sem a coluna) de um _fs.csv"""
    d = np.genfromtxt(arq, delimiter=",", names=True, dtype=None, encoding=None)
    t, fs = np.atleast_1d(d["t_h"]).astype(float), np.atleast_1d(d["FS"]).astype(float)
    pa = np.atleast_1d(d["pa_max"]).astype(float) if "pa_max" in d.dtype.names else np.zeros_like(t)
    return t, fs, pa


def pronto(pasta):
    c = os.path.join(pasta, "codigo")
    return os.path.exists(os.path.join(pasta, "fim")) and open(c).read().strip() == "0"


def local(s, I, mod, D, kra=None):
    """a pasta e o _fs.csv de uma rodada dos solos do artigo"""
    if kra is not None:
        return os.path.join(E2, f"P_kra{kra}_{s}_I{I:g}"), f"rah_i_{s}_{I:g}_kra{float(kra):g}_fs.csv"
    if D == 24:
        return (os.path.join(F24I if mod == "i" else F24, f"{s}_I{I:g}"),
                f"rah_{'i_' if mod == 'i' else ''}{s}_{I:g}_fs.csv")
    return (os.path.join(E2, f"D{D}_{mod}_{s}_I{I:g}"), f"rah_{'i_' if mod == 'i' else ''}{s}_{I:g}_D{D}_fs.csv")


def local_s(a, ks, I, mod):
    """a pasta e o _fs.csv de uma rodada dos solos novos da grade (chuva de 24 h)"""
    return (os.path.join(E2, f"S_{mod}_a{a}_ks{ks:g}_I{I:g}"),
            f"rah_{'i_' if mod == 'i' else ''}a{a}_ks{ks:g}_{I:g}_fs.csv")


def rodada(s, I, mod, D, kra=None):
    """(t, FS, p_a) de uma rodada terminada dos solos do artigo, ou None"""
    pasta, arq = local(s, I, mod, D, kra)
    return le(os.path.join(pasta, arq)) if pronto(pasta) else None


def minimo(r):
    """o FS minimo (os FS <= 0 sao as horas sem fator) e o instante"""
    t, f = r[0], r[1]
    i = int(np.argmin(np.where(f > 0, f, np.inf)))
    return f[i], t[i]


def sig(I, A, B, C, D):
    return A + B / (1. + np.exp(-(I - C) / D))


def ajusta(Is, F, ksmm, p0=None, Cfixo=None):
    """a Eq. 6 por minimos quadrados, com varias sementes (a do artigo, quando ha, e uma grade de C e D em multiplos de
    k_s): fica a de maior R2. Cfixo: C fixo (os solos de k_s = 1e-4: so B exp(C/|D|) e identificavel). Volta (p, R2)
    na forma do artigo (B > 0, D < 0), ou (None, None)"""
    Is, F = np.asarray(Is, float), np.asarray(F, float)
    sementes = [list(p0)] if p0 is not None else []
    sementes += [[F.min(), F.max() - F.min(), c * ksmm, -d * ksmm] for c in (0.05, 0.1, 0.2, 0.3, 0.5, 1., 2., 3.)
                 for d in (0.05, 0.1, 0.2, 0.4, 0.8, 1.5)]
    melhor = (None, None)
    for q0 in sementes:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                if Cfixo is None:
                    p, _ = curve_fit(sig, Is, F, p0=q0, maxfev=20000)
                else:
                    q, _ = curve_fit(lambda I, A, B, D: sig(I, A, B, Cfixo, D), Is, F, p0=[q0[0], q0[1], q0[3]],
                                     maxfev=20000)
                    p = np.array([q[0], q[1], Cfixo, q[2]])
            except (RuntimeError, ValueError):
                continue
            if not np.all(np.isfinite(p)):
                continue
            res = F - sig(Is, *p)
        r2 = 1. - (res ** 2).sum() / ((F - F.mean()) ** 2).sum()
        if p[1] < 0:  # a forma espelhada (B < 0, D > 0): a mesma curva com A no patamar de cima
            p = np.array([p[0] + p[1], -p[1], p[2], -p[3]])
        if melhor[1] is None or r2 > melhor[1] + 1e-9:
            melhor = (p, r2)
    return melhor


def ini_thr(A, B, C, D):
    """I_ini e I_thr como na Fig. 6 do artigo: a tangente no ponto de maior inclinacao da curva FS x log10(I) cruzando
    o patamar de cima (o FS em I -> 0) e o de baixo (A)"""
    x = np.linspace(-3., 5., 80001)
    with np.errstate(over="ignore"):
        f = sig(10. ** x, A, B, C, D)
        topo = sig(1.e-6, A, B, C, D)
    df = np.gradient(f, x)
    k = int(np.argmin(df))
    return 10. ** (x[k] + (topo - f[k]) / df[k]), 10. ** (x[k] + (A - f[k]) / df[k])


def eixo(ax):
    ax.grid(True, color=GRADE, lw=0.7)
    ax.tick_params(labelsize=7.5, colors=TINTA2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def rot_ks(ks):
    return {1e-4: "$10^{-4}$", 1e-5: "$10^{-5}$", 1e-6: "$10^{-6}$"}[ks]


# ------------------------------------------------------------------ 0. as rodadas
feitas = sum(1 for d in os.listdir(E2) if pronto(os.path.join(E2, d)))
NUM["eDFeitas"], NUM["eDTotal"] = str(feitas), "408"
print(f"etapa 2: {feitas} de 408 rodadas terminadas")

# ------------------------------------------------------------------ 1. o piso de k_ra
print("\n== o piso de k_ra (modelo i): FS minimo de 0 a 48 h e o instante")
print(f"{'caso':>12} {'1e-3':>16} {'1e-4 (padrao)':>16} {'1e-5':>16}")
dTres, dCinco, linhas = 0., 0., []
for s, I in (("f10", 900), ("f50", 18), ("f50", 180), ("f100", 9)):
    cel, v = [], {}
    for kra in ("1e-3", None, "1e-5"):
        r = rodada(s, I, "i", 24, kra) if kra else rodada(s, I, "i", 24)
        v[kra] = minimo(r) if r is not None else None
        cel.append("%.4f (%2.0f h)" % v[kra] if v[kra] else "--")
    print(f"{s + ' ' + str(I):>12} {cel[0]:>16} {cel[1]:>16} {cel[2]:>16}")
    if all(v.values()):
        dTres = max(dTres, abs(v["1e-3"][0] - v[None][0]))
        dCinco = max(dCinco, abs(v["1e-5"][0] - v[None][0]))
        linhas.append(f"{NOME[s]} & {vg(I, '%g')} & {vg(I / KSMM[s], '%g')} & {vg(v['1e-3'][0], '%.4f')} & "
                      f"{vg(v[None][0], '%.4f')} & {vg(v['1e-5'][0], '%.4f')} & "
                      f"{vg(v['1e-3'][0] - v[None][0], '%+.4f')} & {vg(v['1e-5'][0] - v[None][0], '%+.4f')}\\\\")
NUM["eDKraTres"], NUM["eDKraCinco"] = vg(dTres, "%.4f"), vg(dCinco, "%.4f")
with open(os.path.join(TABS, "etapa2_kra.tex"), "w") as f:
    f.write("\\begin{tabular}{lrrrrrrr}\n\\toprule\n")
    f.write("solo & $I_r$ (mm/h) & $I_r/k_s$ & $10^{-3}$ & $10^{-4}$ (o usado) & $10^{-5}$ & "
            "$10^{-3} - 10^{-4}$ & $10^{-5} - 10^{-4}$\\\\\n\\midrule\n")
    f.write("\n".join(linhas) + "\n\\bottomrule\n\\end{tabular}\n")

# ------------------------------------------------------------------ 2. a duracao: FS minimo contra I
TAB = {}
for s in SOLOS:
    for mod in ("iii", "i"):
        for D in DUR:
            for I in INT[s]:
                r = rodada(s, I, mod, D)
                if r is not None:
                    TAB[(s, mod, D, I)] = minimo(r)
print("\n== FS minimo (de 0 a D + 24 h) contra a intensidade; entre parenteses o instante do minimo (h)")
for s in SOLOS:
    for mod in ("iii", "i"):
        print(f"-- {s} ({mod})")
        print(f"{'I (mm/h)':>9}" + "".join(f"{'D = ' + str(D) + ' h':>16}" for D in DUR))
        for I in INT[s]:
            linha = f"{I:>9g}"
            for D in DUR:
                v = TAB.get((s, mod, D, I))
                linha += f"{('%.3f (%3.0f)' % v) if v else '--':>16}"
            print(linha)

# a Eq. 6 por duracao (so as series completas)
AJ, R2 = {}, {}
print("\n== Eq. 6 ajustada (A, B, C, D) e I_thr/k_s por duracao")
for s in SOLOS:
    for mod in ("iii", "i"):
        for D in DUR:
            Is = [I for I in INT[s] if (s, mod, D, I) in TAB]
            if len(Is) < len(INT[s]):
                continue
            p, r2 = ajusta(Is, [TAB[(s, mod, D, I)][0] for I in Is], KSMM[s], EQ6_ARTIGO[s],
                           CFIXO if KS[s] == 1e-4 else None)
            if p is None:
                continue
            AJ[(s, mod, D)], R2[(s, mod, D)] = p, r2
            ini, thr = ini_thr(*p)
            print(f"{s:>5} ({mod:>3}) D = {D:>3} h: A = {p[0]:.3f}, B = {p[1]:8.3f}, C = {p[2]:8.2f}, D = {p[3]:7.2f}, "
                  f"R2 = {r2:.4f}; I_ini = {ini:7.2f}, I_thr = {thr:7.2f} mm/h = {thr / KSMM[s]:.3f} k_s")
NUM["eDRdoisMin"] = vg(min(R2.values()), "%.3f")
linhas = []
for s in SOLOS:
    for mod in ("iii", "i"):
        for D in DUR:
            if (s, mod, D) not in AJ:
                continue
            p = AJ[(s, mod, D)]
            ini, thr = ini_thr(*p)
            ks = KSMM[s]
            tag = PSOLO[s] + PMOD[mod] + PDUR[D]
            NUM["eDA" + tag], NUM["eDThr" + tag] = vg(p[0], "%.3f"), vg(thr / ks, "%.2f")
            linhas.append(f"{NOME[s] if (mod, D) == ('iii', DUR[0]) else ''} & {'(' + mod + ')' if D == DUR[0] else ''} & "
                          f"{D} & {vg(p[0], '%.3f')} & {vg(p[1], '%.3f')} & {vg(p[2], '%.2f')} & {vg(p[3], '%.2f')} & "
                          f"{vg(R2[(s, mod, D)], '%.4f')} & {vg(ini / ks, '%.3f')} & {vg(thr / ks, '%.3f')}\\\\")
        linhas.append("\\addlinespace")
with open(os.path.join(TABS, "etapa2_eq6.tex"), "w") as f:
    f.write("\\begin{tabular}{lcrrrrrrrr}\n\\toprule\n")
    f.write("solo & modelo & $D$ (h) & $A$ & $B$ & $C$ & $D_{eq}$ & $R^2$ & $I_{r(ini)}/k_s$ & $I_{r(thr)}/k_s$\\\\\n"
            "\\midrule\n")
    f.write("\n".join(linhas[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")
# FS minimos citados no texto
for (s, I, D, mod), nome in {("f50", 9, 72, "i"): "eDFsCinqNoveSetUm", ("f50", 9, 72, "iii"): "eDFsCinqNoveSetTres"}.items():
    if (s, mod, D, I) in TAB:
        NUM[nome] = vg(TAB[(s, mod, D, I)][0], "%.2f")

# ------------------------------------------------------------------ 2b. as chuvas curtas e a aproximacao da Secao 9
# a rodada de D horas tem a mesma historia da de 24 h ate t = D; a Secao 9 usou o FS em t = D da de 24 h no lugar do FS
# minimo da chuva de D horas. Aqui: a historia (o FS ate D nas duas), o erro da aproximacao e a Eq. 6 das duas formas
print("\n== chuvas de 6 e 12 h: a historia ate D e o FS no fim da chuva (da rodada de 24 h) contra o FS minimo")
hist, erro, AJF = 0., {}, {}
for s in SOLOS:
    for mod in ("iii", "i"):
        for D in (6, 12):
            for I in INT[s]:
                r24, rD = rodada(s, I, mod, 24), rodada(s, I, mod, D)
                if r24 is None or rD is None:
                    continue
                a24, aD = r24[0] <= D + 1e-9, rD[0] <= D + 1e-9
                if a24.sum() == aD.sum():
                    hist = max(hist, float(np.max(np.abs(r24[1][a24] - rD[1][aD]))))
                else:
                    hist = np.inf
                fim = r24[1][int(np.argmin(np.abs(r24[0] - D)))]
                erro[(s, mod, D, I)] = (fim - TAB[(s, mod, D, I)][0], TAB[(s, mod, D, I)][1], fim)
            Is = [I for I in INT[s] if (s, mod, D, I) in erro]
            if len(Is) == len(INT[s]):
                AJF[(s, mod, D)] = ajusta(Is, [erro[(s, mod, D, I)][2] for I in Is], KSMM[s], EQ6_ARTIGO[s],
                                          CFIXO if KS[s] == 1e-4 else None)[0]
print(f"maior diferenca do FS ate t = D entre a rodada de D horas e a de 24 h: {hist:.2e}")
NUM["eDHist"] = ("é o mesmo da rodada de 24~h em todas as casas do CSV" if hist == 0. else
                 f"difere do da rodada de 24~h em no máximo {vg(hist, '%.1e')}")
for mod, nome in (("iii", "Tres"), ("i", "Um")):
    k = max((k for k in erro if k[1] == mod), key=lambda k: erro[k][0])
    s, _, D, I = k
    print(f"({mod}): maior erro do FS no fim da chuva = {erro[k][0]:.3f} ({s}, {I:g} mm/h, D = {D} h; o minimo vem em "
          f"{erro[k][1]:.0f} h)")
    NUM["eDErro" + nome] = vg(erro[k][0], "%.3f")
    NUM["eDErroCaso" + nome] = (f"{NOME[s]} a {vg(I, '%g')}~mm/h e {D}~h, com o mínimo em {erro[k][1]:.0f}~h")
    outros = [erro[k][0] for k in erro if k[1] == mod and k[0] != "f100"]
    NUM["eDErroOutros" + nome] = vg(max(outros), "%.3f")
dA = [abs(p[0] - AJ[k][0]) for k, p in AJF.items() if k[:2] != ("f100", "iii")]
dT = [abs(ini_thr(*p)[1] / ini_thr(*AJ[k])[1] - 1.) for k, p in AJF.items() if k[:2] != ("f100", "iii")]
NUM["eDFimDA"], NUM["eDFimDThr"] = vg(max(dA), "%.3f"), "%.0f" % (100. * max(dT))
for (s, mod, D), p in AJF.items():
    _, thr = ini_thr(*p)
    tag = PSOLO[s] + PMOD[mod] + PDUR[D]
    NUM["eDFimA" + tag], NUM["eDFimThr" + tag] = vg(p[0], "%.2f"), vg(thr / KSMM[s], "%.2f")
    pr = AJ[(s, mod, D)]
    print(f"{s:>5} ({mod:>3}) D = {D:>2} h: A {p[0]:.3f} (fim da chuva) e {pr[0]:.3f} (minimo); I_thr/k_s "
          f"{thr / KSMM[s]:.3f} e {ini_thr(*pr)[1] / KSMM[s]:.3f}")

# o minimo no fim da janela (D + 24 h): o FS ainda descia quando a rodada parou
janela, taxa = [], 0.
for s in SOLOS:
    for mod in ("iii", "i"):
        for D in DUR:
            for I in INT[s]:
                r = rodada(s, I, mod, D)
                if r is None:
                    continue
                t, fs = r[0], r[1]
                ok = fs > 0
                i = int(np.argmin(np.where(ok, fs, np.inf)))
                if i == len(fs) - 1 and len(fs) > 1:
                    janela.append((s, mod, D, I))
                    taxa = max(taxa, fs[-2] - fs[-1])
print(f"\n{len(janela)} rodadas com o minimo na ultima hora; a maior queda nessa hora: {taxa:.4f}")
print("  " + ", ".join(f"{s} {mod} {D} h {I:g}" for s, mod, D, I in janela))
NUM["eDJanela"], NUM["eDJanelaTaxa"] = str(len(janela)), vg(taxa, "%.3f")
NUM["eDJanelaSolos"] = ", ".join(NOME[s] for s in SOLOS if any(j[0] == s for j in janela)) or "nenhum"

# ------------------------------------------------------------------ 3. a figura: FS minimo contra I por duracao
cor = dict(zip(DUR, ["#c6dbef", "#9ec5f0", "#5a9be0", "#2a6fc0", "#174f96", "#0b2f5e"]))
fig, axs = plt.subplots(2, 3, figsize=(7.8, 5.6), sharex="col", sharey=True)
for j, s in enumerate(SOLOS):
    for i, mod in enumerate(("iii", "i")):
        ax = axs[i, j]
        x = np.logspace(np.log10(min(INT[s]) / 2), np.log10(max(INT[s]) * 2), 300)
        for D in DUR:
            Is = [I for I in INT[s] if (s, mod, D, I) in TAB]
            if not Is:
                continue
            ax.semilogx(Is, [TAB[(s, mod, D, I)][0] for I in Is], "o", ms=3.0, color=cor[D], label=f"{D} h")
            if (s, mod, D) in AJ:
                ax.semilogx(x, sig(x, *AJ[(s, mod, D)]), color=cor[D], lw=1.1)
        ax.axvline(KSMM[s], color=GRADE, lw=1.2, zorder=0)
        ax.set_title(f"{NOME[s]}, modelo ({mod})", fontsize=8, loc="left")
        eixo(ax)
        if j == 0:
            ax.set_ylabel("FS mínimo", fontsize=8.5)
        if i == 1:
            ax.set_xlabel("$I_r$ (mm/h)", fontsize=8.5)
axs[0, 0].legend(fontsize=6.5, frameon=False, title="chuva", title_fontsize=7, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "etapa2_duracao.pdf"))
fig.savefig(os.path.join(FIGS, "etapa2_duracao.png"), dpi=110)
plt.close(fig)
print("\nfigura:", os.path.join(FIGS, "etapa2_duracao.pdf"))

# ------------------------------------------------------------------ 4. os parametros da Eq. 6 contra a duracao
CS = {"f10": "#e34948", "f50": "#2a78d6", "f100": "#3a9a5b"}
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.0))
for s in SOLOS:
    for mod, ls, mk in (("iii", "-", "o"), ("i", "--", "s")):
        Ds = [D for D in DUR if (s, mod, D) in AJ]
        if not Ds:
            continue
        kw = dict(color=CS[s], ls=ls, marker=mk, ms=3.5, lw=1.1, mfc="none" if mod == "i" else CS[s])
        axs[0].plot(Ds, [AJ[(s, mod, D)][0] for D in Ds], label=f"{NOME[s]} ({mod})", **kw)
        axs[1].loglog(Ds, [ini_thr(*AJ[(s, mod, D)])[1] / KSMM[s] for D in Ds], **kw)
axs[0].axhline(0.826, color=TINTA2, lw=0.8, ls=":")
axs[0].text(6.3, 0.775, "patamar saturado (0,826)", fontsize=6.5, color=TINTA2)
axs[0].set_ylabel("A: o patamar de baixo da Eq. 6", fontsize=8)
axs[1].set_ylabel("$I_{r(thr)}/k_s$", fontsize=8)
for ax in axs:
    ax.set_xlabel("duração da chuva (h)", fontsize=8)
    ax.set_xscale("log")
    ax.set_xticks(DUR)
    ax.set_xticklabels([str(D) for D in DUR])
    ax.minorticks_off()
    eixo(ax)
axs[1].set_yticks([0.2, 0.3, 0.5, 1, 2, 3, 5])
axs[1].set_yticklabels(["0,2", "0,3", "0,5", "1", "2", "3", "5"])
axs[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
axs[0].legend(fontsize=6.3, frameon=False, ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "etapa2_eq6.pdf"))
fig.savefig(os.path.join(FIGS, "etapa2_eq6.png"), dpi=110)
plt.close(fig)
print("figura:", os.path.join(FIGS, "etapa2_eq6.pdf"))

# ------------------------------------------------------------------ 5. o FS no tempo para cada duracao (menos 24 h)
# como a figura fs_tempo_i do relatorio: as 7 intensidades da Fig. 5 do artigo; a esquerda o FS, (i) cheia e (iii)
# tracejada; a direita a maior p_a do dominio no (i); a linha vertical e o fim da chuva
F5I = {"f10": [9, 18, 36, 90, 180, 360, 900], "f50": [3.6, 9, 18, 36, 54, 90, 180],
       "f100": [0.9, 1.8, 3.6, 5.4, 9, 18, 36]}


def serie(s, I, mod, D):
    """t, FS, a maior p_a e se terminou, de uma rodada (terminada ou nao), ou None"""
    pasta, arq = local(s, I, mod, D)
    f = os.path.join(pasta, arq)
    return (*le(f), pronto(pasta)) if os.path.exists(f) else None


def rot(s, I):
    return f"{I:g} mm/h ({I / KSMM[s]:g} $k_s$)".replace(".", ",")


for D in (6, 12, 48, 72, 144):
    # a escala da p_a: a maior das rodadas desta duracao, arredondada para cima de 10 em 10 kPa
    pamax = max((d[2].max() for s in SOLOS for I in F5I[s] for d in [serie(s, I, "i", D)] if d is not None),
                default=60.)
    pamax = 10. * np.ceil(pamax / 10. + 1e-9)
    fig, axs = plt.subplots(3, 2, figsize=(7.6, 10.), sharex=True, gridspec_kw=dict(width_ratios=[1.45, 1.]))
    faltam = []
    for k, s in enumerate(SOLOS):
        a1, a2 = axs[k]
        cores = plt.cm.viridis(np.linspace(0.0, 0.88, len(F5I[s])))
        for I, c in zip(F5I[s], cores):
            d3, di = serie(s, I, "iii", D), serie(s, I, "i", D)
            for d, mod in ((d3, "iii"), (di, "i")):
                if d is None or not d[3]:
                    faltam.append(f"{s} {I:g} ({mod})")
            if d3 is not None:
                ok = d3[1] > 0
                a1.plot(d3[0][ok], d3[1][ok], color=c, lw=0.9, ls=(0, (2.5, 1.5)), zorder=3)
            if di is not None:
                ok = di[1] > 0
                a1.plot(di[0][ok], di[1][ok], color=c, lw=1.6, zorder=4)
                a2.plot(di[0], di[2], color=c, lw=1.6)
            a1.plot([], [], color=c, lw=1.6, label=rot(s, I))
        passo = 6 if D < 24 else (12 if D < 144 else 24)
        for ax in (a1, a2):
            ax.axvline(D, color=TINTA2, lw=0.8, ls=(0, (4, 3)))
            ax.set_xlim(0, D + 24.5), ax.set_xticks(range(0, D + 25, passo))
            eixo(ax)
        a1.axhline(1., color=TINTA2, lw=0.6)
        a1.set_ylim(0.25, 2.25), a2.set_ylim(0., pamax)  # a faixa de 0,25 a 0,8 fica livre para a legenda
        a1.set_ylabel("FS", fontsize=9, color=TINTA)
        a2.set_ylabel("maior $p_a$ no domínio (kPa)", fontsize=9, color=TINTA)
        a1.set_title(f"{NOME[s]}, $k_s$ = {KSMM[s]:g} mm/h: o FS".replace(".", ","), fontsize=9, loc="left",
                     color=TINTA)
        a2.set_title("a pressão do ar, modelo (i)", fontsize=9, loc="left", color=TINTA)
        a1.legend(fontsize=6.5, frameon=False, loc="lower left", ncol=2)
    axs[-1][0].set_xlabel(f"t (h)  (chuva até {D} h)", fontsize=9, color=TINTA)
    axs[-1][1].set_xlabel("t (h)", fontsize=9, color=TINTA)
    nota = "linhas cheias: modelo (i), ar ativo; tracejadas: modelo (iii); FS de hora em hora"
    if faltam:
        nota += f"; ainda rodando: {len(faltam)} curvas"
    fig.text(0.99, 0.005, nota, fontsize=7, color=TINTA2, ha="right")
    fig.tight_layout(rect=(0, 0.01, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIGS, f"etapa2_fs_tempo_D{D}.{ext}"), dpi=100)
    plt.close(fig)
    print(f"figura: etapa2_fs_tempo_D{D}.pdf" + (f" (incompletas: {', '.join(faltam)})" if faltam else ""))

# a pressao do ar citada no texto: o pico e o valor no fim da chuva, na chuva mais forte da Fig. 5 de cada solo
for s, I in (("f10", 900), ("f50", 180), ("f100", 36)):
    for D in (6, 12, 72, 144):
        d = serie(s, I, "i", D)
        if d is None:
            continue
        t, fs, pa, ok = d
        tag = PSOLO[s] + PDUR[D]
        NUM["eDPaPico" + tag] = "%.0f" % pa.max()
        NUM["eDPaFim" + tag] = "%.0f" % pa[int(np.argmin(abs(t - D)))]

# ------------------------------------------------------------------ 6. os 9 solos da grade a x k_s (chuva de 24 h)
# os 6 solos novos tem 10 intensidades de 0,025 a 10 k_s; os 3 da diagonal sao os do artigo (as rodadas de 24 h)
GS, AJS, R2S = {}, {}, {}  # (a, ks, mod) -> (I mm/h, FS min, t do min, maior p_a); a Eq. 6; o R2
for a in AGRADE:
    for ks in KSGRADE:
        ksmm = ks * 3.6e6
        for mod in ("iii", "i"):
            pts = []
            if (a, ks) in DIAG:
                s = DIAG[(a, ks)]
                for I in INT[s]:
                    r = rodada(s, I, mod, 24)
                    if r is not None:
                        pts.append((I, *minimo(r), r[2].max()))
            else:
                for q in REL:
                    I = float("%g" % (q * ksmm))
                    pasta, arq = local_s(a, ks, I, mod)
                    if pronto(pasta):
                        r = le(os.path.join(pasta, arq))
                        pts.append((I, *minimo(r), r[2].max()))
            if not pts:
                continue
            GS[(a, ks, mod)] = np.array(pts)
            if (a, ks) in DIAG and (DIAG[(a, ks)], mod, 24) in AJ:
                s = DIAG[(a, ks)]
                AJS[(a, ks, mod)], R2S[(a, ks, mod)] = AJ[(s, mod, 24)], R2[(s, mod, 24)]
            elif len(pts) == len(REL):
                p, r2 = ajusta(GS[(a, ks, mod)][:, 0], GS[(a, ks, mod)][:, 1], ksmm, None, CFIXO if ks == 1e-4 else None)
                if p is not None:
                    AJS[(a, ks, mod)], R2S[(a, ks, mod)] = p, r2
NUM["eSRdoisMin"] = vg(min(R2S.values()), "%.3f")
print("\n== os 9 solos (24 h): FS minimo contra I/k_s; a Eq. 6 (A, I_thr/k_s)")
for a in AGRADE:
    for ks in KSGRADE:
        for mod in ("iii", "i"):
            g = GS.get((a, ks, mod))
            if g is None:
                continue
            ksmm = ks * 3.6e6
            txt = " ".join(f"{I / ksmm:g}:{F:.3f}" for I, F, _, _ in g)
            aj = ""
            if (a, ks, mod) in AJS:
                p = AJS[(a, ks, mod)]
                aj = f" | A = {p[0]:.3f}, I_thr/k_s = {ini_thr(*p)[1] / ksmm:.3f}, R2 = {R2S[(a, ks, mod)]:.4f}"
            print(f"a = {a:3d}, k_s = {ks:g} ({mod:>3}) pa_max {g[:, 3].max():5.1f}: {txt}{aj}")

# a maior queda e a maior subida do (i) em relacao ao (iii), nas mesmas intensidades; a tabela dos 9 solos
linhas, QUEDA = [], {}
for a in AGRADE:
    for ks in KSGRADE:
        g3, g1 = GS.get((a, ks, "iii")), GS.get((a, ks, "i"))
        if g3 is None or g1 is None:
            continue
        ksmm = ks * 3.6e6
        comum = sorted(set(g3[:, 0]) & set(g1[:, 0]))
        dif = [(g1[g1[:, 0] == I, 1][0] - g3[g3[:, 0] == I, 1][0], I) for I in comum]
        q, qI = min(dif)
        QUEDA[(a, ks)] = (q, qI / ksmm, max(dif)[0], g1[:, 3].max())
        tag = PA[a] + PK[ks]
        cel = []
        for mod in ("iii", "i"):
            p = AJS.get((a, ks, mod))
            cel.append((vg(p[0], "%.3f"), vg(ini_thr(*p)[1] / ksmm, "%.2f")) if p is not None else ("--", "--"))
            if p is not None:
                NUM["eSA" + tag + PMOD[mod]] = vg(p[0], "%.3f")
                NUM["eSThr" + tag + PMOD[mod]] = vg(ini_thr(*p)[1] / ksmm, "%.2f")
        NUM["eSQueda" + tag], NUM["eSQuedaI" + tag] = vg(q, "%.2f"), vg(qI / ksmm, "%g")
        NUM["eSPa" + tag] = "%.0f" % g1[:, 3].max()
        nome = f" ({NOME[DIAG[(a, ks)]]})" if (a, ks) in DIAG else ""
        linhas.append(f"{a}{nome} & {rot_ks(ks)} & {vg(dteta(a), '%.3f')} & {vg(Ls(a, ks, 24), '%.2f')} & "
                      f"{cel[0][0]} & {cel[1][0]} & {cel[0][1]} & {cel[1][1]} & {vg(q, '%.2f')} ({vg(qI / ksmm, '%g')}) & "
                      f"{vg(max(dif)[0], '%+.2f') if abs(max(dif)[0]) >= 0.005 else '0{,}00'} & {g1[:, 3].max():.0f}\\\\")
    linhas.append("\\addlinespace")
with open(os.path.join(TABS, "etapa2_solos.tex"), "w") as f:
    f.write("\\begin{tabular}{lcrr|rr|rr|rr|r}\n\\toprule\n")
    f.write(" & & & & \\multicolumn{2}{c|}{$A$} & \\multicolumn{2}{c|}{$I_{r(thr)}/k_s$} & "
            "\\multicolumn{2}{c|}{(i) $-$ (iii)} & maior $p_a$\\\\\n")
    f.write("$a$ (kPa) & $k_s$ (m/s) & $\\Delta\\theta_0$ & $L_s$ (m) & (iii) & (i) & (iii) & (i) & "
            "queda ($I_r/k_s$) & subida & (i), kPa\\\\\n\\midrule\n")
    f.write("\n".join(linhas[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")
for a in AGRADE:
    NUM["eSDteta" + PA[a]] = vg(dteta(a), "%.3f")
    NUM["eSKw" + PA[a]] = "%.0f" % (100. / np.log(np.e + S0 / a) ** 4)  # k_w(75 kPa)/k_s, em %
NUM["eSQuedaMax"] = vg(min(v[0] for v in QUEDA.values()), "%.2f")

# a figura: os 9 solos, FS minimo contra I/k_s nos dois modelos
fig, axs = plt.subplots(3, 3, figsize=(7.8, 7.4), sharex=True, sharey=True)
x = np.logspace(-3, 1.3, 300)
for i, a in enumerate(AGRADE):
    for j, ks in enumerate(KSGRADE):
        ax = axs[i, j]
        ksmm = ks * 3.6e6
        for mod, ls, lw, mfc in (("iii", (0, (3, 1.5)), 1.0, "none"), ("i", "-", 1.5, None)):
            g = GS.get((a, ks, mod))
            if g is None:
                continue
            c = CORKS[ks]
            ax.semilogx(g[:, 0] / ksmm, g[:, 1], MARCA[a], ms=3.6, color=c, mfc=mfc or c, mec=c)
            if (a, ks, mod) in AJS:
                ax.semilogx(x, sig(x * ksmm, *AJS[(a, ks, mod)]), color=c, lw=lw, ls=ls)
        ax.axvline(1., color=GRADE, lw=1.2, zorder=0)
        ax.axhline(0.826, color=TINTA2, lw=0.6, ls=":")
        tit = f"$a$ = {a} kPa, $k_s$ = {rot_ks(ks)} m/s"
        ax.set_title(tit, fontsize=7.5, loc="left", color=TINTA)
        diag = f"{NOME[DIAG[(a, ks)]]}, " if (a, ks) in DIAG else ""
        ax.text(0.97, 0.95, f"{diag}$L_s$ = {Ls(a, ks, 24):.2f} m".replace(".", ","), transform=ax.transAxes,
                ha="right", va="top", fontsize=7, color=TINTA2)
        ax.set_xlim(1.5e-3, 15), ax.set_ylim(0.7, 2.2)
        eixo(ax)
        if j == 0:
            ax.set_ylabel("FS mínimo (0 a 48 h)", fontsize=8, color=TINTA)
        if i == 2:
            ax.set_xlabel("$I_r/k_s$", fontsize=8.5, color=TINTA)
axs[0, 0].legend(handles=[Line2D([], [], color=TINTA2, lw=1.5, marker="o", ms=4, label="(i), ar ativo"),
                          Line2D([], [], color=TINTA2, lw=1.0, ls=(0, (3, 1.5)), marker="o", mfc="none", ms=4,
                                 label="(iii)")], fontsize=7, frameon=False, loc="lower left")
fig.text(0.99, 0.005, "pontos: as rodadas (chuva de 24 h); linhas: a Eq. 6 ajustada; pontilhada: o patamar saturado "
         "(0,826); a diagonal são os solos do artigo", fontsize=6.8, color=TINTA2, ha="right")
fig.tight_layout(rect=(0, 0.015, 1, 1))
fig.savefig(os.path.join(FIGS, "etapa2_solos.pdf"))
fig.savefig(os.path.join(FIGS, "etapa2_solos.png"), dpi=100)
plt.close(fig)
print("figura:", os.path.join(FIGS, "etapa2_solos.pdf"))

# ------------------------------------------------------------------ 7. os parametros da Eq. 6 contra L_s = k_s D/dteta_0
# todos os ajustes: os 3 solos do artigo nas 6 duracoes e os 6 solos novos em 24 h
PTS = []  # (a, ks, D, mod, L_s, A, I_thr/k_s)
for (s, mod, D), p in AJ.items():
    a, ks = ASOLO[s], KS[s]
    PTS.append((a, ks, D, mod, Ls(a, ks, D), p[0], ini_thr(*p)[1] / KSMM[s]))
for (a, ks, mod), p in AJS.items():
    if (a, ks) not in DIAG:
        PTS.append((a, ks, 24, mod, Ls(a, ks, 24), p[0], ini_thr(*p)[1] / (ks * 3.6e6)))
print("\n== os parametros da Eq. 6 contra L_s = k_s D / dteta_0 (m)")
for q in sorted(PTS, key=lambda q: (q[3], q[4])):
    print(f"({q[3]:>3}) a = {q[0]:3d}, k_s = {q[1]:g}, D = {q[2]:3d} h: L_s = {q[4]:7.2f} m, A = {q[5]:.3f}, "
          f"I_thr/k_s = {q[6]:.3f}")


def pega(mod, cond=lambda q: True):
    return [q for q in PTS if q[3] == mod and cond(q)]


# a lei de potencia de I_thr/k_s em L_s (a = 50 e 100 kPa, L_s ate 20 m), nos dois modelos
LEI = {}
for mod in ("iii", "i"):
    qs = pega(mod, lambda q: q[0] >= 50 and q[4] <= 20.)
    m, c = np.polyfit(np.log(np.array([q[4] for q in qs])), np.log(np.array([q[6] for q in qs])), 1)
    LEI[mod] = (np.exp(c), m)
    NUM["eLc" + PMOD[mod]], NUM["eLm" + PMOD[mod]] = vg(np.exp(c), "%.2f"), vg(-m, "%.2f")
    res = [np.log(q[6]) - (c + m * np.log(q[4])) for q in qs]
    NUM["eLerro" + PMOD[mod]] = "%.0f" % (100. * (np.exp(np.max(np.abs(res))) - 1.))
    print(f"({mod}) I_thr/k_s = {np.exp(c):.3f} L_s^{m:.3f} (a >= 50, L_s <= 20 m, {len(qs)} pontos); maior desvio "
          f"{100. * (np.exp(np.max(np.abs(res))) - 1.):.0f} %")
# A do (iii): o menor L_s em que o talude satura e o maior em que nao satura (a >= 50)
sat = [q[4] for q in pega("iii", lambda q: q[0] >= 50 and q[5] < 0.85)]
nsat = [q[4] for q in pega("iii", lambda q: q[0] >= 50 and q[5] >= 0.85)]
NUM["eLSat"], NUM["eLNaoSat"] = vg(min(sat), "%.1f"), vg(max(nsat), "%.1f")
# a diferenca A(i) - A(iii) em cada (solo, duracao)
DA = {}
for q in pega("iii"):
    par = [r for r in pega("i") if r[:3] == q[:3]]
    if par:
        DA[q[:3]] = (q[4], par[0][5] - q[5])
neg = [v for k, v in DA.items() if k[0] >= 50 and v[1] < 0]
pos = [v for k, v in DA.items() if k[0] >= 50 and v[1] > 0]
NUM["eLNegMax"], NUM["eLPosMin"] = vg(max(v[0] for v in neg), "%.1f"), vg(min(v[0] for v in pos), "%.1f")
NUM["eLDANeg"] = vg(min(v[1] for v in neg), "%.2f")
NUM["eLDAPos"] = vg(max(v[1] for v in pos), "%.2f")
print(f"A(i) - A(iii) (a >= 50): negativo ate L_s = {max(v[0] for v in neg):.2f} m (ate {min(v[1] for v in neg):.3f}), "
      f"positivo de L_s = {min(v[0] for v in pos):.2f} m (ate {max(v[1] for v in pos):+.3f})")
for k, v in sorted(DA.items(), key=lambda kv: kv[1][0]):
    print(f"   a = {k[0]:3d}, k_s = {k[1]:g}, D = {k[2]:3d}: L_s = {v[0]:7.2f}, A(i) - A(iii) = {v[1]:+.3f}")
# os pontos do a = 10 kPa em L_s pequeno: o A do (iii) contra o dos outros solos interpolado no mesmo L_s
ref = sorted((q[4], q[5]) for q in pega("iii", lambda q: q[0] >= 50))
desv = []
for q in pega("iii", lambda q: q[0] == 10 and q[4] < 10.):
    Aref = np.interp(np.log(q[4]), np.log([r[0] for r in ref]), [r[1] for r in ref])
    desv.append(q[5] - Aref)
    print(f"   a = 10, k_s = {q[1]:g}, D = {q[2]}: L_s = {q[4]:.2f}, A = {q[5]:.3f} contra {Aref:.3f} dos outros")
NUM["eLDezDesv"] = vg(max(desv), "%.2f")

fig, axs = plt.subplots(1, 3, figsize=(7.9, 3.4))
for mod, mfc in (("iii", None), ("i", "none")):
    for q in pega(mod):
        a, ks, D, _, L, A, thr = q
        c = CORKS[ks]
        kw = dict(marker=MARCA[a], ms=4.2, color=c, mfc=mfc or c, mec=c, ls="none")
        axs[0].plot(L, A, **kw)
        axs[1].plot(L, thr, **kw)
    # as series de duracao dos 3 solos do artigo, ligadas
    for s in SOLOS:
        qs = sorted(pega(mod, lambda q, s=s: (q[0], q[1]) == (ASOLO[s], KS[s])), key=lambda q: q[4])
        kw = dict(color=CORKS[KS[s]], lw=0.7, ls="-" if mod == "iii" else (0, (3, 1.5)), alpha=0.7)
        axs[0].plot([q[4] for q in qs], [q[5] for q in qs], **kw)
        axs[1].plot([q[4] for q in qs], [q[6] for q in qs], **kw)
    c, m = LEI[mod]
    xl = np.logspace(np.log10(0.2), np.log10(20.), 50)
    axs[1].plot(xl, c * xl ** m, color=TINTA2, lw=0.9, ls=":" if mod == "iii" else (0, (1, 3)))
for k, (L, d) in DA.items():
    a, ks, D = k
    axs[2].plot(L, d, marker=MARCA[a], ms=4.2, color=CORKS[ks], ls="none")
axs[0].axhline(0.826, color=TINTA2, lw=0.6, ls=":")
axs[2].axhline(0., color=TINTA2, lw=0.6)
axs[0].set_ylabel("$A$ (o patamar de baixo)", fontsize=8)
axs[1].set_ylabel("$I_{r(thr)}/k_s$", fontsize=8)
axs[2].set_ylabel("$A$ (i) $-$ $A$ (iii)", fontsize=8)
for ax in axs:
    ax.set_xscale("log")
    ax.set_xlabel("$L_s = k_s D/\\Delta\\theta_0$ (m)", fontsize=8)
    eixo(ax)
axs[1].set_yscale("log")
axs[1].set_yticks([0.3, 0.5, 1, 2, 3, 5])
axs[1].set_yticklabels(["0,3", "0,5", "1", "2", "3", "5"])
axs[1].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
mao = [Line2D([], [], marker=MARCA[a], color=TINTA2, ls="none", ms=4.2, label=f"$a$ = {a} kPa") for a in AGRADE]
mao += [Line2D([], [], marker="s", color=CORKS[ks], ls="none", ms=4.2, label=f"$k_s$ = {rot_ks(ks)}") for ks in KSGRADE]
mao += [Line2D([], [], marker="o", color=TINTA2, ls="none", ms=4.2, label="(iii)"),
        Line2D([], [], marker="o", color=TINTA2, mfc="none", ls="none", ms=4.2, label="(i)")]
fig.legend(handles=mao, fontsize=6.8, frameon=False, ncol=8, loc="lower center", handletextpad=0.2, columnspacing=1.0)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(os.path.join(FIGS, "etapa2_colapso.pdf"))
fig.savefig(os.path.join(FIGS, "etapa2_colapso.png"), dpi=110)
plt.close(fig)
print("figura:", os.path.join(FIGS, "etapa2_colapso.pdf"))

NUM["eLRazao"] = vg(LEI["i"][0] / LEI["iii"][0], "%.2f")


# ------------------------------------------------------------------ 7b. os dados das equacoes corrigidas (eq_corrigidas.py)
# tab/etapa2_fsmin.csv: o FS minimo de cada rodada (os 3 solos do artigo nas 6 duracoes e os 6 solos novos com 24 h);
# tab/etapa2_t1.csv: o primeiro instante com FS <= 1 durante a chuva (a de 144 h nos solos do artigo, a de 24 h nos novos;
# vazio se nao chega a 1); tab/etapa2_forte.csv: o FS de hora em hora, durante a chuva, na chuva mais forte de cada solo
def t1_de(t, f, D):
    """o primeiro instante com FS <= 1 ate o fim da chuva (interpolado entre as horas), ou None"""
    ok = (f > 0) & (t <= D + 1e-9)
    t, f = t[ok], f[ok]
    k = np.nonzero(f <= 1.)[0]
    if len(k) == 0:
        return None
    k = int(k[0])
    return float(t[0]) if k == 0 else float(t[k - 1] + (f[k - 1] - 1.) / (f[k - 1] - f[k]) * (t[k] - t[k - 1]))


LFS, LT1, LFORTE, POS = [], [], [], []


def guarda(mod, a, ks, D, I, r, serie_t1, forte):
    """as linhas dos tres csv para uma rodada"""
    ksmm = ks * 3.6e6
    fmin, tmin = minimo(r)
    LFS.append(f"{mod},{a},{ks:g},{D},{I:g},{I / ksmm:.6g},{Ls(a, ks, D):.6g},{fmin:.6g},{tmin:g}")
    if fmin <= 1. and t1_de(r[0], r[1], D) is None:
        POS.append(f"{mod} a = {a} k_s = {ks:g} D = {D} I = {I:g}")
    if serie_t1:
        v = t1_de(r[0], r[1], D)
        LT1.append(f"{mod},{a},{ks:g},{I:g},{I / ksmm:.6g},{D},{'' if v is None else '%.4f' % v}")
    if forte:
        for t, fs in zip(r[0], r[1]):
            if t <= D + 1e-9 and fs > 0:
                LFORTE.append(f"{mod},{a},{ks:g},{I:g},{t:g},{Ls(a, ks, t):.6g},{fs:.6g}")


for s in SOLOS:
    for mod in ("iii", "i"):
        for D in DUR:
            for I in INT[s]:
                r = rodada(s, I, mod, D)
                if r is not None:
                    guarda(mod, ASOLO[s], KS[s], D, I, r, D == 144, D == 144 and I == max(INT[s]))
for a in AGRADE:
    for ks in KSGRADE:
        if (a, ks) in DIAG:
            continue
        for mod in ("iii", "i"):
            for q in REL:
                I = float("%g" % (q * ks * 3.6e6))
                pasta, arq = local_s(a, ks, I, mod)
                if pronto(pasta):
                    guarda(mod, a, ks, 24, I, le(os.path.join(pasta, arq)), True, q == REL[-1])
for nome, cab, ls in (("etapa2_fsmin.csv", "modelo,a,ks,D,I,x,Ls,fsmin,tmin", LFS),
                      ("etapa2_t1.csv", "modelo,a,ks,I,x,D,t1", LT1),
                      ("etapa2_forte.csv", "modelo,a,ks,I,t,Ls,FS", LFORTE)):
    with open(os.path.join(TABS, nome), "w") as f:
        f.write(cab + "\n" + "\n".join(ls) + "\n")
print(f"\n== dados das equacoes: {len(LFS)} FS minimos, {len(LT1)} series para t1, {len(LFORTE)} pontos das chuvas fortes; "
      f"{len(POS)} rodadas chegam a FS <= 1 so depois da chuva" + (": " + "; ".join(POS) if POS else ""))
NUM["eDPosChuva"] = str(len(POS))

# ------------------------------------------------------------------ 8. o custo (do eventos.log da campanha)
import re
from datetime import datetime

ini, fim, tempo = [], [], {}
with open(os.path.join(E2, "eventos.log")) as f:
    for l in f:
        quando = datetime.strptime(l[:19], "%Y-%m-%d %H:%M:%S")
        if " inicio em " in l:
            ini.append(quando)
        elif " fim em " in l:
            fim.append(quando)
        m = re.search(r"\] (\S+) codigo 0 \((\d+) s\)", l)
        if m:
            tempo[m.group(1)] = int(m.group(2)) / 60.
if ini and fim and tempo:
    horas = (max(fim) - min(ini)).total_seconds() / 3600.
    NUM["eCHoras"], NUM["eCNos"] = vg(horas, "%.1f"), str(len(ini))
    print(f"\n== o custo: {len(tempo)} rodadas em {horas:.1f} h, {len(ini)} nos (7 processos de 3 threads por no)")
    fam = {}
    for nome, mnt in tempo.items():
        k = nome.split("_")[0] + "_" + nome.split("_")[1] if nome[0] in "DS" else "P"
        fam.setdefault(k, []).append(mnt)
    for k in sorted(fam, key=lambda k: -np.mean(fam[k])):
        print(f"   {k:>8}: {len(fam[k]):3d} rodadas, {min(fam[k]):5.0f} a {max(fam[k]):5.0f} min (media {np.mean(fam[k]):5.0f})")
    for k, nome in (("D144_iii", "CentoTres"), ("D144_i", "CentoUm"), ("S_iii", "STres"), ("S_i", "SUm"),
                    ("D6_iii", "SeisTres"), ("D6_i", "SeisUm")):
        if k in fam:
            NUM["eCMedia" + nome] = "%.0f" % np.mean(fam[k])

with open(os.path.join(AQUI, "numeros_etapa2.tex"), "w") as f:
    for k, v in NUM.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("macros:", len(NUM), "em numeros_etapa2.tex")
