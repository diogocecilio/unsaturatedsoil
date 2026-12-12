#!/usr/bin/env python3
"""As equacoes corrigidas (Secao 10.7): o FS minimo e o instante t_1 em que o FS chega a 1, para os modelos (iii) e (i).

Variaveis: x = I_r/k_s e L_s = k_s D/dteta_0 (m), com dteta_0 = theta_s [1 - Theta(75 kPa)].
  FS minimo:  FS_min = A(L_s) + [F_0 - A(L_s)] exp{-[x/x_s(L_s)]^q(L_s)}
              A(L_s) = A_s + (F_0 - A_s) phi(L_s), phi = 1/(1 + (L_s/L_1)^r), vezes [1 - (L_s/L_sat)^k]_+ no (iii)
              x_s(L_s) = x_inf + b L_s^-m exp(-L_s/L_x);  q(L_s) = q_0 + q_1 ln(L_s/1 m)
  t_1:        k_s t_1/dteta_0 = G(x) = G_inf + beta (x - x_c)^-rho, para x > x_c (x_c: o FS do regime permanente = 1)
F_0 (o FS inicial) e A_s (o FS do talude saturado) vem das rodadas. O ajuste usa os solos com a >= 50 kPa; o a = 10 kPa
fica de fora (so e avaliado). Le tab/etapa2_fsmin.csv, tab/etapa2_t1.csv e tab/etapa2_forte.csv (do etapa2.py) e grava
figs/eqc_*.pdf, tab/eqc_*.tex e numeros_eqc.tex. Uso: python3 eq_corrigidas.py
"""
import os
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.optimize import brentq, curve_fit, least_squares

AQUI = os.path.dirname(os.path.abspath(__file__))
FIGS, TABS = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
if not os.path.exists(os.path.join(TABS, "etapa2_fsmin.csv")):
    print("eq_corrigidas.py: sem tab/etapa2_fsmin.csv (rode o etapa2.py): nada a fazer")
    raise SystemExit(0)
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
CORKS = {1e-4: "#e34948", 1e-5: "#2a78d6", 1e-6: "#3a9a5b"}
MARCA = {10: "o", 50: "s", 100: "^"}
MODS = ("iii", "i")
PMOD = {"iii": "Tres", "i": "Um"}
TETAS, S0 = 0.45, 75.
LMIN, LMAX = 0.24, 202.  # a faixa de L_s das rodadas (m): fora dela x_s e q ficam no valor da ponta
NUM = {}


def vg(x, fmt):
    t = (fmt % x).replace(".", "{,}")
    return "$-$" + t[1:] if t.startswith("-") else t


def dteta(a):
    return TETAS * (1. - 1. / np.log(np.e + S0 / a))


def le_csv(nome):
    d = np.genfromtxt(os.path.join(TABS, nome), delimiter=",", names=True, dtype=None, encoding=None)
    return {k: np.atleast_1d(d[k]) for k in d.dtype.names}


FS, T1, FO = le_csv("etapa2_fsmin.csv"), le_csv("etapa2_t1.csv"), le_csv("etapa2_forte.csv")
for d in (FS, T1, FO):
    d["modelo"] = d["modelo"].astype(str)
    d["a"] = d["a"].astype(float)
# F_0: o FS inicial (o mesmo em todas as rodadas: a sucao inicial e chi = 1 nao dependem do solo); A_s: o FS do talude
# saturado, o patamar das chuvas fortes e longas do (iii)
F0 = float(np.median(FO["FS"][FO["t"] == 0.]))
sat = (FS["modelo"] == "iii") & (FS["x"] >= 2.5) & (FS["Ls"] >= 10.) & (FS["a"] >= 50)
AS = float(np.median(FS["fsmin"][sat]))
NUM["eqFzero"], NUM["eqAs"] = vg(F0, "%.3f"), vg(AS, "%.3f")
print(f"F_0 = {F0:.4f}, A_s = {AS:.4f} ({sat.sum()} rodadas saturadas)")

# ------------------------------------------------------------------ 1. a equacao do FS minimo
NOMES = {"iii": ["L1", "r", "Lsat", "k", "xinf", "b", "m", "Lx", "q0", "q1"],
         "i": ["L1", "r", "xinf", "b", "m", "Lx", "q0", "q1"]}
P0 = {"iii": [0.99, 0.96, 5.9, 2.6, 0.148, 1.59, 0.39, 13., 1.54, -0.10],
      "i": [0.54, 1.04, 0.146, 1.0, 0.65, 20., 1.62, -0.11]}
LIM = {"L1": (0.05, 20.), "r": (0.3, 5.), "Lsat": (2., 20.), "k": (1., 60.), "xinf": (0., 1.), "b": (0.01, 20.),
       "m": (0.05, 3.), "Lx": (1., 500.), "q0": (0.3, 5.), "q1": (-2., 2.)}


def cdic(p, mod):
    return dict(zip(NOMES[mod], p))


def A_eq(L, c, mod):
    phi = 1. / (1. + (np.asarray(L, float) / c["L1"]) ** c["r"])
    if mod == "iii":
        phi = phi * np.clip(1. - (np.asarray(L, float) / c["Lsat"]) ** c["k"], 0., None)
    return AS + (F0 - AS) * phi


def xs_eq(L, c):
    Lc = np.clip(L, LMIN, LMAX)
    return c["xinf"] + c["b"] * Lc ** (-c["m"]) * np.exp(-Lc / c["Lx"])


def q_eq(L, c):
    return c["q0"] + c["q1"] * np.log(np.clip(L, LMIN, LMAX))


def fsmin_eq(x, L, c, mod):
    A = A_eq(L, c, mod)
    return A + (F0 - A) * np.exp(-(np.asarray(x, float) / xs_eq(L, c)) ** q_eq(L, c))


def ajusta_fs(mod, sel):
    """minimos quadrados no FS minimo das rodadas sel, com varios pontos de partida (sementes fixas)"""
    x, L, F = FS["x"][sel], FS["Ls"][sel], FS["fsmin"][sel]
    lb = [LIM[n][0] for n in NOMES[mod]]
    ub = [LIM[n][1] for n in NOMES[mod]]
    melhor = None
    for k in range(12):
        p0 = np.array(P0[mod]) * (1. + (0.2 * np.random.default_rng(k).standard_normal(len(lb)) if k else 0.))
        p0 = np.clip(p0, np.array(lb) + 1e-9, np.array(ub) - 1e-9)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = least_squares(lambda p: fsmin_eq(x, L, cdic(p, mod), mod) - F, p0, bounds=(lb, ub))
        if melhor is None or r.cost < melhor.cost:
            melhor = r
    return cdic(melhor.x, mod)


C, ERRO = {}, {}
for mod in MODS:
    m_ = FS["modelo"] == mod
    cal = m_ & (FS["a"] >= 50)
    C[mod] = ajusta_fs(mod, cal)
    e = fsmin_eq(FS["x"], FS["Ls"], C[mod], mod) - FS["fsmin"]
    fora = m_ & (FS["a"] < 50)
    # validacao cruzada: tira um solo (a, k_s) de cada vez, ajusta com os outros e preve o que saiu
    ecv = []
    for a, ks in sorted({(a, k) for a, k in zip(FS["a"][cal], FS["ks"][cal])}):
        sai = cal & (FS["a"] == a) & (FS["ks"] == ks)
        c = ajusta_fs(mod, cal & ~sai)
        ecv += list(fsmin_eq(FS["x"][sai], FS["Ls"][sai], c, mod) - FS["fsmin"][sai])
    ecv = np.array(ecv)
    ERRO[mod] = dict(n=int(cal.sum()), rms=np.sqrt(np.mean(e[cal] ** 2)), mx=np.abs(e[cal]).max(),
                     cvrms=np.sqrt(np.mean(ecv ** 2)), cvmx=np.abs(ecv).max(), nf=int(fora.sum()),
                     frms=np.sqrt(np.mean(e[fora] ** 2)), fmx=np.abs(e[fora]).max())
    print(f"FS minimo ({mod}): " + ", ".join(f"{k} = {v:.4g}" for k, v in C[mod].items()))
    print(f"   a >= 50: {cal.sum()} rodadas, erro rms {ERRO[mod]['rms']:.4f}, max {ERRO[mod]['mx']:.4f}; validacao cruzada "
          f"(um solo fora) rms {ERRO[mod]['cvrms']:.4f}, max {ERRO[mod]['cvmx']:.4f}; a = 10: rms {ERRO[mod]['frms']:.4f}, "
          f"max {ERRO[mod]['fmx']:.4f}")
    k = np.argsort(-np.abs(np.where(cal, e, 0.)))[:4]
    for j in k:
        print(f"      maior erro: a = {FS['a'][j]:.0f}, k_s = {FS['ks'][j]:g}, D = {FS['D'][j]} h, x = {FS['x'][j]:g}: "
              f"FS {FS['fsmin'][j]:.3f}, equacao {FS['fsmin'][j] + e[j]:.3f}")

# x_c: o FS do regime permanente (L_s no fim da faixa) igual a 1
XC = {mod: brentq(lambda x: fsmin_eq(x, LMAX, C[mod], mod) - 1., 1e-3, 5.) for mod in MODS}
print("x_c (FS permanente = 1): " + ", ".join(f"{m}: {v:.3f}" for m, v in XC.items()))

# ------------------------------------------------------------------ 2. a equacao de t_1
def G_eq(x, g, xc):
    x = np.asarray(x, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(x > xc, g["Ginf"] + g["beta"] * np.clip(x - xc, 1e-12, None) ** (-g["rho"]), np.inf)


def t1_eq(x, a, ks, g, xc):
    """t_1 em horas"""
    return dteta(a) * G_eq(x, g, xc) / (ks * 3600.)


G, ERT = {}, {}
TMIN = 3.  # h: com o FS de hora em hora, um t_1 menor que 3 h nao e bem medido (fica fora do ajuste)
ok1 = np.isfinite(T1["t1"])
curto = ok1 & (T1["t1"] < TMIN)
L1 = np.where(ok1, T1["ks"] * T1["t1"] * 3600. / dteta(T1["a"]), np.nan)
for mod in MODS:
    sel = (T1["modelo"] == mod) & ok1 & (T1["a"] >= 50) & ~curto
    x, y = T1["x"][sel], L1[sel]

    def res(p):
        return np.log(G_eq(x, dict(Ginf=p[0], beta=p[1], rho=p[2]), XC[mod])) - np.log(y)

    melhor = None
    for p0 in ([4., 1.5, 1.4], [3.3, 0.4, 1.5], [4., 3., 1.], [3., 1., 2.]):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = least_squares(res, p0, bounds=([0., 0., 0.2], [20., 50., 5.]))
        if melhor is None or r.cost < melhor.cost:
            melhor = r
    G[mod] = dict(Ginf=melhor.x[0], beta=melhor.x[1], rho=melhor.x[2])
    e = np.log(G_eq(T1["x"], G[mod], XC[mod])) - np.log(L1)
    fora = (T1["modelo"] == mod) & ok1 & (T1["a"] < 50)
    ecurto = e[(T1["modelo"] == mod) & curto & (T1["a"] >= 50)]
    # as chuvas que nao chegam a FS = 1: a equacao tem de dar t_1 maior que a chuva
    nunca = (T1["modelo"] == mod) & ~ok1 & (T1["a"] >= 50)
    tnunca = t1_eq(T1["x"][nunca], T1["a"][nunca], T1["ks"][nunca], G[mod], XC[mod])
    contra = int(np.sum(tnunca <= T1["D"][nunca]))
    ERT[mod] = dict(n=int(sel.sum()), rms=100. * (np.exp(np.sqrt(np.mean(e[sel] ** 2))) - 1.),
                    mx=100. * (np.exp(np.abs(e[sel]).max()) - 1.), nf=int(fora.sum()),
                    fmx=100. * (np.exp(np.abs(e[fora]).max()) - 1.) if fora.any() else 0., nn=int(nunca.sum()),
                    contra=contra, nc=int(len(ecurto)),
                    cmx=100. * (np.exp(np.abs(ecurto).max()) - 1.) if len(ecurto) else 0.)
    print(f"t_1 ({mod}): G_inf = {G[mod]['Ginf']:.4g}, beta = {G[mod]['beta']:.4g}, rho = {G[mod]['rho']:.4g}, x_c = "
          f"{XC[mod]:.4g}; {sel.sum()} rodadas, erro rms {ERT[mod]['rms']:.1f} %, max {ERT[mod]['mx']:.1f} %; a = 10: max "
          f"{ERT[mod]['fmx']:.0f} %; {nunca.sum()} rodadas sem FS <= 1, {contra} com t_1 da equacao dentro da chuva")

# ------------------------------------------------------------------ 3. as tabelas e as macros
def fmt3(v):
    return vg(v, "%.3g") if abs(v) < 100 else vg(v, "%.0f")


ROT = {"L1": "$L_1$ (m)", "r": "$r$", "Lsat": "$L_{sat}$ (m)", "k": "$k$", "xinf": "$x_\\infty$", "b": "$b$",
       "m": "$m$", "Lx": "$L_x$ (m)", "q0": "$q_0$", "q1": "$q_1$"}
with open(os.path.join(TABS, "eqc_constantes.tex"), "w") as f:
    f.write("\\begin{tabular}{llcc}\n\\toprule\nequação & constante & (iii) & (i)\\\\\n\\midrule\n")
    for k, n in enumerate(NOMES["iii"]):
        parte = "$A(L_s)$" if n in ("L1", "r", "Lsat", "k") else ("$x_s(L_s)$" if n in ("xinf", "b", "m", "Lx")
                                                                   else "$q(L_s)$")
        prim = n in ("L1", "xinf", "q0")
        f.write(f"{('FS mínimo, ' + parte) if prim else ''} & {ROT[n]} & {fmt3(C['iii'][n])} & "
                f"{fmt3(C['i'][n]) if n in C['i'] else '--'}\\\\\n")
        if n in ("k", "Lx"):
            f.write("\\addlinespace\n")
    f.write("\\midrule\n")
    for n, rot in (("Ginf", "$G_\\infty$ (m)"), ("beta", "$\\beta$ (m)"), ("rho", "$\\rho$")):
        f.write(f"{'$t_1$' if n == 'Ginf' else ''} & {rot} & {fmt3(G['iii'][n])} & {fmt3(G['i'][n])}\\\\\n")
    f.write(f" & $x_c$ & {vg(XC['iii'], '%.3f')} & {vg(XC['i'], '%.3f')}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")
with open(os.path.join(TABS, "eqc_erros.tex"), "w") as f:
    f.write("\\begin{tabular}{lcc}\n\\toprule\n & (iii) & (i)\\\\\n\\midrule\n")
    f.write("\\multicolumn{3}{l}{\\textit{FS mínimo}}\\\\\n")
    f.write(f"rodadas do ajuste ($a \\ge 50$~kPa) & {ERRO['iii']['n']} & {ERRO['i']['n']}\\\\\n")
    f.write(f"erro médio (rms) & {vg(ERRO['iii']['rms'], '%.3f')} & {vg(ERRO['i']['rms'], '%.3f')}\\\\\n")
    f.write(f"maior erro & {vg(ERRO['iii']['mx'], '%.3f')} & {vg(ERRO['i']['mx'], '%.3f')}\\\\\n")
    f.write(f"validação cruzada (um solo fora): erro médio & {vg(ERRO['iii']['cvrms'], '%.3f')} & "
            f"{vg(ERRO['i']['cvrms'], '%.3f')}\\\\\n")
    f.write(f"validação cruzada: maior erro & {vg(ERRO['iii']['cvmx'], '%.3f')} & {vg(ERRO['i']['cvmx'], '%.3f')}\\\\\n")
    f.write(f"fora do ajuste, $a$ = 10~kPa ({ERRO['iii']['nf']} rodadas): erro médio & {vg(ERRO['iii']['frms'], '%.3f')} & "
            f"{vg(ERRO['i']['frms'], '%.3f')}\\\\\n")
    f.write("\\addlinespace\n\\multicolumn{3}{l}{\\textit{$t_1$}}\\\\\n")
    f.write(f"rodadas do ajuste ($a \\ge 50$~kPa, $t_1 \\ge 3$~h) & {ERT['iii']['n']} & {ERT['i']['n']}\\\\\n")
    f.write(f"erro médio & {ERT['iii']['rms']:.0f}\\,\\% & {ERT['i']['rms']:.0f}\\,\\%\\\\\n")
    f.write(f"maior erro & {ERT['iii']['mx']:.0f}\\,\\% & {ERT['i']['mx']:.0f}\\,\\%\\\\\n")
    f.write(f"rodadas que não chegam a 1 com $t_1$ da equação dentro da chuva & {ERT['iii']['contra']} de "
            f"{ERT['iii']['nn']} & {ERT['i']['contra']} de {ERT['i']['nn']}\\\\\n")
    f.write(f"fora do ajuste, $t_1 < 3$~h ({ERT['iii']['nc']} e {ERT['i']['nc']} rodadas): maior erro & "
            f"{ERT['iii']['cmx']:.0f}\\,\\% & {ERT['i']['cmx']:.0f}\\,\\%\\\\\n")
    f.write(f"fora do ajuste, $a$ = 10~kPa: maior erro & {ERT['iii']['fmx']:.0f}\\,\\% & {ERT['i']['fmx']:.0f}\\,\\%\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")
for mod in MODS:
    t = PMOD[mod]
    MAC = {"L1": "Lum", "r": "R", "Lsat": "Lsat", "k": "K", "xinf": "Xinf", "b": "B", "m": "M", "Lx": "Lx",
           "q0": "Qzero", "q1": "Qum", "Ginf": "Ginf", "beta": "Beta", "rho": "Rho"}  # sem digitos (macros do LaTeX)
    for n, v in list(C[mod].items()) + list(G[mod].items()):
        NUM["eq" + MAC[n] + t] = fmt3(v)
    NUM["eqXc" + t] = vg(XC[mod], "%.2f")
    NUM["eqRms" + t], NUM["eqMax" + t] = vg(ERRO[mod]["rms"], "%.3f"), vg(ERRO[mod]["mx"], "%.2f")
    NUM["eqCvRms" + t], NUM["eqCvMax" + t] = vg(ERRO[mod]["cvrms"], "%.3f"), vg(ERRO[mod]["cvmx"], "%.2f")
    NUM["eqForaRms" + t], NUM["eqForaMax" + t] = vg(ERRO[mod]["frms"], "%.2f"), vg(ERRO[mod]["fmx"], "%.2f")
    NUM["eqTRms" + t], NUM["eqTMax" + t] = "%.0f" % ERT[mod]["rms"], "%.0f" % ERT[mod]["mx"]
    NUM["eqTFora" + t] = "%.0f" % ERT[mod]["fmx"]
    NUM["eqTContra" + t], NUM["eqTNunca" + t] = str(ERT[mod]["contra"]), str(ERT[mod]["nn"])
    NUM["eqTCurtoN" + t], NUM["eqTCurtoMax" + t] = str(ERT[mod]["nc"]), "%.0f" % ERT[mod]["cmx"]
    NUM["eqN" + t], NUM["eqTN" + t] = str(ERRO[mod]["n"]), str(ERT[mod]["n"])
    # o L_s em que a chuva forte leva o FS a 1 (G_inf) e o patamar de baixo A nesse ponto, para o texto
    NUM["eqAsat" + t] = vg(A_eq(LMAX, C[mod], mod), "%.3f")

# o exemplo do texto: o f50 (a = 50 kPa, k_s = 1e-5 m/s) a 18 mm/h por 48 h
ex_a, ex_ks, ex_I, ex_D = 50., 1e-5, 18., 48.
ex_x, ex_L = ex_I / (ex_ks * 3.6e6), ex_ks * ex_D * 3600. / dteta(ex_a)
NUM["exX"], NUM["exL"], NUM["exDteta"] = vg(ex_x, "%.2f"), vg(ex_L, "%.1f"), vg(dteta(ex_a), "%.3f")
for mod in MODS:
    t = PMOD[mod]
    c = C[mod]
    sel = (FS["modelo"] == mod) & (FS["a"] == ex_a) & (FS["ks"] == ex_ks) & (FS["D"] == ex_D) & (FS["I"] == ex_I)
    sel1 = (T1["modelo"] == mod) & (T1["a"] == ex_a) & (T1["ks"] == ex_ks) & (T1["I"] == ex_I)
    NUM["exA" + t], NUM["exXs" + t] = vg(A_eq(ex_L, c, mod), "%.3f"), vg(xs_eq(ex_L, c), "%.3f")
    NUM["exQ" + t] = vg(q_eq(ex_L, c), "%.2f")
    NUM["exFs" + t] = vg(fsmin_eq(ex_x, ex_L, c, mod), "%.2f")
    NUM["exFsRod" + t] = vg(FS["fsmin"][sel][0], "%.2f")
    NUM["exG" + t] = vg(G_eq(ex_x, G[mod], XC[mod]), "%.1f")
    NUM["exTum" + t] = vg(t1_eq(ex_x, ex_a, ex_ks, G[mod], XC[mod]), "%.0f")
    NUM["exTumRod" + t] = vg(T1["t1"][sel1][0], "%.0f")
    print(f"exemplo ({mod}): x = {ex_x:.2f}, L_s = {ex_L:.2f} m: A = {A_eq(ex_L, c, mod):.3f}, x_s = {xs_eq(ex_L, c):.3f}, "
          f"q = {q_eq(ex_L, c):.3f}, FS_min = {fsmin_eq(ex_x, ex_L, c, mod):.3f} (rodada {FS['fsmin'][sel][0]:.3f}); "
          f"t_1 = {t1_eq(ex_x, ex_a, ex_ks, G[mod], XC[mod]):.1f} h (rodada {T1['t1'][sel1][0]:.1f} h)")

with open(os.path.join(AQUI, "numeros_eqc.tex"), "w") as f:
    for k, v in NUM.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("macros:", len(NUM), "em numeros_eqc.tex")


# ------------------------------------------------------------------ 4. as figuras
def eixo(ax):
    ax.grid(True, color=GRADE, lw=0.7)
    ax.tick_params(labelsize=7.5, colors=TINTA2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


# 4a. as funcoes de L_s: A (com as chuvas fortes de hora em hora), x_s e q (com os ajustes de cada serie)
def weibull_serie(x, F):
    """A, x_s e q de uma serie (FS minimo contra x numa duracao), com F_0 fixo"""
    melhor = None
    for x0 in (0.05, 0.1, 0.3, 1., 3.):
        for q0 in (0.8, 1.2, 1.8):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    p, _ = curve_fit(lambda x, A, xs, q: A + (F0 - A) * np.exp(-(x / xs) ** q), x, F,
                                     p0=[F.min(), x0, q0], bounds=([0., 1e-4, 0.2], [F0, 100., 10.]), maxfev=20000)
                except (RuntimeError, ValueError):
                    continue
            r = np.sum((F - (p[0] + (F0 - p[0]) * np.exp(-(x / p[1]) ** p[2]))) ** 2)
            if melhor is None or r < melhor[1]:
                melhor = (p, r)
    return melhor[0]


SER = []  # (mod, a, ks, D, L_s, A, x_s, q)
for mod in MODS:
    m_ = FS["modelo"] == mod
    for a, ks, D in sorted({(a, k, D) for a, k, D in zip(FS["a"][m_], FS["ks"][m_], FS["D"][m_])}):
        s = m_ & (FS["a"] == a) & (FS["ks"] == ks) & (FS["D"] == D)
        p = weibull_serie(FS["x"][s], FS["fsmin"][s])
        SER.append((mod, a, ks, D, FS["Ls"][s][0], *p))
fig, axs = plt.subplots(2, 3, figsize=(7.9, 5.4), sharex=True)
Lg = np.logspace(np.log10(0.05), np.log10(400.), 400)
for i, mod in enumerate(MODS):
    a1, a2, a3 = axs[i]
    fo = FO["modelo"] == mod
    for a, ks in sorted({(a, k) for a, k in zip(FO["a"][fo], FO["ks"][fo])}):
        s = fo & (FO["a"] == a) & (FO["ks"] == ks) & (FO["t"] > 0)
        a1.plot(FO["Ls"][s], FO["FS"][s], color=CORKS[ks] if a >= 50 else "#b9b8b3", lw=0.8, alpha=0.8, zorder=2)
    for q in SER:
        if q[0] != mod:
            continue
        _, a, ks, D, L, A, xs, qq = q
        kw = dict(marker=MARCA[int(a)], ms=3.8, ls="none", color=CORKS[ks] if a >= 50 else "#b9b8b3",
                  mfc=CORKS[ks] if a >= 50 else "none", zorder=3)
        a1.plot(L, A, **kw)
        a2.plot(L, xs, **kw)
        a3.plot(L, qq, **kw)
    a1.plot(Lg, A_eq(Lg, C[mod], mod), color=TINTA, lw=1.6, zorder=4)
    a2.plot(Lg, xs_eq(Lg, C[mod]), color=TINTA, lw=1.6, zorder=4)
    a3.plot(Lg, q_eq(Lg, C[mod]), color=TINTA, lw=1.6, zorder=4)
    a1.axhline(AS, color=TINTA2, lw=0.6, ls=":")
    a1.axhline(1., color=TINTA2, lw=0.6, ls=(0, (1, 3)))
    a1.set_ylabel(f"({mod}): $A$, o patamar de baixo", fontsize=8)
    a2.set_ylabel("$x_s$", fontsize=8)
    a3.set_ylabel("$q$", fontsize=8)
    a2.set_yscale("log")
    for ax in (a1, a2, a3):
        ax.set_xscale("log")
        eixo(ax)
        ax.axvspan(LMIN, LMAX, color="#f4f3ef", zorder=0)
    a1.set_ylim(0.75, 2.15)
    a3.set_ylim(0.5, 2.2)
for ax in axs[1]:
    ax.set_xlabel("$L_s = k_s D/\\Delta\\theta_0$ (m)", fontsize=8)
mao = [Line2D([], [], color=TINTA, lw=1.6, label="a equação"),
       Line2D([], [], color=TINTA2, lw=0.8, label="FS de hora em hora na chuva mais forte"),
       Line2D([], [], marker="s", color=TINTA2, ls="none", ms=3.8, label="ajuste de cada série ($a \\geq 50$ kPa)"),
       Line2D([], [], marker="o", color="#b9b8b3", mfc="none", ls="none", ms=3.8, label="$a$ = 10 kPa (fora do ajuste)")]
fig.legend(handles=mao, fontsize=6.8, frameon=False, ncol=4, loc="lower center")
fig.tight_layout(rect=(0, 0.045, 1, 1))
fig.savefig(os.path.join(FIGS, "eqc_funcoes.pdf"))
fig.savefig(os.path.join(FIGS, "eqc_funcoes.png"), dpi=110)
plt.close(fig)

# 4b. as curvas: a equacao contra as rodadas
DUR = [6, 12, 24, 48, 72, 144]
cord = dict(zip(DUR, ["#c6dbef", "#9ec5f0", "#5a9be0", "#2a6fc0", "#174f96", "#0b2f5e"]))
xg = np.logspace(-2.7, 1.2, 300)
fig, axs = plt.subplots(2, 3, figsize=(7.9, 5.6), sharey=True)
for i, mod in enumerate(MODS):
    m_ = FS["modelo"] == mod
    for j, (a, ks, tit) in enumerate(((50., 1e-5, "$f_{50,-5}$, 6 a 144 h"), (100., 1e-6, "$f_{100,-6}$, 6 a 144 h"),
                                      (None, None, "os 4 solos novos com $a \\geq 50$ kPa, 24 h"))):
        ax = axs[i, j]
        if a is not None:
            for D in DUR:
                s = m_ & (FS["a"] == a) & (FS["ks"] == ks) & (FS["D"] == D)
                ax.semilogx(FS["x"][s], FS["fsmin"][s], "o", ms=3., color=cord[D], label=f"{D} h")
                ax.semilogx(xg, fsmin_eq(xg, FS["Ls"][s][0], C[mod], mod), color=cord[D], lw=1.1)
        else:
            for a_, ks_ in ((50., 1e-4), (50., 1e-6), (100., 1e-4), (100., 1e-5)):
                s = m_ & (FS["a"] == a_) & (FS["ks"] == ks_)
                ax.semilogx(FS["x"][s], FS["fsmin"][s], MARCA[int(a_)], ms=3.4, color=CORKS[ks_],
                            label=f"$a$ = {a_:.0f}, $k_s$ = {ks_:g}")
                ax.semilogx(xg, fsmin_eq(xg, FS["Ls"][s][0], C[mod], mod), color=CORKS[ks_], lw=1.1)
        ax.axhline(1., color=TINTA2, lw=0.6)
        ax.set_xlim(2e-3, 15)
        ax.set_title(f"({mod}) {tit}", fontsize=7.5, loc="left", color=TINTA)
        eixo(ax)
        if j == 0:
            ax.set_ylabel("FS mínimo", fontsize=8.5)
        if i == 1:
            ax.set_xlabel("$I_r/k_s$", fontsize=8.5)
axs[0, 0].legend(fontsize=6.3, frameon=False, title="chuva", title_fontsize=6.5, loc="lower left")
axs[0, 2].legend(fontsize=5.8, frameon=False, loc="lower left")
fig.text(0.99, 0.005, "pontos: as rodadas; linhas: a equação do FS mínimo (as mesmas constantes em todas as curvas de "
         "cada modelo)", fontsize=6.8, color=TINTA2, ha="right")
fig.tight_layout(rect=(0, 0.015, 1, 1))
fig.savefig(os.path.join(FIGS, "eqc_curvas.pdf"))
fig.savefig(os.path.join(FIGS, "eqc_curvas.png"), dpi=110)
plt.close(fig)

# 4c. t_1: G(x) com os pontos e a curva FS minimo = 1 da outra equacao, um painel por modelo
def contorno(x, mod):
    """o L_s em que a equacao do FS minimo da FS = 1, para a intensidade x (nan se nao chega a 1)"""
    try:
        return brentq(lambda L: fsmin_eq(x, L, C[mod], mod) - 1., 0.01, LMAX)
    except ValueError:
        return np.nan


xg = np.logspace(np.log10(0.27), 1.05, 300)
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.0), sharey=True)
for ax, mod in zip(axs, MODS):
    sel = (T1["modelo"] == mod) & ok1
    for j in np.nonzero(sel)[0]:
        a, ks = T1["a"][j], T1["ks"][j]
        dentro = a >= 50 and not curto[j]
        c = CORKS[ks] if dentro else "#b9b8b3"
        ax.plot(T1["x"][j], L1[j], marker=MARCA[int(a)], ms=4., color=c, mfc=c if dentro else "none", ls="none")
    ax.plot(xg, G_eq(xg, G[mod], XC[mod]), color=TINTA, lw=1.5, label="equação de $t_1$")
    ax.plot(xg, [contorno(x, mod) for x in xg], color=TINTA2, lw=1.0, ls=(0, (2, 2)),
            label="FS mínimo = 1 (equação do FS mínimo)")
    ax.axvline(XC[mod], color=TINTA2, lw=0.6, ls=":")
    ax.set_xscale("log"), ax.set_yscale("log")
    ax.set_ylim(2., 60.)
    ax.set_xlabel("$I_r/k_s$", fontsize=8)
    ax.set_title(f"modelo ({mod})", fontsize=8, loc="left", color=TINTA)
    eixo(ax)
axs[0].set_ylabel("$k_s t_1/\\Delta\\theta_0$ (m)", fontsize=8)
axs[0].legend(fontsize=6.5, frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "eqc_t1.pdf"))
fig.savefig(os.path.join(FIGS, "eqc_t1.png"), dpi=110)
plt.close(fig)
# a concordancia das duas equacoes: o L_s de FS minimo = 1 contra G(x), de x_c a 10
for mod in MODS:
    xs_ = np.logspace(np.log10(0.5), 1., 60)  # a faixa com rodadas que chegam a FS = 1
    raz = np.array([contorno(x, mod) / G_eq(x, G[mod], XC[mod]) for x in xs_])
    raz = raz[np.isfinite(raz)]
    NUM["eqConc" + PMOD[mod]] = "%.0f" % (100. * np.max(np.abs(raz - 1.)))
    print(f"({mod}) a curva FS minimo = 1 fica a ate {100. * np.max(np.abs(raz - 1.)):.0f} % de G(x) "
          f"(de 0,5 a 10 k_s)")

# 4d. a equacao contra as rodadas: o FS minimo e t_1
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.3))
for mod, mfc in (("iii", None), ("i", "none")):
    m_ = FS["modelo"] == mod
    for j in np.nonzero(m_)[0]:
        a, ks = FS["a"][j], FS["ks"][j]
        c = CORKS[ks] if a >= 50 else "#b9b8b3"
        axs[0].plot(FS["fsmin"][j], fsmin_eq(FS["x"][j], FS["Ls"][j], C[mod], mod), marker=MARCA[int(a)], ms=2.8,
                    color=c, mfc=(mfc or c) if a >= 50 else "none", ls="none", alpha=0.85)
    sel = (T1["modelo"] == mod) & ok1
    for j in np.nonzero(sel)[0]:
        a, ks = T1["a"][j], T1["ks"][j]
        c = CORKS[ks] if (a >= 50 and not curto[j]) else "#b9b8b3"
        axs[1].plot(T1["t1"][j], t1_eq(T1["x"][j], a, ks, G[mod], XC[mod]), marker=MARCA[int(a)], ms=3.8, color=c,
                    mfc=(mfc or c) if a >= 50 else "none", ls="none")
axs[0].plot([0.7, 2.2], [0.7, 2.2], color=TINTA2, lw=0.8)
for d in (0.1, -0.1):
    axs[0].plot([0.7, 2.2], [0.7 + d, 2.2 + d], color=TINTA2, lw=0.5, ls=":")
axs[0].set_xlabel("FS mínimo das rodadas", fontsize=8)
axs[0].set_ylabel("FS mínimo da equação", fontsize=8)
tx = np.array([0.5, 300.])
axs[1].plot(tx, tx, color=TINTA2, lw=0.8)
for f_ in (1.3, 1. / 1.3):
    axs[1].plot(tx, f_ * tx, color=TINTA2, lw=0.5, ls=":")
axs[1].set_xscale("log"), axs[1].set_yscale("log")
axs[1].set_xlabel("$t_1$ das rodadas (h)", fontsize=8)
axs[1].set_ylabel("$t_1$ da equação (h)", fontsize=8)
for ax in axs:
    eixo(ax)
mao = [Line2D([], [], marker=MARCA[a], color=TINTA2, ls="none", ms=4, label=f"$a$ = {a} kPa") for a in (50, 100)]
mao += [Line2D([], [], marker="o", color="#b9b8b3", mfc="none", ls="none", ms=4, label="$a$ = 10 kPa (fora do ajuste)")]
mao += [Line2D([], [], marker="s", color=CORKS[k], ls="none", ms=4, label=f"$k_s$ = $10^{{{int(round(np.log10(k)))}}}$ m/s")
        for k in CORKS]
mao += [Line2D([], [], marker="s", color=TINTA2, ls="none", ms=4, label="(iii)"),
        Line2D([], [], marker="s", color=TINTA2, mfc="none", ls="none", ms=4, label="(i)")]
fig.legend(handles=mao, fontsize=6.3, frameon=False, ncol=4, loc="lower center")
fig.tight_layout(rect=(0, 0.13, 1, 1))
fig.savefig(os.path.join(FIGS, "eqc_erros.pdf"))
fig.savefig(os.path.join(FIGS, "eqc_erros.png"), dpi=110)
plt.close(fig)
with open(os.path.join(AQUI, "numeros_eqc.tex"), "w") as f:
    for k, v in NUM.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("figuras: eqc_funcoes, eqc_curvas, eqc_t1, eqc_erros")
