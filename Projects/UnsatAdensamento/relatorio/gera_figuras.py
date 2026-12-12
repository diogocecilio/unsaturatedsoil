#!/usr/bin/env python3
"""Figuras, tabelas e numeros do relatorio do teste 5 (UnsatAdensamento).

Le ../resultados (os CSV gravados pelos testes 5b, 5c e 5d) e grava figs/*.pdf, tab/*.tex e numeros.tex. Os
coeficientes e a solucao exata sao refeitos aqui em Python, de forma independente do main.cpp (Fredlund-Xing,
Brooks-Corey, a matriz A, a resposta nao drenada e os autovalores): os numeros conferem com os que o teste imprime.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "..", "resultados")
FIGS, TAB = os.path.join(AQUI, "figs"), os.path.join(AQUI, "tab")
os.makedirs(FIGS, exist_ok=True)
os.makedirs(TAB, exist_ok=True)
TINTA, TINTA2, GRADE = "#0b0b0b", "#5c5c58", "#e4e3df"
AGUA, AR = "#2a78d6", "#e34948"
TONS = ["#9ec5f0", "#5a9be0", "#2a6fc0", "#123f78"]
TONS_AR = ["#f2a9a8", "#e8706f", "#c63a39", "#7d1f1e"]
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8.5})


def estilo(ax):
    ax.grid(True, color=GRADE, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TINTA2)
    ax.tick_params(labelsize=7.5, colors=TINTA2)


def virgula(x, fmt):
    return (fmt % x).replace(".", "{,}")


# ------------------------------------------------------------------ o modelo linearizado, em Python
class Linear:
    """Coeficientes da coluna linearizada em p_w = -s0, p_a = 0 (os do main.cpp, refeitos aqui)."""

    def __init__(self, E, nu, chi_sat, s0=50.0, a=50.0, n=0.45, Kw=2.2e6, ks=1e-5, gw=9.81, mu=1e-3 / 1.8e-5,
                 patm=101.325, lam=3.0, H=1.0):
        pc = s0
        x = pc / a
        L = np.log(np.e + x)
        S = 1.0 / L  # Fredlund-Xing, C = 1, n = m = 1, theta_r = 0
        G = S * S / (a * (np.e + x))  # Gamma = -dS/dp_c
        krw = S ** 4
        kra = (1 - S) ** 2 * (1 - S ** ((2 + lam) / lam))  # Brooks-Corey
        Sa = 1 - S
        if chi_sat:
            chiw, chia = S - G * pc, Sa + G * pc
        else:
            chiw, chia = 1.0, 0.0
        M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
        A = np.array([[S * chiw / M + n * G + n * S / Kw, S * chia / M - n * G],
                      [Sa * chiw / M - n * G, Sa * chia / M + n * G + n * Sa / patm]])
        b = np.array([S / M, Sa / M])
        D = np.diag([ks * krw / gw, ks * mu * kra / gw])
        self.__dict__.update(S=S, G=G, krw=krw, kra=kra, chiw=chiw, chia=chia, M=M, A=A, b=b, D=D, H=H, s0=s0, E=E)
        self.U0 = np.linalg.solve(A, b)
        self.P = np.linalg.solve(A, D)
        w, V = np.linalg.eig(self.P)
        o = np.argsort(-w.real)
        self.mu, self.V = w.real[o], V[:, o].real
        self.Ts = H * H / self.mu.min()

    def U(self, y, t, nmax=4000):
        """(dp_w, dp_a) por unidade de dsigma nos pontos y (base em 0) no instante t."""
        y = np.atleast_1d(y)
        out = np.zeros((2, y.size))
        Vi = np.linalg.inv(self.V)
        for m in range(1, nmax + 1):
            l = (2 * m - 1) * np.pi / (2 * self.H)
            c = 4 * (-1) ** (m + 1) / ((2 * m - 1) * np.pi)
            E = self.V @ np.diag(np.exp(-l * l * t * self.mu)) @ Vi
            out += np.outer(E @ (c * self.U0), np.cos(l * y))
            if l * l * t * self.mu.min() > 40 and m > 5:
                break
        return out


casos = {"5b": Linear(2.0e4, 0.3, False), "5c": Linear(1.0e3, 0.3, True)}
nomes = {"5b": r"5b: $\chi = 1$, $E$ = 20 MPa", "5c": r"5c: $\chi = S_w$, $E$ = 1 MPa"}

# ------------------------------------------------------------------ numeros e tabela dos parametros
num = {}
linhas = []
for k, L in casos.items():
    tag = "B" if k == "5b" else "C"
    num[f"Uw{tag}"] = virgula(L.U0[0], "%.4f")
    num[f"Ua{tag}"] = virgula(L.U0[1], "%.4f")
    num[f"cUm{tag}"] = virgula(L.mu[0] * 1e4, "%.3f")
    num[f"cDois{tag}"] = virgula(L.mu[1] * 1e4, "%.3f")
    num[f"TfEsc{tag}"] = "%.0f" % (L.H ** 2 / L.mu[0])
    num[f"TsEsc{tag}"] = "%.0f" % (L.H ** 2 / L.mu[1])
    linhas.append(
        f"{k} & {virgula(L.E / 1e3, '%.0f')} & {virgula(L.chiw, '%.4f')} & {virgula(L.chia, '%.4f')} & "
        f"{virgula(L.M, '%.0f')} & {virgula(L.U0[0], '%.4f')} & {virgula(L.U0[1], '%.4f')} & "
        f"{virgula(L.mu[0] * 1e4, '%.3f')} & {virgula(L.mu[1] * 1e4, '%.3f')} & "
        f"{L.H ** 2 / L.mu[0]:.0f} & {L.H ** 2 / L.mu[1]:.0f}\\\\")
L = casos["5b"]
num["Ssat"] = virgula(L.S, "%.4f")
num["Gam"] = virgula(L.G * 1e3, "%.4f")
num["krw"] = virgula(L.krw, "%.4f")
num["kra"] = virgula(L.kra, "%.4f")
with open(os.path.join(TAB, "parametros.tex"), "w") as f:
    f.write("\\begin{tabular}{lrrrrrrrrrr}\n\\toprule\n")
    f.write("caso & $E$ (MPa) & $\\chi_w$ & $\\chi_a$ & $M$ (kPa) & $\\Delta p_{w0}/\\Delta\\sigma$ & "
            "$\\Delta p_{a0}/\\Delta\\sigma$ & $c_1$ ($10^{-4}$ m$^2$/s) & $c_2$ ($10^{-4}$ m$^2$/s) & "
            "$H^2/c_1$ (s) & $H^2/c_2$ (s)\\\\\n\\midrule\n")
    f.write("\n".join(linhas) + "\n\\bottomrule\n\\end{tabular}\n")

# ------------------------------------------------------------------ a malha da coluna (a RectangleMesh do teste)
fig, axs = plt.subplots(1, 6, figsize=(7.2, 3.4), gridspec_kw={"width_ratios": [1, 1, 1, 1, 1, 2.2]})
for ax, N in zip(axs[:5], (5, 10, 20, 40, 80)):
    W, H = 0.1, 1.0
    ys = np.linspace(0, H, N + 1)
    tri = []
    for j in range(N):  # cada retangulo em dois triangulos: (a, b, c) e (a, c, d), como a StructuredMesh
        a, b, c, d = (0, ys[j]), (W, ys[j]), (W, ys[j + 1]), (0, ys[j + 1])
        tri += [[a, b, c], [a, c, d]]
    ax.add_collection(PolyCollection(tri, facecolor="#f4f3ef", edgecolor=TINTA2, lw=0.35))
    ax.set_xlim(-0.02, W + 0.02), ax.set_ylim(-0.02, H + 0.05)
    ax.set_aspect("equal")
    ax.set_title(f"N = {N}", fontsize=7.5, color=TINTA)
    ax.set_xticks([]), ax.set_yticks([] if N > 5 else [0, 0.5, 1])
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    if N > 5:
        ax.spines["left"].set_visible(False)
axs[0].set_ylabel("y (m)")
# o contorno e as condicoes, ao lado
ax = axs[5]
ax.axis("off")
ax.set_xlim(0, 1), ax.set_ylim(0, 1)
txt = ("topo (y = 1 m): carga $\\Delta\\sigma$ de compressão;\n$p_w = -s_0$ e $p_a = 0$ (drenado)\n\n"
       "laterais: $u_x = 0$, sem fluxo\n\nbase: $u = 0$, sem fluxo\n\n"
       "$u$: P2; $p_w$, $p_a$: P1 (lumped)\nlargura 0,1 m, um retângulo por camada\n(2 triângulos)")
ax.text(0.02, 0.95, txt, va="top", fontsize=7, color=TINTA, linespacing=1.3)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "malhas.pdf"))
plt.close(fig)


# ------------------------------------------------------------------ os passos de tempo (a Passos do teste)
def passos(L, k, T_saida):
    h0, r, hmax = 1e-4 / 2 ** k, 1.1 ** (1 / 2 ** k), 0.01 / 2 ** k
    Tf, Ts = L.H ** 2 / L.mu[0], L.Ts
    t, i, ts, dts = 0.0, 0, [], []
    for Tk in T_saida:
        alvo = Tk * Ts
        while t < alvo * (1 - 1e-12):
            dt = h0 * Tf if i == 0 else min(h0 * Tf * r ** i, hmax * Ts)
            dt = min(dt, alvo - t)
            if alvo - t - dt < 1e-3 * dt:
                dt = alvo - t
            t += dt
            i += 1
            ts.append(t), dts.append(dt)
    return np.array(ts), np.array(dts)


TSAIDA = [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
fig, ax = plt.subplots(figsize=(4.6, 2.8))
for k, cor in zip(range(4), TONS):
    ts, dts = passos(casos["5b"], k, TSAIDA)
    ax.loglog(ts / casos["5b"].Ts, dts, color=cor, lw=1.2, label=f"$\\Delta t$/{2 ** k}: {len(ts)} passos")
for T in TSAIDA:
    ax.axvline(T, color=GRADE, lw=0.8, zorder=0)
ax.set_xlabel("$T = t\\,c_2/H^2$"), ax.set_ylabel("$\\Delta t$ (s)")
ax.legend(fontsize=6.5, frameon=False, loc="upper left")
estilo(ax)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "passos.pdf"))
plt.close(fig)
num["passosB"] = str(len(passos(casos["5b"], 2, TSAIDA)[0]))

# ------------------------------------------------------------------ perfis (5b e 5c) e conferencia da referencia
TEMPOS = [0.005, 0.02, 0.1, 0.5]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
difref = 0.0
for ax, (k, L) in zip(axs, casos.items()):
    d = pd.read_csv(os.path.join(RES, f"{k}_perfis.csv"))
    for i, T in enumerate(TEMPOS):
        g = d[np.isclose(d["T"], T)].sort_values("y")
        # a referencia do C++ (pw_ref, pa_ref) contra a deste script
        Upy = L.U(g.y.values, T * L.Ts)
        difref = max(difref, np.abs(Upy[0] - g.pw_ref.values).max() / abs(L.U0[0]),
                     np.abs(Upy[1] - g.pa_ref.values).max() / abs(L.U0[1]))
        yy = np.linspace(0, 1, 201)
        Uf = L.U(yy, T * L.Ts)
        ax.plot(Uf[0] / L.U0[0], yy, color=TONS[i], lw=1.3)
        ax.plot(Uf[1] / L.U0[1], yy, color=TONS_AR[i], lw=1.3, ls=(0, (4, 2)))
        s = g.iloc[::4]
        ax.plot(s.pw_ef / L.U0[0], s.y, "o", ms=3, mfc="none", mec=TONS[i], mew=0.8)
        ax.plot(s.pa_ef / L.U0[1], s.y, "s", ms=3, mfc="none", mec=TONS_AR[i], mew=0.8)
        j = int(0.35 * len(yy))
        ax.annotate(f"{T:g}".replace(".", ","), (Uf[0][j] / L.U0[0], yy[j]), fontsize=6.5, color=TONS[i],
                    xytext=(2, 0), textcoords="offset points")
    ax.set_xlabel(r"$\Delta p_w/\Delta p_{w0}$ (azul, círculos) e $\Delta p_a/\Delta p_{a0}$ (vermelho, quadrados)",
                  fontsize=7.5)
    ax.set_ylabel("y (m)")
    ax.set_title(nomes[k], loc="left")
    ax.set_ylim(0, 1)
    estilo(ax)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "perfis.pdf"))
plt.close(fig)
num["difRef"] = "%.0e" % difref if difref > 0 else "0"

# ------------------------------------------------------------------ recalque
fig, ax = plt.subplots(figsize=(4.6, 3.0))
for k, cor in (("5b", AGUA), ("5c", AR)):
    d = pd.read_csv(os.path.join(RES, f"{k}_topo.csv"))
    d = d[d["T"] > 0]
    u0, uf = d.u_ref.iloc[0], d.u_ref.iloc[-1]
    U = lambda u: (u - u0) / (uf - u0)
    ax.semilogx(d["T"], U(d.u_ref), color=cor, lw=1.3, label=f"{k}: exata")
    s = d.iloc[:: max(len(d) // 35, 1)]
    ax.semilogx(s["T"], U(s.u_ef), "o", ms=3, mfc="none", mec=cor, mew=0.8, label=f"{k}: MEF")
ax.set_xlabel("$T = t\\,c_2/H^2$"), ax.set_ylabel("grau de adensamento (recalque)")
ax.legend(fontsize=7, frameon=False, loc="upper left")
estilo(ax)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "recalque.pdf"))
plt.close(fig)

# ------------------------------------------------------------------ erro por instante (5b e 5c, N = 80, dt/4)
with open(os.path.join(TAB, "erros.tex"), "w") as f:
    f.write("\\begin{tabular}{l" + "r" * len(TSAIDA) + "}\n\\toprule\n")
    f.write("$T$ & " + " & ".join(virgula(T, "%g") for T in TSAIDA) + "\\\\\n\\midrule\n")
    for k, L in casos.items():
        d = pd.read_csv(os.path.join(RES, f"{k}_perfis.csv"))
        for col, ref, U0, rot in (("pw_ef", "pw_ref", L.U0[0], "$p_w$"), ("pa_ef", "pa_ref", L.U0[1], "$p_a$")):
            e = [np.abs(d[np.isclose(d["T"], T)][col] - d[np.isclose(d["T"], T)][ref]).max() / abs(U0)
                 for T in TSAIDA]
            f.write(f"{k}, {rot} ($10^{{-3}}$) & " + " & ".join(virgula(1e3 * x, "%.2f") for x in e) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

# ------------------------------------------------------------------ convergencia
c = pd.read_csv(os.path.join(RES, "convergencia.csv"))
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.8))
for k, cor in (("5b", AGUA), ("5c", AR)):
    h = c[(c.caso == k) & (c.estudo == "h")]
    t = c[(c.caso == k) & (c.estudo == "dt")]
    a = c[(c.caso == k) & (c.estudo == "amplitude")]
    for col, mk, rot in (("erro_pw", "o", "$p_w$"), ("erro_pa", "s", "$p_a$")):
        axs[0].loglog(1.0 / h.N, h[col], mk + "-", color=cor, ms=3.5, lw=1.1, mfc="none" if mk == "s" else cor,
                      label=f"{k}, {rot}")
        axs[1].loglog(2.0 ** -t.nivel_dt, t[col], mk + "-", color=cor, ms=3.5, lw=1.1,
                      mfc="none" if mk == "s" else cor)
        axs[2].loglog(a.dsig, a[col], mk + "-", color=cor, ms=3.5, lw=1.1, mfc="none" if mk == "s" else cor)
x = np.array([0.025, 0.2])
axs[0].loglog(x, 0.02 * (x / 0.2) ** 2, color=TINTA2, lw=0.8, ls="-.")
axs[0].text(0.05, 0.02 * 0.0625 * 0.6, "ordem 2", fontsize=6.5, color=TINTA2)
x = np.array([0.125, 1.0])
axs[1].loglog(x, 0.025 * x, color=TINTA2, lw=0.8, ls=":")
axs[1].text(0.25, 0.025 * 0.25 * 1.3, "ordem 1", fontsize=6.5, color=TINTA2)
axs[0].set_xlabel("$h/H$ ($\\Delta t$/32)"), axs[1].set_xlabel("$\\Delta t/\\Delta t_0$ (N = 160)")
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
for ax, tk, lb in ((axs[0], [1 / 40, 1 / 20, 1 / 10, 1 / 5], ["1/40", "1/20", "1/10", "1/5"]),
                   (axs[1], [1 / 8, 1 / 4, 1 / 2, 1], ["1/8", "1/4", "1/2", "1"]),
                   (axs[2], [0.25, 1, 4, 16], ["0,25", "1", "4", "16"])):
    ax.xaxis.set_major_locator(FixedLocator(tk))
    ax.set_xticklabels(lb)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
axs[2].set_xlabel("$\\Delta\\sigma$ (kPa; N = 80, $\\Delta t$/4)")
axs[0].set_ylabel("máx. $|\\Delta p - \\Delta p_{ref}|/\\Delta p_0$")
axs[0].legend(fontsize=6.3, frameon=False, loc="lower right")
for ax, tt in zip(axs, ("(a) malha", "(b) passo", "(c) amplitude da carga")):
    ax.set_title(tt, loc="left")
    estilo(ax)
fig.tight_layout()
fig.savefig(os.path.join(FIGS, "convergencia.pdf"))
plt.close(fig)


def ordens(v):
    v = np.asarray(v, float)
    return ["--"] + [virgula(np.log2(v[i - 1] / v[i]), "%.2f") for i in range(1, len(v))]


with open(os.path.join(TAB, "convergencia.tex"), "w") as f:
    f.write("\\begin{tabular}{llrrrrrrrrr}\n\\toprule\n")
    f.write("caso & estudo & $N$ & $\\Delta t$ & passos & \\multicolumn{2}{c}{$p_w$} & "
            "\\multicolumn{2}{c}{$p_a$} & \\multicolumn{2}{c}{recalque}\\\\\n")
    f.write(" & & & & & erro & ordem & erro & ordem & erro & ordem\\\\\n\\midrule\n")
    for k in ("5b", "5c"):
        for est in ("h", "dt"):
            g = c[(c.caso == k) & (c.estudo == est)]
            ow, oa, ou = ordens(g.erro_pw), ordens(g.erro_pa), ordens(g.erro_u)
            for i, (_, r) in enumerate(g.iterrows()):
                f.write(f"{k} & {'malha' if est == 'h' else 'passo'} & {r.N} & /{2 ** int(r.nivel_dt)} & "
                        f"{r.passos} & {virgula(r.erro_pw, '%.2e')} & {ow[i]} & {virgula(r.erro_pa, '%.2e')} & "
                        f"{oa[i]} & {virgula(r.erro_u, '%.2e')} & {ou[i]}\\\\\n")
            f.write("\\addlinespace\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

# ------------------------------------------------------------------ numeros
with open(os.path.join(AQUI, "numeros.tex"), "w") as f:
    for k, v in num.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("figuras:", sorted(os.listdir(FIGS)))
print("max |ref C++ - ref Python| / dp0 =", difref)
for k, L in casos.items():
    print(k, "U0 =", L.U0, "c =", L.mu, "Ts =", L.Ts)
