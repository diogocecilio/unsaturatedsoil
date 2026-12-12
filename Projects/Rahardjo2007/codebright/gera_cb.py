#!/usr/bin/env python3
"""Gera a entrada do CODE_BRIGHT (<raiz>_gen.dat, <raiz>_gri.dat e root.dat) para o transiente do Rahardjo et al. (2007)
nos modelos do NeoPZ (Projects/Rahardjo2007): (iii) so a agua, esqueleto rigido e ar passivo; (i) agua e ar ativo, com o
esqueleto rigido (no NeoPZ: modelo=i com E muito grande).

Tudo igual ao NeoPZ (o RainTransient do SlopeRandomFieldRefinement; as opcoes retencao=vg avg= nvg= e, no (i),
kra=mualem):
  - a malha do transiente do NeoPZ (~/projects/runs/rahardjo2007/malhas/m_transiente.csv): os mesmos nos, triangulos
    lineares (o p_w e o p_a do NeoPZ tambem sao lineares);
  - van Genuchten S_e = [1 + (alpha s)^n]^(-m), m = 1 - 1/n, S_wr = 0 (o equivalente ao Fredlund-Xing de cada solo, do
    relatorio/hidraulica.py) e k_rw = S_e^4 (o k_s Theta^4 do artigo); porosidade 0,45; agua com rho = 1000 kg/m3,
    mu = 1e-3 Pa s e K_w = 2,2e6 kPa;
  - no (i): o ar como gas ideal (M = 0,02895 kg/mol: 1,20 kg/m3 a 1 atm), mu_a = 1,8e-5 Pa s (mu_w/mu_a = 55,6) e
    k_ra de Mualem-van Genuchten (1 - S_e)^(1/2) [1 - S_e^(1/m)]^(2m) (o EMualemAir do NeoPZ); p_a = 0 (P_g = 1 atm) na
    superficie e sem fluxo de ar nos outros contornos; sem vapor; o ar dissolvido (lei de Henry) e opcional (o NeoPZ
    nao tem: o padrao e sem);
  - p_w inicial = gamma_w (nivel - y), com a succao limitada a 75 kPa; nivel = 15 + (40 - x) tan 7 graus; p_a = 0;
  - laterais (x = 0 e x = 70) abaixo do nivel inicial: p_w hidrostatica fixa (um tipo de contorno por no, gamma grande,
    valores nodais); base e laterais acima do nivel sem fluxo;
  - superficie: a chuva I por metro de superficie inclinada e, onde a agua empocaria, a face de percolacao (p_w = 0):
    o fluxo prescrito j_l = rho I mais o termo de vazamento com gamma negativo (so saida) em torno de P_l = P_g;
  - chuva de 24 h; o transiente ate 48 h, com passo fixo de 0,1 h (360 s), Euler implicito.
Os resultados saem no fim de cada intervalo de passo_saida horas (o .flavia.res do GiD; exporta_campos.py os passa
para o NeoPZ calcular o FS).

Uso: python3 gera_cb.py <pasta> [modelo=iii|i] [solo=f50] [I=<mm/h; padrao 1 k_s>] [avg=] [nvg=] [horas=48] [chuva=24]
     [passo_saida=6] [ar_dissolvido=0|1] [gama_sup=1e4] [gama_lat=1e4] [gama_gas=1e4] [dt=360]
"""
import math
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import reverse_cuthill_mckee

KS = {"f10": 1.e-4, "f50": 1.e-5, "f100": 1.e-6}  # k_s (m/s) dos solos do artigo
# o van Genuchten equivalente ao Fredlund-Xing (alpha em 1/kPa, n), do relatorio/hidraulica.py (ajuste de 0 a 75 kPa)
VG = {"f10": (0.17225, 1.3246), "f50": (0.04386, 1.2653), "f100": (0.02639, 1.2190)}
POROS, GAMMAW, KW = 0.45, 9.81, 2.2e6  # -, kN/m3, kPa
XCR, YCR, XPE, YPE, XFIM = 30., 30., 40., 20., 70.
SUCCAO_MAX = 75.  # kPa
MU, MU_A = 1.e-9, 1.8e-11  # MPa s (1e-3 e 1,8e-5 Pa s)
RHO = 1000.  # kg/m3
M_AR, R_GAS, T_C = 0.02895, 8.314, 20.


def nivel(x):
    return YPE - 5. + (XPE - x) * math.tan(math.radians(7.))


def opcoes(argv):
    op = {"modelo": "iii", "solo": "f50", "I": None, "avg": None, "nvg": None, "horas": 48., "passo_saida": 6.,
          "chuva": 24., "ar_dissolvido": 0., "gama_sup": 1.e4, "gama_lat": 1.e4, "gama_gas": 1.e4, "dt": 360.,
          "malha": os.path.expanduser("~/projects/runs/rahardjo2007/malhas/m_transiente.csv")}
    for a in argv:
        k, v = a.split("=", 1)
        if k not in op:
            sys.exit(f"opcao invalida: {a}")
        op[k] = v if k in ("solo", "malha", "modelo") else float(v)
    if op["modelo"] not in ("iii", "i") or op["solo"] not in KS:
        sys.exit("modelo=iii|i, solo=f10|f50|f100")
    if op["I"] is None:
        op["I"] = KS[op["solo"]] * 3.6e6
    if op["avg"] is None:
        op["avg"], op["nvg"] = VG[op["solo"]]
    return op


def malha(arq):
    """nos (sem repeticao) e triangulos (anti-horarios) da malha do transiente do NeoPZ"""
    t = np.loadtxt(arq, delimiter=",", skiprows=1)
    chave, nos, tri = {}, [], []
    for linha in t:
        idx = []
        for k in range(3):
            x, y = linha[2 * k], linha[2 * k + 1]
            c = (round(x, 6), round(y, 6))
            if c not in chave:
                chave[c] = len(nos)
                nos.append((x, y))
            idx.append(chave[c])
        tri.append(idx)
    nos, tri = np.array(nos), np.array(tri)
    a = nos[tri[:, 1]] - nos[tri[:, 0]]
    b = nos[tri[:, 2]] - nos[tri[:, 0]]
    neg = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] < 0.
    tri[neg] = tri[neg][:, [0, 2, 1]]
    return nos, tri


def na_superficie(x, y, tol=1.e-6):
    if x <= XCR + tol and abs(y - YCR) < tol:
        return True
    if XCR - tol <= x <= XPE + tol and abs((x - XCR) + (y - YCR)) < tol:
        return True
    return x >= XPE - tol and abs(y - YPE) < tol


def fmt(v):
    return f"{v: .16E}"


def par(t1, v1, t2="void", v2=0.):
    return f"  {t1:<22}{fmt(v1)} {t2:<22}{fmt(v2)}"


def lei(icl, nome, itycl, tits, vals):
    """uma lei constitutiva: ICL, nome, ITYCL e os 10 parametros em duas colunas"""
    linhas = [f"{icl:12d} {nome:<30}{itycl:d}"]
    for i in range(5):
        linhas.append(par(tits[i], vals[i], tits[i + 5], vals[i + 5]))
    return linhas


FLUX_TIT = [("-omega_wg(Kg-Kg)", "-surface_nbr"), ("-j_g(Kg-s)", "-Dj_g(Kg-s)"), ("-P_g(MPa)", "-DP_g(MPa)"),
            ("-gamma_g", "void"), ("-beta_g", "void"), ("-rho_g(Kg-m3)", "void"), ("-Solute", "void"),
            ("-omega_al(Kg-Kg)", "void"), ("-j_l(Kg-s)", "-Dj_l(Kg-s)"), ("-P_l(MPa)", "-DP_l(MPa)"),
            ("-gamma_l", "void"), ("-beta_l", "void"), ("-rho_l(Kg-m3)", "void"), ("-j_E(J-s)", "-Dj_E(J-s)"),
            ("-T(C)", "-DT(C)"), ("-gamma_E(J-s-C)", "void"), ("-lambda_E(1-s)", "void"), ("void", "void"),
            ("-delta", "void"), ("-index", "void")]


def fluxo(tipo, jl=0., pl=0., gama=0., indice=2., pg=0., gama_g=0., rho_g=0., omega_al=0.):
    """um tipo de contorno de fluxo (CardGroup 20): FL1..FL20 e FL21..FL40, os nao usados em zero. omega_al: a fracao
    de ar dissolvido da agua que entra (FL8)"""
    fl = [0.] * 40
    fl[2], fl[3], fl[5], fl[7] = pg, gama_g, rho_g, omega_al
    fl[8], fl[9], fl[10], fl[12], fl[19] = jl, pl, gama, RHO, indice
    return [f"{tipo:6d}"] + [par(FLUX_TIT[i][0], fl[i], FLUX_TIT[i][1], fl[20 + i]) for i in range(20)]


def main():
    pasta = sys.argv[1]
    op = opcoes(sys.argv[2:])
    ar = op["modelo"] == "i"
    ks, alfa, nvg = KS[op["solo"]], op["avg"], op["nvg"]
    raiz = f"{op['solo']}_I{op['I']:g}"
    os.makedirs(pasta, exist_ok=True)
    pg = 0.101325 if ar else 0.1  # MPa: 1 atm no (i) (o gas ideal do NeoPZ); no (iii) so a referencia
    rho_g = pg * 1.e6 * M_AR / (R_GAS * (273.15 + T_C))

    nos, tri = malha(op["malha"])
    # numeracao: Cuthill-McKee reverso (a banda conta para o LU do CODE_BRIGHT)
    n = len(nos)
    ii = tri[:, [0, 1, 2, 0, 1, 2]].ravel()
    jj = tri[:, [1, 2, 0, 2, 0, 1]].ravel()
    g = coo_matrix((np.ones(len(ii)), (ii, jj)), shape=(n, n)).tocsr()
    perm = reverse_cuthill_mckee(g, symmetric_mode=True)
    novo = np.empty(n, int)
    novo[perm] = np.arange(n)
    nos = nos[perm]
    tri = novo[tri]
    mxdifn = int(np.max(np.abs(tri[:, [0, 1, 2]] - tri[:, [1, 2, 0]])))
    mbandt = 2 * (mxdifn + 1) - 1

    # contornos: tipo 1 a superficie (chuva, face de percolacao e, no (i), p_a = 0), por metro de contorno; um tipo por
    # no lateral abaixo do nivel (p_w hidrostatica, valores nodais)
    tipos, lat = {}, []
    for k, (x, y) in enumerate(nos):
        if na_superficie(x, y):
            tipos.setdefault(k, []).append(1)
    for k, (x, y) in enumerate(nos):
        if (abs(x) < 1.e-6 or abs(x - XFIM) < 1.e-6) and y <= nivel(x) + 1.e-9:
            lat.append(k)
            tipos.setdefault(k, []).append(1 + len(lat))
    nflux = 1 + len(lat)
    pl0 = pg + np.maximum(GAMMAW * (nivel(nos[:, 0]) - nos[:, 1]), -SUCCAO_MAX) / 1000.  # MPa

    tf = np.arange(op["passo_saida"], op["horas"] + 1.e-9, op["passo_saida"])
    jchuva = RHO * op["I"] / 3.6e6  # kg/(m2 s): I (mm/h) em m/s vezes rho
    lam = 1. - 1. / nvg
    p0 = 1. / (alfa * 1000.)  # MPa
    k_int = ks * MU / (RHO * 9.81e-6)  # m2: k = k_s mu / (rho g), com mu em MPa s e rho g em MPa/m
    sigma0 = 0.03059 * math.exp(252.93 / (273.15 + T_C))  # a tensao superficial a 20 C (P = P0 sigma/sigma0 = P0)
    ndf = 2 if ar else 1

    def intervalo(t0, t1):
        return (" " + " ".join(fmt(v) for v in (t0 * 3600., op["dt"], 0., op["dt"], t1 * 3600., -1., -1., 0., 3600.)))

    # com o ar dissolvido, a agua que entra (chuva e laterais) traz o ar em equilibrio com a atmosfera (Henry com
    # H = 10000 MPa, o da lei 17): sem isso a agua sem ar das laterais derruba P_g na zona saturada
    omega = pg * M_AR / (1.e4 * 0.018) if (ar and op["ar_dissolvido"]) else 0.

    def superficie(jl):
        return fluxo(1, jl=jl, pl=pg, gama=-op["gama_sup"], indice=2., pg=pg if ar else 0.,
                     gama_g=op["gama_gas"] if ar else 0., rho_g=rho_g if ar else 0., omega_al=omega)

    gen = [f" Rahardjo2007_{raiz}_modelo_{op['modelo']}_VG", " -999",  # o -999 (formato livre) tem de caber em I5
           f"{n:12d}{len(tri):12d}{2:12d}{0:12d}{1:12d}{1:12d}",
           f"{mxdifn:12d}{mbandt:12d}{0:12d}{ndf:12d}{1:12d}{3:12d}",
           f"{0:12d}{nflux:12d}",
           f"{0:12d}{1:12d}{1 if ar else 0:12d}{0:12d}{0:12d}",
           f"{0:12d}{0:12d}{1:12d}{0 if (ar and op['ar_dissolvido']) else 1:12d}{-1:12d}{0:12d}{0:12d}{0:12d}",
           f"{0:12d}{0:12d}{0:12d}{0:12d}{0:12d}",
           " " + " ".join(fmt(v) for v in (1., 1., pg, T_C, pg)),
           intervalo(0., tf[0]),
           f"{1:12d}{100000:12d}{20:12d}{2:12d}{5000:12d}{0:12d}{0:12d}{1:12d}{0:12d}",
           # as tolerancias do Newton: correcao (MPa) ou residuo (kg/s); no (i), 1e-6 MPa (0,001 kPa): com 1e-7 o
           # Newton oscila onde o ar some (o nivel d'agua) e o passo cai a dezenas de segundos
           " " + " ".join(fmt(v) for v in ((1.e-6, 0., 1.e-8, 0.1) if ar else (1.e-7, 0., 1.e-9, 0.1)))]
    if ar:
        gen.append(" " + " ".join(fmt(v) for v in (1.e-6, 0., 1.e-11, 0.1)))
    gen += [f"{-1:12d}", " " + " ".join(fmt(v) for v in (0., -9.81))]
    # intervalo 1: materiais e contornos
    gen.append(intervalo(0., tf[0]) + f" ! Time_fin {tf[0] * 3600.:.1f}")
    gen.append(f"{1:12d}")
    gen += lei(6, "Retention_curve", 1, ["P0", "sigma0", "lambda", "Srl", "Sls", "a", "b", "void", "phi0", "void"],
               [p0, sigma0, lam, 0., 1., 0., 0., 0., 0., 0.])
    gen += lei(7, "Intrinsic_Permeab.", 1, ["k11O", "k22O", "k33O", "phi0", "phimin", "beta(arg._koz)", "osm_eff",
                                             "void", "void", "void"], [k_int, k_int, k_int, 0., 0., 0., 0., 0., 0., 0.])
    gen += lei(14, "Liquid_rel.permeab.", 6, ["void", "A", "lambda", "Srl", "Sls", "void", "void", "void", "void", "void"],
               [0., 1., 4., 0., 1., 0., 0., 0., 0., 0.])
    gen += lei(15, "Liquid_Phase_Prop.", 1, ["rhol0", "beta", "alpha", "gamma", "Pl0", "void", "void", "void", "void",
                                              "void"], [RHO, 1. / (KW / 1000.), 1.e-20, 0., pg, 0., 0., 0., 0., 0.])
    gen += lei(16, "Liquid_Phase_Prop.", 1, ["A", "B", "void", "void", "void", "void", "void", "void", "void", "void"],
               [MU, 0., 0., 0., 0., 0., 0., 0., 0., 0.])
    if ar:
        gen += lei(17, "Gas_Phase_Prop.", 1, ["void"] * 10, [0.] * 10)  # gas ideal, ar seco (M = 0,02895 kg/mol)
        gen += lei(18, "Gas_Phase_Prop.", 2, ["A", "B", "void", "void", "void", "void", "void", "void", "void", "void"],
                   [MU_A, 0., 0., 0., 0., 0., 0., 0., 0., 0.])
        gen += lei(19, "Gas_rel.permeab.", 12, ["void", "power", "lambda", "Srg", "Sgs", "void", "void", "void", "void",
                                                 "void"], [0., 0.5, lam, 0., 1., 0., 0., 0., 0., 0.])
    gen += [f"{'-1':>6}{'':40}!No more materials cons", f"{'-1':>6}{'':40}!No more materials"]
    gen += superficie(jchuva if op["chuva"] > 0. else 0.)
    for m, k in enumerate(lat):
        gen += fluxo(2 + m, pl=pl0[k], gama=op["gama_lat"], indice=1., omega_al=omega)
    gen.append(f"{'-1':>6}{'':40}!No more Flux conditions")
    for t0, t1 in zip(tf[:-1], tf[1:]):
        gen.append(intervalo(t0, t1) + f" ! Time_fin {t1 * 3600.:.1f}")
        gen.append(f"{'-1':>6}{'':40}!No more materials")
        if abs(t0 - op["chuva"]) < 1.e-9:  # o fim da chuva: a superficie fica so com a face de percolacao
            gen += superficie(0.)
        gen.append(f"{'-1':>6}{'':40}!No more Flux conditions")
    gen.append(f"{'-1':>6}{'':40}!End of problem")

    gri = [f"{0:12d}{0:12d}"]
    for k, (x, y) in enumerate(nos):
        tt = (tipos.get(k, []) + [0, 0, 0])[:3]
        gri.append(f"{k + 1:12d}{x:26.16f}{y:26.16f}{0:12d}{0:12d}{0:12d}{tt[0]:12d}{tt[1]:12d}{tt[2]:12d}")
    for e, (a, b, c) in enumerate(tri):
        gri.append(f"{e + 1:12d}{1:12d}{1:12d}{a + 1:12d}{b + 1:12d}{c + 1:12d} end")
    for k in range(n):
        gri.append(f"{k + 1:12d} {fmt(pl0[k])}" + (f" {fmt(pg)}" if ar else "") + " end")
    for e in range(len(tri)):
        gri.append(f"{e + 1:12d} {fmt(POROS)}" + "".join(f" {fmt(0.)}" for _ in range(14)) + " end")
    gri += [f"{0:12d} end", f"{0:12d} end", f"{0:12d}{0:12d} end", f"{0:12d}{0:12d} end", f"{0:12d} end",
            f"{0:12d} end",
            "".join(f"{v:12d}" for v in (0, 1, 1 if ar else 0, 0, 0, 0)),
            "".join(f"{v:12d}" for v in (0, 0, 0, 0, 0)),
            "".join(f"{v:12d}" for v in (0, 1, 0, 1, 1 if ar else 0)),
            "".join(f"{0:12d}" for _ in range(36)),
            "".join(f"{v:12d}" for v in (0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0)),
            "  end"]
    for nome, linhas in ((f"{raiz}_gen.dat", gen), (f"{raiz}_gri.dat", gri), ("root.dat", [raiz + " "])):
        with open(os.path.join(pasta, nome), "w", newline="\r\n") as f:
            f.write("\n".join(linhas) + "\n")
    # os nos (na numeracao do CODE_BRIGHT), o estado inicial e a pressao de referencia (p = (P - pg) 1000 kPa)
    np.savetxt(os.path.join(pasta, "nos.csv"), np.column_stack([np.arange(1, n + 1), nos, pl0, np.full(n, pg)]),
               delimiter=",", header="no,x,y,pl0_MPa,pg0_MPa", comments="",
               fmt=["%d", "%.10g", "%.10g", "%.10g", "%.10g"])
    print(f"{raiz} ({op['modelo']}): {n} nos, {len(tri)} triangulos, mxdifn {mxdifn}, {nflux} tipos de fluxo "
          f"({sum(1 for k in tipos if 1 in tipos[k])} nos na superficie, {len(lat)} laterais), P0 = {p0:.6g} MPa, "
          f"lambda = {lam:.6g}, k = {k_int:.6g} m2, j = {jchuva:.6g} kg/(m2 s), P_g = {pg} MPa"
          + (f", rho_g = {rho_g:.4f} kg/m3, ar dissolvido {'sim' if op['ar_dissolvido'] else 'nao'}" if ar else ""))


if __name__ == "__main__":
    main()
