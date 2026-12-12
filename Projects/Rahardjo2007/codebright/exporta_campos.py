#!/usr/bin/env python3
"""Passa campos de pressao para o modo externo= do Rahardjo2007 (o FS do NeoPZ com as pressoes de outro programa):
arquivos <prefixo>_<t>h.csv com x,y,pw,pa (kPa, relativas a atmosfera), um no da malha do transiente por linha.

  cb <pasta_cb> <prefixo>   do CODE_BRIGHT (gera_cb.py): o .flavia.res (Liq.Pres. e, no modelo i, Gas Pres.) em cada
                            instante gravado e o estado inicial (nos.csv) em t = 0; p = (P - P_g da referencia) 1000
  nz <campo.csv> <saida>    um campo do NeoPZ (<pre>_campo_<t>h.csv: os vertices de cada triangulo) numa lista de nos
"""
import os
import re
import sys

import numpy as np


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


def grava(arq, x, y, pw, pa):
    with open(arq, "w") as f:
        f.write("x,y,pw,pa\n")
        for a, b, c, d in zip(x, y, pw, pa):
            f.write(f"{a:.10g},{b:.10g},{c:.10g},{d:.10g}\n")


def cb(pasta, prefixo):
    raiz = open(os.path.join(pasta, "root.dat")).read().split()[0]
    nos = np.loadtxt(os.path.join(pasta, "nos.csv"), delimiter=",", skiprows=1)
    x, y, pl0 = nos[:, 1], nos[:, 2], nos[:, 3]
    pg0 = nos[:, 4] if nos.shape[1] > 4 else np.full(len(x), 0.1)  # nos.csv antigo (so o (iii)): P_g = 0,1 MPa
    pref = pg0[0]
    res = le_flavia(os.path.join(pasta, raiz + ".flavia.res"))
    pl, pg = res["Liq.Pres."], res.get("Gas Pres.")
    grava(f"{prefixo}_0h.csv", x, y, (pl0 - pref) * 1000., (pg0 - pref) * 1000.)
    n = 1
    for t in sorted(pl):
        if abs(t - round(t)) > 1.e-6 or t < 0.5:  # so os instantes inteiros (o primeiro passo, 0,1 h, fica de fora)
            continue
        pa = (pg[t] - pref) * 1000. if pg is not None else np.zeros_like(x)
        grava(f"{prefixo}_{round(t):d}h.csv", x, y, (pl[t] - pref) * 1000., pa)
        n += 1
    print(f"{n} instantes em {prefixo}_<t>h.csv")


def nz(campo, saida):
    d = np.loadtxt(campo, delimiter=",", skiprows=1)
    tem_pa = d.shape[1] >= 12
    nos = {}
    for linha in d:
        for k in range(3):
            c = (round(linha[3 * k], 6), round(linha[3 * k + 1], 6))
            nos[c] = (linha[3 * k + 2], linha[9 + k] if tem_pa else 0.)
    xy = np.array(list(nos.keys()))
    v = np.array(list(nos.values()))
    grava(saida, xy[:, 0], xy[:, 1], v[:, 0], v[:, 1])
    print(f"{len(nos)} nos em {saida}")


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("cb", "nz"):
        sys.exit(__doc__)
    (cb if sys.argv[1] == "cb" else nz)(sys.argv[2], sys.argv[3])
