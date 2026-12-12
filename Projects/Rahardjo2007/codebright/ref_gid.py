"""Gera o Tcl de um caso de referencia minimo no GiD (quadrado 1 x 1, balanco de agua, leis do solo, fluxo com face de
percolacao no topo, outro tipo na esquerda, p_l inicial, dois intervalos) para ver o formato que o Trans.exe escreve."""
import sys
from campos_cnd import campos
PT = "/home/diogo/programas/CODE_BRIGHT_2026_10.gid"
CND = PT + "/CODE_BRIGHT_2026_10.cnd"
out = sys.argv[1]

def lista(nome, troca):
    vals = []
    for q, v in campos(CND, nome):
        chave = q.split("#CB#")[0]
        vals.append(str(troca.get(chave, v)))
    return "{" + " ".join("{%s}" % v for v in vals) + "}"

topo = {"Prescribed_liquid_flow_[kg/s]": 0.01, "Prescribed_liquid_pressure_[MPa]": 0.1, "Gamma_for_liquid": -1.e4,
        "Prescribed_liquid_density_[kg/m^3]": 1000.}
esq = {"Prescribed_liquid_pressure_[MPa]": 0.12, "Gamma_for_liquid": 1.e4, "Prescribed_liquid_density_[kg/m^3]": 1000.}
topo2 = dict(topo, **{"Prescribed_liquid_flow_[kg/s]": 0.0})
ini = {"_Pl_[MPa]": 0.05}
tcl = f"""
GiD_Process Mescape Geometry Create Line 0,0 1,0 1,1 0,1 Close escape
GiD_Process Mescape Geometry Create NurbsSurface 1 2 3 4 escape escape
GiD_AccessValue set gendata "_Mass_balance_of_water_(unknow_liquid_pressure_Pl)" 1
GiD_AccessValue set gendata "_Vapour_into_gas_phase" "_Not_allowed"
GiD_AccessValue set gendata "_Dissolved_air_into_liquid_phase" "_Not_allowed"
GiD_AccessValue set gendata "_Output_points_" "Nodes"
GiD_AccessValue set gendata "_Writing_frequency_" 100000
GiD_AccessValue set gendata "_Time_step_control_(see_manual)" 0
GiD_AccessValue set material Soil "_Retention_Curve(ITYCL,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10)" "#N# 11 1 0.0228 0.07249 0.2097 0 1 0 0 0 0 0"
GiD_AccessValue set material Soil "_Intrinsic_Permeability(ITYCL,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10)" "#N# 11 1 1.0194e-12 1.0194e-12 1.0194e-12 0 0 0 0 0 0 0"
GiD_AccessValue set material Soil "_Liquid_Phase_Relative_Permeability(ITYCL,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10)" "#N# 11 6 0 1 4 0 1 0 0 0 0 0"
GiD_AccessValue set material Soil "_Liquid_Phase_Density(ITYCL,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10)" "#N# 11 1 1000 4.545e-4 1e-20 0 0.1 0 0 0 0 0"
GiD_AccessValue set material Soil "_Liquid_Phase_Viscosity(ITYCL,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10)" "#N# 11 1 1e-9 0 0 0 0 0 0 0 0 0"
GiD_AssignData material Soil surfaces 1
GiD_AccessValue set intvdata "Units_of_time_discretization" "Seconds"
GiD_AccessValue set intvdata "Initial_Time_(interval_starts)" 0
GiD_AccessValue set intvdata "Initial_Time_Step" 360
GiD_AccessValue set intvdata "Final_Time_(interval_ends)" 21600
GiD_AccessValue set intvdata "Maximum_Time_Step" 360
GiD_AssignData condition Line_Flux_B.C. lines {lista("Line_Flux_B.C.", topo)} 3
GiD_AssignData condition Line_Flux_B.C. lines {lista("Line_Flux_B.C.", esq)} 4
GiD_AssignData condition Surface_Initial_unknowns surfaces {lista("Surface_Initial_unknowns", ini)} 1
GiD_IntervalData create 1 copyconditions
GiD_IntervalData set 2
GiD_AccessValue set intvdata "Units_of_time_discretization" "Seconds"
GiD_AccessValue set intvdata "Initial_Time_(interval_starts)" 21600
GiD_AccessValue set intvdata "Initial_Time_Step" 360
GiD_AccessValue set intvdata "Final_Time_(interval_ends)" 43200
GiD_AccessValue set intvdata "Maximum_Time_Step" 360
GiD_UnAssignData condition Line_Flux_B.C. lines 3
GiD_AssignData condition Line_Flux_B.C. lines {lista("Line_Flux_B.C.", topo2)} 3
set f [open {out}/info.txt w]
puts $f "intervals [GiD_Info intvdata num]"
puts $f "gendata water [GiD_AccessValue get gendata _Mass_balance_of_water_(unknow_liquid_pressure_Pl)]"
puts $f "mat [GiD_AccessValue get material Soil _Retention_Curve(ITYCL,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10)]"
close $f
GiD_Process Mescape Meshing Generate 0.5 escape
GiD_Process Mescape Files SaveAs {out}/ref escape
GiD_Process Mescape Utilities Calculate escape
"""
open(out + "/ref.tcl", "w").write(tcl)
open(out + "/ref.bch", "w").write(
    f"Mescape Data Defaults ProblemType yes {PT} escape\n"
    f"*****TCL if {{[catch {{source {out}/ref.tcl}} err]}} {{set f [open {out}/err.txt w]; puts $f $err; "
    f"puts $f $::errorInfo; close $f}}\nMescape Quit\n")
