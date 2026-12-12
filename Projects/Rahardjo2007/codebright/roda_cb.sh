#!/bin/bash
# roda_cb.sh [processos = 12]: as 21 rodadas da Fig. 5 do relatorio (3 solos x 7 intensidades, chuva de 24 h, ate 48 h)
# nos modelos (iii) e (i) do CODE_BRIGHT (gera_cb.py), cada uma em $CB_RUNS/fig8/<modelo>_<solo>_I<I>/, e os campos de
# p_w e p_a de 6 em 6 h para o FS do NeoPZ (campo_<t>h.csv, exporta_campos.py). No (i) o ar dissolvido fica ligado: sem
# ele a equacao do ar fica singular onde o solo satura (o CODE_BRIGHT nao tem piso de k_ra) e a rodada nao passa de 13 h
# no f50 a 36 mm/h. Feito: <pasta>/fim com o codigo de saida e o ultimo instante. Pode rodar de novo: pula os feitos.
# TEMPO_CB: o limite de cada rodada (o timeout; 6h). O (i) do f10 a 360 e 900 mm/h passa de 6 h (passos de 2 a 6 s
# na chuva): foi refeito com TEMPO_CB=24h.
set -uo pipefail
AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export AQUI
export RAIZ="${CB_RUNS:-$HOME/projects/runs/codebright_rahardjo}/fig8"
export CB="${CB_EXE:-$HOME/programas/CODE_BRIGHT_2026_10.gid/CODE_BRIGHT.exe}"
P="${1:-12}"
mkdir -p "$RAIZ"

casos() { # o (i) primeiro: e o mais demorado
    for m in i iii; do
        for I in 9 18 36 90 180 360 900; do echo "$m f10 $I"; done
        for I in 3.6 9 18 36 54 90 180; do echo "$m f50 $I"; done
        for I in 0.9 1.8 3.6 5.4 9 18 36; do echo "$m f100 $I"; done
    done
}

roda() {
    local m=$1 s=$2 I=$3
    local d="$RAIZ/${m}_${s}_I$I"
    [ -f "$d/fim" ] && return 0
    mkdir -p "$d"
    local extra=""
    [ "$m" = i ] && extra="ar_dissolvido=1"
    python3 "$AQUI/gera_cb.py" "$d" modelo="$m" solo="$s" I="$I" $extra > "$d/gera.log" 2>&1 || { echo "gera $?" > "$d/fim"; return 0; }
    local t0=$SECONDS rc=0
    (cd "$d" && WINEDEBUG=-all KMP_AFFINITY=disabled OMP_NUM_THREADS=1 timeout "${TEMPO_CB:-6h}" wine "$CB" > cb_stdout.txt 2>&1) || rc=$?
    python3 "$AQUI/exporta_campos.py" cb "$d" "$d/campo" > "$d/exporta.log" 2>&1
    local ultimo
    ultimo=$(tr -d '\r' < "$d/${s}_I${I}_gen.out" | grep 'Time step#' | tail -n 1 | awk '{print $5}')
    echo "$rc $ultimo $((SECONDS - t0))" > "$d/fim"
    echo "$(date '+%F %T') ${m}_${s}_I$I: codigo $rc, ultimo instante $ultimo s, $((SECONDS - t0)) s"
}
export -f roda

casos | xargs -P "$P" -L 1 bash -c 'roda "$0" "$1" "$2"'
echo "pronto: $RAIZ"
