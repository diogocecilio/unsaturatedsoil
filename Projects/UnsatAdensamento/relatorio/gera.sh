#!/bin/bash
# gera.sh: refaz o relatorio do teste 5 (relatorio_unsat_adensamento.tex): figuras, tabelas e numeros (gera_figuras.py, com
# os CSV de ../resultados, gravados pelos testes 5b, 5c e 5d) e o LaTeX em duas passadas. A capa leva a data e o commit
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
python3 -I gera_figuras.py
v="$(date +%d/%m/%Y), commit $(git rev-parse --short HEAD)$(git diff --quiet HEAD -- .. ':!relatorio/relatorio_unsat_adensamento.pdf' 2>/dev/null && [ -z "$(git ls-files --others --exclude-standard ..)" ] || echo +)"
for i in 1 2; do pdflatex -interaction=nonstopmode "\\def\\versao{$v}\\input{relatorio_unsat_adensamento.tex}" > /dev/null || true; done
grep -E "^!|undefined" relatorio_unsat_adensamento.log | head -20 || true
rm -f relatorio_unsat_adensamento.{aux,log,out,toc}
echo "pronto: relatorio_unsat_adensamento.pdf ($(pdfinfo relatorio_unsat_adensamento.pdf | awk '/Pages/ {print $2}') p.)"
