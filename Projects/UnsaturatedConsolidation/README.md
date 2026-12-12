# UnsaturatedConsolidation: adensamento não saturado com ar ativo, quadriláteros de 8 nós

Coluna de 1 m, sem peso, com p_w = −50 kPa e p_a = 0, carregada no topo (Δσ = 0,25 kPa) e drenada pelo topo para a
água e para o ar. É a Seção 4.1.2 do artigo. O elemento é o mesmo do projeto `TerzaguiMandel`: 8 nós para u, 4 para p_w
e p_a (código comum em `UnsatCommon/UnsatQ8.h`). O material é o `TPZMatUnsaturatedUPwPa`, sem alteração.

```
make UnsaturatedConsolidation
./UnsaturatedConsolidation          # os dois casos; CSVs em resultados/ (poucos segundos)
./UnsaturatedConsolidation estudo   # erro contra o número de elementos e a graduação, resultados/estudo.csv
./UnsaturatedConsolidation carga    # erro contra o valor da carga, resultados/carga.csv
```

- **Caso 1:** χ = 1, E = 20 MPa. **Caso 2:** χ = S_w, E = 1 MPa.
- **Referência:** solução em série das equações linearizadas em torno do estado inicial. Só vale para cargas pequenas.
- **Tempo:** T = c₂t/H², com c₂ o menor coeficiente de adensamento; passo ΔT = 10⁻³.

## A malha

Maior erro nos nós (água e ar sobre a resposta não drenada; deslocamento sobre o recalque do topo por adensamento), em
T = 0,02, 0,05, 0,1 e 0,5, com a melhor das sete graduações testadas:

| N | caso 1 | caso 2 |
|---|---|---|
| 1 | 0,1466 | 0,2494 |
| 2 | 0,0381 | 0,0654 |
| 3 | 0,0201 | 0,0304 |
| 4 | 0,0122 | 0,0164 |
| 5 | 0,0089 | 0,0106 |
| **6** | **0,0074** | **0,0089** |
| 8 | 0,0063 | 0,0071 |
| 10 | 0,0059 | 0,0068 |

Critério: erro abaixo de 1%. O mínimo que serve aos dois casos é **6 elementos**; com 5, o caso 2 fica em 1,06%. A
malha usada tem graduação 0,6 (último/primeiro comprimento), a mesma do `TerzaguiMandel`; com ela o erro é 0,0080 no
caso 1 e 0,0091 no caso 2.

Em T = 0,01 nenhuma malha testada (até 10 elementos) desce de 1% com ΔT = 10⁻³: ali o erro é do passo de tempo. Por
isso esse instante fica fora do critério.

## A carga

Maior erro com 6 elementos. O crescimento é o limite da linearização, não erro do modelo:

| Δσ (kPa) | caso 1 | caso 2 |
|---|---|---|
| 0,25 | 0,0080 | 0,0091 |
| 1 | 0,0080 | 0,0093 |
| 4 | 0,0082 | 0,0159 |
| 16 | 0,0102 | 0,0460 |
