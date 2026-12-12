# LiakopoulosColumn: ensaio de drenagem de Liakopoulos, quadriláteros de 8 nós

Coluna de areia de 1 m, saturada e com p_w = 0 em t = 0 (fluxo permanente para baixo), que drena pela base por
gravidade, com ar passivo. É a Seção 4.1.3 do artigo, na configuração da Seção 4.1 de Callari e Abati (2009). O elemento
é o mesmo dos projetos `TerzaguiMandel` e `UnsaturatedConsolidation`: 8 nós para u, 4 para p_w e p_a (código comum em
`UnsatCommon/UnsatQ8.h`). O material é o `TPZMatUnsaturatedUPwPa`, sem alteração.

```
make LiakopoulosColumn
./LiakopoulosColumn          # os dois casos; CSVs em resultados/ (poucos segundos)
./LiakopoulosColumn estudo   # erro contra o número de elementos e a graduação (6 min), resultados/estudo.csv
./LiakopoulosColumn passo    # erro contra o passo de tempo, resultados/passo.csv
```

- **ensaio:** a areia do ensaio, comparada com os pontos medidos. A comparação é feita em
  `paper/scripts/fig_liako_q8.py`.
- **saturada:** a mesma coluna com S_w = k_rw = 1, comparada com a solução analítica (pressão, deslocamento e vazão).
- **Passos:** 1 s até 60 s, 5 s até 600 s, 10 s até 2000 s e 20 s até 7500 s (583 passos).
- **Coordenada:** nos resultados, z é a profundidade.

## A malha

Maior erro com elementos iguais, a melhor das sete graduações em quase todos os N (p_w sobre γ_w H, deslocamento sobre
γ_w H²/2(λ + 2G), vazão sobre k_s a partir de 299 s). A referência do ensaio é uma malha de 80 elementos, porque ele não
tem solução analítica:

| N | saturada | ensaio |
|---|---|---|
| 1 | 0,1078 | 0,0820 |
| 2 | 0,0260 | 0,0282 |
| 3 | 0,0113 | 0,0134 |
| **4** | **0,0065** | **0,0077** |
| 5 | 0,0042 | 0,0050 |
| 6 | 0,0035 | 0,0035 |
| 10 | 0,0033 | 0,0013 |

Critério: erro abaixo de 1%. O mínimo é **4 elementos iguais**, nos dois casos. Aqui não há vantagem em diminuir os
elementos perto da base drenada.

O passo de tempo muda o resultado do ensaio em no máximo 0,0005 (passos até 4 vezes menores, contra 16 vezes).

## Contra as medidas

| | este projeto | cálculo de Callari e Abati |
|---|---|---|
| vazão, média quadrática das diferenças (10⁻⁶ m/s) | 0,28 | 0,35 (até 5700 s) |
| a mesma, sem o primeiro ponto | 0,22 | 0,28 |
| p_w, média quadrática das diferenças (kPa) | 0,44 | 0,46 |

- **Primeiro ponto (7 s):** a vazão medida, 5,34·10⁻⁶ m/s, é maior que k_s = 4,41·10⁻⁶ m/s, a vazão inicial do modelo.
- **Malha:** a coluna de 320 triângulos do `LearningLiakopoulos` dá as mesmas diferenças (0,29 e 0,44).
- **Começo da drenagem:** nos primeiros 10 s a vazão calculada passa de k_s em até 0,5%, um efeito da malha grossa.
