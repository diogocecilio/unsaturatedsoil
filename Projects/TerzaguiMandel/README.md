# TerzaguiMandel: Terzaghi e Mandel com quadriláteros de 8 nós

Os dois problemas de adensamento saturado do artigo (testes 4a e 4b do `UnsatCoupled`, lá com triângulos T6/T3),
resolvidos com o elemento de 8 nós e o menor número de elementos.

```
make TerzaguiMandel
./TerzaguiMandel            # resolve os dois e grava os CSVs em resultados/
./TerzaguiMandel estudo     # erro contra o número de elementos (4 min), resultados/estudo.csv
python3 plot_terzagui_mandel.py   # resultados/terzagui_mandel.pdf
```

## O elemento

- **Geometria:** `TPZQuadraticQuad`, 8 nós; contornos com `TPZQuadraticLine`, 3 nós.
- **Deslocamento:** as 8 funções do elemento. A base de ordem 2 do NeoPZ tem 9 no quadrilátero; a do interior é
  retirada com `SetSideOrder(8, 1)`. A função de aresta que sobra, (1 − ξ²)(1 − η)/2, é a do nó do meio do lado.
- **p_w e p_a:** bilineares, nos 4 vértices, como no artigo (quadrático para u, linear para as pressões).
- **Código:** a malha e o espaço estão em `UnsatCommon/UnsatQ8.h`, comum ao projeto `UnsaturatedConsolidation`.
- **Integração:** 3 × 3 pontos. Com 2 × 2 o resultado é o mesmo.

O material é o `TPZMatUnsaturatedUPwPa` sem nenhuma alteração. O armazenamento concentrado só existe para triângulos;
com S_w = 1 ele não tem efeito.

## A malha

As duas soluções variam numa só direção, então basta uma fileira: um elemento na largura da coluna (Terzaghi) e um na
altura do bloco (Mandel). O que falta escolher é o número de elementos na fileira. Maior |p_w − exata|/p₀ nos vértices
e nos instantes T ≥ 0,05, com a melhor das oito graduações testadas:

| N | Terzaghi | Mandel |
|---|---|---|
| 1 | 0,2945 | 0,3665 |
| 2 | 0,0764 | 0,0854 |
| 3 | 0,0279 | 0,0319 |
| 4 | 0,0151 | 0,0167 |
| 5 | 0,0100 | 0,0110 |
| **6** | **0,0067** | **0,0074** |
| 7 | 0,0049 | 0,0059 |
| 8 | 0,0038 | 0,0052 |

Critério: erro abaixo de 1% de p₀. O mínimo é **6 elementos em cada problema**. Com 5, o Mandel passa de 1% em todas as
graduações e o Terzaghi fica no limite. A malha usada tem o último elemento (lado drenado) com 0,6 do comprimento do
primeiro, nos dois problemas.

## Resultados com 6 elementos

Mesmos parâmetros, passos de tempo e instantes do artigo. Maior |p_w − exata|/p₀ nos vértices:

| Terzaghi, T | 0,05 | 0,1 | 0,2 | 0,5 |
|---|---|---|---|---|
| 6 elementos de 8 nós | 0,0069 | 0,0076 | 0,0044 | 0,0001 |
| artigo, 80 triângulos | 0,0028 | 0,0014 | 0,0007 | 0,0007 |

| Mandel, T | 0,01 | 0,05 | 0,1 | 0,3 | 0,6 |
|---|---|---|---|---|---|
| 6 elementos de 8 nós | 0,0262 | 0,0074 | 0,0076 | 0,0035 | 0,0006 |
| artigo, 320 triângulos | 0,0277 | 0,0063 | 0,0034 | 0,0038 | 0,0024 |

- **T = 0,01 do Mandel:** fica fora do critério. São só 5 passos de tempo até lá, e com eles nenhuma malha desce de
  0,023, nem a de 320 triângulos. Com passos 5 vezes menores, 6 elementos ainda dão 0,022 (graduação 0,5) e só com
  8 elementos (graduação 0,2) o erro fica abaixo de 1%, nesse instante e nos demais.
- **Entre os vértices:** p_w é linear no elemento, e o erro ao longo da linha chega a 0,011 (Terzaghi) e 0,009 (Mandel,
  T ≥ 0,05).
- **Deslocamentos:** maior diferença da solução analítica de 0,0016 (Terzaghi, sobre qH/(λ + 2G)) e 0,0011 (Mandel,
  borda drenada e placa, sobre σ₀a/2G e σ₀b/2G). CSVs `terzaghi_desloc.csv` e `mandel_desloc.csv`.
- **Efeito Mandel-Cryer:** pico de 1,0819 em T = 0,068; a solução analítica dá 1,0763 em T = 0,064.
