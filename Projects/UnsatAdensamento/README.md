# UnsatAdensamento: teste 5 (adensamento não saturado com ar ativo)

Verificação do modelo completo (u, p_w e p_a acoplados, ar ativo) contra uma solução exata. Os testes 4a e 4b
(`UnsatCoupled`) verificam só o limite saturado (Terzaghi e Mandel), e o 4d (Liakopoulos com ar ativo) é qualitativo.

## O problema

Coluna edométrica de 1 m, sem peso, no estado uniforme p_w = −50 kPa, p_a = 0. O estado inicial é o do
`RainTransient`: o geostático com as pressões congeladas e depois u = 0 com a tensão efetiva mantida.

- Em t = 0 entra no topo a carga Δσ de compressão.
- Topo drenado para a água (p_w = −50 kPa) e para o ar (p_a = 0); base e laterais sem fluxo.

Linearizado em torno do estado inicial, o sistema da Seção 8 de `docs/nao_saturado/formulacao` vira duas equações de
difusão acopladas, A ∂U/∂t = D ∂²U/∂y² com U = (Δp_w, Δp_a). É a estrutura de Fredlund e Hasan (1979), com os
coeficientes do modelo:

- os termos de armazenamento nΓ, nS/K_w e nS_a/p_abs;
- o acoplamento com o esqueleto, α²S_π χ_π/M, com M = λ + 2G;
- as condutâncias k_s k_rw/γ_w e k_s (μ_w/μ_a) k_ra/γ_w.

Os dois fluidos têm os mesmos contornos. Cada modo cos((2m − 1)πy/2H) é então um sistema 2 × 2 de equações ordinárias,
com solução exata exp(−l_m² t A⁻¹D), escrita pela fórmula de Sylvester. A resposta não drenada é A U₀ = α(S, S_a)Δσ/M.

| teste | o que é | critério | resultado |
|---|---|---|---|
| 5a | a série com S = 1 contra a de Terzaghi (`UnsatReference.h`) | < 10⁻¹⁰ | 3·10⁻¹⁶ |
| 5b | ar ativo com os parâmetros do modelo (i) da chuva (f50 do Rahardjo2007, χ = 1, E = 20 MPa, s₀ = 50 kPa); N = 80, Δt/4, Δσ = 0,25 kPa | máx. erro < 0,01 | p_w 0,0032; p_a 0,0046; recalque 0,0026 |
| 5c | χ = S_w (o padrão do material) e esqueleto mole (E = 1 MPa): acoplamento forte | máx. erro < 0,01 | p_w 0,0020; p_a 0,0045; recalque 0,0021 |
| 5d `[.lento]` | convergência em h (Δt/32) e em Δt (N = 160), e o efeito da amplitude da carga | — | `resultados/convergencia.csv` |

Erros máximos sobre os vértices e os instantes T = t c₂/H² de 0,002 a 1, divididos pela resposta não drenada. O erro do
recalque é dividido pela parcela de adensamento.

O teste 5d usa Δσ = 0,25 kPa e grava em `resultados/convergencia.csv`:

- **Em Δt** (N = 160), a ordem é 1,0 nos dois casos. No 5b o erro de p_a vai de 0,018 a 0,0091, 0,0046 e 0,0023.
- **Em h** (Δt/32), de N = 5 a 40:
  - no 5b o erro de p_w vai de 0,021 a 0,0065, 0,0019 e 0,0005 (ordem 1,7 a 1,9);
  - no 5c a ordem fica entre 1,3 e 1,5, porque o erro máximo inclui a camada-limite junto ao topo em T = 0,002.
- **Amplitude:** no 5b o erro não muda até Δσ = 16 kPa. No 5c o erro de p_a dobra com 4 kPa e chega a 0,041 com
  16 kPa: é o erro da linearização, com Δp da ordem de 9 kPa sobre a sucção de 50 kPa.

Os coeficientes de 5b, na mão e no código:
- Δp_w/Δσ = 0,0523 e Δp_a/Δσ = 0,0332 (não drenado);
- c₁ = 1,43·10⁻³ m²/s e c₂ = 1,79·10⁻⁴ m²/s, ou seja H²/c de 700 s e 5600 s.

O ar se dissipa primeiro e a água depois.

## Rodar

```sh
cd <build>/Projects/UnsatAdensamento
./UnsatAdensamento               # 5a, 5b e 5c (1 min 20 s)
./UnsatAdensamento "Teste 5d*"   # convergência (uns 17 min)
python3 <fonte>/Projects/UnsatAdensamento/plot_adensamento.py   # resultados/adensamento.pdf
```

Relatório: `relatorio/relatorio_unsat_adensamento.pdf` (`relatorio/gera.sh` refaz as figuras, as tabelas e o PDF a
partir de `resultados/`; a solução exata é refeita em Python e confere com a do C++).
