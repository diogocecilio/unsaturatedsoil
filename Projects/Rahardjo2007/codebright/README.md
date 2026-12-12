# CODE_BRIGHT no Linux e a verificação do Rahardjo2007 (f50, 36 mm/h)

## Instalação (29/11/2026)

- **Pacote:** `~/Downloads/CB_2026_10.zip` (o problem type do GiD, com os executáveis de Windows), extraído em
  `~/programas/CODE_BRIGHT_2026_10.gid`.
- **Executáveis:** rodam pelo Wine 10 (`/usr/bin/wine`).
- **DLL que faltava:** o `CODE_BRIGHT.exe` precisa da `libiomp5md.dll` (runtime OpenMP da Intel), que não vem no zip.
  Ela foi tirada do pacote oficial `intel-openmp` do PyPI (roda `win_amd64`, versão 2026.2.1) e copiada para a pasta
  do problem type.
- **Afinidade:** o runtime da Intel chama `GetNumaNodeProcessorMaskEx`, que o Wine não tem. É preciso
  `KMP_AFFINITY=disabled`; sem isso o programa para com "OMP: Error #179".
- **`CODE_BRIGHT_2026_10.unix.bat`:** a versão Linux do `.bat`, criada na pasta do problem type. Ela renomeia os
  `a-*.dat`, roda o `Trans.exe` e o `CODE_BRIGHT.exe` pelo Wine e liga a variável acima. Com ela, o GiD
  (`/opt/gid-17.2.1`) roda o CODE_BRIGHT pelo "Calculate". Para carregar o problem type, use Data → Problem type →
  Load e escolha a pasta.
- **Manual:** o User's Guide de abril de 2026 está em `~/programas/CODE_BRIGHT_docs/CB_users_guide_2026.pdf`.
- **Rodar sem o GiD:** na pasta do caso, com `root.dat`, `<raiz>_gen.dat` e `<raiz>_gri.dat`, rodar
  `WINEDEBUG=-all KMP_AFFINITY=disabled wine ~/programas/CODE_BRIGHT_2026_10.gid/CODE_BRIGHT.exe`.

### O formato dos arquivos de entrada

Foi visto num caso de referência gerado pelo GiD em batch (`ref_gid.py`) e convertido pelo `Trans.exe`.

- **Formato livre:**
  - a linha 1 é o título e a linha 2 é ` -999`, que tem de caber em I5: com dois espaços antes, é lido como −99;
  - os arquivos têm fim de linha CRLF, inclusive o `root.dat`.
- **Card 9 e intervalos:** o card 9 e cada card de intervalo têm 9 valores: TIMEI, DTIME, TIME1, DTIMEC, TIMEF, ε
  (−1 = o geral), ITIME (−1 = o geral), frequência de escrita e FACTTIME.
- **Leis dos materiais:** cada lei é a linha "ICL título ITYCL" e 5 linhas de pares "nome valor nome valor".
- **Contornos de fluxo:** cada tipo é o número do tipo e 20 linhas de pares (FL1–FL20 e FL21–FL40). γ_l negativo dá
  a face de percolação, em que a água só sai. O índice 2 dá fluxo por metro de contorno; o índice 1, valores nodais.
- **`_gri.dat`:**
  - nós: "N x y" seguido de 3 tipos mecânicos e 3 tipos de fluxo;
  - elementos: "L material tipo n1 n2 n3 end" (o tipo 1 é o triângulo linear);
  - valores iniciais: "N P_l end" (nós omitidos são interpolados);
  - por elemento: "L porosidade + 14 valores end";
  - no fim, as opções de saída.
- **Zeros e padrões:** parâmetros com valor padrão que recebem 0 viram o padrão. Para zerar de verdade, use um valor
  pequeno, como 1e-20.

## Os scripts

- `gera_cb.py <pasta> [I=36] [solo=f50] [avg=] [nvg=] ...`: escreve a entrada do modelo (iii) do NeoPZ no CODE_BRIGHT.
  - **Malha:** a malha do transiente do NeoPZ, os mesmos 3550 nós e 6860 triângulos.
  - **Solo:** van Genuchten (α = 0,04386 1/kPa, n = 1,2653, o equivalente ao f50 do `hidraulica.py`), k_r = S_e⁴,
    porosidade 0,45, água com 1000 kg/m³, μ = 1e-3 Pa·s e K_w = 2,2e6 kPa.
  - **Estado inicial e laterais:** p_w inicial hidrostática com a sucção limitada a 75 kPa; as laterais abaixo do
    nível ficam com p_w fixa.
  - **Superfície:** a chuva por metro inclinado, com a face de percolação.
  - **Tempo:** dt = 360 s fixo; saída de 6 em 6 h até 48 h; a chuva dura 24 h.
- `compara.py <cb> <nz> <prefixo_nz>`: casa os nós e compara o p_w do CODE_BRIGHT com o dos campos do NeoPZ; grava
  os perfis verticais.
- `campos_cnd.py`, `ref_gid.py`: os auxiliares do caso de referência no GiD.

## Resultado: o modelo (iii) (`~/projects/runs/codebright_rahardjo`)

- **NeoPZ:** `Rahardjo2007 solo=f50 I=36 modelo=iii retencao=vg avg=0.04386 nvg=1.2653 so_transiente=1 tempos=6h
  campos=0,6,...,48` (218 s).
- **CODE_BRIGHT:** 483 passos, 2,8 iterações de Newton por passo, 29 s.
- **p_w nos 3550 nós** (p_w de −75 a 208 kPa):

  | t (h) | 6 | 12 | 18 | 24 | 30 | 36 | 42 | 48 |
  |---|---|---|---|---|---|---|---|---|
  | maior diferença (kPa) | 0,08 | 0,61 | 0,57 | 1,08 | 0,79 | 0,14 | 0,08 | 0,07 |
  | média quadrática (kPa) | 0,03 | 0,12 | 0,10 | 0,13 | 0,11 | 0,05 | 0,03 | 0,02 |

- **Nível d'água** na crista, no meio da face e no pé: iguais a menos de 7 cm.
- **Retenção:** |S_l do CODE_BRIGHT − VG(P_l)| ≤ 5,4·10⁻⁴.
- **Figura:** `compara_iii_vg_perfis.png`.

## A Fig. 8 com o CODE_BRIGHT (29/11/2026)

O FS e a maior p_a das 21 rodadas da Fig. 5, nos modelos (iii) e (i).
- **Hipóteses nos dois programas:** van Genuchten equivalente (`hidraulica.py`) e, no (i), k_ra de Mualem e esqueleto
  rígido. São as que o CODE_BRIGHT consegue reproduzir.
- **O (i) no CODE_BRIGHT** (`gera_cb.py modelo=i`):
  - ar como gás ideal (M = 0,02895 kg/mol), μ_a = 1,8e-5 Pa·s;
  - k_ra de van Genuchten–Mualem (ICL 19, ITYCL 12, potência 0,5 e λ = m), o `kra=mualem` do NeoPZ;
  - P_g = 1 atm na superfície e sem fluxo de ar nos outros contornos.
- **Ar dissolvido:** sem ele (`ar_dissolvido=0`), a equação do ar fica singular onde o solo satura. O CODE_BRIGHT não
  tem piso de k_ra; o NeoPZ usa 1e-4. Assim a rodada para em 12,8 h no f50 a 36 mm/h. Com ele (`ar_dissolvido=1`,
  Henry com H = 10⁴ MPa), a água que entra pelas laterais e pela chuva tem de trazer o ar em equilíbrio com a
  atmosfera (FL8 = P_g M_a/(H M_w) ≈ 1,6e-5). Sem isso, a água sem ar derruba P_g na zona saturada.
- **Tolerâncias do (i):** 1e-6 MPa. Com 1e-7, o Newton oscila no nível d'água, onde o ar some.
- `roda_cb.sh [processos]`: as 42 rodadas no PC, em `~/projects/runs/codebright_rahardjo/fig8/<modelo>_<solo>_I<I>/`.
  Os campos saem de 6 em 6 h em `campo_<t>h.csv` (`exporta_campos.py`). Cada rodada tem um limite de tempo
  (`TEMPO_CB`, 6 h). O (i) do f10 a 360 e 900 mm/h passa disso: na chuva, os passos ficam em 2 a 6 s. As duas foram
  cortadas em 27 e 25 h e refeitas com `TEMPO_CB=24h`. As outras 40 levaram de 1 min a 5 h.
- **O FS das pressões do CODE_BRIGHT:** a opção nova `externo=<prefixo>` do `Rahardjo2007`. Ela lê `<prefixo>_<t>h.csv`
  (x, y, p_w, p_a em kPa, os nós da malha do transiente) e roda o mesmo SRM. Conferida: com os campos do próprio NeoPZ,
  dá o mesmo FS que ele (2,09799 em 0 h e 1,02842 em 24 h no f50 a 36 mm/h).
- **No fermi:**
  - `casos_cb_vg.txt`: o NeoPZ com as mesmas hipóteses, FS de hora em hora;
  - `casos_cb_ext.txt`: o FS das pressões do CODE_BRIGHT, de 6 em 6 h, com os campos enviados para
    `/mnt/data/diogo/cb_campos`;
  - a saída vai para `/mnt/data/diogo/rahardjo2007_cb`, e o download é `cluster/baixar.sh cb`.
- **Figura:** `relatorio/codebright.py` faz `figs/cb_fig8.pdf`.
- **A maior p_a com ar livre** (coluna `pa_livre` do `Rahardjo2007`, nos dois modos, e `ar_livre()` do
  `codebright.py`): a maior p_a nos nós com S_a >= 0,1 % e fora das laterais. Onde não há ar (S_a ~ 0), o p_a é só a
  variável do sistema: o NeoPZ o espalha pela zona saturada pelo piso de k_ra; no CODE_BRIGHT, P_g é a pressão do ar
  dissolvido. No topo do trecho da lateral com p_w fixa, a p_w presa ao nível inicial dá p_a > p_w sem ar. Com esse
  critério, a maior p_a dos dois programas difere no máximo 0,1 kPa no f50 a 36 mm/h; sem ele, até 8,9 kPa.
- **O `.flavia.res`** às vezes cola o número do nó num valor negativo (`1870-0.52358E-04`). Os leitores
  (`exporta_campos.py`, `compara.py`, `relatorio/codebright.py`) separam os números por expressão regular.

## As escolhas do ar ativo (modelo i)

- **k_ra:** Mualem nos dois programas. O Brooks–Corey do relatório não existe no CODE_BRIGHT.
- **Esqueleto:** rígido. O CODE_BRIGHT roda sem mecânica, e o NeoPZ com E = 2e7 kPa.
- **Ar dissolvido:** ligado só no CODE_BRIGHT. É a única diferença de modelo que fica, e sem ele o CODE_BRIGHT não
  passa da saturação.
- **Resultados:** a comparação do f50 a 36 mm/h está no relatório, Seção 11.3. A Fig. 8 inteira está na Seção 11.4,
  e depende das rodadas do fermi.
