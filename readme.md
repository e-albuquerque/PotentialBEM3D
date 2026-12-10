# POTENCIAL3D — Método dos Elementos de Contorno 3D para a Equação de Laplace com Elementos Quadráticos

[![Fortran](https://img.shields.io/badge/Language-Fortran%202008-734f96?logo=fortran)](https://fortran-lang.org/)
[![Python](https://img.shields.io/badge/Language-Python%203-3776ab?logo=python)](https://python.org/)
[![OpenMP](https://img.shields.io/badge/Parallel-OpenMP-blue)](https://www.openmp.org/)
[![LAPACK](https://img.shields.io/badge/Solver-LAPACK%20DGESV-orange)](https://netlib.org/lapack/)
[![Gmsh](https://img.shields.io/badge/Mesh-Gmsh%20%2F%20meshio-teal)](https://gmsh.info/)
[![License](https://img.shields.io/badge/License-MIT%20%2F%20Academic-green)]()

Este repositório apresenta uma implementação **didática e moderna em Fortran 2008 + OpenMP + LAPACK** do **Método dos Elementos de Contorno (MEC / BEM)** para **problemas estacionários tridimensionais de potencial (Equação de Laplace 3D)** — aplicável à condução de calor em regime permanente, eletrostática e escoamento potencial em meios porosos — empregando elementos isoparamétricos quadráticos de superfície (**quadrilátero Lagrangeano biquadrático de 9 nós `quad9`** e **triângulo quadrático de 6 nós `tri6`**).

O projeto foi concebido como material de ensino para cursos de graduação e pós-graduação em Método dos Elementos de Contorno, combinando um solver Fortran amplamente comentado em português com um pipeline completo em **Gmsh + Python** para geração de malha, pré-processamento, pós-processamento e validação analítica, inspirado na formulação clássica de elementos quadráticos 3D de:

> **Dominguez, J. (1993)**. *Boundary Elements in Dynamics*. Computational Mechanics Publications & Elsevier Applied Science, Southampton & Boston (Capítulos 2 e 3).
>
> **Brebbia, C. A.; Dominguez, J. (1992)**. *Boundary Elements: An Introductory Course*. 2nd ed., Computational Mechanics Publications & McGraw-Hill.

---

## Destaques da Arquitetura e Implementação

1. **Formulação Estacionária em Aritmética Real de Precisão Dupla (`real64`)**:
   - Precisão portátil de 64 bits via módulo intrínseco `iso_fortran_env` (`dp => real64`), operando integralmente com variáveis, matrizes de influência e condições de contorno escalares reais.
2. **Arquitetura Modular em Fortran 2008 ([`potencial3d.f90`](potencial3d.f90))**:
   - Código livre de blocos `COMMON`, tipagem implícita (`implicit none` em todos os módulos) e desvios `GO TO`, estruturado em sete módulos independentes:
     - `bem_constants`: precisão `real64`, constantes geométricas e tabelas de quadratura de Gauss–Legendre.
     - `bem_types`: tipos derivados (`bem_model_t`, `elem_gauss_data_t`) com alocação 100% dinâmica (`allocatable`) e rotina explícita de liberação de memória (`free_bem_model`).
     - `bem_geometry`: funções de forma quadráticas (`quad9` e `tri6`), vetores tangentes, vetor normal externo $\mathbf{n} = (\mathbf{t_1} \times \mathbf{t_2}) / \lVert \mathbf{t_1} \times \mathbf{t_2} \rVert$, Jacobiano superficial e pré-cálculo paralelo nos pontos de Gauss.
     - `bem_kernels`: solução fundamental estacionária 3D de Laplace ($u^{\ast}$ e $q^{\ast}$), integração regular de Gauss ($6 \times 6$ para `quad9` e $4 \times 4$ para `tri6`) e integração singular por subdivisão em subtriângulos com transformação polar / quadrilátero colapsado de **Lachat–Watson**.
     - `bem_assembly`: separação explícita entre a montagem paralela das matrizes de influência $[H]$ e $[G]$ (com cálculo indireto de $H_{ii}$ pela **condição de potencial constante**) e a aplicação das condições de contorno ($[H]\lbrace u \rbrace = [G]\lbrace q \rbrace \Rightarrow [A]\lbrace x \rbrace = \lbrace b \rbrace$).
     - `bem_solver`: bloco `interface` explícito para a rotina **`DGESV` do LAPACK** ($P A = L U$ com pivoteamento parcial e BLAS Nível 3) e verificação de diagnóstico `info`.
     - `bem_io_and_postproc`: abertura segura de arquivos via `newunit`, avaliação paralela do potencial em pontos internos ($c = 1$) e exportação detalhada (`.out` e `pot_flux.dat`).
3. **Paralelismo Multithread com OpenMP**:
   - Pré-cálculo paralelo da geometria nos pontos de quadratura de Gauss sobre os elementos de contorno.
   - Montagem paralela de $[H]$ e $[G]$ sobre os nós de colocação (`!$omp do schedule(dynamic)`) usando vetor acumulador privado por thread (`h_row`), evitando *race conditions*, bloqueios e *false sharing*.
   - Avaliação paralela do potencial nos pontos internos do domínio.
4. **Pipeline Integrado Gmsh + Python**:
   - Geração paramétrica de malha quadrática estruturada `quad9` no Gmsh ([`cube.geo`](cube.geo)).
   - Pré-processador ([`preproc.py`](preproc.py)) baseado em `meshio` com conversão automática da conectividade do Gmsh para a numeração anti-horária do MEC (`[0, 4, 1, 5, 2, 6, 3, 7, 8]`), geração de linha central de pontos internos e renderização 3D das faces físicas ([`cube_faces.png`](cube_faces.png)).
   - Pós-processador ([`posproc.py`](posproc.py)) com comparação direta frente à solução analítica exata da Equação de Laplace, cálculo de normas de erro relativo e geração do gráfico de validação ([`result_plot.png`](result_plot.png)).

![Fluxograma de Execução do POTENCIAL3D](diagrama_graphviz.png)

---

## Estrutura do Repositório

```text
potential3D/
├── potencial3d.f90       # Solver MEC 3D (Equação de Laplace) em Fortran 2008 + OpenMP + LAPACK
├── Makefile              # Compilação multiplataforma (mingw32-make no Windows / make no Linux)
├── cube.geo              # Geometria OpenCASCADE e malha transfinita quad9 no Gmsh
├── cube.msh              # Malha superficial quadrática 3D gerada pelo Gmsh
├── input_data.py         # Definição das condições de contorno estacionárias por face física
├── preproc.py            # Pré-processador: lê cube.msh, gera cube6b.dat e cube_faces.png
├── posproc.py            # Pós-processador: lê pot_flux.dat, valida erros e gera result_plot.png
├── flowchart.py          # Gerador Graphviz do fluxograma estacionário do solver
├── RunCodes.ipynb        # Notebook Jupyter interativo com teoria e execução passo a passo
├── cube6b.dat            # Arquivo de entrada do solver Fortran gerado por preproc.py
├── cube6b.out            # Relatório detalhado do MEC (nós, elementos, fluxos e pontos internos)
├── pot_flux.dat          # Tabela estruturada (compatível com numpy.loadtxt) de potencial e fluxo
├── diagrama_graphviz.png # Fluxograma linear do programa POTENCIAL3D
├── cube_faces.png        # Visualização 3D das faces físicas e pontos internos da malha
├── result_plot.png       # Comparação espacial e perfil de erro relativo: MEC 3D vs. Analítica
└── readme.md             # Documentação teórica e guia de uso do projeto
```

---

## Formulação Matemática (Equação de Laplace 3D)

### 1. Equação Governante e Condições de Contorno

Problemas estacionários de potencial escalar em um meio tridimensional homogêneo e isotrópico $\Omega \subset \mathbb{R}^{3}$, delimitado pela superfície fechada $\Gamma = \Gamma_u \cup \Gamma_q$ com vetor normal unitário externo $\mathbf{n}$, são governados pela **Equação de Laplace**:

$$
\nabla^{2} u(\mathbf{x}) = \frac{\partial^{2} u}{\partial x^{2}} + \frac{\partial^{2} u}{\partial y^{2}} + \frac{\partial^{2} u}{\partial z^{2}} = 0, \qquad \mathbf{x} \in \Omega
$$

sujeita às condições de contorno clássicas:

- **Dirichlet** (`bc_type = 0`): potencial escalar prescrito $u(\mathbf{x}) = \bar{u}(\mathbf{x})$ para $\mathbf{x} \in \Gamma_u$.
- **Neumann** (`bc_type = 1`): fluxo normal externo prescrito $q(\mathbf{x}) = \frac{\partial u}{\partial n}(\mathbf{x}) = \nabla u(\mathbf{x}) \cdot \mathbf{n}(\mathbf{x}) = \bar{q}(\mathbf{x})$ para $\mathbf{x} \in \Gamma_q$.

### 2. Equação Integral de Contorno e Solução Fundamental 3D

Aplicando a segunda identidade de Green entre o campo físico $u(\mathbf{x})$ e a solução fundamental de espaço livre $u^{\ast}(\boldsymbol{\xi}, \mathbf{x})$ (solução distribucional de $\nabla^{2} u^{\ast} + \delta(\mathbf{x} - \boldsymbol{\xi}) = 0$) e tomando o limite quando o ponto fonte $\boldsymbol{\xi}$ tende ao contorno $\Gamma$, obtém-se a **Equação Integral de Contorno (EIC)**:

$$
c(\boldsymbol{\xi}) u(\boldsymbol{\xi}) + \int_{\Gamma} q^{\ast}(\boldsymbol{\xi}, \mathbf{x}) u(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma(\mathbf{x}) = \int_{\Gamma} u^{\ast}(\boldsymbol{\xi}, \mathbf{x}) q(\mathbf{x}) \mspace{3mu} \mathrm{d}\Gamma(\mathbf{x})
$$

onde $c(\boldsymbol{\xi})$ é o coeficiente geométrico livre dependente do ângulo sólido interno em $\boldsymbol{\xi}$ ($c = 1/2$ em pontos suaves do contorno e $c = 1$ para pontos internos $\boldsymbol{\xi} \in \Omega$). Em três dimensões, o **potencial fundamental** e o **fluxo normal fundamental** de Laplace são dados por:

$$
u^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = \frac{1}{4\pi r}, \qquad q^{\ast}(\boldsymbol{\xi}, \mathbf{x}) = \frac{\partial u^{\ast}}{\partial n}(\boldsymbol{\xi}, \mathbf{x}) = -\frac{1}{4\pi r^{2}} \frac{\partial r}{\partial n}
$$

com distância euclidiana e derivada direcional normal definidas por:

$$
r = \lVert \mathbf{x} - \boldsymbol{\xi} \rVert, \qquad \frac{\partial r}{\partial n} = \frac{(\mathbf{x} - \boldsymbol{\xi}) \cdot \mathbf{n}(\mathbf{x})}{r}
$$

### 3. Discretização Isoparamétrica Quadrática (`quad9` e `tri6`)

O contorno $\Gamma$ é subdividido em $N_e$ elementos superficiais isoparamétricos quadráticos ($n_e = 9$ nós para quadriláteros Lagrangeanos `quad9` ou $n_e = 6$ nós para triângulos `tri6`), nos quais a geometria e os campos de contorno são interpolados pelas mesmas funções de forma $N_k(\xi_1, \xi_2)$:

$$
\mathbf{x}(\xi_1, \xi_2) = \sum_{k=1}^{n_e} N_k(\xi_1, \xi_2) \mathbf{x}^{(k)}, \qquad u(\xi_1, \xi_2) = \sum_{k=1}^{n_e} N_k(\xi_1, \xi_2) u^{(k)}, \qquad q(\xi_1, \xi_2) = \sum_{k=1}^{n_e} N_k(\xi_1, \xi_2) q^{(k)}
$$

Os vetores tangentes covariantes $\mathbf{t_1} = \partial \mathbf{x} / \partial \xi_1$ e $\mathbf{t_2} = \partial \mathbf{x} / \partial \xi_2$ fornecem o elemento diferencial de área $\mathrm{d}\Gamma = J \mspace{3mu} \mathrm{d}\xi_1 \mspace{3mu} \mathrm{d}\xi_2$ e a normal unitária externa:

$$
J(\xi_1, \xi_2) = \lVert \mathbf{t_1} \times \mathbf{t_2} \rVert, \qquad \mathbf{n}(\xi_1, \xi_2) = \frac{\mathbf{t_1} \times \mathbf{t_2}}{\lVert \mathbf{t_1} \times \mathbf{t_2} \rVert}
$$

### 4. Integração Regular, Regularização Singular de Lachat–Watson e Diagonal Indireta

- **Elementos regulares** ($\boldsymbol{\xi_i} \notin \Gamma_e$): integrados por quadratura produto de Gauss–Legendre ($6 \times 6 = 36$ pontos em `quad9` e $4 \times 4 = 16$ pontos em `tri6`), reutilizando coordenadas, normais e pesos pré-calculados em paralelo.
- **Elementos singulares** ($\boldsymbol{\xi_i} \in \Gamma_e$): o domínio intrínseco do elemento é particionado em subtriângulos irradiando a partir do nó singular (2 subtriângulos para vértices, 3 para nós de meio de aresta e 4 para o nó central em `quad9`; 1 ou 2 em `tri6`). Cada subtriângulo de área natural $A_{\triangle}$ é mapeado a partir do quadrado $[-1, 1]^{2}$ de coordenadas $(t_1, t_2)$ colapsando o lado $t_1 = -1$ sobre o vértice singular:

$$
\mathrm{d}\xi_1 \mspace{3mu} \mathrm{d}\xi_2 = \frac{1}{4} (t_1 + 1) A_{\triangle} \mspace{3mu} \mathrm{d}t_1 \mspace{3mu} \mathrm{d}t_2
$$

Como a distância física satisfaz $r = \mathcal{O}(t_1 + 1)$ na vizinhança do vértice singular, o Jacobiano polar $(t_1 + 1)$ **cancela analiticamente a singularidade fraca $1/r$** do núcleo $u^{\ast}$ na matriz $[G]$, além de suavizar completamente as integrais fora da diagonal de $[H]$ (nas quais $N_k = 0$ no nó singular, resultando em $N_k = \mathcal{O}(r)$ para os nós fora da diagonal).

- **Termos diagonais $H_{ii}$ pela condição de potencial constante**: aplicando um potencial uniforme $u(\mathbf{x}) = 1$ sobre todo um domínio limitado interno (para o qual $q = \partial u / \partial n = 0$ em todo $\Gamma$), o sistema discretizado $[H]\lbrace 1 \rbrace = \lbrace 0 \rbrace$ determina indiretamente cada coeficiente diagonal sem necessidade de calcular ângulos sólidos em arestas ou cantos:

$$
H_{ii} = -\sum_{j \neq i} H_{ij}
$$

Para domínios externos ilimitados, a integral sobre a fronteira no infinito acrescenta uma unidade à diagonal ($H_{ii} = 1 - \sum_{j \neq i} H_{ij}$).

### 5. Sistema Algébrico Linear e Avaliação em Pontos Internos

Reunindo as equações de colocação nos $N$ nós de contorno obtém-se $[H]\lbrace u \rbrace = [G]\lbrace q \rbrace$, onde $[H]$ possui dimensão $N \times N$ (potencial contínuo nos nós) e $[G]$ possui dimensão $N \times 9 \times N_e$ (tratando naturalmente a descontinuidade do fluxo normal em arestas e vértices). A imposição das condições de contorno reorganiza as colunas conhecidas e incógnitas no sistema linear denso real:

$$
[A]\lbrace x \rbrace = \lbrace b \rbrace
$$

resolvido via fatoração $P A = L U$ com pivoteamento parcial na sub-rotina **`DGESV` do LAPACK**. Uma vez conhecidos todos os valores de contorno $(u, q)$, como $c(\boldsymbol{\xi_p}) = 1$ no interior do domínio, o potencial em qualquer ponto interno $\boldsymbol{\xi_p} \in \Omega$ é avaliado explicitamente por quadratura direta sobre $\Gamma$:

$$
u(\boldsymbol{\xi_p}) = \sum_{e=1}^{N_e} \sum_{m=1}^{n_e} ( G_{pm, e} \mspace{3mu} q_{m, e} - H_{pm, e} \mspace{3mu} u_{j(m, e)} )
$$

---

## Pré-requisitos e Compilação

### Pré-requisitos
- **GFortran** (GCC com suporte a Fortran 2008 e OpenMP)
- **LAPACK & BLAS** (`-llapack -lblas`)
- **GNU Make** (`mingw32-make` no Windows MSYS2 UCRT64 ou `make` no Linux)
- **Graphviz** (`dot`, opcional para regenerar `diagrama_graphviz.png`)
- **Python 3.10+** com ambiente virtual `.venv` contendo `numpy`, `matplotlib`, `meshio`, `gmsh` e `graphviz`

#### Instalação das ferramentas no Windows (MSYS2 UCRT64):
```bash
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran \
          mingw-w64-ucrt-x86_64-lapack \
          mingw-w64-ucrt-x86_64-make \
          mingw-w64-ucrt-x86_64-graphviz
```

#### Instalação das ferramentas no Ubuntu / Debian:
```bash
sudo apt-get update
sudo apt-get install gfortran liblapack-dev libblas-dev make graphviz python3-venv
```

#### Configuração do Ambiente Virtual Python (`.venv`):
```powershell
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\pip install numpy matplotlib meshio gmsh graphviz
# Linux / macOS:
# ./.venv/bin/pip install numpy matplotlib meshio gmsh graphviz
```

### Compilação do Solver Fortran via `Makefile`

No Windows (com `mingw32-make`) ou Linux (com `make`):

```powershell
mingw32-make                 # Compilação otimizada com OpenMP + LAPACK (-std=f2008 -O3 -fopenmp)
mingw32-make debug           # Compilação de depuração (-fcheck=all -fbacktrace -ffpe-trap)
mingw32-make serial          # Compilação sequencial sem OpenMP (comparação didática de tempo)
mingw32-make clean           # Remove executável (potencial3d.exe) e arquivos .mod / .o
mingw32-make help            # Lista todos os alvos disponíveis no Makefile
```

---

## Problema Benchmark e Execução Completa

### Definição Física do Problema

Valida-se o código com o problema clássico estacionário de condução/potencial unidimensional em um domínio cúbico tridimensional $\Omega = [0, L]^{3}$ de aresta $L = 6\text{ m}$ (configurado em [`input_data.py`](input_data.py) e [`cube.geo`](cube.geo)):

- **Face com potencial prescrito (`sup5`, plano $y = 0\text{ m}$)**: $u = u_0 = 0$ (`type = 0`, Dirichlet).
- **Face com fluxo normal uniforme (`sup6`, plano $y = 6\text{ m}$)**: $q = q_0 = 50$ (`type = 1`, Neumann).
- **Quatro faces laterais isoladas (`sup1` em $z = 6\text{ m}$, `sup3` em $z = 0\text{ m}$, `sup2` em $x = 0\text{ m}$, `sup4` em $x = 6\text{ m}$)**: $q = 0$ (`type = 1`, Neumann).
- **Discretização da malha ([`cube.msh`](cube.msh))**:
  - **54** elementos quadráticos Lagrangeanos de 9 nós (`quad9`, malha $3 \times 3 = 9$ elementos por face).
  - **218** nós de colocação no contorno.
  - **9** pontos internos ao longo do eixo central $(3, y, 3)\text{ m}$ para $y \in [1.0, 5.0]\text{ m}$ (espaçados de $0.5\text{ m}$).

A solução analítica exata da Equação de Laplace $\nabla^{2} u = 0$ em $\Omega$ é linear ao longo da coordenada $y$:

$$
u(x, y, z) = q_0 y = 50 y, \qquad q(y = 6) = +50, \qquad q(y = 0) = -50, \qquad q_{\mathrm{lat}} = 0
$$

### Passo a Passo de Execução

#### 1. Geração da Malha Gmsh e Pré-processamento
```powershell
.\.venv\Scripts\python -c "import gmsh; gmsh.initialize(); gmsh.open('cube.geo'); gmsh.model.mesh.generate(2); gmsh.write('cube.msh'); gmsh.finalize()"
.\.venv\Scripts\python flowchart.py
.\.venv\Scripts\python preproc.py
```

![Malha 3D de Elementos Quadráticos quad9 e Pontos Internos](cube_faces.png)

#### 2. Execução do Solver Paralelo `POTENCIAL3D`
```powershell
mingw32-make run             # Executa utilizando todas as threads OpenMP disponíveis
mingw32-make run THREADS=4   # Executa fixando 4 threads OpenMP
```

Também é possível informar nomes personalizados de arquivos diretamente na linha de comando:
```powershell
.\potencial3d.exe cube6b.dat cube6b.out pot_flux.dat
```

#### 3. Pós-processamento e Comparação Analítica
```powershell
.\.venv\Scripts\python posproc.py
```

---

## Resultados de Validação Numérica

Em uma CPU de 8 threads OpenMP, a montagem paralela das matrizes $[H]$ e $[G]$, a fatoração LU via `DGESV` ($218 \times 218$) e a avaliação nos pontos internos completam-se em **~0,02–0,04 s** sem nenhum *warning* de compilação (`-std=f2008 -Wall -Wextra`).

| Grandeza Avaliada | Valor MEC 3D | Solução Analítica Exata | Erro Relativo Máximo (%) |
| :--- | :---: | :---: | :---: |
| Potencial em $y = 1.0\text{ m}$ (contorno / interno) | `50.00010` / `50.00002` | `50.00000` | `0.00090 %` / `0.00003 %` |
| Potencial em $y = 3.0\text{ m}$ (centro do cubo) | `149.99981` | `150.00000` | `0.00012 %` |
| Potencial em $y = 5.0\text{ m}$ (contorno / interno) | `249.99956` / `249.99340` | `250.00000` | `0.00031 %` / `0.00264 %` |
| Potencial em $y = 6.0\text{ m}$ (face com fluxo $q_0 = 50$) | `299.99973` | `300.00000` | `0.00029 %` |
| Fluxo normal de reação em $y = 0\text{ m}$ (`sup5`, 49 nós) | `-49.99974` (médio) | `-50.00000` | `0.00272 %` |
| Norma global $L_2$ do potencial ($218 + 9$ pontos) | — | — | `0.00028 %` |

![Comparação Espacial e Erro Relativo Pontual: MEC 3D vs. Solução Analítica](result_plot.png)

Todos os erros relativos no contorno, nos pontos internos e nas reações de fluxo situam-se na faixa de `0.0001%` a `0.0027%` ($10^{-4}$ % a $2.7 \times 10^{-3}$ %, **muito abaixo do limiar de `0.01%`**), confirmando a exatidão da integração singular polar de Lachat–Watson, da avaliação indireta dos termos diagonais $H_{ii}$ pela condição de potencial constante e do solver `DGESV`.

---

## Referências Bibliográficas

- **Brebbia, C. A.; Telles, J. C. F.; Wrobel, L. C.** (1984). *Boundary Element Techniques: Theory and Applications in Engineering*. Springer-Verlag, Berlin & New York.
- **Brebbia, C. A.; Dominguez, J.** (1992). *Boundary Elements: An Introductory Course*. 2nd ed., Computational Mechanics Publications & McGraw-Hill.
- **Dominguez, J.** (1993). *Boundary Elements in Dynamics*. Computational Mechanics Publications & Elsevier Applied Science. ISBN: 1-85312-258-0.
- **Lachat, J. C.; Watson, J. O.** (1976). Effective numerical treatment of boundary integral equations: A formulation for three-dimensional elastostatics. *International Journal for Numerical Methods in Engineering*, 10(5), 991–1005.
