# Capítulo 1 — Treliças

> **Curso de Mecânica Computacional**
> Engenharia Civil — Último Semestre de Graduação

---

## Sumário

1. [Introdução e Tópicos do Curso](#1-introdução-e-tópicos-do-curso)
2. [Revisão: o Elemento de Treliça](#2-revisão-o-elemento-de-treliça)
   - 2.1 [Cinemática do Elemento](#21-cinemática-do-elemento)
   - 2.2 [Tensões e Potência dos Esforços Internos](#22-tensões-e-potência-dos-esforços-internos)
   - 2.3 [Elasticidade e Lei Constitutiva](#23-elasticidade-e-lei-constitutiva)
3. [Formulação Vetorial do Elemento](#3-formulação-vetorial-do-elemento)
   - 3.1 [Vetores de Posição e Deslocamento](#31-vetores-de-posição-e-deslocamento)
   - 3.2 [Derivada Temporal do Vetor Unitário](#32-derivada-temporal-do-vetor-unitário)
   - 3.3 [Vetores do Elemento e Força Interna](#33-vetores-do-elemento-e-força-interna)
   - 3.4 [Taxa de Variação da Força Interna — Matriz de Rigidez Tangente](#34-taxa-de-variação-da-força-interna--matriz-de-rigidez-tangente)
4. [Formulação Vetorial da Estrutura](#4-formulação-vetorial-da-estrutura)
   - 4.1 [Tabela de Conectividade e Matriz Booleana](#41-tabela-de-conectividade-e-matriz-booleana)
   - 4.2 [Potência Interna da Estrutura e Vetor de Esforços Internos](#42-potência-interna-da-estrutura-e-vetor-de-esforços-internos)
   - 4.3 [Equilíbrio Nodal e da Estrutura](#43-equilíbrio-nodal-e-da-estrutura)
   - 4.4 [Problema Estático e Cadeia de Cálculo](#44-problema-estático-e-cadeia-de-cálculo)
5. [Implementação em Fortran](#5-implementação-em-fortran)
6. [Resumo das Equações Principais](#6-resumo-das-equações-principais)

---

## 1. Introdução e Tópicos do Curso

Este curso aborda a **mecânica computacional de treliças** utilizando uma formulação geometricamente exata, ou seja, **não são introduzidas aproximações cinemáticas**. Isso significa que a teoria é válida para grandes deslocamentos e grandes deformações, ao contrário do que é usual em cursos introdutórios de estruturas.

Os tópicos cobertos ao longo do curso são:

| # | Tópico |
|---|--------|
| 1 | Revisão: o elemento de treliça |
| 2 | Estática de Treliças |
| 3 | Dinâmica de Treliças |
| 4 | Estabilidade de Treliças |

> **Observação importante:** A teoria aqui apresentada é **geometricamente exata** — nenhuma aproximação é feita na cinemática. Isso contrasta com a análise linear clássica, onde se assume que os deslocamentos são pequenos o suficiente para que a geometria deformada coincida com a geometria de referência.

---

## 2. Revisão: o Elemento de Treliça

### 2.1 Cinemática do Elemento

Um elemento de treliça é uma barra que resiste apenas a esforços axiais (tração ou compressão), sem resistência a flexão ou cisalhamento. Isso decorre da hipótese de que as extremidades são articuladas (rótulas).

#### Configurações

Consideram-se duas configurações do elemento:

```
Configuração de Referência (r)          Configuração Atual/Deformada
        A^r                                        A
       /                                          /  N
      / ℓ^r                                      / ℓ
     /                                          /
```

- **Configuração de referência:** área $A^r$, comprimento $\ell^r$, volume $V^r = A^r \ell^r$
- **Configuração atual (deformada):** área $A$, comprimento $\ell$, volume $V = A \ell$; $N$ é a força axial (positiva em tração)

#### Medidas de Deformação

**Por que precisamos de medidas de deformação?** Porque a tensão em um material depende de como ele se deformou, e não de como se moveu como corpo rígido. As medidas abaixo quantificam exclusivamente a deformação do elemento.

**Estiramento** (*stretch*): razão entre o comprimento atual e o de referência.

$$\boxed{\lambda = \frac{\ell}{\ell^r}} \tag{1}$$

> O estiramento $\lambda = 1$ indica que o elemento não se deformou; $\lambda > 1$ indica alongamento; $\lambda < 1$ indica encurtamento.

**Alongamento linear** (deformação de engenharia):

$$\boxed{\varepsilon = \lambda - 1 = \frac{\ell - \ell^r}{\ell^r}} \tag{2}$$

> Esta é exatamente a deformação de engenharia clássica $\varepsilon = \Delta\ell / \ell^r$. Para pequenas deformações ela coincide com a deformação logarítmica.

**Taxa de alongamento** (derivada temporal de $\varepsilon$):

$$\boxed{\dot{\varepsilon} = \ell^{r^{-1}} \dot{\ell} = \frac{\dot{\ell}}{\ell^r}} \tag{3}$$

A derivada temporal de $\lambda$ é:
$$\dot{\lambda} = \frac{\dot{\ell}}{\ell^r}$$

portanto $\dot{\varepsilon} = \dot{\lambda}$.

> **Por que usar derivadas temporais?** Nas formulações incrementais e dinâmicas, as equações de equilíbrio são escritas em termos de taxas (derivadas no tempo). Isso permite linearizar as equações não-lineares em cada passo de tempo ou iteração.

---

### 2.2 Tensões e Potência dos Esforços Internos

#### Tensões

Existem duas definições de tensão axial:

**Tensão Nominal** (referida à área de referência):

$$\boxed{\sigma = \frac{N}{A^r}} \tag{4}$$

**Tensão de Cauchy** (referida à área atual, tensão "verdadeira"):

$$\boxed{\sigma_c = \frac{N}{A}} \tag{5}$$

> **Qual usar?** A tensão nominal é conveniente na formulação Lagrangiana (referenciada à configuração original), pois $A^r$ é constante. A tensão de Cauchy é a tensão física real, usada em critérios de resistência. Para materiais quase-incompressíveis ou com grandes mudanças de área, a diferença é significativa.

#### Potência dos Esforços Internos

A **potência dos esforços internos** é o trabalho por unidade de tempo realizado pelas tensões internas:

$$\boxed{P_{\text{int}} = N \dot{\ell}} \tag{6}$$

> **Dedução:** A força axial $N$ realiza trabalho quando o comprimento $\ell$ varia. A taxa de trabalho é $P = F \cdot v$, e aqui $v = \dot{\ell}$.

**Potência por unidade de volume de referência:**

$$p_{\text{int}} = \frac{1}{V^r} P_{\text{int}} = \frac{N}{A^r} \cdot \frac{\dot{\ell}}{\ell^r} = \sigma \dot{\varepsilon} \tag{7}$$

> Esta expressão $p_{\text{int}} = \sigma \dot{\varepsilon}$ é o produto **tensão nominal × taxa de deformação** e é o ponto de partida para o Princípio dos Trabalhos Virtuais.

**Trabalho dos Esforços Internos** (integral no tempo):

$$W_{\text{int}} = \int_{t_1}^{t_2} P_{\text{int}} \, dt \tag{8}$$

**Trabalho das Tensões** (por unidade de volume de referência):

$$w_{\sigma} = \int_{t_1}^{t_2} p_{\text{int}} \, dt \tag{9}$$

#### Taxa de Tensionamento

$$\boxed{\dot{\sigma} = \frac{\dot{N}}{A^r} = A^{r^{-1}} \dot{N}} \tag{10}$$

#### Potencial das Tensões

Para um material **elástico**, existe uma função potencial $\hat{\psi}(\varepsilon)$ tal que:

$$\boxed{\sigma = \frac{\partial \psi}{\partial \varepsilon}} \tag{11}$$

A derivada temporal do potencial é:

$$\dot{\psi} = \frac{\partial \psi}{\partial \varepsilon} \dot{\varepsilon} = \sigma \dot{\varepsilon} \tag{12}$$

> **Por que isso é importante?** A existência do potencial elástico garante que o trabalho realizado pelo material é conservado, ou seja, ao voltar ao estado inicial, nenhuma energia é dissipada. Isso é a definição de elasticidade.

**Módulo tangente de rigidez:**

$$\boxed{\mathcal{D} = \frac{\partial \sigma}{\partial \varepsilon} = \frac{\partial^2 \psi}{\partial \varepsilon^2}} \tag{13}$$

> $\mathcal{D}$ é o equivalente unidimensional do tensor constitutivo (tensor de elasticidade). Ele relaciona incrementos de tensão a incrementos de deformação: $d\sigma = \mathcal{D} \, d\varepsilon$.

---

### 2.3 Elasticidade e Lei Constitutiva

#### Elasticidade Geral

Para um material elástico, a tensão é uma função exclusiva da deformação:

$$\sigma = \hat{\sigma}(\varepsilon)$$

O potencial existe e é dado por:

$$\psi = \int_0^{\varepsilon} \hat{\sigma}(\eta) \, d\eta \tag{14}$$

tal que $\sigma = \partial\psi/\partial\varepsilon$.

#### Elasticidade Linear

Para materiais com resposta linear (Lei de Hooke generalizada), com tensão inicial $\sigma_0$:

$$\sigma = E \varepsilon + \sigma_0 \tag{15}$$

onde $\sigma_0$ é a **tensão inicial** (pré-tensão), satisfazendo $\sigma = \sigma_0$ quando $\varepsilon = 0$.

**Caso sem tensão inicial** ($\sigma_0 = 0$):

$$\boxed{\sigma = E \varepsilon} \tag{16}$$

$$\boxed{\psi = \frac{1}{2} E \varepsilon^2} \tag{17}$$

$$\boxed{\mathcal{D} = E} \tag{18}$$

> Aqui $E$ é o módulo de elasticidade longitudinal (módulo de Young). Para o aço, $E \approx 200$ GPa; para o concreto, $E \approx 30$ GPa.

> **Nota:** Embora a lei constitutiva seja linear ($\sigma = E\varepsilon$), a relação entre deformação e deslocamentos nodais pode ser não-linear para grandes deslocamentos. Esse é exatamente o caso da formulação geometricamente exata aqui estudada.

---

## 3. Formulação Vetorial do Elemento

### 3.1 Vetores de Posição e Deslocamento

Adota-se um sistema de coordenadas cartesianas com versores $\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$. Um elemento de treliça possui dois nós: nó 1 e nó 2.

```
              2 (nó 2 — atual)
             /
      ℓ^r  / ℓ
           /  e
   1(ref) /→
         1 (nó 1 — atual)
```

**Vetor posição do nó $I$** na configuração atual:

$$\mathbf{x}_I \in \mathbb{R}^{n_{sd}} \quad (n_{sd} = 2 \text{ ou } 3)$$

**Vetor deslocamento do nó $I$:**

$$\boxed{\mathbf{u}_I = \mathbf{x}_I - \mathbf{x}_I^r} \tag{19}$$

**Vetor diretor atual** (do nó 1 ao nó 2):

$$\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1 \tag{20}$$

**Comprimento atual ao quadrado:**

$$\ell^2 = \boldsymbol{\ell} \cdot \boldsymbol{\ell} = \boldsymbol{\ell}^T \boldsymbol{\ell} \tag{21}$$

**Vetor unitário na direção atual:**

$$\boxed{\mathbf{e} = \ell^{-1} \boldsymbol{\ell}} \tag{22}$$

> O vetor $\mathbf{e}$ aponta do nó 1 para o nó 2 na configuração deformada. Ele define a direção axial do elemento, que muda conforme a estrutura se deforma — daí a natureza geometricamente não-linear do problema.

---

### 3.2 Derivada Temporal do Vetor Unitário

A derivada temporal de $\mathbf{e}$ é necessária para obter a taxa de deformação em termos das velocidades nodais.

**Derivando** $\mathbf{e} = \ell^{-1} \boldsymbol{\ell}$:

$$\dot{\mathbf{e}} = \ell^{-1} \dot{\boldsymbol{\ell}} - \ell^{-2} \dot{\ell} \boldsymbol{\ell}$$

**Taxa de variação do comprimento:** de $\ell^2 = \boldsymbol{\ell} \cdot \boldsymbol{\ell}$, derivando:

$$2 \ell \dot{\ell} = 2 \boldsymbol{\ell} \cdot \dot{\boldsymbol{\ell}} \implies \dot{\ell} = \ell^{-1} \boldsymbol{\ell} \cdot \dot{\boldsymbol{\ell}} = \mathbf{e} \cdot \dot{\boldsymbol{\ell}} \tag{23}$$

Substituindo:

$$\dot{\mathbf{e}} = \ell^{-1} \left[ \dot{\boldsymbol{\ell}} - (\mathbf{e} \cdot \dot{\boldsymbol{\ell}}) \mathbf{e} \right] \tag{24}$$

Em forma tensorial compacta:

$$\boxed{\dot{\mathbf{e}} = \ell^{-1} \left[ \mathbf{I} - \mathbf{e} \otimes \mathbf{e} \right] \dot{\boldsymbol{\ell}}} \tag{25}$$

onde $(\mathbf{e} \otimes \mathbf{e})\dot{\boldsymbol{\ell}} = (\mathbf{e} \cdot \dot{\boldsymbol{\ell}})\mathbf{e}$ e $\mathbf{I}$ é o tensor identidade.

> **Interpretação geométrica:** O tensor $(\mathbf{I} - \mathbf{e} \otimes \mathbf{e})$ é o **projetor ortogonal** ao vetor $\mathbf{e}$. Ele extrai apenas a componente de $\dot{\boldsymbol{\ell}}$ perpendicular à direção axial — que é justamente a que faz $\mathbf{e}$ girar.

> **Nota:** $\mathbf{I} - \mathbf{e} \otimes \mathbf{e} = \mathbf{I} - \mathbf{e}\mathbf{e}^T$ (notação matricial equivalente).

---

### 3.3 Vetores do Elemento e Força Interna

#### Vetores Nodais do Elemento

Agrupam-se as posições e deslocamentos dos dois nós em vetores de elemento:

$$\mathbf{x}_e^r = \begin{bmatrix} \mathbf{x}_1^r \\ \mathbf{x}_2^r \end{bmatrix}, \qquad \mathbf{x}_e = \begin{bmatrix} \mathbf{x}_1 \\ \mathbf{x}_2 \end{bmatrix} \tag{26}$$

$$\mathbf{u}_e = \begin{bmatrix} \mathbf{u}_1 \\ \mathbf{u}_2 \end{bmatrix} = \boldsymbol{\rho} \quad \text{(vetor de deslocamentos nodais do elemento } e\text{)} \tag{27}$$

> A notação $\boldsymbol{\rho}$ é frequentemente usada para o vetor de graus de liberdade do elemento.

#### Operador de Diferença

O vetor diretor pode ser escrito como:

$$\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1 = \boldsymbol{\Phi} \, \mathbf{x}_e \tag{28}$$

onde $\boldsymbol{\Phi} = \begin{bmatrix} -\mathbf{I} & \mathbf{I} \end{bmatrix}$ é o **operador de diferença** nodal.

Derivando no tempo:

$$\dot{\boldsymbol{\ell}} = \boldsymbol{\Phi} \, \dot{\mathbf{u}}_e = \boldsymbol{\Phi} \, \dot{\boldsymbol{\rho}} \tag{29}$$

A taxa de comprimento fica:

$$\dot{\ell} = \mathbf{e}^T \dot{\boldsymbol{\ell}} = \mathbf{e}^T \boldsymbol{\Phi} \dot{\boldsymbol{\rho}} \tag{30}$$

#### Vetor de Força Interna do Elemento

```
         RM              RM
   -Ne ←●─────────────────●→ Ne
        nó 1    e →      nó 2
```

O vetor de forças internas do elemento $e$, agindo nos seus dois nós, é:

$$\mathbf{P}_e = \mathbf{R}_e = \begin{bmatrix} -N\mathbf{e} \\ N\mathbf{e} \end{bmatrix} = N \boldsymbol{\Phi}^T \mathbf{e} \tag{31}$$

> **Física:** $N$ é a força axial no elemento. No nó 1, a reação interna é $-N\mathbf{e}$ (aponta para fora do elemento se $N > 0$); no nó 2, é $+N\mathbf{e}$. O sinal de $N$ define tração ($N > 0$) ou compressão ($N < 0$).

**Potência dos Esforços Internos do elemento:**

$$P_{\text{int}} = N \dot{\ell} = \mathbf{P}_e \cdot \dot{\mathbf{u}}_e \tag{32}$$

**Demonstração:**

$$P_{\text{int}} = N \mathbf{e}^T \boldsymbol{\Phi} \dot{\boldsymbol{\rho}} = (N \boldsymbol{\Phi}^T \mathbf{e})^T \dot{\boldsymbol{\rho}} = \mathbf{P}_e^T \dot{\boldsymbol{\rho}} = \mathbf{P}_e \cdot \dot{\mathbf{u}}_e \tag{33}$$

> Esta equivalência é fundamental: a potência pode ser calculada tanto como $N\dot{\ell}$ (escalar, grandeza do elemento) quanto como $\mathbf{P}_e \cdot \dot{\mathbf{u}}_e$ (produto de vetores nodais). A segunda forma é a base do Método dos Elementos Finitos.

---

### 3.4 Taxa de Variação da Força Interna — Matriz de Rigidez Tangente

A **matriz de rigidez tangente** do elemento relaciona a taxa de variação das forças internas com a taxa de variação dos deslocamentos nodais. Ela é a pedra angular do método incremental de Newton-Raphson.

**Expressão da força interna:**

$$\mathbf{P} = A^r \sigma \boldsymbol{\Phi}^T \mathbf{e} \tag{34}$$

**Derivando no tempo:**

$$\dot{\mathbf{P}} = A^r \dot{\sigma} \boldsymbol{\Phi}^T \mathbf{e} + A^r \sigma \boldsymbol{\Phi}^T \dot{\mathbf{e}} \tag{35}$$

Substituindo as expressões intermediárias:

$$\dot{\mathbf{e}} = \ell^{-1}(\mathbf{I} - \mathbf{e}\mathbf{e}^T)\dot{\boldsymbol{\ell}}, \quad \dot{\boldsymbol{\ell}} = \boldsymbol{\Phi}\dot{\boldsymbol{\rho}}, \quad \dot{\sigma} = \mathcal{D}\dot{\varepsilon}, \quad \dot{\varepsilon} = \ell^{r^{-1}}\dot{\ell}, \quad \dot{\ell} = \mathbf{e}^T\boldsymbol{\Phi}\dot{\boldsymbol{\rho}}$$

obtém-se:

$$\dot{\mathbf{P}} = A^r \mathcal{D} \ell^{r^{-1}} \boldsymbol{\Phi}^T \mathbf{e} \mathbf{e}^T \boldsymbol{\Phi} \dot{\boldsymbol{\rho}} + A^r \sigma \ell^{-1} \boldsymbol{\Phi}^T (\mathbf{I} - \mathbf{e}\mathbf{e}^T) \boldsymbol{\Phi} \dot{\boldsymbol{\rho}} \tag{36}$$

Portanto:

$$\boxed{\dot{\mathbf{P}} = \mathbf{k}_e \dot{\boldsymbol{\rho}} \qquad \text{ou} \qquad \dot{\mathbf{R}}_e = \mathbf{k}_e \dot{\mathbf{u}}_e} \tag{37}$$

com a **matriz de rigidez tangente do elemento**:

$$\boxed{\mathbf{k}_e = \underbrace{A^r \mathcal{D} \ell^{r^{-1}} \boldsymbol{\Phi}^T \mathbf{e} \mathbf{e}^T \boldsymbol{\Phi}}_{\mathbf{k}_e^m} + \underbrace{A^r \sigma \ell^{-1} \boldsymbol{\Phi}^T (\mathbf{I} - \mathbf{e}\mathbf{e}^T) \boldsymbol{\Phi}}_{\mathbf{k}_e^g}} \tag{38}$$

#### Decomposição da Rigidez Tangente

A matriz $\mathbf{k}_e$ se decompõe em duas partes com significados físicos distintos:

$$\mathbf{k}_e = \mathbf{k}_e^m + \mathbf{k}_e^g \tag{39}$$

**Parte material** $\mathbf{k}_e^m$: depende do módulo de elasticidade tangente $\mathcal{D}$ e da deformação atual. Representa a rigidez que o material oferece ao ser deformado axialmente.

$$\mathbf{k}_e^m = A^r \mathcal{D} \, \ell^{r^{-1}} \boldsymbol{\Phi}^T \mathbf{e} \mathbf{e}^T \boldsymbol{\Phi} = \begin{bmatrix} \mathbf{k}^m & -\mathbf{k}^m \\ -\mathbf{k}^m & \mathbf{k}^m \end{bmatrix} \tag{40}$$

**Parte geométrica** $\mathbf{k}_e^g$: depende da força axial atual $N = A^r \sigma$ e da geometria corrente. Representa o efeito da força axial sobre a rigidez à flexão (efeito P-delta em análise linear). É responsável pelos fenômenos de flambagem.

$$\mathbf{k}_e^g = A^r \sigma \, \ell^{-1} \boldsymbol{\Phi}^T (\mathbf{I} - \mathbf{e}\mathbf{e}^T) \boldsymbol{\Phi} = \begin{bmatrix} \mathbf{k}^g & -\mathbf{k}^g \\ -\mathbf{k}^g & \mathbf{k}^g \end{bmatrix} \tag{41}$$

onde:

$$\mathbf{k}^m = V^r \mathcal{D} \, \ell^{r^{-2}} (\mathbf{e} \otimes \mathbf{e}) \tag{42}$$

$$\mathbf{k}^g = N \ell^{-1} (\mathbf{I} - \mathbf{e} \otimes \mathbf{e}) \tag{43}$$

> **Interpretação física de $\mathbf{k}^g$:** Quando uma barra está tracionada ($N > 0$), ela adquire rigidez transversal — como uma corda esticada. Quando está comprimida ($N < 0$), a rigidez transversal é negativa, o que pode levar à instabilidade (flambagem). Esse efeito é capturado pela parcela $\mathbf{k}^g$.

A rigidez tangente implica:

$$\frac{\partial \mathbf{P}}{\partial \boldsymbol{\rho}} = \mathbf{k}_e \tag{44}$$

#### Potência Virtual Interna e Trabalho Virtual Externo

O **princípio dos trabalhos virtuais** é o fundamento da formulação fraca (variacional) do equilíbrio.

**Potência virtual interna:**

$$\delta P_{\text{int}} = N \, \delta\ell \tag{45}$$

**Trabalho virtual externo:**

$$\delta W_{\text{int}} = N \, \delta\ell \tag{46}$$

**Expressões vetoriais:**

$$\delta P_{\text{int}} = \mathbf{P} \cdot \delta\boldsymbol{\rho} \tag{47}$$

$$\delta W_{\text{ext}} = \mathbf{P} \cdot \delta\boldsymbol{\rho} \tag{48}$$

> **Por que os trabalhos virtuais?** A igualdade $\delta W_{\text{int}} = \delta W_{\text{ext}}$ para todo deslocamento virtual admissível equivale exatamente às equações de equilíbrio. Essa formulação é mais robusta do que a forma forte para construir aproximações numéricas.

---

## 4. Formulação Vetorial da Estrutura

Agora passa-se do elemento isolado para a estrutura completa, com $N_{\text{nós}}$ nós e $N_{\text{el}}$ elementos.

### 4.1 Tabela de Conectividade e Matriz Booleana

#### Exemplo: Treliça com 5 nós e 6 elementos

```
         5
        /|\
       / | \
      /  |  \
  R3 3---+---4 R4
     |\ (4)/|
     | \  / |
  (1)|  \/  |(3)
     |(2)/\ |
     | /    \|
  R1 1       2 R2
```

**Tabela de Conectividade** (define a topologia da malha):

| Elemento | Nó 1 | Nó 2 |
|----------|------|------|
| 1        | 1    | 3    |
| 2        | 1    | 4    |
| 3        | 2    | 4    |
| 4        | 3    | 4    |
| 5        | 3    | 5    |
| 6        | 5    | 4    |

#### Vetor Global de Deslocamentos

Agrupa os vetores de deslocamento de todos os nós:

$$\mathbf{r} = \begin{bmatrix} \mathbf{u}_1 \\ \mathbf{u}_2 \\ \mathbf{u}_3 \\ \mathbf{u}_4 \\ \mathbf{u}_5 \end{bmatrix} \tag{49}$$

#### Vetor Global de Forças Externas

$$\mathbf{R}_{\text{ext}} = \begin{bmatrix} \mathbf{R}_1 \\ \mathbf{R}_2 \\ \mathbf{R}_3 \\ \mathbf{R}_4 \\ \mathbf{R}_5 \end{bmatrix} \tag{50}$$

**Potência dos Esforços Externos:**

$$P_{\text{ext}} = \mathbf{R}_{\text{ext}} \cdot \dot{\mathbf{r}} = \mathbf{R}_{\text{ext}}^T \dot{\mathbf{r}} \tag{51}$$

#### Matriz Booleana de Conectividade

A matriz $\mathbf{A}_e$ **extrai** do vetor global $\mathbf{r}$ os deslocamentos nodais do elemento $e$:

$$\mathbf{u}_e = \mathbf{A}_e \, \mathbf{r} \qquad \text{ou} \qquad \boldsymbol{\rho} = \mathbf{A}_e \, \mathbf{r} \tag{52}$$

Para o **elemento 3** (nós 2 e 4), em um problema 2D ($n_{sd} = 2$):

$$\mathbf{A}_e = \begin{bmatrix}
\mathbf{0} & \mathbf{I} & \mathbf{0} & \mathbf{0} & \mathbf{0} \\
\mathbf{0} & \mathbf{0} & \mathbf{0} & \mathbf{I} & \mathbf{0}
\end{bmatrix}_{(2n_{sd}) \times (N_{\text{nós}} \cdot n_{sd})} \tag{53}$$

> **Papel da matriz $\mathbf{A}_e$:** Ela "monta" e "desmonta" a estrutura. No sentido direto $\boldsymbol{\rho} = \mathbf{A}_e \mathbf{r}$, extrai os graus de liberdade do elemento. No sentido transposto $\mathbf{A}_e^T$, espalha as forças do elemento de volta ao vetor global — isso é o que se faz na **montagem** da matriz de rigidez global.

---

### 4.2 Potência Interna da Estrutura e Vetor de Esforços Internos

#### Potência Interna Total

A potência interna da estrutura é a soma das potências de todos os elementos:

$$P_{\text{int}} = \sum_{e=1}^{N_{\text{el}}} \mathbf{R}_e \cdot \dot{\mathbf{u}}_e = \sum_{e=1}^{N_{\text{el}}} \mathbf{P}_e^T \dot{\boldsymbol{\rho}}_e \tag{54}$$

Usando $\dot{\mathbf{u}}_e = \mathbf{A}_e \dot{\mathbf{r}}$:

$$P_{\text{int}} = \sum_{e=1}^{N_{\text{el}}} (\mathbf{A}_e^T \mathbf{P}_e)^T \cdot \dot{\mathbf{r}} = \mathbf{R}_{\text{int}} \cdot \dot{\mathbf{r}} = \mathbf{R}_{\text{int}}^T \dot{\mathbf{r}} \tag{55}$$

#### Vetor de Esforços Internos da Estrutura

$$\boxed{\mathbf{R}_{\text{int}} = \sum_{e=1}^{N_{\text{el}}} \mathbf{A}_e^T \mathbf{R}_e = \sum_{e=1}^{N_{\text{el}}} \mathbf{A}_e^T \mathbf{P}_e} \tag{56}$$

> **Esta equação é o coração do MEF:** ela transforma as forças internas de cada elemento no vetor global de forças internas, através da operação de montagem $\mathbf{A}_e^T$. Na prática computacional, essa operação é feita sem construir $\mathbf{A}_e$ explicitamente — utiliza-se a tabela de conectividade para saber em quais posições do vetor global as contribuições de cada elemento devem ser acumuladas.

---

### 4.3 Equilíbrio Nodal e da Estrutura

#### Equilíbrio do Nó $i$

Para cada nó $i$, as forças externas aplicadas $\mathbf{R}_{\text{ext},i}$ devem ser equilibradas pelas forças internas $\mathbf{R}_{\text{int},i}$ transmitidas pelos elementos que chegam ao nó:

```
         ↑ R_ext,i
         |
    ←────(i)────→   (forças internas de todos os elementos conectados)
         |
         ↑
```

$$\mathbf{R}_{\text{ext},i} = \mathbf{R}_{\text{int},i} \tag{57}$$

**Vetor de Resíduos Nodais:**

$$\mathbf{R}_i = \mathbf{R}_{\text{ext},i} - \mathbf{R}_{\text{int},i} = \mathbf{0} \tag{58}$$

**Equilíbrio por Trabalhos Virtuais:**

$$\mathbf{R}_i \cdot \delta\mathbf{u}_i = 0 \qquad \forall \, \delta\mathbf{u}_i \tag{59}$$

#### Equilíbrio Global da Estrutura

Reunindo o equilíbrio de todos os nós:

$$\boxed{\mathbf{R} = \mathbf{R}_{\text{ext}} - \mathbf{R}_{\text{int}} = \mathbf{0}} \tag{60}$$

**Formulação por Trabalhos Virtuais:**

$$\delta W = \mathbf{R} \cdot \delta\mathbf{r} = 0 \qquad \forall \, \delta\mathbf{r} \tag{61}$$

ou equivalentemente:

$$\delta W = \sum_{i=1}^{N_{\text{nós}}} \delta W_i = 0 \qquad \forall \, \delta\mathbf{u}_i \tag{62}$$

> **Formulação forte vs. fraca:** A equação $\mathbf{R}(\mathbf{r}) = \mathbf{0}$ é a forma forte (equilíbrio pontual em cada nó). A equação $\mathbf{R} \cdot \delta\mathbf{r} = 0 \; \forall \delta\mathbf{r}$ é a forma fraca (Princípio dos Trabalhos Virtuais). Para elementos finitos, ambas são equivalentes quando os deslocamentos são nodais (sem aproximação interna).

---

### 4.4 Problema Estático e Cadeia de Cálculo

Para um material elástico, as grandezas dependem apenas da configuração atual:

$$\sigma = \hat{\sigma}(\varepsilon), \qquad \varepsilon = \hat{\varepsilon}(\mathbf{r}), \qquad \mathbf{R}_{\text{int}} = \hat{\mathbf{R}}_{\text{int}}(\mathbf{r})$$

O problema estático é: **dado $\mathbf{R}_{\text{ext}}$, resolver**

$$\boxed{\mathbf{R}(\mathbf{r}) = \mathbf{R}_{\text{ext}} - \mathbf{R}_{\text{int}}(\mathbf{r}) = \mathbf{0}} \tag{63}$$

**e obter o vetor de deslocamentos nodais $\mathbf{r}$.**

#### Cadeia de Pós-Processamento

Uma vez obtido $\mathbf{r}$, calculam-se as deformações e tensões **nos elementos** pela cadeia:

$$\mathbf{r} \xrightarrow{\text{elem. }e} \varepsilon_e \xrightarrow{\text{lei constitutiva}} \sigma_e \tag{64}$$

Para o elemento $e$:
1. Extrair deslocamentos: $\boldsymbol{\rho} = \mathbf{A}_e \mathbf{r}$
2. Calcular posições atuais: $\mathbf{x}_{1,2} = \mathbf{x}_{1,2}^r + \mathbf{u}_{1,2}$
3. Calcular $\boldsymbol{\ell}$, $\ell$, $\varepsilon = \ell/\ell^r - 1$
4. Calcular $\sigma = E\varepsilon$ (ou lei constitutiva geral)
5. Calcular $N = A^r \sigma$

> **Este é o fluxo típico de um código de elementos finitos:** resolver o sistema não-linear para $\mathbf{r}$, depois percorrer os elementos para calcular deformações e tensões. Note que a equação (63) é não-linear em $\mathbf{r}$ (pois $\mathbf{R}_{\text{int}}$ depende da geometria deformada), sendo resolvida iterativamente pelo método de Newton-Raphson.

---

## 5. Implementação em Fortran

A seguir, apresenta-se uma implementação comentada dos núcleos computacionais do elemento de treliça em **Fortran 90/95**, linguagem largamente utilizada em engenharia estrutural de alto desempenho.

### 5.1 Módulo de Dados

```fortran
module trelica_dados
  implicit none

  integer, parameter :: dp = kind(1.0d0)  ! dupla precisão

  ! Parâmetros da estrutura
  integer  :: nnos    ! número de nós
  integer  :: nel     ! número de elementos
  integer  :: nsd     ! número de dimensões espaciais (2 ou 3)
  integer  :: ndof    ! graus de liberdade totais = nnos * nsd

  ! Arrays globais
  real(dp), allocatable :: xr(:,:)    ! coordenadas de referência (nsd x nnos)
  real(dp), allocatable :: r(:)       ! deslocamentos nodais globais (ndof)
  real(dp), allocatable :: Rext(:)    ! forças externas globais (ndof)
  real(dp), allocatable :: Rint(:)    ! forças internas globais (ndof)
  real(dp), allocatable :: Ar(:)      ! área de referência (nel)
  real(dp), allocatable :: lr(:)      ! comprimento de referência (nel)
  real(dp), allocatable :: E_mod(:)   ! módulo de Young (nel)
  integer,  allocatable :: conec(:,:) ! conectividade (2 x nel): nós do elemento

end module trelica_dados
```

### 5.2 Cálculo das Grandezas do Elemento

```fortran
subroutine elemento_trelica(e, r_global, N_axial, eps, sigma, Re, ke)
  !-----------------------------------------------------------------------
  ! Calcula grandezas do elemento de treliça e:
  !   N_axial : força axial
  !   eps     : deformação de alongamento
  !   sigma   : tensão nominal
  !   Re      : vetor de forças internas do elemento (2*nsd)
  !   ke      : matriz de rigidez tangente do elemento (2*nsd x 2*nsd)
  !-----------------------------------------------------------------------
  use trelica_dados
  implicit none

  integer,  intent(in)  :: e
  real(dp), intent(in)  :: r_global(ndof)
  real(dp), intent(out) :: N_axial, eps, sigma
  real(dp), intent(out) :: Re(2*nsd), ke(2*nsd, 2*nsd)

  ! Variáveis locais
  integer  :: no1, no2, i, j, i1, i2, j1, j2
  real(dp) :: x1r(nsd), x2r(nsd)   ! posições de referência
  real(dp) :: u1(nsd),  u2(nsd)    ! deslocamentos
  real(dp) :: x1(nsd),  x2(nsd)    ! posições atuais
  real(dp) :: lvec(nsd)             ! vetor diretor atual ℓ
  real(dp) :: evec(nsd)             ! vetor unitário e
  real(dp) :: l_atual, l_ref        ! comprimentos
  real(dp) :: km_tens(nsd,nsd)      ! k^m (nsd x nsd)
  real(dp) :: kg_tens(nsd,nsd)      ! k^g (nsd x nsd)
  real(dp) :: Imat(nsd,nsd)         ! identidade
  real(dp) :: ee_outer(nsd,nsd)     ! e ⊗ e
  real(dp) :: D_tang                ! módulo tangente

  ! Nós do elemento
  no1 = conec(1, e)
  no2 = conec(2, e)

  ! Posições de referência
  x1r = xr(:, no1)
  x2r = xr(:, no2)

  ! Deslocamentos nodais (extrair do vetor global)
  i1 = (no1-1)*nsd + 1
  i2 = (no2-1)*nsd + 1
  u1 = r_global(i1 : i1+nsd-1)
  u2 = r_global(i2 : i2+nsd-1)

  ! Posições atuais
  x1 = x1r + u1
  x2 = x2r + u2

  ! Vetor diretor atual ℓ = x2 - x1
  lvec = x2 - x1

  ! Comprimento atual
  l_atual = sqrt(dot_product(lvec, lvec))

  ! Comprimento de referência
  l_ref = lr(e)

  ! Vetor unitário e = ℓ/ℓ
  evec = lvec / l_atual

  ! Deformação de alongamento: ε = ℓ/ℓ^r - 1
  eps = l_atual / l_ref - 1.0_dp

  ! Tensão nominal: σ = E ε  (lei linear, sem tensão inicial)
  D_tang = E_mod(e)
  sigma  = D_tang * eps

  ! Força axial: N = A^r σ
  N_axial = Ar(e) * sigma

  !--- Vetor de forças internas Re = [-Ne; Ne]
  Re(    1:  nsd) = -N_axial * evec
  Re(nsd+1:2*nsd) =  N_axial * evec

  !--- Matriz de rigidez tangente ke = ke^m + ke^g

  ! Tensor identidade
  Imat = 0.0_dp
  do i = 1, nsd
    Imat(i,i) = 1.0_dp
  end do

  ! Produto externo e ⊗ e
  do i = 1, nsd
    do j = 1, nsd
      ee_outer(i,j) = evec(i) * evec(j)
    end do
  end do

  ! k^m = V^r D / ℓ^r² (e ⊗ e)
  km_tens = (Ar(e) * D_tang / l_ref) * ee_outer

  ! k^g = N / ℓ (I - e ⊗ e)
  kg_tens = (N_axial / l_atual) * (Imat - ee_outer)

  ! Montar ke (2nsd x 2nsd) em blocos 2x2 de (nsd x nsd)
  ! ke = [ k    -k ]
  !      [ -k    k ]
  ! onde k = k^m + k^g
  ke = 0.0_dp
  do i = 1, nsd
    do j = 1, nsd
      ke(i,        j       ) =  km_tens(i,j) + kg_tens(i,j)
      ke(i,        j+nsd   ) = -(km_tens(i,j) + kg_tens(i,j))
      ke(i+nsd,    j       ) = -(km_tens(i,j) + kg_tens(i,j))
      ke(i+nsd,    j+nsd   ) =  km_tens(i,j) + kg_tens(i,j)
    end do
  end do

end subroutine elemento_trelica
```

### 5.3 Montagem do Vetor de Forças Internas Globais

```fortran
subroutine montar_Rint(r_global, Rint_global)
  !-----------------------------------------------------------------------
  ! Monta o vetor global de forças internas:
  !   Rint = Σ_e  A_e^T R_e
  !-----------------------------------------------------------------------
  use trelica_dados
  implicit none

  real(dp), intent(in)  :: r_global(ndof)
  real(dp), intent(out) :: Rint_global(ndof)

  integer  :: e, no1, no2, i1, i2
  real(dp) :: Re(2*nsd)
  real(dp) :: ke_dummy(2*nsd, 2*nsd)
  real(dp) :: N_dummy, eps_dummy, sigma_dummy

  Rint_global = 0.0_dp

  do e = 1, nel
    ! Calcular Re do elemento e
    call elemento_trelica(e, r_global, N_dummy, eps_dummy, sigma_dummy, &
                          Re, ke_dummy)

    ! Montar na posição correta (operação A_e^T)
    no1 = conec(1, e)
    no2 = conec(2, e)
    i1  = (no1-1)*nsd + 1
    i2  = (no2-1)*nsd + 1

    Rint_global(i1:i1+nsd-1) = Rint_global(i1:i1+nsd-1) + Re(1:nsd)
    Rint_global(i2:i2+nsd-1) = Rint_global(i2:i2+nsd-1) + Re(nsd+1:2*nsd)
  end do

end subroutine montar_Rint
```

### 5.4 Vetor Residual e Convergência

```fortran
subroutine calcular_residuo(r_global, Rext_global, Res_global, norm_res)
  !-----------------------------------------------------------------------
  ! Calcula o vetor residual R = Rext - Rint
  ! e sua norma (critério de convergência Newton-Raphson)
  !-----------------------------------------------------------------------
  use trelica_dados
  implicit none

  real(dp), intent(in)  :: r_global(ndof), Rext_global(ndof)
  real(dp), intent(out) :: Res_global(ndof), norm_res

  real(dp) :: Rint_global(ndof)

  call montar_Rint(r_global, Rint_global)

  Res_global = Rext_global - Rint_global

  norm_res = sqrt(dot_product(Res_global, Res_global))

end subroutine calcular_residuo
```

> **Observação sobre o método de Newton-Raphson:** A equação $\mathbf{R}(\mathbf{r}) = \mathbf{0}$ é não-linear. Para resolvê-la iterativamente, lineariza-se em torno da solução corrente $\mathbf{r}^{(k)}$:
>
> $$\mathbf{R}(\mathbf{r}^{(k+1)}) \approx \mathbf{R}(\mathbf{r}^{(k)}) + \mathbf{K}_T^{(k)} \Delta\mathbf{r} = \mathbf{0}$$
>
> onde $\mathbf{K}_T = \partial\mathbf{R}/\partial\mathbf{r} = -\sum_e \mathbf{A}_e^T \mathbf{k}_e \mathbf{A}_e$ é a **matriz de rigidez tangente global**. A cada iteração, resolve-se $\mathbf{K}_T \Delta\mathbf{r} = -\mathbf{R}$ e atualiza-se $\mathbf{r}^{(k+1)} = \mathbf{r}^{(k)} + \Delta\mathbf{r}$.

---

## 6. Resumo das Equações Principais

| Equação | Expressão | Número |
|---------|-----------|--------|
| Estiramento | $\lambda = \ell / \ell^r$ | (1) |
| Deformação de alongamento | $\varepsilon = \lambda - 1$ | (2) |
| Taxa de deformação | $\dot{\varepsilon} = \dot{\ell}/\ell^r$ | (3) |
| Tensão nominal | $\sigma = N/A^r$ | (4) |
| Tensão de Cauchy | $\sigma_c = N/A$ | (5) |
| Potência interna | $P_{\text{int}} = N\dot{\ell}$ | (6) |
| Potência por vol. ref. | $p_{\text{int}} = \sigma\dot{\varepsilon}$ | (7) |
| Lei de Hooke | $\sigma = E\varepsilon$ | (16) |
| Módulo tangente | $\mathcal{D} = \partial\sigma/\partial\varepsilon$ | (13) |
| Vetor unitário atual | $\mathbf{e} = \ell^{-1}\boldsymbol{\ell}$ | (22) |
| Taxa de comprimento | $\dot{\ell} = \mathbf{e} \cdot \dot{\boldsymbol{\ell}}$ | (23) |
| Taxa do vetor unitário | $\dot{\mathbf{e}} = \ell^{-1}[\mathbf{I} - \mathbf{e}\otimes\mathbf{e}]\dot{\boldsymbol{\ell}}$ | (25) |
| Força interna do elemento | $\mathbf{R}_e = N\boldsymbol{\Phi}^T\mathbf{e}$ | (31) |
| Matriz de rigidez tangente | $\mathbf{k}_e = \mathbf{k}_e^m + \mathbf{k}_e^g$ | (38) |
| Rigidez material | $\mathbf{k}^m = V^r\mathcal{D}\ell^{r^{-2}}(\mathbf{e}\otimes\mathbf{e})$ | (42) |
| Rigidez geométrica | $\mathbf{k}^g = N\ell^{-1}(\mathbf{I} - \mathbf{e}\otimes\mathbf{e})$ | (43) |
| Extração de DOFs | $\mathbf{u}_e = \mathbf{A}_e\mathbf{r}$ | (52) |
| Vetor de esforços internos | $\mathbf{R}_{\text{int}} = \sum_e \mathbf{A}_e^T\mathbf{R}_e$ | (56) |
| Equilíbrio global | $\mathbf{R} = \mathbf{R}_{\text{ext}} - \mathbf{R}_{\text{int}} = \mathbf{0}$ | (60) |

---

## Referências e Leituras Complementares

- **Crisfield, M.A.** (1991). *Non-linear Finite Element Analysis of Solids and Structures*, Vol. 1. Wiley.
- **Belytschko, T., Liu, W.K., Moran, B.** (2000). *Nonlinear Finite Elements for Continua and Structures*. Wiley.
- **Bonet, J., Wood, R.D.** (2008). *Nonlinear Continuum Mechanics for Finite Element Analysis*. Cambridge University Press.
- **Bathe, K.J.** (1996). *Finite Element Procedures*. Prentice Hall.

---

*Próximo capítulo: **2 — Estática de Treliças** (resolução iterativa de Newton-Raphson, controle de arco, exemplos numéricos).*
