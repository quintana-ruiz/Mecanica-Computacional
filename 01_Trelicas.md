# Capítulo 1 — Armaduras

> **Curso de Mecánica Computacional** — Ingeniería Civil, Último Semestre de Grado

---

## Índice

1. [Introducción y Temas del Curso](#1-introducción-y-temas-del-curso)
2. [Revisión: el Elemento de Armadura](#2-revisión-el-elemento-de-armadura)
   - 2.1 [Cinemática del Elemento](#21-cinemática-del-elemento)
   - 2.2 [Tensiones y Potencia de los Esfuerzos Internos](#22-tensiones-y-potencia-de-los-esfuerzos-internos)
   - 2.3 [Elasticidad y Ley Constitutiva](#23-elasticidad-y-ley-constitutiva)
3. [Formulación Vectorial del Elemento](#3-formulación-vectorial-del-elemento)
   - 3.1 [Vectores de Posición y Desplazamiento](#31-vectores-de-posición-y-desplazamiento)
   - 3.2 [Derivada Temporal del Vector Unitario](#32-derivada-temporal-del-vector-unitario)
   - 3.3 [Vectores del Elemento y Fuerza Interna](#33-vectores-del-elemento-y-fuerza-interna)
   - 3.4 [Matriz de Rigidez Tangente](#34-matriz-de-rigidez-tangente)
4. [Formulación Vectorial de la Estructura](#4-formulación-vectorial-de-la-estructura)
   - 4.1 [Tabla de Conectividad y Matriz Booleana](#41-tabla-de-conectividad-y-matriz-booleana)
   - 4.2 [Potencia Interna y Vector de Esfuerzos Internos](#42-potencia-interna-y-vector-de-esfuerzos-internos)
   - 4.3 [Equilibrio Nodal y de la Estructura](#43-equilibrio-nodal-y-de-la-estructura)
   - 4.4 [Problema Estático y Cadena de Cálculo](#44-problema-estático-y-cadena-de-cálculo)
5. [Implementación en Fortran](#5-implementación-en-fortran)
6. [Resumen de Ecuaciones](#6-resumen-de-ecuaciones)
7. [Referencias](#7-referencias)

---

## 1. Introducción y Temas del Curso

Este curso aborda la **mecánica computacional de armaduras** usando una formulación **geométricamente exacta**: no se introducen aproximaciones cinemáticas. La teoría es válida para grandes desplazamientos y grandes deformaciones, a diferencia del análisis lineal clásico donde se supone que la geometría deformada coincide con la de referencia.

| N° | Tema |
|----|------|
| 1  | Revisión: el elemento de armadura |
| 2  | Estática de Armaduras |
| 3  | Dinámica de Armaduras |
| 4  | Estabilidad de Armaduras |

> **Observación:** La formulación es **geométricamente exacta** — ninguna aproximación cinemática es introducida. El tratamiento es válido para grandes desplazamientos y grandes deformaciones.

---

## 2. Revisión: el Elemento de Armadura

### 2.1 Cinemática del Elemento

Un elemento de armadura es una barra que resiste únicamente esfuerzos axiales (tracción o compresión). Sus extremos están articulados, lo que elimina la resistencia a flexión y cortante.

#### Configuraciones

```
Config. de Referencia (r)        Config. Actual / Deformada
       A^r                                 A
      /                                   /  N
     /  l^r                              /  l
    /                                   /
```

- **Referencia:** área $A^r$, longitud $\ell^r$, volumen $V^r = A^r \ell^r$
- **Actual:** área $A$, longitud $\ell$, volumen $V = A\ell$; $N$ = fuerza axial (positiva en tracción)

#### Medidas de Deformación

**Estiramiento** (*stretch*):

$$\lambda = \ell / \ell^r \tag{1}$$

> $\lambda = 1$: sin deformación. $\lambda > 1$: alargamiento. $\lambda < 1$: acortamiento.

**Alargamiento lineal** (deformación de ingeniería):

$$\varepsilon = \lambda - 1 = (\ell - \ell^r) / \ell^r \tag{2}$$

> Coincide con la deformación de ingeniería clásica $\varepsilon = \Delta\ell / \ell^r$.

**Tasa de alargamiento** (derivada temporal de $\varepsilon$):

$$\dot{\varepsilon} = \dot{\ell} / \ell^r \tag{3}$$

Derivando (1): $\dot{\lambda} = \dot{\ell}/\ell^r$, por lo tanto $\dot{\varepsilon} = \dot{\lambda}$.

> **¿Por qué usar derivadas temporales?** En formulaciones incrementales y dinámicas las ecuaciones de equilibrio se escriben en términos de tasas. Esto permite linealizar las ecuaciones no lineales en cada paso de tiempo o iteración.

---

### 2.2 Tensiones y Potencia de los Esfuerzos Internos

#### Definiciones de Tensión

**Tensión nominal** (referida al área de referencia):

$$\sigma = N / A^r \tag{4}$$

**Tensión de Cauchy** (referida al área actual — tensión "verdadera"):

$$\sigma_c = N / A \tag{5}$$

> La tensión nominal es conveniente en la formulación Lagrangiana pues $A^r$ es constante. La tensión de Cauchy es la tensión física real usada en criterios de resistencia. Para materiales casi incompresibles o con grandes cambios de área, la diferencia entre ambas es significativa.

#### Potencia de los Esfuerzos Internos

La potencia de los esfuerzos internos es el trabajo por unidad de tiempo realizado por las tensiones internas:

$$P_\text{int} = N\, \dot{\ell} \tag{6}$$

> **Deducción:** La fuerza axial $N$ realiza trabajo cuando la longitud $\ell$ varía. La tasa de trabajo es $P = F \cdot v$ y aquí $v = \dot{\ell}$.

**Potencia por unidad de volumen de referencia:**

$$p_\text{int} = P_\text{int} / V^r = (N / A^r)\cdot(\dot{\ell} / \ell^r) = \sigma\,\dot{\varepsilon} \tag{7}$$

> El producto $\sigma\dot{\varepsilon}$ — tensión nominal por tasa de deformación — es el punto de partida del Principio de los Trabajos Virtuales.

**Trabajo de los esfuerzos internos:**

$$W_\text{int} = \int_{t_1}^{t_2} P_\text{int}\; dt \tag{8}$$

**Trabajo de las tensiones por unidad de volumen de referencia:**

$$w_\sigma = \int_{t_1}^{t_2} p_\text{int}\; dt \tag{9}$$

#### Tasa de Tensionamiento

$$\dot{\sigma} = \dot{N} / A^r \tag{10}$$

#### Potencial de las Tensiones

Para un material **elástico** existe una función potencial $\psi(\varepsilon)$ tal que:

$$\sigma = \partial\psi / \partial\varepsilon \tag{11}$$

La derivada temporal del potencial es:

$$\dot{\psi} = (\partial\psi / \partial\varepsilon)\,\dot{\varepsilon} = \sigma\,\dot{\varepsilon} \tag{12}$$

> La existencia del potencial elástico garantiza que el trabajo realizado es conservativo: al volver al estado inicial no se disipa energía. Esa es la definición de elasticidad.

**Módulo tangente de rigidez:**

$$\mathcal{D} = \partial\sigma / \partial\varepsilon = \partial^2\psi / \partial\varepsilon^2 \tag{13}$$

> $\mathcal{D}$ es el equivalente unidimensional del tensor constitutivo. Relaciona incrementos de tensión con incrementos de deformación: $d\sigma = \mathcal{D}\, d\varepsilon$.

---

### 2.3 Elasticidad y Ley Constitutiva

#### Elasticidad General

Para un material elástico la tensión es función exclusiva de la deformación: $\sigma = \hat{\sigma}(\varepsilon)$.

El potencial existe y vale:

$$\psi = \int_0^{\varepsilon} \hat{\sigma}(\eta)\, d\eta \tag{14}$$

de modo que $\sigma = \partial\psi/\partial\varepsilon$.

#### Elasticidad Lineal con Tensión Inicial

$$\sigma = E\,\varepsilon + \sigma_0 \tag{15}$$

donde $\sigma_0$ es la **tensión inicial** (pretensión), con $\sigma = \sigma_0$ cuando $\varepsilon = 0$.

**Caso sin tensión inicial** ($\sigma_0 = 0$):

$$\sigma = E\,\varepsilon \tag{16}$$

$$\psi = E\,\varepsilon^2 / 2 \tag{17}$$

$$\mathcal{D} = E \tag{18}$$

> $E$ es el módulo de elasticidad longitudinal (Young). Para el acero $E \approx 200$ GPa; para el hormigón $E \approx 30$ GPa.

> **Nota importante:** Aunque la ley constitutiva sea lineal ($\sigma = E\varepsilon$), la relación entre deformación y desplazamientos nodales es **no lineal** para grandes desplazamientos. Ese es exactamente el caso de esta formulación geométricamente exacta.

---

## 3. Formulación Vectorial del Elemento

### 3.1 Vectores de Posición y Desplazamiento

Se adopta un sistema cartesiano con base $\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$. El elemento tiene dos nodos.

```
              nodo 2 (actual)
             /
      l^r  / l
           /  e
         nodo 1 (actual)
```

**Vector posición del nodo** $I$ en la configuración actual: $\mathbf{x}_I \in \mathbb{R}^{n_{sd}}$, $n_{sd} \in \{2,3\}$.

**Vector desplazamiento del nodo** $I$:

$$\mathbf{u}_I = \mathbf{x}_I - \mathbf{x}_I^r \tag{19}$$

**Vector director actual** (de nodo 1 a nodo 2):

$$\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1 \tag{20}$$

**Longitud actual al cuadrado:**

$$\ell^2 = \boldsymbol{\ell} \cdot \boldsymbol{\ell} = \boldsymbol{\ell}^T \boldsymbol{\ell} \tag{21}$$

**Vector unitario en la dirección actual:**

$$\mathbf{e} = \boldsymbol{\ell} / \ell \tag{22}$$

> El vector $\mathbf{e}$ apunta del nodo 1 al nodo 2 en la configuración deformada y **cambia con el movimiento** — de ahí la naturaleza geométricamente no lineal del problema.

---

### 3.2 Derivada Temporal del Vector Unitario

Esta derivada es necesaria para obtener la tasa de deformación en términos de velocidades nodales.

Derivando $\mathbf{e} = \boldsymbol{\ell}/\ell$:

$$\dot{\mathbf{e}} = \dot{\boldsymbol{\ell}}/\ell - (\dot{\ell}/\ell^2)\,\boldsymbol{\ell} \tag{23a}$$

**Tasa de variación de la longitud.** De $\ell^2 = \boldsymbol{\ell}\cdot\boldsymbol{\ell}$, derivando:

$$2\ell\,\dot{\ell} = 2\,\boldsymbol{\ell}\cdot\dot{\boldsymbol{\ell}} \quad\Longrightarrow\quad \dot{\ell} = (\boldsymbol{\ell}\cdot\dot{\boldsymbol{\ell}})\,/\,\ell = \mathbf{e}\cdot\dot{\boldsymbol{\ell}} \tag{23}$$

Sustituyendo en (23a):

$$\dot{\mathbf{e}} = (1/\ell)\left[\,\dot{\boldsymbol{\ell}} - (\mathbf{e}\cdot\dot{\boldsymbol{\ell}})\,\mathbf{e}\,\right] \tag{24}$$

En forma tensorial compacta:

$$\dot{\mathbf{e}} = (1/\ell)\,(\mathbf{I} - \mathbf{e}\otimes\mathbf{e})\,\dot{\boldsymbol{\ell}} \tag{25}$$

donde $(\mathbf{e}\otimes\mathbf{e})\,\dot{\boldsymbol{\ell}} = (\mathbf{e}\cdot\dot{\boldsymbol{\ell}})\,\mathbf{e}$. En notación matricial equivalente:

$$\dot{\mathbf{e}} = (1/\ell)\,(\mathbf{I} - \mathbf{e}\,\mathbf{e}^T)\,\dot{\boldsymbol{\ell}} \tag{25b}$$

> **Interpretación geométrica:** El tensor $(\mathbf{I} - \mathbf{e}\otimes\mathbf{e})$ es el **proyector ortogonal** al vector $\mathbf{e}$. Extrae únicamente la componente de $\dot{\boldsymbol{\ell}}$ perpendicular a la dirección axial, que es la que hace girar a $\mathbf{e}$.

---

### 3.3 Vectores del Elemento y Fuerza Interna

#### Vectores Nodales del Elemento

$$\mathbf{x}_e^r = \begin{bmatrix} \mathbf{x}_1^r \\ \mathbf{x}_2^r \end{bmatrix}, \qquad \mathbf{x}_e = \begin{bmatrix} \mathbf{x}_1 \\ \mathbf{x}_2 \end{bmatrix}, \qquad \mathbf{u}_e = \begin{bmatrix} \mathbf{u}_1 \\ \mathbf{u}_2 \end{bmatrix} = \boldsymbol{\rho} \tag{26}$$

$\boldsymbol{\rho}$ es el **vector de desplazamientos nodales del elemento** $e$.

#### Operador de Diferencia

$$\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1 = \boldsymbol{\Phi}\,\mathbf{x}_e, \qquad \boldsymbol{\Phi} = \begin{bmatrix} -\mathbf{I} & \mathbf{I} \end{bmatrix} \tag{27}$$

Derivando:

$$\dot{\boldsymbol{\ell}} = \boldsymbol{\Phi}\,\dot{\boldsymbol{\rho}} \tag{28}$$

La tasa de longitud queda:

$$\dot{\ell} = \mathbf{e}^T\boldsymbol{\Phi}\,\dot{\boldsymbol{\rho}} \tag{29}$$

#### Vector de Fuerza Interna del Elemento

```
  -Ne <-- nodo 1 --------e--l--------- nodo 2 --> +Ne
```

El vector de fuerzas internas del elemento $e$ actuando sobre sus dos nodos es:

$$\mathbf{P}_e = \mathbf{R}_e = \begin{bmatrix} -N\mathbf{e} \\ +N\mathbf{e} \end{bmatrix} = N\,\boldsymbol{\Phi}^T\mathbf{e} \tag{30}$$

> $N > 0$ corresponde a tracción; $N < 0$ a compresión. La dirección de las fuerzas nodales viene dada por el vector unitario $\mathbf{e}$, que depende de la geometría deformada.

**Potencia de los esfuerzos internos del elemento:**

$$P_\text{int} = N\,\dot{\ell} = \mathbf{P}_e\cdot\dot{\mathbf{u}}_e \tag{31}$$

**Demostración:**

$$P_\text{int} = N\,\mathbf{e}^T\boldsymbol{\Phi}\,\dot{\boldsymbol{\rho}} = (N\,\boldsymbol{\Phi}^T\mathbf{e})^T\dot{\boldsymbol{\rho}} = \mathbf{P}_e^T\dot{\boldsymbol{\rho}} = \mathbf{P}_e\cdot\dot{\mathbf{u}}_e \tag{32}$$

> Esta equivalencia es fundamental: la potencia puede calcularse como el escalar $N\dot{\ell}$ o como el producto vectorial $\mathbf{P}_e\cdot\dot{\mathbf{u}}_e$. La segunda forma es la base del MEF.

---

### 3.4 Matriz de Rigidez Tangente

La **matriz de rigidez tangente** relaciona la tasa de variación de las fuerzas internas con la tasa de variación de los desplazamientos nodales. Es la piedra angular del método incremental de Newton-Raphson.

**Expresión de la fuerza interna:**

$$\mathbf{P} = A^r\,\sigma\,\boldsymbol{\Phi}^T\mathbf{e} \tag{33}$$

**Derivando en el tiempo** y usando las relaciones intermedias

$$\dot{\sigma} = \mathcal{D}\,\dot{\varepsilon}, \quad \dot{\varepsilon} = \dot{\ell}/\ell^r, \quad \dot{\ell} = \mathbf{e}^T\boldsymbol{\Phi}\dot{\boldsymbol{\rho}}, \quad \dot{\mathbf{e}} = (1/\ell)(\mathbf{I}-\mathbf{e}\mathbf{e}^T)\boldsymbol{\Phi}\dot{\boldsymbol{\rho}}$$

se obtiene:

$$\dot{\mathbf{P}} = (A^r\mathcal{D}/\ell^r)\,\boldsymbol{\Phi}^T\mathbf{e}\,\mathbf{e}^T\boldsymbol{\Phi}\,\dot{\boldsymbol{\rho}} + (A^r\sigma/\ell)\,\boldsymbol{\Phi}^T(\mathbf{I}-\mathbf{e}\mathbf{e}^T)\boldsymbol{\Phi}\,\dot{\boldsymbol{\rho}} \tag{34}$$

Por lo tanto:

$$\dot{\mathbf{R}}_e = \mathbf{k}_e\,\dot{\mathbf{u}}_e \tag{35}$$

con:

$$\mathbf{k}_e = \mathbf{k}_e^m + \mathbf{k}_e^g \tag{36}$$

$$\mathbf{k}_e^m = (A^r\mathcal{D}/\ell^r)\,\boldsymbol{\Phi}^T\mathbf{e}\,\mathbf{e}^T\boldsymbol{\Phi} \tag{37}$$

$$\mathbf{k}_e^g = (A^r\sigma/\ell)\,\boldsymbol{\Phi}^T(\mathbf{I}-\mathbf{e}\mathbf{e}^T)\boldsymbol{\Phi} \tag{38}$$

#### Estructura en Bloques

$$\mathbf{k}_e = \begin{bmatrix} \mathbf{k} & -\mathbf{k} \\ -\mathbf{k} & \mathbf{k} \end{bmatrix}, \qquad \mathbf{k} = \mathbf{k}^m + \mathbf{k}^g \tag{39}$$

$$\mathbf{k}^m = (V^r\mathcal{D}/(\ell^r)^2)\,(\mathbf{e}\otimes\mathbf{e}) \tag{40}$$

$$\mathbf{k}^g = (N/\ell)\,(\mathbf{I} - \mathbf{e}\otimes\mathbf{e}) \tag{41}$$

> **Interpretación física:**
>
> - $\mathbf{k}^m$ — **rigidez material:** depende del módulo $\mathcal{D}$ y la deformación actual. Representa la resistencia axial del material.
> - $\mathbf{k}^g$ — **rigidez geométrica:** depende de la fuerza axial $N$ y la geometría corriente. Para $N > 0$ (tracción) añade rigidez transversal — como una cuerda tensada. Para $N < 0$ (compresión) la rigidez transversal es negativa, lo que puede producir **pandeo**. Este efecto es capturado exclusivamente por $\mathbf{k}^g$.

La rigidez tangente satisface:

$$\mathbf{k}_e = \partial\mathbf{P} / \partial\boldsymbol{\rho} \tag{42}$$

#### Principio de los Trabajos Virtuales

La igualdad entre trabajo virtual interno y externo para todo desplazamiento virtual admisible equivale exactamente a las ecuaciones de equilibrio:

$$\delta P_\text{int} = N\,\delta\ell = \mathbf{P}\cdot\delta\boldsymbol{\rho} \tag{43}$$

$$\delta W_\text{ext} = N\,\delta\ell = \mathbf{P}\cdot\delta\boldsymbol{\rho} \tag{44}$$

---

## 4. Formulación Vectorial de la Estructura

Se pasa ahora del elemento aislado a la estructura completa con $N_\text{nodos}$ nodos y $N_\text{el}$ elementos.

### 4.1 Tabla de Conectividad y Matriz Booleana

#### Ejemplo: Armadura con 5 Nodos y 6 Elementos

```
           5
          /|\
        (5) | (6)
        /   |   \
  R3 - 3---(4)---4 - R4
       |\  / \  /|
      (1)(2)  (3)|
       |/       \|
  R1 - 1         2 - R2
```

**Tabla de Conectividad:**

| Elemento | Nodo 1 | Nodo 2 |
|----------|--------|--------|
| 1        | 1      | 3      |
| 2        | 1      | 4      |
| 3        | 2      | 4      |
| 4        | 3      | 4      |
| 5        | 3      | 5      |
| 6        | 5      | 4      |

#### Vectores Globales

**Vector global de desplazamientos** (agrupa los desplazamientos de todos los nodos):

$$\mathbf{r} = \begin{bmatrix} \mathbf{u}_1 \\ \mathbf{u}_2 \\ \mathbf{u}_3 \\ \mathbf{u}_4 \\ \mathbf{u}_5 \end{bmatrix} \tag{45}$$

**Vector global de fuerzas externas:**

$$\mathbf{R}_\text{ext} = \begin{bmatrix} \mathbf{R}_1 \\ \mathbf{R}_2 \\ \mathbf{R}_3 \\ \mathbf{R}_4 \\ \mathbf{R}_5 \end{bmatrix} \tag{46}$$

**Potencia de los esfuerzos externos:**

$$P_\text{ext} = \mathbf{R}_\text{ext}\cdot\dot{\mathbf{r}} = \mathbf{R}_\text{ext}^T\dot{\mathbf{r}} \tag{47}$$

#### Matriz Booleana de Conectividad

La matriz $\mathbf{A}_e$ **extrae** del vector global $\mathbf{r}$ los desplazamientos nodales del elemento $e$:

$$\mathbf{u}_e = \mathbf{A}_e\,\mathbf{r} \qquad\Longleftrightarrow\qquad \boldsymbol{\rho} = \mathbf{A}_e\,\mathbf{r} \tag{48}$$

Para el **elemento 3** (nodos 2 y 4) en 2D ($n_{sd}=2$):

$$\mathbf{A}_e = \begin{bmatrix} \mathbf{0} & \mathbf{I} & \mathbf{0} & \mathbf{0} & \mathbf{0} \\ \mathbf{0} & \mathbf{0} & \mathbf{0} & \mathbf{I} & \mathbf{0} \end{bmatrix} \tag{49}$$

dimensiones: $(2\,n_{sd}) \times (N_\text{nodos}\,n_{sd})$.

> En la práctica computacional **no se construye $\mathbf{A}_e$ explícitamente**: se usa la tabla de conectividad para saber directamente en qué posiciones del vector global acumular las contribuciones de cada elemento. La operación $\mathbf{A}_e^T$ realiza el **ensamblaje** — distribuye las fuerzas del elemento al vector global.

---

### 4.2 Potencia Interna y Vector de Esfuerzos Internos

**Potencia interna total de la estructura** (suma sobre todos los elementos):

$$P_\text{int} = \sum_{e=1}^{N_\text{el}} \mathbf{P}_e^T\,\dot{\boldsymbol{\rho}}_e \tag{50}$$

Usando $\dot{\mathbf{u}}_e = \mathbf{A}_e\,\dot{\mathbf{r}}$:

$$P_\text{int} = \sum_{e=1}^{N_\text{el}} (\mathbf{A}_e^T\mathbf{P}_e)^T\,\dot{\mathbf{r}} = \mathbf{R}_\text{int}^T\,\dot{\mathbf{r}} \tag{51}$$

**Vector de esfuerzos internos de la estructura:**

$$\mathbf{R}_\text{int} = \sum_{e=1}^{N_\text{el}} \mathbf{A}_e^T\,\mathbf{R}_e \tag{52}$$

> **Ésta es la operación de ensamblaje del MEF:** transforma las fuerzas internas de cada elemento en el vector global de fuerzas internas. La suma recorre todos los elementos; cada $\mathbf{A}_e^T$ coloca la contribución del elemento $e$ en las posiciones correctas del vector global.

---

### 4.3 Equilibrio Nodal y de la Estructura

**Equilibrio del nodo** $i$: las fuerzas externas deben equilibrar las fuerzas internas transmitidas por los elementos conectados:

$$\mathbf{R}_{\text{ext},i} = \mathbf{R}_{\text{int},i} \tag{53}$$

**Vector residual del nodo** $i$:

$$\mathbf{R}_i = \mathbf{R}_{\text{ext},i} - \mathbf{R}_{\text{int},i} = \mathbf{0} \tag{54}$$

**Por Trabajos Virtuales:** $\mathbf{R}_i\cdot\delta\mathbf{u}_i = 0\;\;\forall\,\delta\mathbf{u}_i$.

**Equilibrio global de la estructura:**

$$\mathbf{R} = \mathbf{R}_\text{ext} - \mathbf{R}_\text{int} = \mathbf{0} \tag{55}$$

**Por Trabajos Virtuales:**

$$\delta W = \mathbf{R}\cdot\delta\mathbf{r} = 0 \qquad \forall\;\delta\mathbf{r} \tag{56}$$

o equivalentemente:

$$\delta W = \sum_{i=1}^{N_\text{nodos}} \delta W_i = 0 \qquad \forall\;\delta\mathbf{u}_i \tag{57}$$

> **Forma fuerte vs. forma débil:** La ecuación (55) es la forma fuerte (equilibrio puntual). La ecuación (56) es la forma débil — Principio de los Trabajos Virtuales. Para elementos finitos con GDL nodales ambas son equivalentes.

---

### 4.4 Problema Estático y Cadena de Cálculo

Para un material elástico las grandezas dependen únicamente de la configuración actual:

$$\sigma = \hat{\sigma}(\varepsilon), \qquad \varepsilon = \hat{\varepsilon}(\mathbf{r}), \qquad \mathbf{R}_\text{int} = \hat{\mathbf{R}}_\text{int}(\mathbf{r})$$

El **problema estático** es: dado $\mathbf{R}_\text{ext}$, resolver

$$\mathbf{R}(\mathbf{r}) = \mathbf{R}_\text{ext} - \mathbf{R}_\text{int}(\mathbf{r}) = \mathbf{0} \tag{58}$$

para obtener el vector de desplazamientos nodales $\mathbf{r}$.

#### Cadena de Posprocesamiento

Una vez obtenido $\mathbf{r}$, las deformaciones y tensiones se calculan **por elemento** siguiendo la cadena:

$$\mathbf{r} \;\xrightarrow{\text{elem. }e}\; \varepsilon_e \;\xrightarrow{\text{ley constitutiva}}\; \sigma_e \tag{59}$$

Para el elemento $e$:

1. Extraer desplazamientos: $\boldsymbol{\rho} = \mathbf{A}_e\,\mathbf{r}$
2. Calcular posiciones actuales: $\mathbf{x}_{1,2} = \mathbf{x}_{1,2}^r + \mathbf{u}_{1,2}$
3. Calcular $\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1$, $\;\ell = \|\boldsymbol{\ell}\|$, $\;\varepsilon = \ell/\ell^r - 1$
4. Calcular $\sigma = E\varepsilon$ (o ley general)
5. Calcular $N = A^r\sigma$

> La ecuación (58) es **no lineal** en $\mathbf{r}$ pues $\mathbf{R}_\text{int}$ depende de la geometría deformada. Se resuelve iterativamente mediante el **método de Newton-Raphson**, presentado en el Capítulo 2.

---

## 5. Implementación en Fortran

A continuación se presenta una implementación comentada en **Fortran 90/95** de los núcleos computacionales del elemento de armadura.

### 5.1 Módulo de Datos

```fortran
module armadura_datos
  implicit none
  integer, parameter :: dp = kind(1.0d0)   ! doble precision

  integer  :: nnos, nel, nsd, ndof

  real(dp), allocatable :: xr(:,:)    ! coordenadas de referencia  (nsd x nnos)
  real(dp), allocatable :: r(:)       ! desplazamientos globales    (ndof)
  real(dp), allocatable :: Rext(:)    ! fuerzas externas globales   (ndof)
  real(dp), allocatable :: Rint(:)    ! fuerzas internas globales   (ndof)
  real(dp), allocatable :: Ar(:)      ! area de referencia          (nel)
  real(dp), allocatable :: lr(:)      ! longitud de referencia      (nel)
  real(dp), allocatable :: E_mod(:)   ! modulo de Young             (nel)
  integer,  allocatable :: conec(:,:) ! conectividad                (2 x nel)

end module armadura_datos
```

### 5.2 Elemento de Armadura

```fortran
subroutine elemento_armadura(e, r_global, N_axial, eps, sigma, Re, ke)
  !----------------------------------------------------------------
  ! Calcula para el elemento e:
  !   N_axial : fuerza axial
  !   eps     : deformacion de alargamiento      [Ec. 2]
  !   sigma   : tension nominal                  [Ec. 4]
  !   Re      : vector de fuerzas internas       [Ec. 30]
  !   ke      : matriz de rigidez tangente       [Ec. 36]
  !----------------------------------------------------------------
  use armadura_datos
  implicit none

  integer,  intent(in)  :: e
  real(dp), intent(in)  :: r_global(ndof)
  real(dp), intent(out) :: N_axial, eps, sigma
  real(dp), intent(out) :: Re(2*nsd), ke(2*nsd, 2*nsd)

  integer  :: no1, no2, i, j, i1, i2
  real(dp) :: x1r(nsd), x2r(nsd), u1(nsd), u2(nsd)
  real(dp) :: x1(nsd),  x2(nsd),  lvec(nsd), evec(nsd)
  real(dp) :: l_act, l_ref, D_tang
  real(dp) :: km(nsd,nsd), kg(nsd,nsd)
  real(dp) :: Imat(nsd,nsd), eet(nsd,nsd)

  ! -- nodos y posiciones de referencia --
  no1 = conec(1,e) ;  no2 = conec(2,e)
  x1r = xr(:,no1)  ;  x2r = xr(:,no2)

  ! -- desplazamientos nodales --
  i1 = (no1-1)*nsd + 1 ;  i2 = (no2-1)*nsd + 1
  u1 = r_global(i1:i1+nsd-1)
  u2 = r_global(i2:i2+nsd-1)

  ! -- posiciones actuales --
  x1 = x1r + u1  ;  x2 = x2r + u2

  ! -- vector director actual: lvec = x2 - x1  [Ec. 20] --
  lvec  = x2 - x1
  l_act = sqrt(dot_product(lvec,lvec))
  l_ref = lr(e)

  ! -- vector unitario  [Ec. 22] --
  evec = lvec / l_act

  ! -- deformacion  [Ec. 2] --
  eps = l_act/l_ref - 1.0_dp

  ! -- tension y fuerza axial  [Ec. 16, 4] --
  D_tang  = E_mod(e)
  sigma   = D_tang * eps
  N_axial = Ar(e)  * sigma

  ! -- vector de fuerzas internas  [Ec. 30] --
  Re(    1:  nsd) = -N_axial * evec
  Re(nsd+1:2*nsd) =  N_axial * evec

  ! -- rigidez tangente  [Ec. 36-41] --
  Imat = 0.0_dp
  do i = 1, nsd
    Imat(i,i) = 1.0_dp
  end do

  do i = 1, nsd        ! producto externo e * e^T
    do j = 1, nsd
      eet(i,j) = evec(i)*evec(j)
    end do
  end do

  ! k^m = (A^r * D / l^r) * (e x e^T)
  km = (Ar(e)*D_tang/l_ref) * eet

  ! k^g = (N / l) * (I - e x e^T)
  kg = (N_axial/l_act) * (Imat - eet)

  ! ke en bloques: [k, -k; -k, k]
  ke = 0.0_dp
  do i = 1, nsd
    do j = 1, nsd
      ke(i,     j    ) =  km(i,j)+kg(i,j)
      ke(i,     j+nsd) = -(km(i,j)+kg(i,j))
      ke(i+nsd, j    ) = -(km(i,j)+kg(i,j))
      ke(i+nsd, j+nsd) =  km(i,j)+kg(i,j)
    end do
  end do

end subroutine elemento_armadura
```

### 5.3 Ensamblaje del Vector de Fuerzas Internas Globales

```fortran
subroutine ensamblar_Rint(r_global, Rint_global)
  !----------------------------------------------------------------
  ! Ensambla Rint = Sum_e  A_e^T * R_e    [Ec. 52]
  !----------------------------------------------------------------
  use armadura_datos
  implicit none

  real(dp), intent(in)  :: r_global(ndof)
  real(dp), intent(out) :: Rint_global(ndof)

  integer  :: e, no1, no2, i1, i2
  real(dp) :: Re(2*nsd), ke_aux(2*nsd,2*nsd)
  real(dp) :: N_aux, eps_aux, sig_aux

  Rint_global = 0.0_dp

  do e = 1, nel
    call elemento_armadura(e, r_global, N_aux, eps_aux, sig_aux, Re, ke_aux)

    no1 = conec(1,e) ;  no2 = conec(2,e)
    i1  = (no1-1)*nsd+1 ;  i2  = (no2-1)*nsd+1

    ! Operacion A_e^T: acumular en las posiciones correctas
    Rint_global(i1:i1+nsd-1) = Rint_global(i1:i1+nsd-1) + Re(1    :nsd  )
    Rint_global(i2:i2+nsd-1) = Rint_global(i2:i2+nsd-1) + Re(nsd+1:2*nsd)
  end do

end subroutine ensamblar_Rint
```

### 5.4 Vector Residual y Criterio de Convergencia

```fortran
subroutine calcular_residuo(r_global, Rext_global, Res, norm_res)
  !----------------------------------------------------------------
  ! R = Rext - Rint    [Ec. 55]
  ! norm_res: norma del residual (criterio de convergencia)
  !----------------------------------------------------------------
  use armadura_datos
  implicit none

  real(dp), intent(in)  :: r_global(ndof), Rext_global(ndof)
  real(dp), intent(out) :: Res(ndof), norm_res
  real(dp)              :: Rint_global(ndof)

  call ensamblar_Rint(r_global, Rint_global)
  Res      = Rext_global - Rint_global
  norm_res = sqrt(dot_product(Res, Res))

end subroutine calcular_residuo
```

> **Método de Newton-Raphson:** La ecuación (58) es no lineal. Se linealiza en torno a la solución corriente $\mathbf{r}^{(k)}$:
>
> $$\mathbf{R}(\mathbf{r}^{(k)}) + \mathbf{K}_T^{(k)}\,\Delta\mathbf{r} = \mathbf{0} \tag{60}$$
>
> donde $\mathbf{K}_T = \sum_e \mathbf{A}_e^T\,\mathbf{k}_e\,\mathbf{A}_e$ es la **matriz de rigidez tangente global**. En cada iteración se resuelve el sistema lineal $\mathbf{K}_T\,\Delta\mathbf{r} = -\mathbf{R}$ y se actualiza $\mathbf{r}^{(k+1)} = \mathbf{r}^{(k)} + \Delta\mathbf{r}$.

---

## 6. Resumen de Ecuaciones

| N° | Nombre | Expresión |
|----|--------|-----------|
| (1) | Estiramiento | $\lambda = \ell / \ell^r$ |
| (2) | Alargamiento lineal | $\varepsilon = (\ell - \ell^r) / \ell^r$ |
| (3) | Tasa de deformación | $\dot{\varepsilon} = \dot{\ell} / \ell^r$ |
| (4) | Tensión nominal | $\sigma = N / A^r$ |
| (5) | Tensión de Cauchy | $\sigma_c = N / A$ |
| (6) | Potencia interna | $P_\text{int} = N\dot{\ell}$ |
| (7) | Potencia por vol. ref. | $p_\text{int} = \sigma\dot{\varepsilon}$ |
| (11) | Potencial elástico | $\sigma = \partial\psi / \partial\varepsilon$ |
| (13) | Módulo tangente | $\mathcal{D} = \partial\sigma / \partial\varepsilon$ |
| (16) | Ley de Hooke | $\sigma = E\varepsilon$ |
| (22) | Vector unitario actual | $\mathbf{e} = \boldsymbol{\ell} / \ell$ |
| (23) | Tasa de longitud | $\dot{\ell} = \mathbf{e}\cdot\dot{\boldsymbol{\ell}}$ |
| (25) | Tasa del vector unitario | $\dot{\mathbf{e}} = (1/\ell)(\mathbf{I}-\mathbf{e}\otimes\mathbf{e})\dot{\boldsymbol{\ell}}$ |
| (30) | Fuerza interna del elemento | $\mathbf{R}_e = N\,\boldsymbol{\Phi}^T\mathbf{e}$ |
| (36) | Rigidez tangente | $\mathbf{k}_e = \mathbf{k}_e^m + \mathbf{k}_e^g$ |
| (40) | Rigidez material | $\mathbf{k}^m = (V^r\mathcal{D}/(\ell^r)^2)\,(\mathbf{e}\otimes\mathbf{e})$ |
| (41) | Rigidez geométrica | $\mathbf{k}^g = (N/\ell)\,(\mathbf{I}-\mathbf{e}\otimes\mathbf{e})$ |
| (48) | Extracción de GDL | $\mathbf{u}_e = \mathbf{A}_e\,\mathbf{r}$ |
| (52) | Esfuerzos internos globales | $\mathbf{R}_\text{int} = \sum_e \mathbf{A}_e^T\mathbf{R}_e$ |
| (55) | Equilibrio global | $\mathbf{R} = \mathbf{R}_\text{ext} - \mathbf{R}_\text{int} = \mathbf{0}$ |

---

## 7. Referencias

- **Crisfield, M.A.** (1991). *Non-linear Finite Element Analysis of Solids and Structures*, Vol. 1. Wiley.
- **Belytschko, T., Liu, W.K., Moran, B.** (2000). *Nonlinear Finite Elements for Continua and Structures*. Wiley.
- **Bonet, J., Wood, R.D.** (2008). *Nonlinear Continuum Mechanics for Finite Element Analysis*. Cambridge University Press.
- **Bathe, K.J.** (1996). *Finite Element Procedures*. Prentice Hall.

---

*Próximo capítulo: **2 — Estática de Armaduras** (Newton-Raphson, control de arco, ejemplos numéricos).*
