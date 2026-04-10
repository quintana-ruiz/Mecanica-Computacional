# Capítulo 1 — Armaduras (Treliças)

> **Curso de Mecánica Computacional**
> Ingeniería Civil — Último Semestre de Grado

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
   - 3.4 [Tasa de Variación de la Fuerza Interna — Matriz de Rigidez Tangente](#34-tasa-de-variación-de-la-fuerza-interna--matriz-de-rigidez-tangente)
4. [Formulación Vectorial de la Estructura](#4-formulación-vectorial-de-la-estructura)
   - 4.1 [Tabla de Conectividad y Matriz Booleana](#41-tabla-de-conectividad-y-matriz-booleana)
   - 4.2 [Potencia Interna de la Estructura y Vector de Esfuerzos Internos](#42-potencia-interna-de-la-estructura-y-vector-de-esfuerzos-internos)
   - 4.3 [Equilibrio Nodal y de la Estructura](#43-equilibrio-nodal-y-de-la-estructura)
   - 4.4 [Problema Estático y Cadena de Cálculo](#44-problema-estático-y-cadena-de-cálculo)
5. [Implementación en Fortran](#5-implementación-en-fortran)
6. [Resumen de las Ecuaciones Principales](#6-resumen-de-las-ecuaciones-principales)
7. [Referencias](#7-referencias)

---

## 1. Introducción y Temas del Curso

Este curso aborda la **mecánica computacional de armaduras** usando una formulación **geométricamente exacta**: no se introducen aproximaciones cinemáticas. Esto significa que la teoría es válida para grandes desplazamientos y grandes deformaciones, a diferencia de lo que es habitual en cursos introductorios de estructuras, donde se asume que la geometría deformada coincide con la de referencia.

Los temas cubiertos a lo largo del curso son:

| N° | Tema |
|----|------|
| 1  | Revisión: el elemento de armadura |
| 2  | Estática de Armaduras |
| 3  | Dinámica de Armaduras |
| 4  | Estabilidad de Armaduras |

> **Observación importante:** La teoría aquí presentada es **geométricamente exacta** — no se realiza ninguna aproximación en la cinemática. Esto contrasta con el análisis lineal clásico, donde se supone que los desplazamientos son lo suficientemente pequeños como para que la geometría deformada coincida con la geometría de referencia.

---

## 2. Revisión: el Elemento de Armadura

### 2.1 Cinemática del Elemento

Un elemento de armadura es una barra que resiste únicamente esfuerzos axiales (tracción o compresión), sin resistencia a flexión ni a cortante. Esto se debe a la hipótesis de que sus extremos están articulados (rótulas).

#### Configuraciones

Se consideran dos configuraciones del elemento:

```
Configuración de Referencia (r)      Configuración Actual / Deformada
        A^r                                    A
       /                                      /  N
      /  l^r                                 /  l
     /                                      /
```

- **Configuración de referencia:** área $A^r$, longitud $\ell^r$, volumen $V^r = A^r \ell^r$
- **Configuración actual (deformada):** área $A$, longitud $\ell$, volumen $V = A \ell$; $N$ es la fuerza axial (positiva en tracción)

#### Medidas de Deformación

Las medidas de deformación a continuación cuantifican exclusivamente el cambio de forma del elemento, independientemente del movimiento de cuerpo rígido.

**Estiramiento** (*stretch*): razón entre la longitud actual y la de referencia.

$$\lambda = \frac{\ell}{\ell^r} \tag{1}$$

> El estiramiento $\lambda = 1$ indica que el elemento no se deformó; $\lambda > 1$ indica alargamiento; $\lambda < 1$ indica acortamiento.

**Alargamiento lineal** (deformación de ingeniería):

$$\varepsilon = \lambda - 1 = \frac{\ell - \ell^r}{\ell^r} \tag{2}$$

> Esta es exactamente la deformación de ingeniería clásica $\varepsilon = \Delta\ell / \ell^r$. Para pequeñas deformaciones coincide con la deformación logarítmica.

**Tasa de alargamiento** (derivada temporal de $\varepsilon$):

$$\dot{\varepsilon} = \frac{\dot{\ell}}{\ell^r} \tag{3}$$

La derivada temporal del estiramiento es $\dot{\lambda} = \dot{\ell}/\ell^r$, por lo tanto $\dot{\varepsilon} = \dot{\lambda}$.

> **¿Por qué usar derivadas temporales?** En las formulaciones incrementales y dinámicas, las ecuaciones de equilibrio se escriben en términos de tasas (derivadas en el tiempo). Esto permite linealizar las ecuaciones no lineales en cada paso de tiempo o iteración.

---

### 2.2 Tensiones y Potencia de los Esfuerzos Internos

#### Tensiones

Existen dos definiciones de tensión axial:

**Tensión Nominal** (referida al área de referencia):

$$\sigma = \frac{N}{A^r} \tag{4}$$

**Tensión de Cauchy** (referida al área actual, tensión "verdadera"):

$$\sigma_c = \frac{N}{A} \tag{5}$$

> **¿Cuál usar?** La tensión nominal es conveniente en la formulación Lagrangiana (referenciada a la configuración original), pues $A^r$ es constante. La tensión de Cauchy es la tensión física real, usada en criterios de resistencia. Para materiales casi incompresibles o con grandes cambios de área, la diferencia es significativa.

#### Potencia de los Esfuerzos Internos

La **potencia de los esfuerzos internos** es el trabajo por unidad de tiempo realizado por las tensiones internas:

$$P_\text{int} = N \dot{\ell} \tag{6}$$

> **Deducción:** La fuerza axial $N$ realiza trabajo cuando la longitud $\ell$ varía. La tasa de trabajo es $P = F \cdot v$, y aquí $v = \dot{\ell}$.

**Potencia por unidad de volumen de referencia:**

$$p_\text{int} = \frac{P_\text{int}}{V^r} = \frac{N}{A^r} \cdot \frac{\dot{\ell}}{\ell^r} = \sigma\, \dot{\varepsilon} \tag{7}$$

> La expresión $p_\text{int} = \sigma \dot{\varepsilon}$ es el producto **tensión nominal × tasa de deformación** y es el punto de partida para el Principio de los Trabajos Virtuales.

**Trabajo de los Esfuerzos Internos** (integral en el tiempo):

$$W_\text{int} = \int_{t_1}^{t_2} P_\text{int} \; dt \tag{8}$$

**Trabajo de las Tensiones** (por unidad de volumen de referencia):

$$w_\sigma = \int_{t_1}^{t_2} p_\text{int} \; dt \tag{9}$$

#### Tasa de Tensionamiento

$$\dot{\sigma} = \frac{\dot{N}}{A^r} \tag{10}$$

#### Potencial de las Tensiones

Para un material **elástico**, existe una función potencial $\psi(\varepsilon)$ tal que:

$$\sigma = \frac{\partial \psi}{\partial \varepsilon} \tag{11}$$

La derivada temporal del potencial es:

$$\dot{\psi} = \frac{\partial \psi}{\partial \varepsilon}\, \dot{\varepsilon} = \sigma\, \dot{\varepsilon} \tag{12}$$

> **¿Por qué es importante?** La existencia del potencial elástico garantiza que el trabajo realizado por el material es conservativo: al volver al estado inicial, ninguna energía se disipa. Esa es la definición de elasticidad.

**Módulo tangente de rigidez:**

$$\mathcal{D} = \frac{\partial \sigma}{\partial \varepsilon} = \frac{\partial^2 \psi}{\partial \varepsilon^2} \tag{13}$$

> $\mathcal{D}$ es el equivalente unidimensional del tensor constitutivo (tensor de elasticidad). Relaciona incrementos de tensión con incrementos de deformación: $d\sigma = \mathcal{D}\, d\varepsilon$.

---

### 2.3 Elasticidad y Ley Constitutiva

#### Elasticidad General

Para un material elástico, la tensión es una función exclusiva de la deformación:

$$\sigma = \hat{\sigma}(\varepsilon) \tag{13b}$$

El potencial existe y viene dado por:

$$\psi = \int_0^{\varepsilon} \hat{\sigma}(\eta)\, d\eta \tag{14}$$

de modo que $\sigma = \partial\psi/\partial\varepsilon$.

#### Elasticidad Lineal

Para materiales con respuesta lineal (Ley de Hooke generalizada), con tensión inicial $\sigma_0$:

$$\sigma = E\, \varepsilon + \sigma_0 \tag{15}$$

donde $\sigma_0$ es la **tensión inicial** (pretensión), satisfaciendo $\sigma = \sigma_0$ cuando $\varepsilon = 0$.

**Caso sin tensión inicial** ($\sigma_0 = 0$):

$$\sigma = E\, \varepsilon \tag{16}$$

$$\psi = \frac{1}{2}\, E\, \varepsilon^2 \tag{17}$$

$$\mathcal{D} = E \tag{18}$$

> Aquí $E$ es el módulo de elasticidad longitudinal (módulo de Young). Para el acero $E \approx 200$ GPa; para el hormigón $E \approx 30$ GPa.

> **Nota:** Aunque la ley constitutiva sea lineal ($\sigma = E\varepsilon$), la relación entre deformación y desplazamientos nodales puede ser no lineal para grandes desplazamientos. Ese es exactamente el caso de la formulación geométricamente exacta aquí estudiada.

---

## 3. Formulación Vectorial del Elemento

### 3.1 Vectores de Posición y Desplazamiento

Se adopta un sistema de coordenadas cartesianas con vectores base $\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$. Un elemento de armadura tiene dos nodos: nodo 1 y nodo 2.

```
              2  (nodo 2 — actual)
             /
      l^r  / l
           /  e
   1(ref) /
         1  (nodo 1 — actual)
```

**Vector posición del nodo** $I$ en la configuración actual: $\mathbf{x}_I \in \mathbb{R}^{n_{sd}}$ ($n_{sd} = 2$ o $3$).

**Vector desplazamiento del nodo** $I$:

$$\mathbf{u}_I = \mathbf{x}_I - \mathbf{x}_I^r \tag{19}$$

**Vector director actual** (del nodo 1 al nodo 2):

$$\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1 \tag{20}$$

**Longitud actual al cuadrado:**

$$\ell^2 = \boldsymbol{\ell} \cdot \boldsymbol{\ell} = \boldsymbol{\ell}^T \boldsymbol{\ell} \tag{21}$$

**Vector unitario en la dirección actual:**

$$\mathbf{e} = \frac{\boldsymbol{\ell}}{\ell} \tag{22}$$

> El vector $\mathbf{e}$ apunta del nodo 1 al nodo 2 en la configuración deformada. Su dirección cambia conforme la estructura se deforma — de ahí la naturaleza geométricamente no lineal del problema.

---

### 3.2 Derivada Temporal del Vector Unitario

La derivada temporal de $\mathbf{e}$ es necesaria para obtener la tasa de deformación en términos de las velocidades nodales.

**Derivando** $\mathbf{e} = \boldsymbol{\ell}/\ell$:

$$\dot{\mathbf{e}} = \frac{\dot{\boldsymbol{\ell}}}{\ell} - \frac{\dot{\ell}}{\ell^2}\, \boldsymbol{\ell} \tag{23a}$$

**Tasa de variación de la longitud.** De $\ell^2 = \boldsymbol{\ell} \cdot \boldsymbol{\ell}$, derivando en el tiempo:

$$2\ell\, \dot{\ell} = 2\, \boldsymbol{\ell} \cdot \dot{\boldsymbol{\ell}} \quad \Longrightarrow \quad \dot{\ell} = \frac{\boldsymbol{\ell} \cdot \dot{\boldsymbol{\ell}}}{\ell} = \mathbf{e} \cdot \dot{\boldsymbol{\ell}} \tag{23}$$

Sustituyendo en la expresión de $\dot{\mathbf{e}}$:

$$\dot{\mathbf{e}} = \frac{1}{\ell} \left[ \dot{\boldsymbol{\ell}} - (\mathbf{e} \cdot \dot{\boldsymbol{\ell}})\, \mathbf{e} \right] \tag{24}$$

En forma tensorial compacta:

$$\dot{\mathbf{e}} = \frac{1}{\ell} \left( \mathbf{I} - \mathbf{e} \otimes \mathbf{e} \right) \dot{\boldsymbol{\ell}} \tag{25}$$

donde $(\mathbf{e} \otimes \mathbf{e})\dot{\boldsymbol{\ell}} = (\mathbf{e} \cdot \dot{\boldsymbol{\ell}})\,\mathbf{e}$ y $\mathbf{I}$ es el tensor identidad. En notación matricial equivalente:

$$\dot{\mathbf{e}} = \frac{1}{\ell} \left( \mathbf{I} - \mathbf{e}\, \mathbf{e}^T \right) \dot{\boldsymbol{\ell}} \tag{25b}$$

> **Interpretación geométrica:** El tensor $(\mathbf{I} - \mathbf{e} \otimes \mathbf{e})$ es el **proyector ortogonal** al vector $\mathbf{e}$. Extrae únicamente la componente de $\dot{\boldsymbol{\ell}}$ perpendicular a la dirección axial — que es justamente la que hace girar a $\mathbf{e}$.

---

### 3.3 Vectores del Elemento y Fuerza Interna

#### Vectores Nodales del Elemento

Se agrupan las posiciones y desplazamientos de los dos nodos en vectores de elemento:

$$\mathbf{x}_e^r = \begin{bmatrix} \mathbf{x}_1^r \\ \mathbf{x}_2^r \end{bmatrix}, \qquad \mathbf{x}_e = \begin{bmatrix} \mathbf{x}_1 \\ \mathbf{x}_2 \end{bmatrix} \tag{26}$$

$$\mathbf{u}_e = \begin{bmatrix} \mathbf{u}_1 \\ \mathbf{u}_2 \end{bmatrix} = \boldsymbol{\rho} \tag{27}$$

$\boldsymbol{\rho}$ es el **vector de desplazamientos nodales del elemento** $e$.

#### Operador de Diferencia

El vector director puede escribirse como:

$$\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1 = \boldsymbol{\Phi}\, \mathbf{x}_e, \qquad \boldsymbol{\Phi} = \begin{bmatrix} -\mathbf{I} & \mathbf{I} \end{bmatrix} \tag{28}$$

Derivando en el tiempo:

$$\dot{\boldsymbol{\ell}} = \boldsymbol{\Phi}\, \dot{\mathbf{u}}_e = \boldsymbol{\Phi}\, \dot{\boldsymbol{\rho}} \tag{29}$$

La tasa de longitud queda:

$$\dot{\ell} = \mathbf{e}^T \dot{\boldsymbol{\ell}} = \mathbf{e}^T \boldsymbol{\Phi}\, \dot{\boldsymbol{\rho}} \tag{30}$$

#### Vector de Fuerza Interna del Elemento

```
         RM                          RM
   -Ne <--+--------  e ->  ----------+--> Ne
        nodo 1          l          nodo 2
```

El vector de fuerzas internas del elemento $e$, actuando en sus dos nodos, es:

$$\mathbf{P}_e = \mathbf{R}_e = \begin{bmatrix} -N\mathbf{e} \\ +N\mathbf{e} \end{bmatrix} = N\, \boldsymbol{\Phi}^T\, \mathbf{e} \tag{31}$$

> **Física:** $N$ es la fuerza axial en el elemento. En el nodo 1 la reacción interna es $-N\mathbf{e}$; en el nodo 2 es $+N\mathbf{e}$. El signo de $N$ define tracción ($N > 0$) o compresión ($N < 0$).

**Potencia de los Esfuerzos Internos del elemento:**

$$P_\text{int} = N\, \dot{\ell} = \mathbf{P}_e \cdot \dot{\mathbf{u}}_e \tag{32}$$

**Demostración:**

$$P_\text{int} = N\, \mathbf{e}^T \boldsymbol{\Phi}\, \dot{\boldsymbol{\rho}} = \left(N\, \boldsymbol{\Phi}^T \mathbf{e}\right)^T \dot{\boldsymbol{\rho}} = \mathbf{P}_e^T \dot{\boldsymbol{\rho}} = \mathbf{P}_e \cdot \dot{\mathbf{u}}_e \tag{33}$$

> Esta equivalencia es fundamental: la potencia puede calcularse tanto como $N\dot{\ell}$ (escalar, grandeza del elemento) como $\mathbf{P}_e \cdot \dot{\mathbf{u}}_e$ (producto de vectores nodales). La segunda forma es la base del Método de los Elementos Finitos.

---

### 3.4 Tasa de Variación de la Fuerza Interna — Matriz de Rigidez Tangente

La **matriz de rigidez tangente** del elemento relaciona la tasa de variación de las fuerzas internas con la tasa de variación de los desplazamientos nodales. Es la piedra angular del método incremental de Newton-Raphson.

**Expresión de la fuerza interna:**

$$\mathbf{P} = A^r\, \sigma\, \boldsymbol{\Phi}^T\, \mathbf{e} \tag{34}$$

**Derivando en el tiempo** y sustituyendo las relaciones:

$$\dot{\mathbf{e}} = \frac{1}{\ell}(\mathbf{I} - \mathbf{e}\,\mathbf{e}^T)\dot{\boldsymbol{\ell}}, \quad \dot{\boldsymbol{\ell}} = \boldsymbol{\Phi}\dot{\boldsymbol{\rho}}, \quad \dot{\sigma} = \mathcal{D}\dot{\varepsilon}, \quad \dot{\varepsilon} = \frac{\dot{\ell}}{\ell^r}, \quad \dot{\ell} = \mathbf{e}^T\boldsymbol{\Phi}\dot{\boldsymbol{\rho}}$$

se obtiene:

$$\dot{\mathbf{P}} = \frac{A^r \mathcal{D}}{\ell^r}\, \boldsymbol{\Phi}^T\, \mathbf{e}\, \mathbf{e}^T\, \boldsymbol{\Phi}\, \dot{\boldsymbol{\rho}} + \frac{A^r \sigma}{\ell}\, \boldsymbol{\Phi}^T\, (\mathbf{I} - \mathbf{e}\,\mathbf{e}^T)\, \boldsymbol{\Phi}\, \dot{\boldsymbol{\rho}} \tag{36}$$

Por lo tanto:

$$\dot{\mathbf{P}} = \mathbf{k}_e\, \dot{\boldsymbol{\rho}} \qquad \Longleftrightarrow \qquad \dot{\mathbf{R}}_e = \mathbf{k}_e\, \dot{\mathbf{u}}_e \tag{37}$$

con la **matriz de rigidez tangente del elemento**:

$$\mathbf{k}_e = \mathbf{k}_e^m + \mathbf{k}_e^g \tag{38}$$

donde:

$$\mathbf{k}_e^m = \frac{A^r \mathcal{D}}{\ell^r}\, \boldsymbol{\Phi}^T\, \mathbf{e}\, \mathbf{e}^T\, \boldsymbol{\Phi} \tag{38a}$$

$$\mathbf{k}_e^g = \frac{A^r \sigma}{\ell}\, \boldsymbol{\Phi}^T\, (\mathbf{I} - \mathbf{e}\,\mathbf{e}^T)\, \boldsymbol{\Phi} \tag{38b}$$

#### Descomposición de la Rigidez Tangente

La matriz $\mathbf{k}_e$ se descompone en dos partes con significados físicos distintos.

**Parte material** $\mathbf{k}_e^m$: depende del módulo de elasticidad tangente $\mathcal{D}$. Representa la rigidez que el material opone al ser deformado axialmente.

$$\mathbf{k}_e^m = \begin{bmatrix} \mathbf{k}^m & -\mathbf{k}^m \\ -\mathbf{k}^m & \mathbf{k}^m \end{bmatrix}, \qquad \mathbf{k}^m = \frac{V^r \mathcal{D}}{(\ell^r)^2}\; (\mathbf{e} \otimes \mathbf{e}) \tag{40}$$

**Parte geométrica** $\mathbf{k}_e^g$: depende de la fuerza axial actual $N = A^r \sigma$ y de la geometría corriente. Es responsable de los fenómenos de pandeo.

$$\mathbf{k}_e^g = \begin{bmatrix} \mathbf{k}^g & -\mathbf{k}^g \\ -\mathbf{k}^g & \mathbf{k}^g \end{bmatrix}, \qquad \mathbf{k}^g = \frac{N}{\ell}\; (\mathbf{I} - \mathbf{e} \otimes \mathbf{e}) \tag{41}$$

> **Interpretación física de** $\mathbf{k}^g$**:** Cuando una barra está traccionada ($N > 0$), adquiere rigidez transversal — como una cuerda tensada. Cuando está comprimida ($N < 0$), la rigidez transversal es negativa, lo que puede conducir a la inestabilidad (pandeo). Ese efecto es capturado por la parte geométrica.

La rigidez tangente implica:

$$\frac{\partial \mathbf{P}}{\partial \boldsymbol{\rho}} = \mathbf{k}_e \tag{42}$$

#### Potencia Virtual Interna y Trabajo Virtual Externo

El **principio de los trabajos virtuales** es el fundamento de la formulación débil (variacional) del equilibrio.

$$\delta P_\text{int} = N\, \delta\ell = \mathbf{P} \cdot \delta\boldsymbol{\rho} \tag{43}$$

$$\delta W_\text{ext} = N\, \delta\ell = \mathbf{P} \cdot \delta\boldsymbol{\rho} \tag{44}$$

> **¿Por qué los trabajos virtuales?** La igualdad $\delta W_\text{int} = \delta W_\text{ext}$ para todo desplazamiento virtual admisible es equivalente exactamente a las ecuaciones de equilibrio. Esta formulación es más robusta que la forma fuerte para construir aproximaciones numéricas.

---

## 4. Formulación Vectorial de la Estructura

Ahora se pasa del elemento aislado a la estructura completa, con $N_\text{nodos}$ nodos y $N_\text{el}$ elementos.

### 4.1 Tabla de Conectividad y Matriz Booleana

#### Ejemplo: Armadura con 5 nodos y 6 elementos

```
         5
        /|\
       / | \
      / (5) (6)
     /   |   \
  R3 3---(4)--4 R4
     |  / \  |
    (1) (2)(3)|
     | /     \|
  R1 1         2 R2
```

**Tabla de Conectividad** (define la topología de la malla):

| Elemento | Nodo 1 | Nodo 2 |
|----------|--------|--------|
| 1        | 1      | 3      |
| 2        | 1      | 4      |
| 3        | 2      | 4      |
| 4        | 3      | 4      |
| 5        | 3      | 5      |
| 6        | 5      | 4      |

#### Vector Global de Desplazamientos

Agrupa los vectores de desplazamiento de todos los nodos:

$$\mathbf{r} = \begin{bmatrix} \mathbf{u}_1 \\ \mathbf{u}_2 \\ \mathbf{u}_3 \\ \mathbf{u}_4 \\ \mathbf{u}_5 \end{bmatrix} \tag{47}$$

#### Vector Global de Fuerzas Externas

$$\mathbf{R}_\text{ext} = \begin{bmatrix} \mathbf{R}_1 \\ \mathbf{R}_2 \\ \mathbf{R}_3 \\ \mathbf{R}_4 \\ \mathbf{R}_5 \end{bmatrix} \tag{48}$$

**Potencia de los Esfuerzos Externos:**

$$P_\text{ext} = \mathbf{R}_\text{ext} \cdot \dot{\mathbf{r}} = \mathbf{R}_\text{ext}^T\, \dot{\mathbf{r}} \tag{49}$$

#### Matriz Booleana de Conectividad

La matriz $\mathbf{A}_e$ **extrae** del vector global $\mathbf{r}$ los desplazamientos nodales del elemento $e$:

$$\mathbf{u}_e = \mathbf{A}_e\, \mathbf{r} \qquad \Longleftrightarrow \qquad \boldsymbol{\rho} = \mathbf{A}_e\, \mathbf{r} \tag{50}$$

Para el **elemento 3** (nodos 2 y 4), en un problema 2D ($n_{sd} = 2$):

$$\mathbf{A}_e = \begin{bmatrix} \mathbf{0} & \mathbf{I} & \mathbf{0} & \mathbf{0} & \mathbf{0} \\ \mathbf{0} & \mathbf{0} & \mathbf{0} & \mathbf{I} & \mathbf{0} \end{bmatrix} \tag{51}$$

dimensiones: $(2\, n_{sd}) \times (N_\text{nodos}\, n_{sd})$.

> **Papel de la matriz** $\mathbf{A}_e$**:** En el sentido directo $\boldsymbol{\rho} = \mathbf{A}_e \mathbf{r}$ extrae los grados de libertad del elemento. En el sentido transpuesto $\mathbf{A}_e^T$ distribuye las fuerzas del elemento de vuelta al vector global — esto es el **ensamblaje**. En la práctica computacional, esta operación se realiza sin construir $\mathbf{A}_e$ explícitamente, usando directamente la tabla de conectividad.

---

### 4.2 Potencia Interna de la Estructura y Vector de Esfuerzos Internos

#### Potencia Interna Total

La potencia interna de la estructura es la suma de las potencias de todos los elementos:

$$P_\text{int} = \sum_{e=1}^{N_\text{el}} \mathbf{R}_e \cdot \dot{\mathbf{u}}_e = \sum_{e=1}^{N_\text{el}} \mathbf{P}_e^T\, \dot{\boldsymbol{\rho}}_e \tag{52}$$

Usando $\dot{\mathbf{u}}_e = \mathbf{A}_e\, \dot{\mathbf{r}}$:

$$P_\text{int} = \sum_{e=1}^{N_\text{el}} \left(\mathbf{A}_e^T\, \mathbf{P}_e\right)^T \cdot \dot{\mathbf{r}} = \mathbf{R}_\text{int}^T\, \dot{\mathbf{r}} \tag{53}$$

#### Vector de Esfuerzos Internos de la Estructura

$$\mathbf{R}_\text{int} = \sum_{e=1}^{N_\text{el}} \mathbf{A}_e^T\, \mathbf{R}_e = \sum_{e=1}^{N_\text{el}} \mathbf{A}_e^T\, \mathbf{P}_e \tag{54}$$

> **Esta ecuación es el núcleo del MEF:** transforma las fuerzas internas de cada elemento en el vector global de fuerzas internas, mediante la operación de ensamblaje $\mathbf{A}_e^T$.

---

### 4.3 Equilibrio Nodal y de la Estructura

#### Equilibrio del Nodo $i$

Para cada nodo $i$, las fuerzas externas aplicadas $\mathbf{R}_{\text{ext},i}$ deben ser equilibradas por las fuerzas internas $\mathbf{R}_{\text{int},i}$ transmitidas por los elementos conectados al nodo:

$$\mathbf{R}_{\text{ext},i} = \mathbf{R}_{\text{int},i} \tag{55}$$

**Vector de Residuos Nodales:**

$$\mathbf{R}_i = \mathbf{R}_{\text{ext},i} - \mathbf{R}_{\text{int},i} = \mathbf{0} \tag{56}$$

**Equilibrio por Trabajos Virtuales:**

$$\mathbf{R}_i \cdot \delta\mathbf{u}_i = 0, \qquad \forall\; \delta\mathbf{u}_i \tag{57}$$

#### Equilibrio Global de la Estructura

Reuniendo el equilibrio de todos los nodos:

$$\mathbf{R} = \mathbf{R}_\text{ext} - \mathbf{R}_\text{int} = \mathbf{0} \tag{58}$$

**Formulación por Trabajos Virtuales:**

$$\delta W = \mathbf{R} \cdot \delta\mathbf{r} = 0, \qquad \forall\; \delta\mathbf{r} \tag{59}$$

o equivalentemente:

$$\delta W = \sum_{i=1}^{N_\text{nodos}} \delta W_i = 0, \qquad \forall\; \delta\mathbf{u}_i \tag{60}$$

> **Forma fuerte vs. forma débil:** La ecuación $\mathbf{R}(\mathbf{r}) = \mathbf{0}$ es la forma fuerte (equilibrio puntual en cada nodo). La ecuación $\mathbf{R} \cdot \delta\mathbf{r} = 0 \;\forall\delta\mathbf{r}$ es la forma débil (Principio de los Trabajos Virtuales). Para elementos finitos con grados de libertad nodales, ambas son equivalentes.

---

### 4.4 Problema Estático y Cadena de Cálculo

Para un material elástico, las grandezas dependen únicamente de la configuración actual:

$$\sigma = \hat{\sigma}(\varepsilon), \qquad \varepsilon = \hat{\varepsilon}(\mathbf{r}), \qquad \mathbf{R}_\text{int} = \hat{\mathbf{R}}_\text{int}(\mathbf{r})$$

El problema estático es: **dado $\mathbf{R}_\text{ext}$, resolver**

$$\mathbf{R}(\mathbf{r}) = \mathbf{R}_\text{ext} - \mathbf{R}_\text{int}(\mathbf{r}) = \mathbf{0} \tag{61}$$

**y obtener el vector de desplazamientos nodales $\mathbf{r}$.**

#### Cadena de Posprocesamiento

Una vez obtenido $\mathbf{r}$, se calculan deformaciones y tensiones **en los elementos**:

$$\mathbf{r} \;\xrightarrow{\text{elem. }e}\; \varepsilon_e \;\xrightarrow{\text{ley constitutiva}}\; \sigma_e \tag{62}$$

Para el elemento $e$:

1. Extraer desplazamientos: $\boldsymbol{\rho} = \mathbf{A}_e\, \mathbf{r}$
2. Calcular posiciones actuales: $\mathbf{x}_{1,2} = \mathbf{x}_{1,2}^r + \mathbf{u}_{1,2}$
3. Calcular $\boldsymbol{\ell} = \mathbf{x}_2 - \mathbf{x}_1$, $\;\ell = \|\boldsymbol{\ell}\|$, $\;\varepsilon = \ell/\ell^r - 1$
4. Calcular $\sigma = E\varepsilon$ (o ley constitutiva general)
5. Calcular $N = A^r\, \sigma$

> **Este es el flujo típico de un código de elementos finitos:** resolver el sistema no lineal para $\mathbf{r}$, y luego recorrer los elementos para calcular deformaciones y tensiones. La ecuación (61) es no lineal en $\mathbf{r}$ (pues $\mathbf{R}_\text{int}$ depende de la geometría deformada) y se resuelve iterativamente mediante el método de Newton-Raphson.

---

## 5. Implementación en Fortran

A continuación se presenta una implementación comentada de los núcleos computacionales del elemento de armadura en **Fortran 90/95**, lenguaje ampliamente utilizado en ingeniería estructural de alto rendimiento.

### 5.1 Módulo de Datos

```fortran
module armadura_datos
  implicit none

  integer, parameter :: dp = kind(1.0d0)  ! doble precisión

  ! Parámetros de la estructura
  integer  :: nnos    ! número de nodos
  integer  :: nel     ! número de elementos
  integer  :: nsd     ! dimensiones espaciales (2 o 3)
  integer  :: ndof    ! grados de libertad totales = nnos * nsd

  ! Arrays globales
  real(dp), allocatable :: xr(:,:)    ! coordenadas de referencia  (nsd x nnos)
  real(dp), allocatable :: r(:)       ! desplazamientos nodales globales (ndof)
  real(dp), allocatable :: Rext(:)    ! fuerzas externas globales (ndof)
  real(dp), allocatable :: Rint(:)    ! fuerzas internas globales (ndof)
  real(dp), allocatable :: Ar(:)      ! área de referencia (nel)
  real(dp), allocatable :: lr(:)      ! longitud de referencia (nel)
  real(dp), allocatable :: E_mod(:)   ! módulo de Young (nel)
  integer,  allocatable :: conec(:,:) ! conectividad (2 x nel)

end module armadura_datos
```

### 5.2 Cálculo de las Grandezas del Elemento

```fortran
subroutine elemento_armadura(e, r_global, N_axial, eps, sigma, Re, ke)
  !-----------------------------------------------------------------
  ! Calcula las grandezas del elemento de armadura e:
  !   N_axial  : fuerza axial
  !   eps      : deformacion de alargamiento
  !   sigma    : tension nominal
  !   Re       : vector de fuerzas internas del elemento (2*nsd)
  !   ke       : matriz de rigidez tangente del elemento (2*nsd x 2*nsd)
  !-----------------------------------------------------------------
  use armadura_datos
  implicit none

  integer,  intent(in)  :: e
  real(dp), intent(in)  :: r_global(ndof)
  real(dp), intent(out) :: N_axial, eps, sigma
  real(dp), intent(out) :: Re(2*nsd), ke(2*nsd, 2*nsd)

  integer  :: no1, no2, i, j, i1, i2
  real(dp) :: x1r(nsd), x2r(nsd)
  real(dp) :: u1(nsd),  u2(nsd)
  real(dp) :: x1(nsd),  x2(nsd)
  real(dp) :: lvec(nsd)
  real(dp) :: evec(nsd)
  real(dp) :: l_act, l_ref
  real(dp) :: km(nsd,nsd), kg(nsd,nsd)
  real(dp) :: Imat(nsd,nsd), eet(nsd,nsd)
  real(dp) :: D_tang

  ! ---- nodos del elemento ----
  no1 = conec(1, e)
  no2 = conec(2, e)

  ! ---- posiciones de referencia ----
  x1r = xr(:, no1)
  x2r = xr(:, no2)

  ! ---- desplazamientos nodales ----
  i1 = (no1 - 1)*nsd + 1
  i2 = (no2 - 1)*nsd + 1
  u1 = r_global(i1 : i1 + nsd - 1)
  u2 = r_global(i2 : i2 + nsd - 1)

  ! ---- posiciones actuales ----
  x1 = x1r + u1
  x2 = x2r + u2

  ! ---- vector director actual: lvec = x2 - x1  [Ec. 20] ----
  lvec = x2 - x1

  ! ---- longitud actual ----
  l_act = sqrt(dot_product(lvec, lvec))

  ! ---- longitud de referencia ----
  l_ref = lr(e)

  ! ---- vector unitario: evec = lvec / l_act  [Ec. 22] ----
  evec = lvec / l_act

  ! ---- deformacion: eps = l/l^r - 1  [Ec. 2] ----
  eps = l_act / l_ref - 1.0_dp

  ! ---- tension nominal: sigma = E * eps  [Ec. 16] ----
  D_tang = E_mod(e)
  sigma  = D_tang * eps

  ! ---- fuerza axial: N = A^r * sigma ----
  N_axial = Ar(e) * sigma

  ! ---- vector de fuerzas internas  [Ec. 31] ----
  Re(    1 :   nsd) = -N_axial * evec
  Re(nsd+1 : 2*nsd) =  N_axial * evec

  ! ---- rigidez tangente  [Ec. 38] ----

  ! Tensor identidad
  Imat = 0.0_dp
  do i = 1, nsd
    Imat(i, i) = 1.0_dp
  end do

  ! Producto externo e * e^T
  do i = 1, nsd
    do j = 1, nsd
      eet(i, j) = evec(i) * evec(j)
    end do
  end do

  ! k^m = (A^r * D / l^r) * (e x e^T)   [Ec. 40]
  km = (Ar(e) * D_tang / l_ref) * eet

  ! k^g = (N / l) * (I - e x e^T)        [Ec. 41]
  kg = (N_axial / l_act) * (Imat - eet)

  ! Ensamblar ke en bloques [k, -k; -k, k]
  ke = 0.0_dp
  do i = 1, nsd
    do j = 1, nsd
      ke(i,      j     ) =  km(i,j) + kg(i,j)
      ke(i,      j+nsd ) = -(km(i,j) + kg(i,j))
      ke(i+nsd,  j     ) = -(km(i,j) + kg(i,j))
      ke(i+nsd,  j+nsd ) =  km(i,j) + kg(i,j)
    end do
  end do

end subroutine elemento_armadura
```

### 5.3 Ensamblaje del Vector de Fuerzas Internas Globales

```fortran
subroutine ensamblar_Rint(r_global, Rint_global)
  !-----------------------------------------------------------------
  ! Ensambla el vector global de fuerzas internas:
  !   Rint = Sum_e  A_e^T * R_e    [Ec. 54]
  !-----------------------------------------------------------------
  use armadura_datos
  implicit none

  real(dp), intent(in)  :: r_global(ndof)
  real(dp), intent(out) :: Rint_global(ndof)

  integer  :: e, no1, no2, i1, i2
  real(dp) :: Re(2*nsd), ke_aux(2*nsd, 2*nsd)
  real(dp) :: N_aux, eps_aux, sig_aux

  Rint_global = 0.0_dp

  do e = 1, nel
    call elemento_armadura(e, r_global, N_aux, eps_aux, sig_aux, Re, ke_aux)

    no1 = conec(1, e)
    no2 = conec(2, e)
    i1  = (no1 - 1)*nsd + 1
    i2  = (no2 - 1)*nsd + 1

    ! Operacion A_e^T: acumular en las posiciones correctas del vector global
    Rint_global(i1 : i1+nsd-1) = Rint_global(i1 : i1+nsd-1) + Re(1    : nsd  )
    Rint_global(i2 : i2+nsd-1) = Rint_global(i2 : i2+nsd-1) + Re(nsd+1: 2*nsd)
  end do

end subroutine ensamblar_Rint
```

### 5.4 Vector Residual y Criterio de Convergencia

```fortran
subroutine calcular_residuo(r_global, Rext_global, Res, norm_res)
  !-----------------------------------------------------------------
  ! Calcula el vector residual R = Rext - Rint   [Ec. 58]
  ! y su norma (criterio de convergencia de Newton-Raphson)
  !-----------------------------------------------------------------
  use armadura_datos
  implicit none

  real(dp), intent(in)  :: r_global(ndof), Rext_global(ndof)
  real(dp), intent(out) :: Res(ndof), norm_res

  real(dp) :: Rint_global(ndof)

  call ensamblar_Rint(r_global, Rint_global)

  Res      = Rext_global - Rint_global
  norm_res = sqrt(dot_product(Res, Res))

end subroutine calcular_residuo
```

> **Método de Newton-Raphson:** La ecuación $\mathbf{R}(\mathbf{r}) = \mathbf{0}$ es no lineal. Para resolverla iterativamente, se linealiza en torno a la solución corriente $\mathbf{r}^{(k)}$:
>
> $$\mathbf{R}\!\left(\mathbf{r}^{(k+1)}\right) \approx \mathbf{R}\!\left(\mathbf{r}^{(k)}\right) + \mathbf{K}_T^{(k)}\, \Delta\mathbf{r} = \mathbf{0}$$
>
> donde $\mathbf{K}_T = \sum_e \mathbf{A}_e^T\, \mathbf{k}_e\, \mathbf{A}_e$ es la **matriz de rigidez tangente global**. En cada iteración se resuelve $\mathbf{K}_T\, \Delta\mathbf{r} = -\mathbf{R}$ y se actualiza $\mathbf{r}^{(k+1)} = \mathbf{r}^{(k)} + \Delta\mathbf{r}$.

---

## 6. Resumen de las Ecuaciones Principales

| N° | Nombre | Expresión |
|----|--------|-----------|
| (1) | Estiramiento | $\lambda = \ell / \ell^r$ |
| (2) | Alargamiento lineal | $\varepsilon = \lambda - 1$ |
| (3) | Tasa de deformación | $\dot{\varepsilon} = \dot{\ell}/\ell^r$ |
| (4) | Tensión nominal | $\sigma = N/A^r$ |
| (5) | Tensión de Cauchy | $\sigma_c = N/A$ |
| (6) | Potencia interna | $P_\text{int} = N\dot{\ell}$ |
| (7) | Potencia por vol. ref. | $p_\text{int} = \sigma\dot{\varepsilon}$ |
| (11) | Potencial elástico | $\sigma = \partial\psi/\partial\varepsilon$ |
| (13) | Módulo tangente | $\mathcal{D} = \partial\sigma/\partial\varepsilon$ |
| (14) | Potencial general | $\psi = \int_0^{\varepsilon} \hat{\sigma}(\eta)\, d\eta$ |
| (16) | Ley de Hooke | $\sigma = E\varepsilon$ |
| (22) | Vector unitario actual | $\mathbf{e} = \boldsymbol{\ell}/\ell$ |
| (23) | Tasa de longitud | $\dot{\ell} = \mathbf{e} \cdot \dot{\boldsymbol{\ell}}$ |
| (25) | Tasa del vector unitario | $\dot{\mathbf{e}} = \ell^{-1}(\mathbf{I} - \mathbf{e}\otimes\mathbf{e})\dot{\boldsymbol{\ell}}$ |
| (31) | Fuerza interna del elemento | $\mathbf{R}_e = N\, \boldsymbol{\Phi}^T\, \mathbf{e}$ |
| (38) | Rigidez tangente | $\mathbf{k}_e = \mathbf{k}_e^m + \mathbf{k}_e^g$ |
| (50) | Extracción de GDL | $\mathbf{u}_e = \mathbf{A}_e\, \mathbf{r}$ |
| (54) | Vector de esfuerzos internos | $\mathbf{R}_\text{int} = \sum_e \mathbf{A}_e^T\, \mathbf{R}_e$ |
| (58) | Equilibrio global | $\mathbf{R} = \mathbf{R}_\text{ext} - \mathbf{R}_\text{int} = \mathbf{0}$ |

---

## 7. Referencias

- **Crisfield, M.A.** (1991). *Non-linear Finite Element Analysis of Solids and Structures*, Vol. 1. Wiley.
- **Belytschko, T., Liu, W.K., Moran, B.** (2000). *Nonlinear Finite Elements for Continua and Structures*. Wiley.
- **Bonet, J., Wood, R.D.** (2008). *Nonlinear Continuum Mechanics for Finite Element Analysis*. Cambridge University Press.
- **Bathe, K.J.** (1996). *Finite Element Procedures*. Prentice Hall.

---

*Próximo capítulo: **2 — Estática de Armaduras** (resolución iterativa de Newton-Raphson, control de arco, ejemplos numéricos).*
