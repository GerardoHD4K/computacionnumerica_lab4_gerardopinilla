# Informe Técnico — Evaluación Laboratorio 4: Sistema frontal de junio 2023 en el Maule

---

## Identificación

| Campo             | Detalle                                                      |
| :---------------- | :----------------------------------------------------------- |
| **Asignatura**    | Computación Numérica (INF-321)                               |
| **Carrera**       | Ingeniería Civil Informática, Universidad Católica del Maule |
| **Docente**       | Juan Manuel Cabezas Contardo                                 |
| **Estudiante(s)** | Matías Araya · Gerardo Pinilla                               |
| **Sección**       | Sección 2                                                    |
| **Fecha**         | Talca, diciembre de 2026                                     |

> **Convención numérica:** Todos los cálculos internos en `src/` se ejecutan en doble precisión (`float64`) sin redondear pasos intermedios, reportando los resultados con **4 decimales** y sus respectivas **unidades físicas** ($\text{mm}$, $\text{h}$, $\text{días}$, $\text{m}^3\text{/s}$, $\text{m}^3$, $\text{Mm}^3$). En las diferencias divididas de orden $\ge 3$ se indica además entre paréntesis la fracción exacta / 6 decimales para evitar errores de truncamiento prematuro al multiplicar por productos grandes de nodos.

---

## Pregunta 1 — Recuperar el dato perdido (Interpolación de Newton)

El sensor pluviométrico de Talca falló a las 00:00 del 24 de junio ($t = 48,0000\text{ h}$). Se reconstruye el valor faltante mediante un polinomio interpolante de Newton de grado 4 sobre los 5 nodos vecinos $S = \{39, 42, 45, 51, 54\}\text{ h}$.

### Inciso 1.1 — Tabla de diferencias divididas hasta orden 4

**Fórmula utilizada:** Para nodos arbitrarios $x_0 < x_1 < \dots < x_n$ (no equiespaciados, pues entre $x_2 = 45\text{ h}$ y $x_3 = 51\text{ h}$ el salto es de $6\text{ h}$, mientras que en los demás tramos consecutivos es de $3\text{ h}$), las diferencias divididas recursivas de orden $k$ se definen como:

$$f[x_i] = P(x_i), \qquad f[x_i, x_{i+1}, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}$$

**Reemplazo de valores paso a paso:**

- **Orden 1** ($\text{mm/h}$):
  - $f[39, 42] = \frac{77,1000 - 74,4000}{42 - 39} = \frac{2,7000}{3} = 0,9000\text{ mm/h}$
  - $f[42, 45] = \frac{78,4000 - 77,1000}{45 - 42} = \frac{1,3000}{3} = 0,4333\text{ mm/h}\ \left(\frac{13}{30}\right)$
  - $f[45, 51] = \frac{90,6000 - 78,4000}{51 - 45} = \frac{12,2000}{6} = 2,0333\text{ mm/h}\ \left(\frac{61}{30}\right)$
  - $f[51, 54] = \frac{96,8000 - 90,6000}{54 - 51} = \frac{6,2000}{3} = 2,0667\text{ mm/h}\ \left(\frac{31}{15}\right)$
- **Orden 2** ($\text{mm/h}^2$):
  - $f[39, 42, 45] = \frac{13/30 - 9/10}{45 - 39} = \frac{-14/30}{6} = -0,0778\text{ mm/h}^2\ \left(-\frac{7}{90}\right)$
  - $f[42, 45, 51] = \frac{61/30 - 13/30}{51 - 42} = \frac{48/30}{9} = 0,1778\text{ mm/h}^2\ \left(\frac{8}{45}\right)$
  - $f[45, 51, 54] = \frac{31/15 - 61/30}{54 - 45} = \frac{1/30}{9} = 0,0037\text{ mm/h}^2\ \left(\frac{1}{270}\right)$
- **Orden 3** ($\text{mm/h}^3$):
  - $f[39, 42, 45, 51] = \frac{8/45 - (-7/90)}{51 - 39} = \frac{23/90}{12} = 0,0213\text{ mm/h}^3\ \left(\frac{23}{1080} \approx 0,021296\right)$
  - $f[42, 45, 51, 54] = \frac{1/270 - 8/45}{54 - 42} = \frac{-47/270}{12} = -0,0145\text{ mm/h}^3\ \left(-\frac{47}{3240} \approx -0,014506\right)$
- **Orden 4** ($\text{mm/h}^4$):
  - $f[39, 42, 45, 51, 54] = \frac{-47/3240 - 23/1080}{54 - 39} = \frac{-116/3240}{15} = -0,0024\text{ mm/h}^4\ \left(-\frac{29}{12150} \approx -0,002387\right)$

**Tabla Markdown de diferencias divididas (hasta orden 4):**

| $i$ | $x_i$ [h] | $f[x_i]$ [mm] | Orden 1 [mm/h] | Orden 2 [mm/h²] |     Orden 3 [mm/h³]     |     Orden 4 [mm/h⁴]     |
| :-: | :-------: | :-----------: | :------------: | :-------------: | :---------------------: | :---------------------: |
|  0  |    39     |    74,4000    |     0,9000     |    $-0,0778$    |  $0,0213$ ($0,021296$)  | $-0,0024$ ($-0,002387$) |
|  1  |    42     |    77,1000    |     0,4333     |    $0,1778$     | $-0,0145$ ($-0,014506$) |            —            |
|  2  |    45     |    78,4000    |     2,0333     |    $0,0037$     |            —            |            —            |
|  3  |    51     |    90,6000    |     2,0667     |        —        |            —            |            —            |
|  4  |    54     |    96,8000    |       —        |        —        |            —            |            —            |

**Interpretación:** Las diferencias divididas de orden 1 revelan que entre las 15:00 y las 21:00 del 23 de junio ($t \in [39, 45]\text{ h}$) la lluvia era débil ($0,4333$ a $0,9000\text{ mm/h}$), pero entre $t = 45\text{ h}$ y $t = 51\text{ h}$ la tasa media saltó casi cinco veces hasta $2,0333\text{ mm/h}$, reflejando la entrada de un pulso frontal activo justo durante la ventana en que falló el sensor.

---

### Inciso 1.2 — Elección de fórmula de Newton, estimación de $P(48)$ y comparación con la otra forma

**Elección del extremo más cercano y fórmula utilizada:** Comparamos la distancia desde $t = 48,0000\text{ h}$ a los extremos de $S$:

$$|t - x_0| = |48 - 39| = 9,0000\text{ h}, \qquad |t - x_4| = |48 - 54| = 6,0000\text{ h}$$

Como $6,0000\text{ h} < 9,0000\text{ h}$, el punto $t = 48\text{ h}$ está **más cerca de $x_4 = 54\text{ h}$**, por lo que corresponde escribir el polinomio con la **fórmula de Newton regresiva** (usando la diagonal inferior de la tabla):

$$N_4(t) = f[x_4] + f[x_3,x_4](t - x_4) + f[x_2,x_3,x_4](t - x_4)(t - x_3) + f[x_1,x_2,x_3,x_4](t - x_4)(t - x_3)(t - x_2) + f[x_0,x_1,x_2,x_3,x_4](t - x_4)(t - x_3)(t - x_2)(t - x_1)$$

**Reemplazo de valores:** Sustituyendo los coeficientes de la diagonal inferior y evaluando en $t = 48,0000\text{ h}$ (donde $t - 54 = -6$, $t - 51 = -3$, $t - 45 = 3$ y $t - 42 = 6$):

$$N_4(t) = 96,8000 + 2,0667(t - 54) + 0,003704(t - 54)(t - 51) - 0,014506(t - 54)(t - 51)(t - 45) - 0,002387(t - 54)(t - 51)(t - 45)(t - 42)$$

$$N_4(48) = 96,8000 + \left(\frac{31}{15}\right)(-6) + \left(\frac{1}{270}\right)(-6)(-3) + \left(-\frac{47}{3240}\right)(-6)(-3)(3) + \left(-\frac{29}{12150}\right)(-6)(-3)(3)(6)$$

$$N_4(48) = 96,8000 - 12,4000 + 0,0667 - 0,7833 - 0,7733 = \mathbf{82,9100\text{ mm}}$$

**¿Cambiaría el resultado si usara la otra fórmula? Justificación:** **No cambia** (al evaluar la fórmula progresiva completa desde $x_0 = 39\text{ h}$ se obtiene $74,4000 + 8,1000 - 4,2000 + 3,4500 + 1,1600 = \mathbf{82,9100\text{ mm}}$, exactamente el mismo valor). Esto se debe al **Teorema de Unicidad del Polinomio Interpolante**: dados los mismos 5 nodos distintos, existe un único polinomio de grado $\le 4$ que interpola los datos, y las formas progresiva y regresiva son únicamente dos bases algebraicas distintas para expresar ese mismo polinomio. En la práctica numérica se prefiere la regresiva cerca de $x_4$ solo porque los productos $|(t-x_k)|$ son más pequeños ($6, 18, 54, 324$ frente a $9, 54, 162, 486$ en la progresiva), lo que disminuye la amplificación del redondeo si se truncan decimales a mano o si se corta el polinomio en un grado menor.

**Interpretación:** A la medianoche del 24 de junio ($t = 48\text{ h}$) se estima una lluvia acumulada de **$82,9100\text{ mm}$**, valor físicamente consistente con la monotonía creciente del registro pluviométrico ($78,4000\text{ mm} \le 82,9100\text{ mm} \le 90,6000\text{ mm}$).

---

### Inciso 1.3 — Estimación del error agregando el nodo $t = 57\text{ h}$

**Fórmula utilizada:** Al incorporar un sexto nodo $x_5 = 57\text{ h}$ ($P(57) = 102,2000\text{ mm}$), el error de truncamiento cometido por $N_4(t)$ se estima mediante el siguiente término de Newton de orden 5:

$$E_{\text{est}}(t) \approx f[x_0, x_1, x_2, x_3, x_4, x_5]\,(t - x_0)(t - x_1)(t - x_2)(t - x_3)(t - x_4)$$

**Reemplazo de valores:** Completamos la nueva diagonal desde $x_5 = 57\text{ h}$:

- $f[54, 57] = \frac{102,2000 - 96,8000}{57 - 54} = 1,8000\text{ mm/h}$
- $f[51, 54, 57] = \frac{1,8000 - 2,0667}{57 - 51} = -0,0444\text{ mm/h}^2\ \left(-\frac{2}{45}\right)$
- $f[45, 51, 54, 57] = \frac{-2/45 - 1/270}{57 - 45} = -0,004012\text{ mm/h}^3\ \left(-\frac{13}{3240}\right)$
- $f[42, 45, 51, 54, 57] = \frac{-13/3240 - (-47/3240)}{57 - 42} = 0,000700\text{ mm/h}^4\ \left(\frac{17}{24300}\right)$
- $f[39, 42, 45, 51, 54, 57] = \frac{17/24300 - (-29/12150)}{57 - 39} = \frac{75/24300}{18} = \frac{1}{5832} \approx 0,00017147\text{ mm/h}^5$

Evaluando el producto nodal en $t = 48,0000\text{ h}$:

$$\prod_{i=0}^{4}(48 - x_i) = (48 - 39)(48 - 42)(48 - 45)(48 - 51)(48 - 54) = (9)(6)(3)(-3)(-6) = +2916,0000\text{ h}^5$$

$$E_{\text{est}}(48) = \left(\frac{1}{5832}\ \frac{\text{mm}}{\text{h}^5}\right) \cdot \left(2916,0000\text{ h}^5\right) = \mathbf{+0,5000\text{ mm}}$$

**Interpretación:** El estimador polinomial predice una incertidumbre del orden de medio milímetro ($+0,5000\text{ mm}$) y sugiere que un polinomio de grado 5 subiría la estimación hasta $N_5(48) = 82,9100 + 0,5000 = 83,4100\text{ mm}$.

---

### Inciso 1.4 — Error real frente al respaldo $P(48) = 82,4\text{ mm}$ e hipótesis del error

**Fórmulas utilizadas:** Con el dato real recuperado $P(48) = 82,4000\text{ mm}$, calculamos el error real con signo $e(48)$, el error absoluto $E_{\text{abs}}$ y el error relativo $E_{\text{rel}}$:

$$e(48) = P(48) - N_4(48), \qquad E_{\text{abs}} = |P(48) - N_4(48)|, \qquad E_{\text{rel}} = \frac{|P(48) - N_4(48)|}{|P(48)|}$$

**Reemplazo de valores y resultados:**

$$e(48) = 82,4000 - 82,9100 = \mathbf{-0,5100\text{ mm}}$$

$$E_{\text{abs}} = |82,4000 - 82,9100| = \mathbf{0,5100\text{ mm}}$$

$$E_{\text{rel}} = \frac{0,5100\text{ mm}}{82,4000\text{ mm}} = \mathbf{0,0062}\quad (\mathbf{0,6189\,\%})$$

**Comparación en magnitud y signo con el inciso 1.3:**

- **En magnitud:** Ambos coinciden de manera notable ($E_{\text{abs}} = 0,5100\text{ mm}$ frente a $|E_{\text{est}}(48)| = 0,5000\text{ mm}$, apenas $0,0100\text{ mm}$ de diferencia), confirmando que el término de orden 5 captura muy bien la escala del error ($O(0,5\text{ mm})$).
- **En signo:** Tienen **signos opuestos** ($e(48) = -0,5100\text{ mm} < 0$, es decir, $N_4(48)$ **sobreestimó** el dato real, mientras que $E_{\text{est}}(48) = +0,5000\text{ mm} > 0$ predecía una subestimación).

**¿Qué hipótesis de la fórmula del error no se cumple del todo con datos de lluvia?**
La fórmula teórica del resto, $P(t) - N_4(t) = \frac{P^{(5)}(\xi)}{5!}\prod_{i=0}^4(t - x_i)$, exige que $P(t)$ sea **cinco veces continuamente diferenciable ($P \in C^5[39, 57]$)** y, para que $f[x_0,\dots,x_5]$ aproxime bien el signo y valor de $\frac{P^{(5)}(\xi)}{5!}$, requiere que $P^{(5)}(t)$ varíe suavemente sin cambiar bruscamente de signo al ampliar el intervalo hasta $t = 57\text{ h}$. En lluvias frontales reales esto no se cumple: la precipitación ocurre en pulsos convectivos intermitentes donde la intensidad $i(t) = P'(t)$ sufre quiebres bruscos (de hecho, la tasa media pasó de $0,4333\text{ mm/h}$ en $[42,45]\text{ h}$ a $1,3333\text{ mm/h}$ en $[45,48]\text{ h}$ y se duplicó a $2,7333\text{ mm/h}$ recién en $[48,51]\text{ h}$), por lo que las derivadas altas no son suaves ni constantes y además amplifican el redondeo instrumental de $0,1\text{ mm}$.

![Reconstrucción de P(48) mediante Newton](results/p1_interpolacion_newton.png)

---

## Pregunta 2 — ¿Cuándo y cuánto fue el peak de la crecida? (Vandermonde y Lagrange)

Se modela el caudal medio diario $Q(t)$ del río Maule durante los 4 días principales de crecida, $S = \{0, 1, 2, 3\}\text{ días}$ (22 al 25 de junio de 2023), donde $Q(0) = 1072,99$, $Q(1) = 3442,50$, $Q(2) = 5481,77$ y $Q(3) = 5210,95\text{ m}^3\text{/s}$.

### Inciso 2.1 — Planteamiento y resolución del sistema de Vandermonde $4 \times 4$

**Fórmula utilizada:** Buscamos $P_3(t) = a_3 t^3 + a_2 t^2 + a_1 t + a_0$ imponiendo $P_3(t_i) = Q(t_i)$ para $t_i \in \{0, 1, 2, 3\}$, lo que genera el sistema lineal $AX = B$:

$$\begin{bmatrix} t_0^3 & t_0^2 & t_0 & 1 \\ t_1^3 & t_1^2 & t_1 & 1 \\ t_2^3 & t_2^2 & t_2 & 1 \\ t_3^3 & t_3^2 & t_3 & 1 \end{bmatrix} \begin{bmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{bmatrix} = \begin{bmatrix} Q(0) \\ Q(1) \\ Q(2) \\ Q(3) \end{bmatrix}$$

**Reemplazo de valores y resolución:**

$$\begin{bmatrix} 0 & 0 & 0 & 1 \\ 1 & 1 & 1 & 1 \\ 8 & 4 & 2 & 1 \\ 27 & 9 & 3 & 1 \end{bmatrix} \begin{bmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{bmatrix} = \begin{bmatrix} 1072,9900 \\ 3442,5000 \\ 5481,7700 \\ 5210,9500 \end{bmatrix}$$

De la primera fila se obtiene directamente $a_0 = 1072,9900\text{ m}^3\text{/s}$. Restando $a_0$ en las filas 2 a 4 y aplicando eliminación gaussiana con pivoteo parcial (`src/p2_vandermonde_lagrange.py`):

- $a_3 = \mathbf{-329,9750\text{ (m}^3\text{/s)/día}^3}$
- $a_2 = \mathbf{824,8050\text{ (m}^3\text{/s)/día}^2}$
- $a_1 = \mathbf{1874,6800\text{ (m}^3\text{/s)/día}}$
- $a_0 = \mathbf{1072,9900\text{ m}^3\text{/s}}$

$$P_3(t) = -329,9750\,t^3 + 824,8050\,t^2 + 1874,6800\,t + 1072,9900\quad [\text{m}^3\text{/s}]$$

**Interpretación:** El coeficiente cúbico negativo ($a_3 = -329,9750 < 0$) permite que el polinomio represente primero la fuerte aceleración inicial del caudal desde los $1072,9900\text{ m}^3\text{/s}$ del 22 de junio y luego el quiebre hacia el descenso tras superar la cresta del evento.

---

### Inciso 2.2 — Polinomio en forma de Lagrange y verificación en $t = 2,5$

**Fórmula utilizada:** En la base de Lagrange sobre $S = \{0, 1, 2, 3\}$:

$$P_3(t) = \sum_{i=0}^{3} Q(t_i)\,L_i(t), \qquad L_i(t) = \prod_{\substack{j=0 \\ j \neq i}}^{3} \frac{t - t_j}{t_i - t_j}$$

Desarrollando cada polinomio base:

$$L_0(t) = -\frac{(t-1)(t-2)(t-3)}{6}, \quad L_1(t) = \frac{t(t-2)(t-3)}{2}, \quad L_2(t) = -\frac{t(t-1)(t-3)}{2}, \quad L_3(t) = \frac{t(t-1)(t-2)}{6}$$

$$P_3(t) = 1072,9900\,L_0(t) + 3442,5000\,L_1(t) + 5481,7700\,L_2(t) + 5210,9500\,L_3(t)$$

**Reemplazo de valores en $t = 2,5000\text{ días}$:**

- **Por Lagrange:**
  - $L_0(2,5) = -\frac{(1,5)(0,5)(-0,5)}{6} = 0,0625$
  - $L_1(2,5) = \frac{(2,5)(0,5)(-0,5)}{2} = -0,3125$
  - $L_2(2,5) = -\frac{(2,5)(1,5)(-0,5)}{2} = 0,9375$
  - $L_3(2,5) = \frac{(2,5)(1,5)(0,5)}{6} = 0,3125$
  - $P_3^{\text{Lag}}(2,5) = 1072,9900(0,0625) + 3442,5000(-0,3125) + 5481,7700(0,9375) + 5210,9500(0,3125) = \mathbf{5758,8619\text{ m}^3\text{/s}}$ ($5758,861875\text{ m}^3\text{/s}$ exacto).
- **Por Vandermonde:**
  - $P_3^{\text{Vand}}(2,5) = -329,9750(2,5)^3 + 824,8050(2,5)^2 + 1874,6800(2,5) + 1072,9900 = -5155,8594 + 5155,0313 + 4686,7000 + 1072,9900 = \mathbf{5758,8619\text{ m}^3\text{/s}}$.

**Interpretación:** Ambas representaciones entregan exactamente **$5758,8619\text{ m}^3\text{/s}$** en $t = 2,5000\text{ días}$ (diferencia numérica $< 2 \times 10^{-12}\text{ m}^3\text{/s}$), verificando que Vandermonde y Lagrange construyen el mismo polinomio único de grado 3.

---

### Inciso 2.3 — Derivación de $P_3(t)$, elección de raíz física, caudal máximo y fecha/hora del peak

**Fórmulas utilizadas:** Derivamos analíticamente $P_3(t)$ e igualamos a cero para hallar puntos críticos, verificando concavidad con $P_3''(t)$:

$$P_3'(t) = 3a_3 t^2 + 2a_2 t + a_1 = 0 \implies t = \frac{-2a_2 \pm \sqrt{(2a_2)^2 - 4(3a_3)(a_1)}}{2(3a_3)}, \qquad P_3''(t) = 6a_3 t + 2a_2$$

**Reemplazo de valores:**

$$P_3'(t) = -989,9250\,t^2 + 1649,6100\,t + 1874,6800 = 0$$

$$\Delta = (1649,6100)^2 - 4(-989,9250)(1874,6800) = 2.721.213,1521 + 7.423.170,3960 = 10.144.383,5481 \implies \sqrt{\Delta} = 3185,0249$$

$$t_1 = \frac{-1649,6100 - 3185,0249}{-1979,8500} = \mathbf{2,4419\text{ días}}, \qquad t_2 = \frac{-1649,6100 + 3185,0249}{-1979,8500} = -0,7755\text{ días}$$

**Argumento físico y matemático para elegir la raíz:** Se descarta $t_2 = -0,7755\text{ días}$ porque cae fuera del dominio de interpolación $[0, 3]$ (correspondería al 21 de junio, antes del temporal) y además tiene segunda derivada positiva ($P_3''(-0,7755) = +3185,0249 > 0$, mínimo local espurio del cúbico). Se elige **$t^* = 2,4419\text{ días}$** porque pertenece al intervalo $[0, 3]$ (entre el 24 y el 25 de junio, los dos días de mayor caudal) y cumple $P_3''(2,4419) = -1979,8500(2,4419) + 1649,6100 = -3185,0249 < 0$ (**máximo local**).

- **Caudal máximo estimado:**
  $$P_3(2,44191979) = -329,9750(2,44191979)^3 + 824,8050(2,44191979)^2 + 1874,6800(2,44191979) + 1072,9900 = \mathbf{5764,2986\text{ m}^3\text{/s}}$$
- **Conversión a fecha y hora aproximada** (con origen $t = 0$ a las 00:00 GMT del 22 de junio, coherente con la Tabla 1):
  - Parte entera: $2\text{ días}$ completos desde el 22 de junio $\implies$ **24 de junio de 2023**.
  - Fracción horaria: $0,44191979\text{ días} \times 24\text{ h/día} = 10,6061\text{ h} \implies 10\text{ h} + 0,6061 \times 60\text{ min} = 10\text{ h } 36,36\text{ min} \approx \mathbf{10\text{:36 h (GMT)}}$ _(nota: si cada promedio diario se considerara centrado a las 12:00 GMT de su día, equivaldría a las 22:36 h GMT del mismo 24 de junio)_.

**Interpretación:** El modelo cúbico estima que el peak de la crecida del río Maule cerca de Constitución ocurrió el **24 de junio alrededor de las 10:36 h**, alcanzando **$5764,2986\text{ m}^3\text{/s}$**, unos $282,5286\text{ m}^3\text{/s}$ por encima del promedio diario de ese mismo día ($5481,7700\text{ m}^3\text{/s}$).

---

### Inciso 2.4 — Repetición con grado 2 en $S = \{1, 2, 3\}$ y comparación

**Fórmula utilizada:** Ajustamos $P_2(t) = b_2 t^2 + b_1 t + b_0$ sobre los nodos $(1; 3442,50)$, $(2; 5481,77)$ y $(3; 5210,95)$ y hallamos su vértice $P_2'(t_2^*) = 2b_2 t_2^* + b_1 = 0 \implies t_2^* = -\frac{b_1}{2b_2}$.

**Reemplazo de valores y resultados:** Resolviendo el sistema de Vandermonde $3 \times 3$:

$$P_2(t) = -1155,0450\,t^2 + 5504,4050\,t - 906,8600\quad [\text{m}^3\text{/s}]$$

$$P_2'(t) = -2310,0900\,t + 5504,4050 = 0 \implies t_2^* = \frac{5504,4050}{2310,0900} = \mathbf{2,3828\text{ días}}$$

- **Fecha y hora aproximada ($P_2$):** $2\text{ días} + 0,382766 \times 24\text{ h} = 2\text{ días y } 9,1864\text{ h} \implies$ **24 de junio a las 09:11 h (GMT)**.
- **Caudal máximo ($P_2$):** $P_2(2,382766) = \mathbf{5650,9958\text{ m}^3\text{/s}}$.

|       Modelo       | Nodos $S$ [días] | Instante $t^*$ [días] | Fecha y hora aprox. | Caudal máximo [m³/s] |              Clasificación              |
| :----------------: | :--------------: | :-------------------: | :-----------------: | :------------------: | :-------------------------------------: |
| $P_3(t)$ (grado 3) | $\{0, 1, 2, 3\}$ |       $2,4419$        |   24 jun, 10:36 h   |     $5764,2986$      | **Interpolación** ($2,4419 \in [0, 3]$) |
| $P_2(t)$ (grado 2) |  $\{1, 2, 3\}$   |       $2,3828$        |   24 jun, 09:11 h   |     $5650,9958$      | **Interpolación** ($2,3828 \in [1, 3]$) |

**Comparación e interpolación vs. extrapolación:** **Ambos cálculos corresponden a interpolación**, puesto que $t^* = 2,4419\text{ días}$ está dentro de $[0, 3]$ y $t_2^* = 2,3828\text{ días}$ está dentro de $[1, 3]$. Ambos modelos coinciden en que el peak ocurrió en la mañana del 24 de junio, pero la parábola $P_2(t)$ adelanta el máximo en $0,0592\text{ días}$ ($\approx 85\text{ minutos}$) y estima un caudal $113,3027\text{ m}^3\text{/s}$ menor ($-1,97\,\%$) porque impone simetría parabólica alrededor del vértice, mientras que $P_3(t)$ incorpora la brusca pendiente de subida desde $t = 0$ ($1072,9900\text{ m}^3\text{/s}$), desplazando ligeramente la cresta hacia adelante y hacia arriba.

![Comparación de peaks P3 vs P2 en el río Maule](results/p2_crecida_maule.png)

---

## Pregunta 3 — Tasas de variación (Diferenciación numérica)

Se estiman la intensidad instantánea de lluvia $i(t) = P'(t)$ en Talca y la velocidad de ascenso/descenso del caudal $Q'(t)$ en el río Maule mediante diferencias finitas centradas.

### Inciso 3.1 — Intensidad de lluvia $P'(t)$ con fórmula central de 3 puntos ($h = 3\text{ h}$)

**Fórmula utilizada:** Fórmula de diferenciación numérica central de 3 puntos con error de truncamiento $O(h^2)$ y paso $h = 3,0000\text{ h}$:

$$P'(t) \approx \frac{P(t + h) - P(t - h)}{2h} = \frac{P(t + 3) - P(t - 3)}{6\text{ h}}$$

**Reemplazo de valores:**

- $P'(6) \approx \frac{P(9) - P(3)}{6} = \frac{23,6000 - 1,4000}{6} = \frac{22,2000}{6} = \mathbf{3,7000\text{ mm/h}}$
- $P'(18) \approx \frac{P(21) - P(15)}{6} = \frac{53,0000 - 36,7000}{6} = \frac{16,3000}{6} = \mathbf{2,7167\text{ mm/h}}$
- $P'(30) \approx \frac{P(33) - P(27)}{6} = \frac{70,7000 - 55,8000}{6} = \frac{14,9000}{6} = \mathbf{2,4833\text{ mm/h}}$
- $P'(54) \approx \frac{P(57) - P(51)}{6} = \frac{102,2000 - 90,6000}{6} = \frac{11,6000}{6} = \mathbf{1,9333\text{ mm/h}}$
- $P'(78) \approx \frac{P(81) - P(75)}{6} = \frac{149,7000 - 122,7000}{6} = \frac{27,0000}{6} = \mathbf{4,5000\text{ mm/h}}$

**Tabla completada de $P'(t)$:**

| $t$ [h]            |     6      |     18     |     30     |     54     |     78     |
| :----------------- | :--------: | :--------: | :--------: | :--------: | :--------: |
| **$P'(t)$ [mm/h]** | **3,7000** | **2,7167** | **2,4833** | **1,9333** | **4,5000** |

**Momento de mayor intensidad e interpretación:** De los instantes evaluados, la lluvia fue más intensa en **$t = 78\text{ h}$** (06:00 del 25 de junio), con **$4,5000\text{ mm/h}$**, correspondiente al segundo frente convectivo intenso que reactivó las precipitaciones en la madrugada del 25 de junio tras la pausa relativa del día 24 por la tarde ($P(66) = P(69) = 114,0\text{ mm}$).

---

### Inciso 3.2 — Cálculo de $P'(78)$ con $h = 1\text{ h}$ y comparación con $h = 3\text{ h}$

**Fórmula utilizada:** La misma fórmula central de 3 puntos con paso reducido $h = 1,0000\text{ h}$ y los registros horarios adicionales $P(77) = 141,5000\text{ mm}$ y $P(79) = 148,7000\text{ mm}$:

$$P'(78) \approx \frac{P(78 + 1) - P(78 - 1)}{2(1\text{ h})} = \frac{P(79) - P(77)}{2\text{ h}}$$

**Reemplazo de valores y resultado:**

$$P'(78) \approx \frac{148,7000\text{ mm} - 141,5000\text{ mm}}{2,0000\text{ h}} = \frac{7,2000\text{ mm}}{2,0000\text{ h}} = \mathbf{3,6000\text{ mm/h}}$$

**Comparación y justificación (orden del error y naturaleza de los datos):**
El valor con $h = 1\text{ h}$ ($3,6000\text{ mm/h}$) es **$0,9000\text{ mm/h}$ menor** ($-20,00\,\%$) que el obtenido con $h = 3\text{ h}$ ($4,5000\text{ mm/h}$). **Representa mucho mejor la intensidad real a las 06:00 del 25 de junio el cálculo con $h = 1\text{ h}$**, por dos razones convergentes:

1. **Orden del error de truncamiento $O(h^2)$:** El error de la fórmula central es $-\frac{h^2}{6}P'''(\xi)$; al reducir el paso 3 veces (de $3\text{ h}$ a $1\text{ h}$), el factor $h^2$ se reduce **9 veces**, disminuyendo fuertemente el truncamiento sin acercarse aún a escalas donde domine el error de redondeo.
2. **Naturaleza física de los datos en torno a las 06:00:** Inspeccionando los subintervalos, entre $t = 75$ y $t = 77\text{ h}$ cayeron $18,8\text{ mm}$ en $2\text{ h}$ ($9,4000\text{ mm/h}$), entre $77$ y $78\text{ h}$ cayeron $6,7\text{ mm}$ ($6,7000\text{ mm/h}$), pero entre $78$ y $79\text{ h}$ solo cayeron $0,5\text{ mm}$ ($0,5000\text{ mm/h}$). Es decir, el chaparrón más fuerte ocurrió _antes_ de las 06:00 y justo en $t = 78\text{ h}$ estaba amainando bruscamente; la ventana ancha de $6\text{ h}$ ($h = 3\text{ h}$, de 03:00 a 09:00) arrastra ese pulso previo y sobrestima la tasa local, mientras que $h = 1\text{ h}$ (05:00 a 07:00) localiza mucho mejor la pendiente en las 06:00.

---

### Inciso 3.3 — Conversión de la mayor intensidad del inciso 1 a $\text{m}^3\text{/h}$ sobre Talca

**Fórmula utilizada:** Sabiendo que $1\text{ mm} = 0,001\text{ m}^3/\text{m}^2$ y que la superficie de Talca es $A_{\text{Talca}} = 232\text{ km}^2 = 232 \times 10^6\text{ m}^2$:

$$Q_{\text{lluvia}} = i_{\text{máx}} \cdot \left(0,001\ \frac{\text{m}^3}{\text{mm}\cdot\text{m}^2}\right) \cdot A_{\text{Talca}}$$

**Reemplazo de valores y resultado:** Con $i_{\text{máx}} = 4,5000\text{ mm/h}$ (del inciso 3.1):

$$Q_{\text{lluvia}} = 4,5000\ \frac{\text{mm}}{\text{h}} \times 0,001\ \frac{\text{m}^3}{\text{mm}\cdot\text{m}^2} \times 232.000.000\text{ m}^2 = \mathbf{1.044.000,0000\text{ m}^3\text{/h}}\quad (1,0440\text{ Mm}^3\text{/h})$$

**Interpretación:** En el momento de mayor intensidad trihoraria caían más de un millón de metros cúbicos de agua por hora sobre la comuna de Talca (equivalentes a $290,0000\text{ m}^3\text{/s}$, un caudal pluvial mayor que todo el caudal basal del río Maule antes del temporal).

---

### Inciso 3.4 — Tabla de $Q'(t)$ del río Maule y relación con el peak de la Pregunta 2

**Fórmula utilizada:** Fórmula central de 3 puntos con paso $h = 1,0000\text{ día}$:

$$Q'(t) \approx \frac{Q(t + 1) - Q(t - 1)}{2(1\text{ día})}$$

**Reemplazo de valores:**

- $Q'(1)\ [\text{23 jun}] \approx \frac{Q(2) - Q(0)}{2} = \frac{5481,7700 - 1072,9900}{2} = \mathbf{+2204,3900\text{ (m}^3\text{/s)/día}}$
- $Q'(2)\ [\text{24 jun}] \approx \frac{Q(3) - Q(1)}{2} = \frac{5210,9500 - 3442,5000}{2} = \mathbf{+884,2250\text{ (m}^3\text{/s)/día}}$
- $Q'(3)\ [\text{25 jun}] \approx \frac{Q(4) - Q(2)}{2} = \frac{3530,8300 - 5481,7700}{2} = \mathbf{-975,4700\text{ (m}^3\text{/s)/día}}$
- $Q'(4)\ [\text{26 jun}] \approx \frac{Q(5) - Q(3)}{2} = \frac{2414,4600 - 5210,9500}{2} = \mathbf{-1398,2450\text{ (m}^3\text{/s)/día}}$
- $Q'(5)\ [\text{27 jun}] \approx \frac{Q(6) - Q(4)}{2} = \frac{1980,5300 - 3530,8300}{2} = \mathbf{-775,1500\text{ (m}^3\text{/s)/día}}$
- $Q'(6)\ [\text{28 jun}] \approx \frac{Q(7) - Q(5)}{2} = \frac{1658,5900 - 2414,4600}{2} = \mathbf{-377,9350\text{ (m}^3\text{/s)/día}}$
- $Q'(7)\ [\text{29 jun}] \approx \frac{Q(8) - Q(6)}{2} = \frac{1457,8100 - 1980,5300}{2} = \mathbf{-261,3600\text{ (m}^3\text{/s)/día}}$

**Tabla completada de $Q'(t)$:**

| $t$ [días]               |   1 (23 jun)   |  2 (24 jun)   |  3 (25 jun)   |   4 (26 jun)   |  5 (27 jun)   |  6 (28 jun)   |  7 (29 jun)   |
| :----------------------- | :------------: | :-----------: | :-----------: | :------------: | :-----------: | :-----------: | :-----------: |
| **$Q'(t)$ [(m³/s)/día]** | **+2204,3900** | **+884,2250** | **−975,4700** | **−1398,2450** | **−775,1500** | **−377,9350** | **−261,3600** |

**Análisis y relación con el peak de la Pregunta 2:**

- **Subida más rápida:** Día **$t = 1$ (23 de junio)**, con **$+2204,3900\text{ (m}^3\text{/s)/día}$**.
- **Bajada más rápida:** Día **$t = 4$ (26 de junio)**, con **$-1398,2450\text{ (m}^3\text{/s)/día}$**.
- **Cambio de signo y relación con P2:** $Q'(t)$ pasa de positivo a negativo **entre $t = 2$ (24 de junio, $+884,2250$) y $t = 3$ (25 de junio, $-975,4700$)**. Por continuidad de la derivada en un máximo suave ($Q'(t^*) = 0$), este cambio de signo demuestra que el caudal máximo debió ocurrir necesariamente dentro del intervalo abierto $(2, 3)$ (incluso una interpolación lineal simple del cero de $Q'$ da $t \approx 2 + \frac{884,2250}{884,2250 + 975,4700} = 2,4755\text{ días}$), lo que confirma de forma independiente el peak hallado en la Pregunta 2 ($t^* = 2,4419\text{ días}$ con $P_3$ y $t_2^* = 2,3828\text{ días}$ con $P_2$).

![Derivadas numéricas P'(t) y Q'(t)](results/p3_derivadas_lluvia_caudal.png)

---

## Pregunta 4 — ¿Cuántos metros cúbicos evacuó el Maule? (Integración de Newton-Cotes por tramos)

Se aproxima el volumen total evacuado entre el 22 de junio ($t = 0$) y el 4 de julio ($t = 12$, 13 nodos equiespaciados):

$$V = \int_{0}^{12} Q(t)\,dt, \qquad h = 1\text{ día} = 86.400\text{ s}$$

Todos los resultados se expresan en millones de metros cúbicos ($1\text{ Mm}^3 = 10^6\text{ m}^3$).

### Tabla resumen de volúmenes integrados (Newton-Cotes)

| Inciso  | Regla de Newton-Cotes   | División del dominio $[0, 12]$ | Orden de error |     Volumen [m³]     |   Volumen [Mm³]   |
| :-----: | :---------------------- | :----------------------------: | :------------: | :------------------: | :---------------: |
| **4.1** | Trapecio ($n = 1$)      |     12 bloques de 1 tramo      |    $O(h^2)$    | $2.652.254.928,0000$ | **2652,2549 Mm³** |
| **4.2** | Simpson $1/3$ ($n = 2$) |     6 bloques de 2 tramos      |    $O(h^4)$    | $2.666.129.184,0000$ | **2666,1292 Mm³** |
| **4.3** | Simpson $3/8$ ($n = 3$) |     4 bloques de 3 tramos      |    $O(h^4)$    | $2.666.214.792,0000$ | **2666,2148 Mm³** |
| **4.4** | Cerrada $n = 4$ (Boole) |     3 bloques de 4 tramos      |    $O(h^6)$    | $2.659.963.276,8000$ | **2659,9633 Mm³** |

---

### Inciso 4.1 — Regla del Trapecio en los 12 tramos

**Fórmula utilizada:** Sumando la regla del Trapecio $V_k = \frac{h}{2}[Q(t_k) + Q(t_{k+1})]$ sobre los 12 tramos $k = 0, \dots, 11$:

$$V_{\text{Trap}} = \sum_{k=0}^{11} \frac{h}{2}\left[Q(k) + Q(k+1)\right] = \frac{h}{2}\left[Q(0) + 2\sum_{k=1}^{11} Q(k) + Q(12)\right]$$

**Reemplazo de valores y resultado:** Con $h = 86.400\text{ s}$, $Q(0) = 1072,99$, $\sum_{k=1}^{11} Q(k) = 29.418,32$ y $Q(12) = 1488,36\text{ m}^3\text{/s}$:

$$V_{\text{Trap}} = \frac{86.400\text{ s}}{2}\left[1072,9900 + 2(29.418,3200) + 1488,3600\right]\frac{\text{m}^3}{\text{s}} = 43.200 \times 61.397,9900 = 2.652.254.928,0000\text{ m}^3 = \mathbf{2652,2549\text{ Mm}^3}$$

**Interpretación:** La aproximación poligonal por tramos rectos estima un volumen evacuado de **$2652,2549\text{ Mm}^3$**, entregando el valor más bajo de las cuatro reglas porque las cuerdas lineales cortan por debajo la cresta cóncava del hidrograma entre $t = 1$ y $t = 4$.

---

### Inciso 4.2 — Regla de Simpson ($1/3$) en 6 bloques de 2 tramos

**Fórmula utilizada:** Aplicando Simpson $1/3$ en cada bloque $[2m, 2m+2]$ para $m = 0, \dots, 5$:

$$V_{\text{S1/3}} = \sum_{m=0}^{5} \frac{h}{3}\left[Q(2m) + 4Q(2m+1) + Q(2m+2)\right]$$

**Reemplazo de valores por bloque (con $\frac{h}{3} = 28.800\text{ s}$):**

- $[0, 2]$: $28.800\,[1072,99 + 4(3442,50) + 5481,77] = 585,3531\text{ Mm}^3$
- $[2, 4]$: $28.800\,[5481,77 + 4(5210,95) + 3530,83] = 859,8643\text{ Mm}^3$
- $[4, 6]$: $28.800\,[3530,83 + 4(2414,46) + 1980,53] = 436,8730\text{ Mm}^3$
- $[6, 8]$: $28.800\,[1980,53 + 4(1658,59) + 1457,81] = 290,0938\text{ Mm}^3$
- $[8, 10]$: $28.800\,[1457,81 + 4(1329,45) + 1376,21] = 234,7724\text{ Mm}^3$
- $[10, 12]$: $28.800\,[1376,21 + 4(1533,62) + 1488,36] = 259,1726\text{ Mm}^3$

$$V_{\text{S1/3}} = 585,3531 + 859,8643 + 436,8730 + 290,0938 + 234,7724 + 259,1726 = \mathbf{2666,1292\text{ Mm}^3}\quad (2.666.129.184,0000\text{ m}^3)$$

**Interpretación:** Al ajustar parábolas sobre bloques cortos de 2 días, Simpson $1/3$ recupera la curvatura positiva de la crecida (especialmente en $[2, 4]$, que aporta por sí solo $859,8643\text{ Mm}^3$), elevando el volumen en $13,8743\text{ Mm}^3$ ($+0,52\,\%$) respecto del Trapecio.

---

### Inciso 4.3 — Regla de Simpson $3/8$ en 4 bloques de 3 tramos

**Fórmula utilizada:** Aplicando Simpson $3/8$ en cada bloque $[3m, 3m+3]$ para $m = 0, 1, 2, 3$:

$$V_{\text{S3/8}} = \sum_{m=0}^{3} \frac{3h}{8}\left[Q(3m) + 3Q(3m+1) + 3Q(3m+2) + Q(3m+3)\right]$$

**Reemplazo de valores por bloque (con $\frac{3h}{8} = 32.400\text{ s}$):**

- $[0, 3]$: $32.400\,[1072,99 + 3(3442,50) + 3(5481,77) + 5210,95] = 1071,0387\text{ Mm}^3$
- $[3, 6]$: $32.400\,[5210,95 + 3(3530,83) + 3(2414,46) + 1980,53] = 810,8861\text{ Mm}^3$
- $[6, 9]$: $32.400\,[1980,53 + 3(1658,59) + 3(1457,81) + 1329,45] = 410,1574\text{ Mm}^3$
- $[9, 12]$: $32.400\,[1329,45 + 3(1376,21) + 3(1533,62) + 1488,36] = 374,1325\text{ Mm}^3$

$$V_{\text{S3/8}} = 1071,0387 + 810,8861 + 410,1574 + 374,1325 = \mathbf{2666,2148\text{ Mm}^3}\quad (2.666.214.792,0000\text{ m}^3)$$

**Interpretación:** El resultado con cúbicas locales ($2666,2148\text{ Mm}^3$) difiere en apenas $0,0856\text{ Mm}^3$ ($0,0032\,\%$) de Simpson $1/3$, confirmando una excelente consistencia entre ambas fórmulas de orden $O(h^4)$.

---

### Inciso 4.4 — Fórmula cerrada de Newton-Cotes de $n = 4$ en 3 bloques de 4 tramos

**Fórmula utilizada:** Aplicando la regla cerrada de Newton-Cotes de $n = 4$ (regla de Boole) en los bloques $[0,4]$, $[4,8]$ y $[8,12]$:

$$V_{\text{NC4}} = \sum_{m=0}^{2} \frac{2h}{45}\left[7Q(4m) + 32Q(4m+1) + 12Q(4m+2) + 32Q(4m+3) + 7Q(4m+4)\right]$$

**Reemplazo de valores por bloque (con $\frac{2h}{45} = 3840\text{ s}$):**

- $[0, 4]$: $3840\,[7(1072,99) + 32(3442,50) + 12(5481,77) + 32(5210,95) + 7(3530,83)] = 1439,6866\text{ Mm}^3$
- $[4, 8]$: $3840\,[7(3530,83) + 32(2414,46) + 12(1980,53) + 32(1658,59) + 7(1457,81)] = 725,8538\text{ Mm}^3$
- $[8, 12]$: $3840\,[7(1457,81) + 32(1329,45) + 12(1376,21) + 32(1533,62) + 7(1488,36)] = 494,4228\text{ Mm}^3$

$$V_{\text{NC4}} = 1439,6866 + 725,8538 + 494,4228 = \mathbf{2659,9633\text{ Mm}^3}\quad (2.659.963.276,8000\text{ m}^3)$$

**Interpretación:** La regla de grado 4 entrega **$2659,9633\text{ Mm}^3$**, un valor levemente inferior ($-0,23\,\%$) a ambas reglas de Simpson porque en el primer bloque $[0, 4]$ asigna peso menor ($12$) al nodo central $t = 2$ ($5481,77\text{ m}^3\text{/s}$, máximo observado) y pesos altos ($32$) a $t = 1$ y $t = 3$ al ajustar un único cuártico sobre 4 días completos.

---

### Inciso 4.5 — Volumen en exceso del temporal y comparación con el Embalse Colbún

**Fórmulas utilizadas:** Restamos al resultado de Simpson $1/3$ ($V_{\text{S1/3}}$) el volumen basal $V_{\text{base}} = Q_{\text{base}} \cdot \Delta T$ que el río habría llevado sin temporal ($Q_{\text{base}} = 268,1500\text{ m}^3\text{/s}$ durante $12\text{ días} = 12 \times 86.400\text{ s} = 1.036.800\text{ s}$) y comparamos con $V_{\text{Colbún}} = 1544,0000\text{ Mm}^3$:

$$V_{\text{exceso}} = V_{\text{S1/3}} - Q_{\text{base}} \cdot (12 \cdot 86.400\text{ s}), \qquad \%\text{Colbún} = \frac{V_{\text{exceso}}}{V_{\text{Colbún}}} \times 100\,\%$$

**Reemplazo de valores y resultados:**

$$V_{\text{base}} = 268,1500\ \frac{\text{m}^3}{\text{s}} \times 1.036.800\text{ s} = 278.017.920,0000\text{ m}^3 = \mathbf{278,0179\text{ Mm}^3}$$

$$V_{\text{exceso}} = 2666,1292\text{ Mm}^3 - 278,0179\text{ Mm}^3 = \mathbf{2388,1113\text{ Mm}^3}$$

$$\%\text{Colbún} = \frac{2388,1113\text{ Mm}^3}{1544,0000\text{ Mm}^3} \times 100\,\% = \mathbf{154,6704\,\%}$$

**Interpretación:** Solo el exceso extraordinario aportado por el temporal en 12 días (**$2388,1113\text{ Mm}^3$**) equivale al **$154,6704\,\%$ de la capacidad total del embalse Colbún** ($1,5467$ veces Colbún lleno desde cero), lo que explica la magnitud de los desbordes aguas abajo en Constitución aunque existiera regulación en la cuenca alta.

![Hidrograma integrado y comparación con Embalse Colbún](results/p4_integracion_colbun.png)

---

## Pregunta 5 — Metros cúbicos llovidos sobre Talca y análisis crítico

### Inciso 5.1 — Volumen total de agua caída sobre Talca en los 4 días y piscinas olímpicas

**Fórmulas utilizadas:** Con $P(96) = 155,8000\text{ mm}$ ($P(0) = 0,0000\text{ mm}$), conversión $1\text{ mm} = 0,001\text{ m}^3/\text{m}^2$, superficie comunal $A_{\text{Talca}} = 232\text{ km}^2 = 232.000.000\text{ m}^2$ y piscina olímpica de $V_{\text{pisc}} = 2500\text{ m}^3$:

$$V_{\text{Talca}} = P(96) \cdot \left(0,001\ \frac{\text{m}^3}{\text{mm}\cdot\text{m}^2}\right) \cdot A_{\text{Talca}}, \qquad N_{\text{piscinas}} = \frac{V_{\text{Talca}}}{2500\text{ m}^3}$$

**Reemplazo de valores y resultados:**

$$V_{\text{Talca}} = 155,8000\text{ mm} \times 0,001\ \frac{\text{m}^3}{\text{mm}\cdot\text{m}^2} \times 232.000.000\text{ m}^2 = \mathbf{36.145.600,0000\text{ m}^3}\quad (36,1456\text{ Mm}^3)$$

$$N_{\text{piscinas}} = \frac{36.145.600,0000\text{ m}^3}{2500,0000\text{ m}^3/\text{piscina}} = \mathbf{14.458,2400\text{ piscinas olímpicas}}$$

**Interpretación:** Sobre la comuna de Talca precipitaron **$36.145.600,0000\text{ m}^3$** ($36,1456\text{ Mm}^3$, equivalentes a **$14.458,2400\text{ piscinas olímpicas}$**); notar además que esto representa apenas el $1,51\,\%$ del exceso evacuado por el río Maule ($2388,1113\text{ Mm}^3$), pues el río drena toda la hoya andina y precordillerana donde las precipitaciones fueron aún mayores.

---

### Inciso 5.2 — Lluvia diaria del 23 y 24 de junio con $P(48)$ estimado vs. valor real

**Fórmulas utilizadas:** Dado que $t = 24\text{ h}$ es el 23 de junio a las 00:00 ($P(24) = 54,6000\text{ mm}$), $t = 48\text{ h}$ es el 24 de junio a las 00:00 y $t = 72\text{ h}$ es el 25 de junio a las 00:00 ($P(72) = 114,8000\text{ mm}$):

$$\Delta P_{\text{23 jun}} = P(48) - P(24), \qquad \Delta P_{\text{24 jun}} = P(72) - P(48)$$

**Reemplazo de valores y resultados:**

- **Con $P_{\text{est}}(48) = 82,9100\text{ mm}$ (Pregunta 1):**
  - $\Delta P_{\text{23 jun, est}} = 82,9100 - 54,6000 = \mathbf{28,3100\text{ mm}}$
  - $\Delta P_{\text{24 jun, est}} = 114,8000 - 82,9100 = \mathbf{31,8900\text{ mm}}$
- **Con $P_{\text{real}}(48) = 82,4000\text{ mm}$ (respaldo):**
  - $\Delta P_{\text{23 jun, real}} = 82,4000 - 54,6000 = \mathbf{27,8000\text{ mm}}$
  - $\Delta P_{\text{24 jun, real}} = 114,8000 - 82,4000 = \mathbf{32,4000\text{ mm}}$
- **Cambio en cada día ($\text{Real} - \text{Estimado}$):**
  - Día 23 de junio: $27,8000 - 28,3100 = \mathbf{-0,5100\text{ mm}}$ (llovió $0,5100\text{ mm}$ menos que lo estimado).
  - Día 24 de junio: $32,4000 - 31,8900 = \mathbf{+0,5100\text{ mm}}$ (llovió $0,5100\text{ mm}$ más que lo estimado).

|          Día          | Tramo $t$ [h] | Con $P_{\text{est}}(48) = 82,9100\text{ mm}$ | Con $P_{\text{real}}(48) = 82,4000\text{ mm}$ | Cambio ($\text{Real} - \text{Est.}$) |
| :-------------------: | :-----------: | :------------------------------------------: | :-------------------------------------------: | :----------------------------------: |
|      23 de junio      |  $[24, 48]$   |             $28,3100\text{ mm}$              |              $27,8000\text{ mm}$              |       **$-0,5100\text{ mm}$**        |
|      24 de junio      |  $[48, 72]$   |             $31,8900\text{ mm}$              |              $32,4000\text{ mm}$              |       **$+0,5100\text{ mm}$**        |
| **Total 23 + 24 jun** |  $[24, 72]$   |           **$60,2000\text{ mm}$**            |            **$60,2000\text{ mm}$**            |        **$0,0000\text{ mm}$**        |

**Interpretación:** Como $P(48)$ actúa como frontera interna entre ambos días, la sobreestimación de $0,5100\text{ mm}$ en $P(48)$ traslada exactamente $0,5100\text{ mm}$ desde el 24 hacia el 23 de junio, sin alterar en nada el acumulado conjunto de $60,2000\text{ mm}$ entre $t = 24\text{ h}$ y $t = 72\text{ h}$.

![Precipitación diaria en Talca con P(48) estimado vs real](results/p5_lluvia_diaria_talca.png)

---

### Inciso 5.3 — Relación de $P(96) - P(0)$ con la integral de $i(t)$ y con las Preguntas 3 y 4

**Explicación:** Como la intensidad instantánea es por definición la derivada temporal de la lluvia acumulada, $i(t) = P'(t)$ ($\text{mm/h}$), el **Segundo Teorema Fundamental del Cálculo (regla de Barrow)** garantiza que la integral definida de la tasa $i(t)$ entre $t = 0\text{ h}$ y $t = 96\text{ h}$ es exactamente la variación neta de su primitiva $P(t)$:

$$\int_{0}^{96} i(t)\,dt = \int_{0}^{96} P'(t)\,dt = P(96) - P(0) = 155,8000 - 0,0000 = 155,8000\text{ mm}$$

**Relación con las Preguntas 3 y 4:** Muestra la dualidad inversa entre derivación e integración según qué variable registra el sensor. En la **Tabla 1** el pluviómetro ya mide directamente la primitiva acumulada $P(t)$, por lo que el total en P5.1 sale exacto restando extremos sin error de cuadratura, mientras que en la **Pregunta 3** debimos **derivar numéricamente** $P(t)$ para estimar la tasa instantánea $i(t) = P'(t)$. En la **Tabla 2**, a la inversa, solo se conoce la tasa de flujo $Q(t) = V'(t)$ ($\text{m}^3\text{/s}$) y no existe lectura directa del volumen acumulado $V(t)$, por lo que en la **Pregunta 4** fue indispensable **integrar numéricamente** $Q(t)$ con Newton-Cotes para aproximar $V(12) - V(0)$.

---

### Inciso 5.4 — ¿Cuál de los volúmenes de la Pregunta 4 es más confiable y por qué?

El volumen más confiable es **Simpson $1/3$ ($2666,1292\text{ Mm}^3$)**, respaldado por su coincidencia al $0,003\,\%$ con Simpson $3/8$ ($2666,2148\text{ Mm}^3$). Frente al Trapecio ($O(h^2)$, que subestima en $\sim 13,87\text{ Mm}^3$ la cresta cóncava al unir nodos con rectas), Simpson $1/3$ alcanza orden **$O(h^4)$** capturando la curvatura en bloques locales cortos de 2 días. Subir a Newton-Cotes $n = 4$ ($O(h^6)$ teórico) no mejora la exactitud real por dos motivos: primero, el bloque ancho $[0, 4]$ fuerza un único polinomio de grado 4 sobre un quiebre abrupto donde $Q^{(6)}$ es enorme; segundo, la Tabla 2 contiene **promedios diarios** ($\bar{Q}_k \approx q(t_k) + \frac{h^2}{24}q''(t_k)$) y no lecturas instantáneas, por lo que los propios datos ya suavizan el peak con un sesgo intrínseco $O(h^2)$ que ningún orden superior a $O(h^4)$ puede eliminar.

---

## Prompts utilizados

De acuerdo con las instrucciones de evaluación, se declara a continuación la totalidad de los prompts empleados durante el desarrollo del laboratorio, junto con qué parte se utilizó y cómo fue verificada con cálculos propios.

| N°  | Pregunta e inciso |   Herramienta y modelo   | Prompt (textual)                                                                                                                                                                                                                                                                                                                                                   | Qué usó de la respuesta                                                                                                                                                                                                                                            | Cómo lo verificó                                                                                                                                                                                                                                                                                         |
| :-: | :---------------: | :----------------------: | :----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
|  1  |    P1.1 – P1.3    | Google Gemini (Gemini 4) | `"Tengo los nodos no equiespaciados S = {39, 42, 45, 51, 54} con P = {74.4, 77.1, 78.4, 90.6, 96.8} y luego agrego x5 = 57 con P(57) = 102.2. ¿Cómo organizo en Python desde cero la matriz de diferencias divididas sin usar librerías de interpolación y cuidando no perder precisión en el término de error de orden 5 en t = 48?"`                             | La estructura de doble ciclo anidado `tabla[i][j] = (tabla[i+1][j-1] - tabla[i][j-1]) / (x[i+j] - x[i])` y la recomendación de no redondear $f[x_0,\dots,x_5]$ antes de multiplicar por $\prod(48 - x_i)$.                                                         | Calculamos a mano las fracciones racionales exactas ($f[x_0,\dots,x_5] = \frac{1}{5832}$, producto $= 2916 \implies E_{\text{est}} = +0,5000\text{ mm}$) y contrastamos $N_4(48) = 82,9100\text{ mm}$ contra `numpy.polyfit` (diferencia $9,25 \times 10^{-12}\text{ mm}$).                              |
|  2  |    P2.1 – P2.3    | Google Gemini (Gemini 4) | `"Para estimar el peak del río Maule con Q(0)=1072.99, Q(1)=3442.50, Q(2)=5481.77 y Q(3)=5210.95 mediante P3(t) = a3*t^3 + a2*t^2 + a1*t + a0, revisa cómo plantear la eliminación gaussiana con pivoteo parcial sin usar np.linalg.solve como método principal, y cómo justificar físicamente cuál raíz de P3'(t)=0 corresponde al peak."`                        | La organización de `eliminacion_gaussiana_pivoteo` para resolver el sistema $4 \times 4$ (ya que el primer pivote en $t_0 = 0$ es $0^3 = 0$ y exige intercambio de filas) y el criterio conjunto de dominio $t^* \in [0,3]$ más segunda derivada $P_3''(t^*) < 0$. | Verificamos los coeficientes contra `np.linalg.solve` (diferencia $0,00$), evaluamos $P_3'(2,44191979) \approx 0$ y comprobamos que Lagrange y Vandermonde dan exactamente $5758,8619\text{ m}^3\text{/s}$ en $t = 2,5\text{ días}$.                                                                     |
|  3  |    P3.2 – P3.4    | Google Gemini (Gemini 4) | `"En diferenciación numérica central de 3 puntos obtuve P'(78) = 4.5000 mm/h con h = 3 h y P'(78) = 3.6000 mm/h con h = 1 h usando P(77)=141.5 y P(79)=148.7, sabiendo además que P(75)=122.7, P(78)=148.2 y P(81)=149.7. Ayúdame a redactar de forma concisa la relación entre el término de error O(h^2) y el comportamiento real de la lluvia en esa ventana."` | La idea de complementar el argumento matemático del factor $h^2$ (que baja 9 veces de $h=3$ a $h=1$) con las tasas horarias previas y posteriores a las 06:00 para explicar por qué $h=3\text{ h}$ sobrestima.                                                     | Calculamos manualmente las pendientes de cada subtramo ($[75,77]: 9,4\text{ mm/h}$, $[77,78]: 6,7\text{ mm/h}$, $[78,79]: 0,5\text{ mm/h}$) y verificamos la tabla de $Q'(t)$ contra `numpy.gradient` (diferencia $0,00$).                                                                               |
|  4  |    P4.1 – P4.5    | Google Gemini (Gemini 4) | `"¿Cuáles son los pesos exactos de la fórmula cerrada de Newton-Cotes de n = 4 (regla de Boole) aplicada por bloques de 4 tramos sobre [0,4], [4,8] y [8,12] para integrar un caudal diario Q(t) en m^3/s con paso h = 1 día = 86400 s y expresar el resultado en Mm^3?"`                                                                                          | La confirmación de los coeficientes cerrados para $n = 4$: $\frac{2h}{45}(7f_0 + 32f_1 + 12f_2 + 32f_3 + 7f_4)$ en cada uno de los 3 bloques.                                                                                                                      | Comprobamos que la suma de pesos $\frac{2}{45}(7 + 32 + 12 + 32 + 7) = \frac{2 \times 90}{45} = 4$ integra exactamente una función constante de $4h$, verificamos el Trapecio con `numpy.trapz` y contrastamos las 4 reglas entre sí (todas en $2652\text{--}2666\text{ Mm}^3$, variación $< 0,55\,\%$). |
|  5  |  P5.4 y gráficos  | Google Gemini (Gemini 4) | `"Necesito generar con Matplotlib sin abrir ventanas (backend Agg) los gráficos para resultados/ de cada pregunta y discutir en máximo 6 líneas por qué tener promedios diarios en vez de datos instantáneos limita la ganancia teórica O(h^6) de Newton-Cotes n=4 frente a Simpson 1/3."`                                                                         | La configuración `matplotlib.use("Agg")` para guardar los PNG limpios en `results/` y la expansión de promedio móvil $\bar{Q}_k \approx q(t_k) + \frac{h^2}{24}q''(t_k)$ para explicar el sesgo $O(h^2)$ inherente a los promedios diarios.                        | Probamos la expansión integrando a mano una parábola de prueba $q(t) = -t^2$ promediada por día, confirmando que el promedio diario introduce un sesgo $O(h^2)$ fijo que Boole ($n=4$) no corrige, y verificamos que los 5 scripts corren de punta a punta sin errores.                                  |
|  6  |      Informe      | Google Gemini (Gemini 4) | `"Necesito ordenar el informe y que las formulas que estan aqui esten mejor a la vista, tambien de las imagenes que te subo, necesito que las agregues al informe y que no cambies nada en la redaccion del informe, simplemente ordenalo y agrega las imagenes"`                                                                                                  | El informe que solto, unos pequeños cambios de lo que agrego.                                                                                                                                                                                                      | Revisamos con el informe sin modificar y comprobamos que no agreagra nada de texto extra y que tampoco cambiase la redaccion del informe, que solo simplemente ordenara el formulario y que agregara las imagenes.                                                                                       |

### Contraste crítico y límites detectados en el uso de IA

Durante la verificación detectamos tres límites concretos en respuestas preliminares de IA que corregimos con nuestros propios cálculos:

1. **Riesgo de redondeo prematuro a 4 decimales en diferencias divididas altas (P1.3):** Si se redondea $f[x_0,\dots,x_5] = 0,00017147$ a 4 decimales (`0,0002`) _antes_ de multiplicar por $2916$, se obtiene erróneamente $0,5832\text{ mm}$ ($16,6\,\%$ de error artificial) en lugar del valor exacto $+0,5000\text{ mm}$ ($\frac{1}{5832} \times 2916 = \frac{1}{2}$). Por eso mantuvimos `float64` completo en los cálculos internos y redondeamos únicamente al reportar.
2. **Pivote nulo en la matriz de Vandermonde con $t_0 = 0$ (P2.1):** Al ordenar el polinomio como $P_3(t) = a_3 t^3 + a_2 t^2 + a_1 t + a_0$, el elemento $A_{1,1} = t_0^3 = 0^3 = 0$ anula el primer pivote; una eliminación gaussiana ingenua sin pivoteo falla con `ZeroDivisionError`. Lo resolvimos implementando pivoteo parcial por filas en `src/p2_vandermonde_lagrange.py`.
3. **Sobrevaloración automática del orden asintótico $O(h^6)$ (P5.4):** Una respuesta genérica tiende a elegir automáticamente la regla de mayor grado ($n = 4$, Boole) solo por su orden formal $O(h^6)$, pasando por alto que sobre datos ya promediados cada $24\text{ h}$ y con un frente brusco en $[0, 4]\text{ días}$ el error dominante proviene del suavizado diario $O(h^2)$ y de las derivadas altas no acotadas, haciendo más confiable a Simpson $1/3$ por bloques cortos.
