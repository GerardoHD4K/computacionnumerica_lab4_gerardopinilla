# Pregunta 2 — Vandermonde, Lagrange y Peak de la Crecida

## 2.1 Coeficientes del polinomio cúbico $P_3(t) = a_3 t^3 + a_2 t^2 + a_1 t + a_0$

| Coeficiente | Valor (método propio) | Verificación NumPy | Unidad |
| :---------: | :-------------------: | :----------------: | :----: |
| $a_3$ | -329.9750 | -329.9750 | (m³/s)/día³ |
| $a_2$ | 824.8050 | 824.8050 | (m³/s)/día² |
| $a_1$ | 1874.6800 | 1874.6800 | (m³/s)/día |
| $a_0$ | 1072.9900 | 1072.9900 | m³/s |

## 2.2 Verificación en $t = 2,5\text{ días}$

- $P_3(2,5)$ por Vandermonde: **5758.8619 m³/s**
- $P_3(2,5)$ por Lagrange: **5758.8619 m³/s** (pesos $L_i(2,5) = [0.0625, -0.3125, 0.9375, 0.3125]\text{}$)

## 2.3 y 2.4 Comparación del peak entre grado 3 ($S=\{0,1,2,3\}$) y grado 2 ($S=\{1,2,3\}$)

- Polinomio cuadrático: $P_2(t) = -1155.0450t^2 + 5504.4050t -906.8600$

| Modelo | Nodos $S$ | $t^*$ [días] | Fecha y hora aprox. | Caudal máx. [m³/s] | Tipo de cálculo |
| :----: | :-------: | :----------: | :-----------------: | :----------------: | :-------------: |
| $P_3(t)$ (grado 3) | $\{0, 1, 2, 3\}$ | 2.4419 | 24 de junio, 10:36 h (GMT) | 5764.2986 | Interpolación ($t^* \in [0,3]$) |
| $P_2(t)$ (grado 2) | $\{1, 2, 3\}$ | 2.3828 | 24 de junio, 09:11 h (GMT) | 5650.9958 | Interpolación ($t^* \in [1,3]$) |
