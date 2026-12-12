# Pregunta 1 — Interpolación de Newton (Resultados Generados)

## Tabla de diferencias divididas (órdenes 0 a 5, incluyendo $t = 57\text{ h}$)

| $i$ | $x_i$ [h] | $f[x_i]$ [mm] | Orden 1 | Orden 2 | Orden 3 | Orden 4 | Orden 5 (error) |
| :-: | :-------: | :-----------: | :-----: | :-----: | :-----: | :-----: | :-------------: |
| 0 | 39 | 74.4000 | 0.9000 | -0.0778 | 0.0213 (0.021296) | -0.0024 (-0.002387) | 0.0002 (0.000171) |
| 1 | 42 | 77.1000 | 0.4333 | 0.1778 | -0.0145 (-0.014506) | 0.0007 (0.000700) | — |
| 2 | 45 | 78.4000 | 2.0333 | 0.0037 | -0.0040 (-0.004012) | — | — |
| 3 | 51 | 90.6000 | 2.0667 | -0.0444 | — | — | — |
| 4 | 54 | 96.8000 | 1.8000 | — | — | — | — |
| 5 | 57 | 102.2000 | — | — | — | — | — |

## Resumen de estimación y análisis del error en $t = 48\text{ h}$

| Magnitud | Valor | Unidad |
| :------- | :---: | :----: |
| Distancia $|48 - x_0|$ ($x_0 = 39$) | 9.0000 | h |
| Distancia $|48 - x_4|$ ($x_4 = 54$) | 6.0000 | h |
| $N_4(48)$ (Newton regresivo, elegido) | 82.9100 | mm |
| $N_4(48)$ (Newton progresivo, control) | 82.9100 | mm |
| Verificación NumPy (`polyfit` grado 4) | 82.9100 | mm |
| Error estimado $E_{\text{est}}(48)$ (con $x_5 = 57$) | +0.5000 | mm |
| Dato real recuperado $P(48)$ | 82.4000 | mm |
| Error real con signo $P(48) - N_4(48)$ | -0.5100 | mm |
| Error absoluto $|P(48) - N_4(48)|$ | 0.5100 | mm |
| Error relativo | 0.6189 | % |
