# Pregunta 4 — Volúmenes Evacuados por el Río Maule (Newton-Cotes)

## Resumen comparativo de las 4 reglas ($t \in [0, 12]$, $h = 86.400\text{ s}$)

| Inciso | Regla de integración | Bloques | Orden de error | Volumen [m³] | Volumen [Mm³] |
| :----: | :------------------- | :-----: | :------------: | :----------: | :-----------: |
| 4.1 | Trapecio compuesto | 12 de 1 tramo | $O(h^2)$ | 2,652,254,928.0000 | **2652.2549** |
| 4.2 | Simpson $1/3$ | 6 de 2 tramos | $O(h^4)$ | 2,666,129,184.0000 | **2666.1292** |
| 4.3 | Simpson $3/8$ | 4 de 3 tramos | $O(h^4)$ | 2,666,214,792.0000 | **2666.2148** |
| 4.4 | Newton-Cotes $n=4$ (Boole) | 3 de 4 tramos | $O(h^6)$ | 2,659,963,276.8000 | **2659.9633** |

## Desglose por bloque en $\text{Mm}^3$

### 4.1 Trapecio (12 tramos)

| Bloque $t$ [días] | Volumen del bloque [Mm³] |
| :---------------: | :----------------------: |
| `[0, 1]` | 195.0692 |
| `[1, 2]` | 385.5285 |
| `[2, 3]` | 461.9255 |
| `[3, 4]` | 377.6449 |
| `[4, 5]` | 256.8365 |
| `[5, 6]` | 189.8636 |
| `[6, 7]` | 157.2100 |
| `[7, 8]` | 134.6285 |
| `[8, 9]` | 120.4096 |
| `[9, 10]` | 116.8845 |
| `[10, 11]` | 125.7047 |
| `[11, 12]` | 130.5495 |

### 4.2 Simpson 1/3 (6 bloques)

| Bloque $t$ [días] | Volumen del bloque [Mm³] |
| :---------------: | :----------------------: |
| `[0, 2]` | 585.3531 |
| `[2, 4]` | 859.8643 |
| `[4, 6]` | 436.8730 |
| `[6, 8]` | 290.0938 |
| `[8, 10]` | 234.7724 |
| `[10, 12]` | 259.1726 |

### 4.3 Simpson 3/8 (4 bloques)

| Bloque $t$ [días] | Volumen del bloque [Mm³] |
| :---------------: | :----------------------: |
| `[0, 3]` | 1071.0387 |
| `[3, 6]` | 810.8861 |
| `[6, 9]` | 410.1574 |
| `[9, 12]` | 374.1325 |

### 4.4 Newton-Cotes n=4 (3 bloques)

| Bloque $t$ [días] | Volumen del bloque [Mm³] |
| :---------------: | :----------------------: |
| `[0, 4]` | 1439.6866 |
| `[4, 8]` | 725.8538 |
| `[8, 12]` | 494.4228 |

## 4.5 Exceso sobre caudal sin temporal y comparación con Embalse Colbún

- Volumen total (Simpson $1/3$): **2666.1292 Mm³**
- Volumen basal sin temporal ($268,15\text{ m}^3\text{/s} \times 12\text{ d}$): **278.0179 Mm³**
- Volumen en exceso del temporal: **2388.1113 Mm³**
- Capacidad Embalse Colbún: **1544.0000 Mm³**
- Porcentaje respecto a Colbún: **154.6704 %** (1.5467 embalses Colbún)
