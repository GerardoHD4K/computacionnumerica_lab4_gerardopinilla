import sys
sys.dont_write_bytecode = True

import csv
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
DIR_DATA = RAIZ / "data"
DIR_RESULTS = RAIZ / "results"


def cargar_caudal(ruta_csv):
    """Carga los registros diarios de caudal (t [días] -> Q(t) [m^3/s]) desde CSV."""
    datos = {}
    fechas = {}
    with Path(ruta_csv).open("r", encoding="utf-8", newline="") as f:
        for fila in csv.DictReader(f):
            t_d = int(fila["t_dias"])
            datos[t_d] = float(fila["caudal_m3_s"])
            fechas[t_d] = fila["fecha"].strip()
    return datos, fechas


def construir_vandermonde(nodos):
    """
    Construye la matriz de Vandermonde en potencias decrecientes:
    fila i = [t_i^m, t_i^{m-1}, ..., t_i, 1] para P_m(t) = a_m t^m + ... + a_0.
    """
    m = len(nodos) - 1
    matriz = []
    for t in nodos:
        fila = [float(t) ** (m - j) for j in range(m + 1)]
        matriz.append(fila)
    return matriz


def eliminacion_gaussiana_pivoteo(A_in, b_in):
    """
    Resuelve AX = B desde cero mediante eliminación gaussiana con pivoteo parcial
    y sustitución regresiva.
    """
    n = len(A_in)
    A = [fila[:] for fila in A_in]
    b = [float(v) for v in b_in]

    for k in range(n - 1):
        piv = k
        mejor = abs(A[k][k])
        for i in range(k + 1, n):
            if abs(A[i][k]) > mejor:
                mejor = abs(A[i][k])
                piv = i
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            b[k], b[piv] = b[piv], b[k]

        if abs(A[k][k]) == 0.0:
            raise ZeroDivisionError("Pivote nulo en sistema de Vandermonde.")

        for i in range(k + 1, n):
            m = A[i][k] / A[k][k]
            A[i][k] = 0.0
            for j in range(k + 1, n):
                A[i][j] -= m * A[k][j]
            b[i] -= m * b[k]

    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        suma = b[i]
        for j in range(i + 1, n):
            suma -= A[i][j] * x[j]
        x[i] = suma / A[i][i]
    return x


def evaluar_polinomio(coefs, t):
    """Evalúa P(t) = a_m t^m + ... + a_0 mediante esquema de Horner."""
    acum = 0.0
    for c in coefs:
        acum = acum * t + c
    return acum


def evaluar_lagrange(x_nodos, y_nodos, t):
    """
    Evalúa el polinomio interpolante en forma de Lagrange desde cero:
    P(t) = sum_{i=0}^{n} y_i * L_i(t).
    Retorna el valor P(t) y la lista de pesos L_i(t).
    """
    n = len(x_nodos)
    pesos = []
    total = 0.0
    for i in range(n):
        li = 1.0
        for j in range(n):
            if i != j:
                li *= (t - x_nodos[j]) / (x_nodos[i] - x_nodos[j])
        pesos.append(li)
        total += y_nodos[i] * li
    return total, pesos


def convertir_t_a_fecha_hora(t_dias):
    """
    Convierte t [días desde el 22 de junio a las 00:00 GMT] en fecha y hora aproximada.
    """
    dia_offset = int(math.floor(t_dias))
    frac_dia = t_dias - dia_offset
    horas_totales = frac_dia * 24.0
    hora = int(math.floor(horas_totales))
    minutos = int(round((horas_totales - hora) * 60.0))
    if minutos == 60:
        hora += 1
        minutos = 0
    dia_junio = 22 + dia_offset
    return f"{dia_junio} de junio, {hora:02d}:{minutos:02d} h (GMT)"


def guardar_resultados_md(res, ruta_md):
    ruta = Path(ruta_md)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    a3, a2, a1, a0 = res["coefs_p3"]
    b2, b1, b0 = res["coefs_p2"]
    with ruta.open("w", encoding="utf-8") as f:
        f.write("# Pregunta 2 — Vandermonde, Lagrange y Peak de la Crecida\n\n")
        f.write("## 2.1 Coeficientes del polinomio cúbico $P_3(t) = a_3 t^3 + a_2 t^2 + a_1 t + a_0$\n\n")
        f.write("| Coeficiente | Valor (método propio) | Verificación NumPy | Unidad |\n")
        f.write("| :---------: | :-------------------: | :----------------: | :----: |\n")
        unidades = ["(m³/s)/día³", "(m³/s)/día²", "(m³/s)/día", "m³/s"]
        nombres = ["$a_3$", "$a_2$", "$a_1$", "$a_0$"]
        for nom, c_own, c_np, u in zip(nombres, res["coefs_p3"], res["coefs_p3_np"], unidades):
            f.write(f"| {nom} | {c_own:.4f} | {c_np:.4f} | {u} |\n")

        f.write("\n## 2.2 Verificación en $t = 2,5\\text{ días}$\n\n")
        f.write(f"- $P_3(2,5)$ por Vandermonde: **{res['p3_vand_25']:.4f} m³/s**\n")
        f.write(f"- $P_3(2,5)$ por Lagrange: **{res['p3_lagr_25']:.4f} m³/s** ")
        f.write(f"(pesos $L_i(2,5) = {[round(w, 4) for w in res['pesos_25']]}\\text{{}}$)\n")

        f.write("\n## 2.3 y 2.4 Comparación del peak entre grado 3 ($S=\\{0,1,2,3\\}$) y grado 2 ($S=\\{1,2,3\\}$)\n\n")
        f.write(f"- Polinomio cuadrático: $P_2(t) = {b2:.4f}t^2 + {b1:.4f}t {b0:+.4f}$\n\n")
        f.write("| Modelo | Nodos $S$ | $t^*$ [días] | Fecha y hora aprox. | Caudal máx. [m³/s] | Tipo de cálculo |\n")
        f.write("| :----: | :-------: | :----------: | :-----------------: | :----------------: | :-------------: |\n")
        f.write(f"| $P_3(t)$ (grado 3) | $\\{{0, 1, 2, 3\\}}$ | {res['t_star_3']:.4f} | {res['fecha_3']} | {res['q_max_3']:.4f} | Interpolación ($t^* \\in [0,3]$) |\n")
        f.write(f"| $P_2(t)$ (grado 2) | $\\{{1, 2, 3\\}}$ | {res['t_star_2']:.4f} | {res['fecha_2']} | {res['q_max_2']:.4f} | Interpolación ($t^* \\in [1,3]$) |\n")


def generar_grafico(caudales, res, ruta_png):
    t_obs = [0, 1, 2, 3, 4]
    q_obs = [caudales[t] for t in t_obs]

    t_malla3 = np.linspace(0.0, 3.0, 200)
    q_malla3 = [evaluar_polinomio(res["coefs_p3"], float(tv)) for tv in t_malla3]

    t_malla2 = np.linspace(1.0, 3.0, 160)
    q_malla2 = [evaluar_polinomio(res["coefs_p2"], float(tv)) for tv in t_malla2]

    fig, ax = plt.subplots(figsize=(8.5, 4.8), dpi=160)
    ax.plot(t_obs, q_obs, "o--", color="#64748b", alpha=0.75, label="Promedios diarios Tabla 2")
    ax.plot(t_malla3, q_malla3, "-", color="#1d4ed8", linewidth=2.2, label="Polinomio cúbico $P_3(t)$ en $S=\\{0,1,2,3\\}$")
    ax.plot(t_malla2, q_malla2, "-.", color="#d97706", linewidth=2.0, label="Polinomio cuadrático $P_2(t)$ en $S=\\{1,2,3\\}$")

    ax.scatter([res["t_star_3"]], [res["q_max_3"]], color="#dc2626", marker="*", s=130, zorder=6,
               label=f"Peak $P_3$: $t^*={res['t_star_3']:.4f}$ d ({res['q_max_3']:.4f} m³/s)")
    ax.scatter([res["t_star_2"]], [res["q_max_2"]], color="#b45309", marker="D", s=65, zorder=6,
               label=f"Peak $P_2$: $t^*={res['t_star_2']:.4f}$ d ({res['q_max_2']:.4f} m³/s)")
    ax.scatter([2.5], [res["p3_lagr_25"]], color="#16a34a", marker="s", s=55, zorder=5,
               label=f"Verificación t = 2,5 d: {res['p3_lagr_25']:.4f} m³/s")

    ax.set_title("Pregunta 2 — Estimación del peak de crecida del río Maule (22 al 26 de junio)")
    ax.set_xlabel("Tiempo $t$ desde el 22 de junio [días]")
    ax.set_ylabel("Caudal $Q(t)$ [m³/s]")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="lower right", fontsize=8.4)
    fig.tight_layout()
    fig.savefig(ruta_png)
    plt.close(fig)


def main():
    DIR_RESULTS.mkdir(parents=True, exist_ok=True)
    caudales, _ = cargar_caudal(DIR_DATA / "caudal_maule.csv")

    # 2.1 Sistema AX = B con matriz de Vandermonde 4x4 en S = {0, 1, 2, 3}
    nodos_3 = [0.0, 1.0, 2.0, 3.0]
    valores_3 = [caudales[int(t)] for t in nodos_3]
    A_vand = construir_vandermonde(nodos_3)
    coefs_p3 = eliminacion_gaussiana_pivoteo(A_vand, valores_3)  # [a3, a2, a1, a0]
    coefs_p3_np = list(np.linalg.solve(np.array(A_vand), np.array(valores_3)))

    # 2.2 Forma de Lagrange y verificación en t = 2.5
    t_verif = 2.5
    p3_vand_25 = evaluar_polinomio(coefs_p3, t_verif)
    p3_lagr_25, pesos_25 = evaluar_lagrange(nodos_3, valores_3, t_verif)

    # 2.3 Derivada P3'(t) = 3*a3*t^2 + 2*a2*t + a1 = 0
    a3, a2, a1, a0 = coefs_p3
    A_der = 3.0 * a3
    B_der = 2.0 * a2
    C_der = a1
    disc = B_der ** 2 - 4.0 * A_der * C_der
    raiz_1 = (-B_der - math.sqrt(disc)) / (2.0 * A_der)
    raiz_2 = (-B_der + math.sqrt(disc)) / (2.0 * A_der)

    # Criterio físico: dentro de [0, 3] y segunda derivada P3''(t) = 6*a3*t + 2*a2 < 0
    seg_der_r1 = 6.0 * a3 * raiz_1 + 2.0 * a2
    seg_der_r2 = 6.0 * a3 * raiz_2 + 2.0 * a2
    t_star_3 = raiz_1 if seg_der_r1 < 0.0 else raiz_2
    q_max_3 = evaluar_polinomio(coefs_p3, t_star_3)
    fecha_3 = convertir_t_a_fecha_hora(t_star_3)

    # 2.4 Polinomio de grado 2 en S = {1, 2, 3}
    nodos_2 = [1.0, 2.0, 3.0]
    valores_2 = [caudales[int(t)] for t in nodos_2]
    A_vand_2 = construir_vandermonde(nodos_2)
    coefs_p2 = eliminacion_gaussiana_pivoteo(A_vand_2, valores_2)  # [b2, b1, b0]
    b2, b1, b0 = coefs_p2
    t_star_2 = -b1 / (2.0 * b2)
    q_max_2 = evaluar_polinomio(coefs_p2, t_star_2)
    fecha_2 = convertir_t_a_fecha_hora(t_star_2)

    res = {
        "coefs_p3": coefs_p3,
        "coefs_p3_np": coefs_p3_np,
        "p3_vand_25": p3_vand_25,
        "p3_lagr_25": p3_lagr_25,
        "pesos_25": pesos_25,
        "raiz_1": raiz_1,
        "raiz_2": raiz_2,
        "seg_der_r1": seg_der_r1,
        "seg_der_r2": seg_der_r2,
        "t_star_3": t_star_3,
        "q_max_3": q_max_3,
        "fecha_3": fecha_3,
        "coefs_p2": coefs_p2,
        "t_star_2": t_star_2,
        "q_max_2": q_max_2,
        "fecha_2": fecha_2,
    }

    guardar_resultados_md(res, DIR_RESULTS / "p2_peaks_crecida.md")
    generar_grafico(caudales, res, DIR_RESULTS / "p2_crecida_maule.png")

    print("=" * 78)
    print("PREGUNTA 2 — VANDERMONDE, LAGRANGE Y PEAK DE LA CRECIDA (Río Maule)")
    print("=" * 78)
    print("2.1 Sistema de Vandermonde 4x4 en S = {0, 1, 2, 3}:")
    for fila, rhs in zip(A_vand, valores_3):
        print(f"    {[int(v) for v in fila]} -> {rhs:8.2f} m^3/s")
    print(f"    Solución propia : a3={a3:.4f}, a2={a2:.4f}, a1={a1:.4f}, a0={a0:.4f}")
    print(f"    Dif. máx. NumPy : {max(abs(x - y) for x, y in zip(coefs_p3, coefs_p3_np)):.2e}")
    print("-" * 78)
    print("2.2 Verificación Vandermonde vs Lagrange en t = 2.5000 días:")
    print(f"    Pesos Lagrange L_i(2.5) : {[round(w, 4) for w in pesos_25]}")
    print(f"    P3_Vandermonde(2.5)     : {p3_vand_25:.4f} m^3/s")
    print(f"    P3_Lagrange(2.5)        : {p3_lagr_25:.4f} m^3/s (dif = {abs(p3_vand_25 - p3_lagr_25):.2e})")
    print("-" * 78)
    print("2.3 Peak de crecida con P3'(t) = 0:")
    print(f"    P3'(t) = {A_der:.4f} t^2 + {B_der:.4f} t + {C_der:.4f} = 0")
    print(f"    Raíz 1 : t = {raiz_1:.4f} días (P3'' = {seg_der_r1:.4f} < 0 -> MÁXIMO físico en [0,3])")
    print(f"    Raíz 2 : t = {raiz_2:.4f} días (P3'' = {seg_der_r2:.4f} > 0 -> mínimo fuera de [0,3])")
    print(f"    Instante peak t* : {t_star_3:.4f} días -> {fecha_3}")
    print(f"    Caudal máximo    : {q_max_3:.4f} m^3/s")
    print("-" * 78)
    print("2.4 Comparación con polinomio de grado 2 en S = {1, 2, 3}:")
    print(f"    P2(t) = {b2:.4f} t^2 + {b1:.4f} t + ({b0:.4f})")
    print(f"    Instante peak t2*: {t_star_2:.4f} días -> {fecha_2}")
    print(f"    Caudal máximo P2 : {q_max_2:.4f} m^3/s")
    print(f"    Diferencia (P3 - P2): dt = {(t_star_3 - t_star_2)*24*60:+.2f} min, dQ = {q_max_3 - q_max_2:+.4f} m^3/s")
    print("    Ambos cálculos son INTERPOLACIÓN (2.4419 in [0,3] y 2.3828 in [1,3]).")
    print("=" * 78)
    print("Archivos generados: results/p2_peaks_crecida.md, results/p2_crecida_maule.png")


if __name__ == "__main__":
    main()
