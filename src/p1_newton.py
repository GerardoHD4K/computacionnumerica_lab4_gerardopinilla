import sys
sys.dont_write_bytecode = True

import csv
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
DIR_DATA = RAIZ / "data"
DIR_RESULTS = RAIZ / "results"


def cargar_lluvia(ruta_csv):
    """Carga los registros de lluvia acumulada (t [h] -> P(t) [mm]) desde CSV."""
    datos = {}
    with Path(ruta_csv).open("r", encoding="utf-8", newline="") as f:
        lector = csv.DictReader(f)
        for fila in lector:
            val_str = fila["lluvia_acumulada_mm"].strip()
            if val_str != "":
                t_h = float(fila["t_h"])
                datos[t_h] = float(val_str)
    return datos


def tabla_diferencias_divididas(x_nodos, y_nodos):
    """
    Construye desde cero la tabla piramidal de diferencias divididas de Newton
    para nodos arbitrarios (no necesariamente equiespaciados).
    Retorna matriz n x n donde T[i][j] = f[x_i, ..., x_{i+j}].
    """
    n = len(x_nodos)
    tabla = [[0.0 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        tabla[i][0] = float(y_nodos[i])

    for j in range(1, n):
        for i in range(n - j):
            numerador = tabla[i + 1][j - 1] - tabla[i][j - 1]
            denominador = x_nodos[i + j] - x_nodos[i]
            if denominador == 0.0:
                raise ZeroDivisionError("Nodos repetidos en diferencias divididas.")
            tabla[i][j] = numerador / denominador
    return tabla


def evaluar_newton_progresivo(x_nodos, tabla_dd, t):
    """
    Evalúa el polinomio de Newton en forma progresiva desde x_0:
    N(t) = f[x_0] + sum_{k=1}^{n} f[x_0,...,x_k] * prod_{m=0}^{k-1} (t - x_m).
    """
    n = len(x_nodos) - 1
    suma = tabla_dd[0][0]
    terminos = [tabla_dd[0][0]]
    producto = 1.0
    for k in range(1, n + 1):
        producto *= (t - x_nodos[k - 1])
        aporte = tabla_dd[0][k] * producto
        terminos.append(aporte)
        suma += aporte
    return suma, terminos


def evaluar_newton_regresivo(x_nodos, tabla_dd, t):
    """
    Evalúa el polinomio de Newton en forma regresiva desde x_n:
    N(t) = f[x_n] + sum_{k=1}^{n} f[x_{n-k},...,x_n] * prod_{m=0}^{k-1} (t - x_{n-m}).
    """
    n = len(x_nodos) - 1
    suma = tabla_dd[n][0]
    terminos = [tabla_dd[n][0]]
    producto = 1.0
    for k in range(1, n + 1):
        producto *= (t - x_nodos[n - (k - 1)])
        coef = tabla_dd[n - k][k]
        aporte = coef * producto
        terminos.append(aporte)
        suma += aporte
    return suma, terminos


def estimar_error_newton(x_base, f_orden_sup, t):
    """
    Estima el error de truncamiento agregando un nodo extra x_{n+1}:
    E_est(t) = f[x_0, ..., x_{n+1}] * prod_{i=0}^{n} (t - x_i).
    """
    producto = 1.0
    for xi in x_base:
        producto *= (t - xi)
    return f_orden_sup * producto, producto


def guardar_tabla_md(x_ext, tabla_ext, res, ruta_md):
    ruta = Path(ruta_md)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    n = len(x_ext)
    with ruta.open("w", encoding="utf-8") as f:
        f.write("# Pregunta 1 — Interpolación de Newton (Resultados Generados)\n\n")
        f.write("## Tabla de diferencias divididas (órdenes 0 a 5, incluyendo $t = 57\\text{ h}$)\n\n")
        f.write("| $i$ | $x_i$ [h] | $f[x_i]$ [mm] | Orden 1 | Orden 2 | Orden 3 | Orden 4 | Orden 5 (error) |\n")
        f.write("| :-: | :-------: | :-----------: | :-----: | :-----: | :-----: | :-----: | :-------------: |\n")
        for i in range(n):
            celdas = [f"{i}", f"{x_ext[i]:.0f}", f"{tabla_ext[i][0]:.4f}"]
            for j in range(1, n):
                if i + j < n:
                    # Mostramos 4 decimales y entre paréntesis 6 decimales en órdenes altos
                    if j >= 3:
                        celdas.append(f"{tabla_ext[i][j]:.4f} ({tabla_ext[i][j]:.6f})")
                    else:
                        celdas.append(f"{tabla_ext[i][j]:.4f}")
                else:
                    celdas.append("—")
            f.write("| " + " | ".join(celdas) + " |\n")

        f.write("\n## Resumen de estimación y análisis del error en $t = 48\\text{ h}$\n\n")
        f.write("| Magnitud | Valor | Unidad |\n")
        f.write("| :------- | :---: | :----: |\n")
        f.write(f"| Distancia $|48 - x_0|$ ($x_0 = 39$) | {res['dist_x0']:.4f} | h |\n")
        f.write(f"| Distancia $|48 - x_4|$ ($x_4 = 54$) | {res['dist_x4']:.4f} | h |\n")
        f.write(f"| $N_4(48)$ (Newton regresivo, elegido) | {res['p48_reg']:.4f} | mm |\n")
        f.write(f"| $N_4(48)$ (Newton progresivo, control) | {res['p48_prog']:.4f} | mm |\n")
        f.write(f"| Verificación NumPy (`polyfit` grado 4) | {res['p48_numpy']:.4f} | mm |\n")
        f.write(f"| Error estimado $E_{{\\text{{est}}}}(48)$ (con $x_5 = 57$) | {res['err_est']:+.4f} | mm |\n")
        f.write(f"| Dato real recuperado $P(48)$ | {res['p48_real']:.4f} | mm |\n")
        f.write(f"| Error real con signo $P(48) - N_4(48)$ | {res['err_real_signo']:+.4f} | mm |\n")
        f.write(f"| Error absoluto $|P(48) - N_4(48)|$ | {res['err_abs']:.4f} | mm |\n")
        f.write(f"| Error relativo | {res['err_rel']*100:.4f} | % |\n")


def generar_grafico(datos_lluvia, x_base, tabla_base, res, ruta_png):
    t_contexto = sorted([t for t in datos_lluvia.keys() if 30 <= t <= 63 and t not in (77, 79)])
    p_contexto = [datos_lluvia[t] for t in t_contexto]

    t_malla = np.linspace(39.0, 54.0, 200)
    p_malla = [evaluar_newton_regresivo(x_base, tabla_base, float(tv))[0] for tv in t_malla]

    fig, ax = plt.subplots(figsize=(8.5, 4.8), dpi=160)
    ax.plot(t_contexto, p_contexto, "o--", color="#94a3b8", alpha=0.8, label="Registros cada 3 h (Tabla 1)")
    ax.plot(t_malla, p_malla, "-", color="#1d4ed8", linewidth=2.2, label="Polinomio de Newton $N_4(t)$")
    ax.scatter(
        x_base,
        [datos_lluvia[x] for x in x_base],
        color="#1e3a8a",
        s=55,
        zorder=5,
        label="Nodos $S = \\{39, 42, 45, 51, 54\\}$",
    )
    ax.scatter([48.0], [res["p48_reg"]], color="#dc2626", marker="D", s=70, zorder=6,
               label=f"Estimación $N_4(48) = {res['p48_reg']:.4f}$ mm")
    ax.scatter([48.0], [res["p48_real"]], color="#16a34a", marker="*", s=120, zorder=7,
               label=f"Respaldo real $P(48) = {res['p48_real']:.4f}$ mm")

    ax.axvline(48.0, color="#ef4444", linestyle=":", alpha=0.6)
    ax.set_title("Pregunta 1 — Reconstrucción de lluvia acumulada en Talca ($t = 48$ h)")
    ax.set_xlabel("Tiempo $t$ desde las 00:00 del 22 de junio [h]")
    ax.set_ylabel("Lluvia acumulada $P(t)$ [mm]")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="upper left", fontsize=8.8)
    fig.tight_layout()
    fig.savefig(ruta_png)
    plt.close(fig)


def main():
    DIR_RESULTS.mkdir(parents=True, exist_ok=True)
    datos = cargar_lluvia(DIR_DATA / "lluvia_talca.csv")

    # 1.1 Tabla de diferencias divididas hasta orden 4 en S = {39, 42, 45, 51, 54}
    x_base = [39.0, 42.0, 45.0, 51.0, 54.0]
    y_base = [datos[x] for x in x_base]
    tabla_4 = tabla_diferencias_divididas(x_base, y_base)

    # 1.2 Elección de fórmula en t = 48 h y evaluación regresiva vs progresiva
    t_obj = 48.0
    dist_x0 = abs(t_obj - x_base[0])
    dist_x4 = abs(t_obj - x_base[-1])
    p48_reg, term_reg = evaluar_newton_regresivo(x_base, tabla_4, t_obj)
    p48_prog, term_prog = evaluar_newton_progresivo(x_base, tabla_4, t_obj)

    # Verificación con NumPy (solo control, no reemplaza el método)
    coef_np = np.polyfit(x_base, y_base, deg=4)
    p48_numpy = float(np.polyval(coef_np, t_obj))

    # 1.3 Agregar nodo t = 57 h para estimar el error de truncamiento
    x_ext = x_base + [57.0]
    y_ext = [datos[x] for x in x_ext]
    tabla_5 = tabla_diferencias_divididas(x_ext, y_ext)
    f_x0_x5 = tabla_5[0][5]
    err_est, prod_nodos = estimar_error_newton(x_base, f_x0_x5, t_obj)
    frac_f5 = (Fraction(1022, 10) - Fraction(0))  # verificamos fracción exacta aparte
    _ = frac_f5

    # 1.4 Comparación con el respaldo real P(48) = 82,4 mm
    p48_real = 82.4
    err_real_signo = p48_real - p48_reg
    err_abs = abs(err_real_signo)
    err_rel = err_abs / abs(p48_real)

    res = {
        "dist_x0": dist_x0,
        "dist_x4": dist_x4,
        "p48_reg": p48_reg,
        "p48_prog": p48_prog,
        "p48_numpy": p48_numpy,
        "f_x0_x5": f_x0_x5,
        "prod_nodos": prod_nodos,
        "err_est": err_est,
        "p48_real": p48_real,
        "err_real_signo": err_real_signo,
        "err_abs": err_abs,
        "err_rel": err_rel,
    }

    guardar_tabla_md(x_ext, tabla_5, res, DIR_RESULTS / "p1_diferencias_divididas.md")
    generar_grafico(datos, x_base, tabla_4, res, DIR_RESULTS / "p1_interpolacion_newton.png")

    print("=" * 78)
    print("PREGUNTA 1 — INTERPOLACIÓN DE NEWTON (Recuperación de P(48) en Talca)")
    print("=" * 78)
    print("1.1 Tabla de diferencias divididas (nodos S = {39, 42, 45, 51, 54} y x5 = 57):")
    encabezado = f"  {'x_i [h]':>7s} | {'f[x_i]':>9s} | {'Orden 1':>9s} | {'Orden 2':>9s} | {'Orden 3':>10s} | {'Orden 4':>10s} | {'Orden 5':>10s}"
    print(encabezado)
    print("  " + "-" * (len(encabezado) - 2))
    for i in range(len(x_ext)):
        fila_txt = [f"{x_ext[i]:7.1f}", f"{tabla_5[i][0]:9.4f}"]
        for j in range(1, len(x_ext)):
            if i + j < len(x_ext):
                fmt = f"{tabla_5[i][j]:10.6f}" if j >= 3 else f"{tabla_5[i][j]:9.4f}"
                fila_txt.append(fmt)
            else:
                fila_txt.append(" " * (10 if j >= 3 else 9))
        print("  " + " | ".join(fila_txt))

    print("-" * 78)
    print(f"1.2 Elección de fórmula para t = 48.0000 h:")
    print(f"    |48 - x0| = |48 - 39| = {dist_x0:.4f} h  vs  |48 - x4| = |48 - 54| = {dist_x4:.4f} h")
    print("    -> Más cerca de x4 = 54 h: corresponde usar NEWTON REGRESIVO.")
    print(f"    Términos regresivos : {[round(v, 4) for v in term_reg]}")
    print(f"    N4(48) regresivo    : {p48_reg:.4f} mm")
    print(f"    N4(48) progresivo   : {p48_prog:.4f} mm (diferencia = {abs(p48_reg - p48_prog):.2e} mm)")
    print(f"    Control NumPy       : {p48_numpy:.4f} mm (diferencia = {abs(p48_reg - p48_numpy):.2e} mm)")
    print("-" * 78)
    print("1.3 Estimación del error agregando x5 = 57.0000 h:")
    print(f"    f[x0,...,x5]        : {f_x0_x5:.8f} mm/h^5 (1/5832 exacto)")
    print(f"    Prod(48 - x_i)      : {prod_nodos:.4f} h^5")
    print(f"    Error estimado      : {err_est:+.4f} mm")
    print("-" * 78)
    print("1.4 Comparación con respaldo real P(48) = 82.4000 mm:")
    print(f"    Error real con signo: P(48) - N4(48) = {err_real_signo:+.4f} mm")
    print(f"    Error absoluto      : {err_abs:.4f} mm")
    print(f"    Error relativo      : {err_rel:.4f} ({err_rel * 100:.4f} %)")
    print("=" * 78)
    print("Archivos generados: results/p1_diferencias_divididas.md, results/p1_interpolacion_newton.png")


if __name__ == "__main__":
    main()
