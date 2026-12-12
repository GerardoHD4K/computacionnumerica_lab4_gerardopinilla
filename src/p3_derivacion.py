import sys
sys.dont_write_bytecode = True

import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
DIR_DATA = RAIZ / "data"
DIR_RESULTS = RAIZ / "results"

def cargar_lluvia(ruta_csv):
    datos = {}
    with Path(ruta_csv).open("r", encoding="utf-8", newline="") as f:
        for fila in csv.DictReader(f):
            val = fila["lluvia_acumulada_mm"].strip()
            if val != "":
                datos[int(fila["t_h"])] = float(val)
    return datos

def cargar_caudal(ruta_csv):
    datos = {}
    fechas = {}
    with Path(ruta_csv).open("r", encoding="utf-8", newline="") as f:
        for fila in csv.DictReader(f):
            t_d = int(fila["t_dias"])
            datos[t_d] = float(fila["caudal_m3_s"])
            fechas[t_d] = fila["fecha"].strip()
    return datos, fechas


def derivada_central_3puntos(valores_dict, t, h):
    t_ant = t - h
    t_sig = t + h
    if t_ant not in valores_dict or t_sig not in valores_dict:
        raise KeyError(f"Faltan nodos para derivar en t={t} con paso h={h}.")
    return (valores_dict[t_sig] - valores_dict[t_ant]) / (2.0 * float(h))

def guardar_tablas_md(tabla_p, p78_h1, caudal_lluvia_m3h, tabla_q, ruta_md):
    ruta = Path(ruta_md)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    with ruta.open("w", encoding="utf-8") as f:
        f.write("# Pregunta 3 — Tasas de Variación (Diferenciación Numérica)\n\n")
        f.write("## 3.1 Intensidad de lluvia $P'(t)$ con fórmula central de 3 puntos ($h = 3\\text{ h}$)\n\n")
        f.write("| $t$ [h] | $P(t-3)$ [mm] | $P(t+3)$ [mm] | $P'(t)$ [mm/h] |\n")
        f.write("| :-----: | :-----------: | :-----------: | :------------: |\n")
        for item in tabla_p:
            f.write(
                f"| {item['t']} | {item['p_izq']:.4f} | {item['p_der']:.4f} | **{item['dp']:.4f}** |\n"
            )

        f.write("\n## 3.2 y 3.3 Comparación de paso en $t = 78\\text{ h}$ y conversión a $\\text{m}^3\\text{/h}$\n\n")
        f.write(f"- $P'(78)$ con $h = 3\\text{{ h}}$: **{tabla_p[-1]['dp']:.4f} mm/h**\n")
        f.write(f"- $P'(78)$ con $h = 1\\text{{ h}}$ ($P(77)=141,5$, $P(79)=148,7$): **{p78_h1:.4f} mm/h**\n")
        f.write(f"- Mayor intensidad ($4,5000\\text{{ mm/h}}$ en $t=78\\text{{ h}}$) sobre Talca ($232\\text{{ km}}^2$): **{caudal_lluvia_m3h:,.4f} m³/h**\n")

        f.write("\n## 3.4 Tasa de variación del caudal $Q'(t)$ del río Maule ($h = 1\\text{ día}$)\n\n")
        f.write("| $t$ [días] | Fecha | $Q(t-1)$ [m³/s] | $Q(t+1)$ [m³/s] | $Q'(t)$ [(m³/s)/día] |\n")
        f.write("| :--------: | :---: | :-------------: | :-------------: | :------------------: |\n")
        for item in tabla_q:
            f.write(
                f"| {item['t']} | {item['fecha']} | {item['q_izq']:.4f} | {item['q_der']:.4f} | **{item['dq']:+.4f}** |\n"
            )

def generar_grafico(tabla_p, p78_h1, tabla_q, ruta_png):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5), dpi=160)

    t_p = [r["t"] for r in tabla_p]
    dp_p = [r["dp"] for r in tabla_p]
    ax1.bar([str(t) for t in t_p], dp_p, color="#3b82f6", width=0.55, label="$h = 3$ h (fórmula central)")
    ax1.scatter(["78"], [p78_h1], color="#dc2626", zorder=6, s=80, marker="D",
                label=f"$t=78$ h con $h=1$ h ({p78_h1:.4f} mm/h)")
    ax1.set_title("3.1–3.2 Intensidad de lluvia $P'(t)$ en Talca")
    ax1.set_xlabel("Tiempo $t$ [h]")
    ax1.set_ylabel("$P'(t)$ [mm/h]")
    ax1.grid(True, axis="y", linestyle=":", alpha=0.6)
    ax1.legend(fontsize=8.5)

    t_q = [r["t"] for r in tabla_q]
    dq_q = [r["dq"] for r in tabla_q]
    colores_q = ["#16a34a" if v >= 0 else "#dc2626" for v in dq_q]
    ax2.axhline(0.0, color="#0f172a", linewidth=1.0)
    ax2.plot(t_q, dq_q, "o-", color="#334155", linewidth=1.5)
    ax2.bar(t_q, dq_q, color=colores_q, alpha=0.7, width=0.55)
    ax2.axvline(2.4419, color="#1d4ed8", linestyle="--", linewidth=1.4,
                label="Peak P2 (t* = 2,4419 d)")
    ax2.set_title("3.4 Tasa de variación del río Maule $Q'(t)$")
    ax2.set_xlabel("Tiempo $t$ desde el 22 de junio [días]")
    ax2.set_ylabel("$Q'(t)$ [(m³/s)/día]")
    ax2.grid(True, linestyle=":", alpha=0.6)
    ax2.legend(fontsize=8.5)

    fig.tight_layout()
    fig.savefig(ruta_png)
    plt.close(fig)


def main():
    DIR_RESULTS.mkdir(parents=True, exist_ok=True)
    lluvia = cargar_lluvia(DIR_DATA / "lluvia_talca.csv")
    caudal, fechas = cargar_caudal(DIR_DATA / "caudal_maule.csv")

    # 3.1 Intensidad de lluvia P'(t)
    nodos_p = [6, 18, 30, 54, 78]
    tabla_p = []
    for t in nodos_p:
        dp = derivada_central_3puntos(lluvia, t, h=3)
        tabla_p.append({
            "t": t,
            "p_izq": lluvia[t - 3],
            "p_der": lluvia[t + 3],
            "dp": dp,
        })

    max_item_p = max(tabla_p, key=lambda r: r["dp"])

    # 3.2 P'(78) con h = 1 h
    p78_h1 = derivada_central_3puntos(lluvia, 78, h=1)

    # 3.3 Conversión a m^3/h
    superficie_talca_m2 = 232.0 * 1e6
    m3_por_mm_m2 = 0.001
    caudal_lluvia_m3h = max_item_p["dp"] * m3_por_mm_m2 * superficie_talca_m2

    # 3.4 Tasa de variación del caudal Q'(t)
    nodos_q = [1, 2, 3, 4, 5, 6, 7]
    tabla_q = []
    serie_q_0_8 = np.array([caudal[t] for t in range(0, 9)], dtype=float)
    grad_np = np.gradient(serie_q_0_8, 1.0)

    for t in nodos_q:
        dq = derivada_central_3puntos(caudal, t, h=1)
        tabla_q.append({
            "t": t,
            "fecha": fechas[t],
            "q_izq": caudal[t - 1],
            "q_der": caudal[t + 1],
            "dq": dq,
            "dq_np": float(grad_np[t]),
        })

    max_subida = max(tabla_q, key=lambda r: r["dq"])
    max_bajada = min(tabla_q, key=lambda r: r["dq"])

    guardar_tablas_md(tabla_p, p78_h1, caudal_lluvia_m3h, tabla_q, DIR_RESULTS / "p3_tasas_variacion.md")
    generar_grafico(tabla_p, p78_h1, tabla_q, DIR_RESULTS / "p3_derivadas_lluvia_caudal.png")

    print("=" * 78)
    print("PREGUNTA 3 — TASAS DE VARIACIÓN (Diferenciación Numérica de 3 Puntos)")
    print("=" * 78)
    print("3.1 Intensidad de lluvia P'(t) con fórmula central (h = 3 h):")
    for r in tabla_p:
        print(f"    t = {r['t']:2d} h -> ({r['p_der']:5.1f} - {r['p_izq']:5.1f}) / 6 = {r['dp']:.4f} mm/h")
    print(f"    Mayor intensidad: t = {max_item_p['t']} h (25 jun, 06:00) con {max_item_p['dp']:.4f} mm/h")
    print("-" * 78)
    print("3.2 Comparación en t = 78 h con paso h = 1 h vs h = 3 h:")
    print(f"    P'(78) [h = 1 h] = ({lluvia[79]:.1f} - {lluvia[77]:.1f}) / 2 = {p78_h1:.4f} mm/h")
    print(f"    P'(78) [h = 3 h] = {tabla_p[-1]['dp']:.4f} mm/h (diferencia = {p78_h1 - tabla_p[-1]['dp']:+.4f} mm/h)")
    print("-" * 78)
    print("3.3 Conversión de la mayor intensidad del inciso 1 a m^3/h en Talca (232 km^2):")
    print(f"    Volumen por hora = {max_item_p['dp']:.4f} * 0.001 * 232,000,000 = {caudal_lluvia_m3h:.4f} m^3/h")
    print("-" * 78)
    print("3.4 Tasa de variación del caudal Q'(t) con fórmula central (h = 1 día):")
    for r in tabla_q:
        dif_np = abs(r["dq"] - r["dq_np"])
        print(
            f"    t = {r['t']} ({r['fecha']:>6s}) -> ({r['q_der']:7.2f} - {r['q_izq']:7.2f}) / 2 "
            f"= {r['dq']:+10.4f} (m^3/s)/día | dif NumPy = {dif_np:.1e}"
        )
    print(f"    Subida más rápida : t = {max_subida['t']} ({max_subida['fecha']}) con {max_subida['dq']:+.4f} (m^3/s)/día")
    print(f"    Bajada más rápida : t = {max_bajada['t']} ({max_bajada['fecha']}) con {max_bajada['dq']:+.4f} (m^3/s)/día")
    print("    Cambio de signo   : entre t = 2 (24 jun, +884.2250) y t = 3 (25 jun, -975.4700).")
    print("=" * 78)
    print("Archivos generados: results/p3_tasas_variacion.md, results/p3_derivadas_lluvia_caudal.png")


if __name__ == "__main__":
    main()