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

SEGUNDOS_POR_DIA = 86400.0
M3_A_MM3 = 1e6


def cargar_caudal(ruta_csv):
    datos = {}
    fechas = {}
    with Path(ruta_csv).open("r", encoding="utf-8", newline="") as f:
        for fila in csv.DictReader(f):
            t_d = int(fila["t_dias"])
            datos[t_d] = float(fila["caudal_m3_s"])
            fechas[t_d] = fila["fecha"].strip()
    return datos, fechas


def trapecio_por_tramos(q_lista, h_seg):
    bloques = []
    total = 0.0
    for k in range(len(q_lista) - 1):
        v_bloque = (h_seg / 2.0) * (q_lista[k] + q_lista[k + 1])
        bloques.append((f"[{k}, {k + 1}]", v_bloque))
        total += v_bloque
    return total, bloques


def simpson_un_tercio_bloques(q_lista, h_seg):
    bloques = []
    total = 0.0
    for k in range(0, len(q_lista) - 1, 2):
        v_bloque = (h_seg / 3.0) * (q_lista[k] + 4.0 * q_lista[k + 1] + q_lista[k + 2])
        bloques.append((f"[{k}, {k + 2}]", v_bloque))
        total += v_bloque
    return total, bloques


def simpson_tres_octavos_bloques(q_lista, h_seg):
    bloques = []
    total = 0.0
    for k in range(0, len(q_lista) - 1, 3):
        v_bloque = (3.0 * h_seg / 8.0) * (
            q_lista[k] + 3.0 * q_lista[k + 1] + 3.0 * q_lista[k + 2] + q_lista[k + 3]
        )
        bloques.append((f"[{k}, {k + 3}]", v_bloque))
        total += v_bloque
    return total, bloques


def newton_cotes_n4_bloques(q_lista, h_seg):
    bloques = []
    total = 0.0
    for k in range(0, len(q_lista) - 1, 4):
        v_bloque = (2.0 * h_seg / 45.0) * (
            7.0 * q_lista[k]
            + 32.0 * q_lista[k + 1]
            + 12.0 * q_lista[k + 2]
            + 32.0 * q_lista[k + 3]
            + 7.0 * q_lista[k + 4]
        )
        bloques.append((f"[{k}, {k + 4}]", v_bloque))
        total += v_bloque
    return total, bloques


def guardar_resultados_md(res, ruta_md):
    ruta = Path(ruta_md)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    with ruta.open("w", encoding="utf-8") as f:
        f.write("# Pregunta 4 — Volúmenes Evacuados por el Río Maule (Newton-Cotes)\n\n")
        f.write("## Resumen comparativo de las 4 reglas ($t \\in [0, 12]$, $h = 86.400\\text{ s}$)\n\n")
        f.write("| Inciso | Regla de integración | Bloques | Orden de error | Volumen [m³] | Volumen [Mm³] |\n")
        f.write("| :----: | :------------------- | :-----: | :------------: | :----------: | :-----------: |\n")
        f.write(f"| 4.1 | Trapecio compuesto | 12 de 1 tramo | $O(h^2)$ | {res['v_trap']:,.4f} | **{res['v_trap']/M3_A_MM3:.4f}** |\n")
        f.write(f"| 4.2 | Simpson $1/3$ | 6 de 2 tramos | $O(h^4)$ | {res['v_s13']:,.4f} | **{res['v_s13']/M3_A_MM3:.4f}** |\n")
        f.write(f"| 4.3 | Simpson $3/8$ | 4 de 3 tramos | $O(h^4)$ | {res['v_s38']:,.4f} | **{res['v_s38']/M3_A_MM3:.4f}** |\n")
        f.write(f"| 4.4 | Newton-Cotes $n=4$ (Boole) | 3 de 4 tramos | $O(h^6)$ | {res['v_nc4']:,.4f} | **{res['v_nc4']/M3_A_MM3:.4f}** |\n")

        f.write("\n## Desglose por bloque en $\\text{Mm}^3$\n\n")
        for titulo, lista_b in [
            ("4.1 Trapecio (12 tramos)", res["b_trap"]),
            ("4.2 Simpson 1/3 (6 bloques)", res["b_s13"]),
            ("4.3 Simpson 3/8 (4 bloques)", res["b_s38"]),
            ("4.4 Newton-Cotes n=4 (3 bloques)", res["b_nc4"]),
        ]:
            f.write(f"### {titulo}\n\n")
            f.write("| Bloque $t$ [días] | Volumen del bloque [Mm³] |\n")
            f.write("| :---------------: | :----------------------: |\n")
            for etiq, val in lista_b:
                f.write(f"| `{etiq}` | {val / M3_A_MM3:.4f} |\n")
            f.write("\n")

        f.write("## 4.5 Exceso sobre caudal sin temporal y comparación con Embalse Colbún\n\n")
        f.write(f"- Volumen total (Simpson $1/3$): **{res['v_s13']/M3_A_MM3:.4f} Mm³**\n")
        f.write(f"- Volumen basal sin temporal ($268,15\\text{{ m}}^3\\text{{/s}} \\times 12\\text{{ d}}$): **{res['v_base']/M3_A_MM3:.4f} Mm³**\n")
        f.write(f"- Volumen en exceso del temporal: **{res['v_exceso']/M3_A_MM3:.4f} Mm³**\n")
        f.write(f"- Capacidad Embalse Colbún: **{res['v_colbun']/M3_A_MM3:.4f} Mm³**\n")
        f.write(f"- Porcentaje respecto a Colbún: **{res['pct_colbun']:.4f} %** ({res['pct_colbun']/100:.4f} embalses Colbún)\n")


def generar_grafico(t_nodos, q_lista, res, ruta_png):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), dpi=160)

    q_base = 268.15
    ax1.plot(t_nodos, q_lista, "o-", color="#1d4ed8", linewidth=2.0, label="Caudal diario $Q(t)$")
    ax1.axhline(q_base, color="#475569", linestyle="--", linewidth=1.3, label="Caudal base (268,15 m³/s)")
    ax1.fill_between(t_nodos, q_base, q_lista, color="#93c5fd", alpha=0.55,
                     label=f"Exceso temporal ({res['v_exceso']/M3_A_MM3:.2f} Mm³)")
    ax1.fill_between(t_nodos, 0, q_base, color="#cbd5e1", alpha=0.65,
                     label=f"Volumen basal ({res['v_base']/M3_A_MM3:.2f} Mm³)")
    ax1.set_title("4.1–4.4 Hidrograma integrado ($t = 0$ a $t = 12$ días)")
    ax1.set_xlabel("Tiempo $t$ desde el 22 de junio [días]")
    ax1.set_ylabel("Caudal $Q(t)$ [m³/s]")
    ax1.grid(True, linestyle=":", alpha=0.6)
    ax1.legend(fontsize=8.2)

    etiquetas = ["Trapecio", "Simpson 1/3", "Simpson 3/8", "Boole (n=4)", "Exceso\ntemporal", "Embalse\nColbún"]
    valores_mm3 = [
        res["v_trap"] / M3_A_MM3,
        res["v_s13"] / M3_A_MM3,
        res["v_s38"] / M3_A_MM3,
        res["v_nc4"] / M3_A_MM3,
        res["v_exceso"] / M3_A_MM3,
        res["v_colbun"] / M3_A_MM3,
    ]
    colores = ["#60a5fa", "#2563eb", "#1d4ed8", "#3b82f6", "#dc2626", "#16a34a"]
    barras = ax2.bar(etiquetas, valores_mm3, color=colores, width=0.58)
    for b in barras:
        y = b.get_height()
        ax2.text(b.get_x() + b.get_width() / 2.0, y + 35, f"{y:.1f}", ha="center", va="bottom", fontsize=7.8)
    ax2.set_ylim(0, max(valores_mm3) * 1.13)
    ax2.set_title("4.5 Comparación de volúmenes y Embalse Colbún [Mm³]")
    ax2.set_ylabel("Volumen [Mm³]")
    ax2.grid(True, axis="y", linestyle=":", alpha=0.6)
    ax2.tick_params(axis="x", labelsize=8.2)

    fig.tight_layout()
    fig.savefig(ruta_png)
    plt.close(fig)


def main():
    DIR_RESULTS.mkdir(parents=True, exist_ok=True)
    caudal, _ = cargar_caudal(DIR_DATA / "caudal_maule.csv")

    t_nodos = list(range(0, 13))
    q_lista = [caudal[t] for t in t_nodos]

    # 4.1 a 4.4 Reglas de Newton-Cotes
    v_trap, b_trap = trapecio_por_tramos(q_lista, SEGUNDOS_POR_DIA)
    v_s13, b_s13 = simpson_un_tercio_bloques(q_lista, SEGUNDOS_POR_DIA)
    v_s38, b_s38 = simpson_tres_octavos_bloques(q_lista, SEGUNDOS_POR_DIA)
    v_nc4, b_nc4 = newton_cotes_n4_bloques(q_lista, SEGUNDOS_POR_DIA)

    fn_trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))
    v_trap_np = float(fn_trapz(np.array(q_lista), dx=SEGUNDOS_POR_DIA))

    # 4.5 Exceso temporal y comparación con Colbún
    q_sin_temporal = 268.15
    v_base = q_sin_temporal * 12.0 * SEGUNDOS_POR_DIA
    v_exceso = v_s13 - v_base
    v_colbun = 1544.0 * M3_A_MM3
    pct_colbun = (v_exceso / v_colbun) * 100.0

    res = {
        "v_trap": v_trap,
        "v_trap_np": v_trap_np,
        "v_s13": v_s13,
        "v_s38": v_s38,
        "v_nc4": v_nc4,
        "b_trap": b_trap,
        "b_s13": b_s13,
        "b_s38": b_s38,
        "b_nc4": b_nc4,
        "v_base": v_base,
        "v_exceso": v_exceso,
        "v_colbun": v_colbun,
        "pct_colbun": pct_colbun,
    }

    guardar_resultados_md(res, DIR_RESULTS / "p4_volumenes_integracion.md")
    generar_grafico(t_nodos, q_lista, res, DIR_RESULTS / "p4_integracion_colbun.png")

    print("=" * 78)
    print("PREGUNTA 4 — INTEGRACIÓN DE NEWTON-COTES POR BLOQUES (h = 86,400 s)")
    print("=" * 78)
    print(f"4.1 Trapecio (12 tramos)        : {v_trap / M3_A_MM3:10.4f} Mm^3 (dif NumPy = {abs(v_trap - v_trap_np):.2e} m^3)")
    print(f"4.2 Simpson 1/3 (6 bloques)     : {v_s13 / M3_A_MM3:10.4f} Mm^3")
    for etiq, val in b_s13:
        print(f"      Bloque {etiq:8s} -> {val / M3_A_MM3:9.4f} Mm^3")
    print(f"4.3 Simpson 3/8 (4 bloques)     : {v_s38 / M3_A_MM3:10.4f} Mm^3")
    for etiq, val in b_s38:
        print(f"      Bloque {etiq:8s} -> {val / M3_A_MM3:9.4f} Mm^3")
    print(f"4.4 Newton-Cotes n=4 (3 bloques): {v_nc4 / M3_A_MM3:10.4f} Mm^3")
    for etiq, val in b_nc4:
        print(f"      Bloque {etiq:8s} -> {val / M3_A_MM3:9.4f} Mm^3")
    print("-" * 78)
    print("4.5 Comparación del exceso de crecida con el Embalse Colbún (1,544.0000 Mm^3):")
    print(f"    Volumen basal (268.15 m^3/s * 12 d) : {v_base / M3_A_MM3:10.4f} Mm^3")
    print(f"    Exceso temporal (V_Simpson - V_base): {v_exceso / M3_A_MM3:10.4f} Mm^3")
    print(f"    Equivalencia Embalse Colbún         : {pct_colbun:10.4f} % ({v_exceso / v_colbun:.4f} veces Colbún)")
    print("=" * 78)
    print("Archivos generados: results/p4_volumenes_integracion.md, results/p4_integracion_colbun.png")


if __name__ == "__main__":
    main()