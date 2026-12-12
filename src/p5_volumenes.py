import sys
sys.dont_write_bytecode = True

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR_SRC = Path(__file__).resolve().parent
if str(DIR_SRC) not in sys.path:
    sys.path.insert(0, str(DIR_SRC))

from p1_newton import (
    cargar_lluvia,
    evaluar_newton_regresivo,
    tabla_diferencias_divididas,
)

RAIZ = DIR_SRC.parent
DIR_DATA = RAIZ / "data"
DIR_RESULTS = RAIZ / "results"

SUPERFICIE_TALCA_KM2 = 232.0
SUPERFICIE_TALCA_M2 = SUPERFICIE_TALCA_KM2 * 1e6
M3_POR_MM_M2 = 0.001
VOL_PISCINA_OLIMPICA_M3 = 2500.0


def guardar_resultados_md(res, ruta_md):
    ruta = Path(ruta_md)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    with ruta.open("w", encoding="utf-8") as f:
        f.write("# Pregunta 5 — Volúmenes Llovidos sobre Talca y Balance Diario\n\n")
        f.write("## 5.1 Volumen total de agua caída sobre Talca en 4 días ($t = 0$ a $t = 96\\text{ h}$)\n\n")
        f.write("| Magnitud | Valor | Unidad |\n")
        f.write("| :------- | :---: | :----: |\n")
        f.write(f"| Lluvia total $P(96) - P(0)$ | {res['p96'] - res['p0']:.4f} | mm |\n")
        f.write(f"| Superficie comunal de Talca | {SUPERFICIE_TALCA_M2:,.4f} | m² |\n")
        f.write(f"| Volumen total precipitado | **{res['vol_m3']:,.4f}** | m³ |\n")
        f.write(f"| Volumen total en millones de m³ | **{res['vol_mm3']:.4f}** | Mm³ |\n")
        f.write(f"| Equivalencia en piscinas olímpicas ($2.500\\text{{ m}}^3$) | **{res['piscinas']:.4f}** | piscinas |\n")

        f.write("\n## 5.2 Lluvia diaria del 23 y 24 de junio: $P(48)$ estimado vs. real\n\n")
        f.write("| Día | Tramo horario | Con $P_{\\text{est}}(48) = 82,9100\\text{ mm}$ | Con $P_{\\text{real}}(48) = 82,4000\\text{ mm}$ | Cambio (Real $-$ Est.) |\n")
        f.write("| :-: | :-----------: | :------------------------------------------: | :-------------------------------------------: | :--------------------: |\n")
        f.write(f"| 23 de junio | $t \\in [24, 48]$ h | {res['d23_est']:.4f} mm | {res['d23_real']:.4f} mm | **{res['cambio_23']:+.4f} mm** |\n")
        f.write(f"| 24 de junio | $t \\in [48, 72]$ h | {res['d24_est']:.4f} mm | {res['d24_real']:.4f} mm | **{res['cambio_24']:+.4f} mm** |\n")
        f.write(f"| **Suma 23 + 24 jun** | $t \\in [24, 72]$ h | **{res['d23_est'] + res['d24_est']:.4f} mm** | **{res['d23_real'] + res['d24_real']:.4f} mm** | **0.0000 mm** |\n")


def generar_grafico(res, ruta_png):
    dias = ["22 jun\n[0, 24] h", "23 jun\n[24, 48] h", "24 jun\n[48, 72] h", "25 jun\n[72, 96] h"]
    serie_est = [res["d22"], res["d23_est"], res["d24_est"], res["d25"]]
    serie_real = [res["d22"], res["d23_real"], res["d24_real"], res["d25"]]

    x = np.arange(len(dias))
    ancho = 0.35

    fig, ax = plt.subplots(figsize=(8.4, 4.7), dpi=160)
    b1 = ax.bar(x - ancho / 2, serie_est, ancho, color="#3b82f6",
                label=f"Con $P_{{\\mathrm{{est}}}}(48) = {res['p48_est']:.4f}$ mm")
    b2 = ax.bar(x + ancho / 2, serie_real, ancho, color="#16a34a",
                label=f"Con $P_{{\\mathrm{{real}}}}(48) = {res['p48_real']:.4f}$ mm")

    for barras in (b1, b2):
        for b in barras:
            y = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2.0, y + 0.8, f"{y:.2f}", ha="center", va="bottom", fontsize=8.0)

    ax.set_xticks(x)
    ax.set_xticklabels(dias)
    ax.set_ylim(0, max(max(serie_est), max(serie_real)) * 1.15)
    ax.set_title("Pregunta 5 — Precipitación diaria en Talca (22 al 25 de junio de 2023)")
    ax.set_ylabel("Lluvia diaria [mm]")
    ax.grid(True, axis="y", linestyle=":", alpha=0.6)
    ax.legend(fontsize=8.8)
    fig.tight_layout()
    fig.savefig(ruta_png)
    plt.close(fig)


def main():
    DIR_RESULTS.mkdir(parents=True, exist_ok=True)
    datos = cargar_lluvia(DIR_DATA / "lluvia_talca.csv")

    # P(48) estimado
    x_base = [39.0, 42.0, 45.0, 51.0, 54.0]
    y_base = [datos[x] for x in x_base]
    tabla_4 = tabla_diferencias_divididas(x_base, y_base)
    p48_est, _ = evaluar_newton_regresivo(x_base, tabla_4, 48.0)
    p48_real = 82.4

    # 5.1 Volumen total
    p0 = datos[0.0]
    p96 = datos[96.0]
    lluvia_total_mm = p96 - p0
    vol_m3 = lluvia_total_mm * M3_POR_MM_M2 * SUPERFICIE_TALCA_M2
    vol_mm3 = vol_m3 / 1e6
    piscinas = vol_m3 / VOL_PISCINA_OLIMPICA_M3

    # 5.2 Lluvia diaria (23 y 24 de junio)
    p24 = datos[24.0]
    p72 = datos[72.0]
    d22 = p24 - p0
    d23_est = p48_est - p24
    d24_est = p72 - p48_est
    d23_real = p48_real - p24
    d24_real = p72 - p48_real
    d25 = p96 - p72

    cambio_23 = d23_real - d23_est
    cambio_24 = d24_real - d24_est

    # 5.3 Teorema Fundamental del Cálculo
    nodos_3h = [float(t) for t in range(0, 97, 3)]
    serie_p = [p48_real if t == 48.0 else datos[t] for t in nodos_3h]
    tasas_medias = [(serie_p[k + 1] - serie_p[k]) / 3.0 for k in range(len(nodos_3h) - 1)]
    integral_tasas = sum(i_med * 3.0 for i_med in tasas_medias)

    res = {
        "p0": p0,
        "p24": p24,
        "p48_est": p48_est,
        "p48_real": p48_real,
        "p72": p72,
        "p96": p96,
        "vol_m3": vol_m3,
        "vol_mm3": vol_mm3,
        "piscinas": piscinas,
        "d22": d22,
        "d23_est": d23_est,
        "d24_est": d24_est,
        "d23_real": d23_real,
        "d24_real": d24_real,
        "d25": d25,
        "cambio_23": cambio_23,
        "cambio_24": cambio_24,
        "integral_tasas": integral_tasas,
    }

    guardar_resultados_md(res, DIR_RESULTS / "p5_balance_talca.md")
    generar_grafico(res, DIR_RESULTS / "p5_lluvia_diaria_talca.png")

    print("=" * 78)
    print("PREGUNTA 5 — VOLÚMENES LLOVIDOS SOBRE TALCA Y ANÁLISIS CRÍTICO")
    print("=" * 78)
    print("5.1 Volumen total precipitado en 4 días sobre Talca (232 km^2):")
    print(f"    P(96) - P(0)        : {lluvia_total_mm:.4f} mm")
    print(f"    Volumen en m^3      : {vol_m3:,.4f} m^3 ({vol_mm3:.4f} Mm^3)")
    print(f"    Piscinas olímpicas  : {piscinas:.4f} piscinas (de 2,500 m^3)")
    print("-" * 78)
    print("5.2 Lluvia diaria del 23 y 24 de junio (P(48) estimado vs real):")
    print(f"    Con P(48) estimado = {p48_est:.4f} mm -> 23 jun: {d23_est:.4f} mm | 24 jun: {d24_est:.4f} mm")
    print(f"    Con P(48) real     = {p48_real:.4f} mm -> 23 jun: {d23_real:.4f} mm | 24 jun: {d24_real:.4f} mm")
    print(f"    Cambio (Real - Est)                -> 23 jun: {cambio_23:+.4f} mm | 24 jun: {cambio_24:+.4f} mm")
    print(f"    Suma invariante (23 + 24 jun)      : {d23_real + d24_real:.4f} mm = P(72) - P(24)")
    print("-" * 78)
    print("5.3 Verificación del Teorema Fundamental del Cálculo:")
    print(f"    Integral de tasas medias en [0, 96] h = {integral_tasas:.4f} mm == P(96) - P(0) = {lluvia_total_mm:.4f} mm")
    print("=" * 78)
    print("Archivos generados: results/p5_balance_talca.md, results/p5_lluvia_diaria_talca.png")


if __name__ == "__main__":
    main()