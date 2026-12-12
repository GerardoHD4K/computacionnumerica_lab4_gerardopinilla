# Laboratorio 4 — Sistema frontal de junio 2023 en el Maule

Aplicación de interpolación polinomial (Newton, Vandermonde y Lagrange), diferenciación numérica de 3 puntos e integración numérica de Newton-Cotes usando datos reales del temporal de junio de 2023 en la Región del Maule.

## Autoría y asignatura

- **Estudiantes:** Matías Araya · Gerardo Pinilla
- **Sección:** Sección 2
- **Asignatura:** Computación Numérica (INF-321) — Universidad Católica del Maule

## Descripción del problema y de los datos

Entre el 22 y el 26 de junio de 2023 un sistema frontal dejó lluvias intensas en el Maule y provocó una crecida fuerte del río Maule cerca de Constitución. En este laboratorio trabajamos con dos tablas reales guardadas en `data/`:

- `data/lluvia_talca.csv`: lluvia acumulada $P(t)$ en **mm** en Talca cada $3\text{ h}$ entre el 22 y el 25 de junio ($t = 0\text{ h}$ a $t = 96\text{ h}$). Falta el dato de $t = 48\text{ h}$ por falla del sensor (respaldo real: $82,4\text{ mm}$) y trae los dos datos horarios extra $P(77) = 141,5\text{ mm}$ y $P(79) = 148,7\text{ mm}$.
- `data/caudal_maule.csv`: caudal medio diario $Q(t)$ en **m³/s** del río Maule cerca de Constitución durante 31 días, desde el 15 de junio ($t = -7\text{ días}$) hasta el 15 de julio ($t = 23\text{ días}$), tomando $t = 0$ el 22 de junio.

## Estructura del repositorio

```text
computacionnumerica_lab4_gerardopinilla_matiasaraya/
├── README.md
├── informe.md
├── requirements.txt
├── .gitignore
├── data/
│   ├── lluvia_talca.csv
│   └── caudal_maule.csv
├── src/
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   └── p5_volumenes.py
└── results/
    └── (tablas Markdown y gráficos PNG generados por los scripts)
```

## Cómo ejecutar

- **Python:** versión `3.9` o superior.
- **Instalar dependencias** desde la raíz del repositorio:

```bash
pip install -r requirements.txt
```

- **Ejecutar cada script** desde la raíz del repositorio (cada uno imprime los resultados en consola y genera sus tablas y gráficos en `results/`):

```bash
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```

## Herramientas de IA utilizadas

- **Google Gemini:** apoyo para revisar la estructura de los scripts en Python y verificar fórmulas numéricas (el detalle de cada prompt está en [informe](informe.md)).
