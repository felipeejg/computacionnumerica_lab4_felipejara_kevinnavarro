# Laboratorio 4 de Cálculo Numérico — Sistema frontal de junio de 2023 en el Maule

**Kevin Navarro y Felipe Jara · Sección 2**

## Problema y datos

El laboratorio analiza la lluvia acumulada en Talca y el caudal medio diario del río Maule cerca de Constitución durante el sistema frontal de junio de 2023. El objetivo es estimar una lectura de lluvia faltante y el momento del peak del caudal, calcular tasas de variación y comparar diferentes estimaciones de volumen.

Los datos se transcribieron de la pauta. La lluvia proviene del reanálisis ERA5 y el caudal diario modelado, de GloFAS. La celda vacía de las 48 h conserva el dato faltante de la Tabla 1. El valor de respaldo se usa en P1 y P5 para comparar, y los dos valores horarios adicionales se registran en P3, donde se necesitan.

## Estructura

```text
computacionnumerica_lab4_kevinnavarro/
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
    ├── p1_diferencias.csv
    ├── p2_peak_caudal.png
    ├── p3_intensidad.csv
    ├── p3_variacion_caudal.csv
    └── p4_volumenes.csv
```

## Cómo ejecutar

Versión usada para verificar el laboratorio: **Python 3.12**. Desde la raíz del repositorio, instala la dependencia de gráficos y ejecuta los scripts:

```bash
python -m pip install -r requirements.txt

python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```

Cada comando se puede ejecutar por separado. Los scripts leen los CSV desde `data/`, muestran los cálculos en la terminal y generan las tablas y el gráfico indicados en `results/`. Matplotlib se usa para dibujar el gráfico de P2. Los métodos numéricos están implementados en Python. En los CSV y en la terminal se usa punto decimal. En el informe se usa coma decimal.

## Herramientas de IA

- ChatGPT en Codex (GPT-6) apoyó el borrador inicial de los scripts y del informe, y la revisión posterior de los cálculos y la redacción. El detalle está en [informe.md](informe.md).
