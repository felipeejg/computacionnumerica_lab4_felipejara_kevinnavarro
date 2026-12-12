import csv
import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]

def leer_caudal():
    caudal = {}
    with (RAIZ / "data/caudal_maule.csv").open(encoding="utf-8", newline="") as archivo:
        for fila in csv.DictReader(archivo):
            caudal[int(fila["t_dias"])] = float(fila["caudal_m3_s"])
    return caudal

def vandermonde(nodos):
    grado = len(nodos) - 1
    return [[float(t ** potencia) for potencia in range(grado, -1, -1)] for t in nodos]

def resolver_sistema(matriz, valores):
    """Eliminación gaussiana con pivoteo parcial y sustitución hacia atrás."""
    cantidad = len(valores)
    aumentada = [fila[:] + [valor] for fila, valor in zip(matriz, valores)]

    for columna in range(cantidad):
        fila_pivote = columna
        for fila in range(columna + 1, cantidad):
            if abs(aumentada[fila][columna]) > abs(aumentada[fila_pivote][columna]):
                fila_pivote = fila
        aumentada[columna], aumentada[fila_pivote] = aumentada[fila_pivote], aumentada[columna]
        pivote = aumentada[columna][columna]
        if pivote == 0:
            raise ValueError("El sistema no tiene un pivote distinto de cero.")

        for fila in range(columna + 1, cantidad):
            factor = aumentada[fila][columna] / pivote
            for j in range(columna, cantidad + 1):
                aumentada[fila][j] -= factor * aumentada[columna][j]

    coeficientes = [0.0] * cantidad
    for fila in range(cantidad - 1, -1, -1):
        resto = aumentada[fila][-1]
        for columna in range(fila + 1, cantidad):
            resto -= aumentada[fila][columna] * coeficientes[columna]
        coeficientes[fila] = resto / aumentada[fila][fila]

    return coeficientes

def evaluar_polinomio(t, coeficientes):
    valor = 0.0
    for coeficiente in coeficientes:
        valor = valor * t + coeficiente
    return valor

def lagrange(t, nodos, valores):
    resultado = 0.0
    for i, nodo in enumerate(nodos):
        base = 1.0
        #cada base excluye el nodo al que le corresponde el peso
        for j, otro in enumerate(nodos):
            if i != j:
                base *= (t - otro) / (nodo - otro)
        resultado += valores[i] * base
    return resultado

def derivar(coeficientes):
    grado = len(coeficientes) - 1
    return [coeficientes[i] * (grado - i) for i in range(grado)]

def raices_cuadraticas(a, b, c):
    discriminante = b**2 - 4 * a * c
    raiz = math.sqrt(discriminante)
    return [(-b + raiz) / (2 * a), (-b - raiz) / (2 * a)]

def fecha_peak(t):
    inicio = datetime(2023, 6, 22, tzinfo=timezone.utc)
    minutos = round(t * 24 * 60)
    return (inicio + timedelta(minutes=minutos)).strftime("%Y-%m-%d %H:%M GMT")

def imprimir_coeficientes(coeficientes, nombre, unidad_base):
    grado = len(coeficientes) - 1
    for i, coeficiente in enumerate(coeficientes):
        potencia = grado - i
        unidad = unidad_base if potencia == 0 else f"({unidad_base})/día^{potencia}"
        print(f"{nombre}{potencia} = {coeficiente:+.4f} {unidad}")

def graficar(caudal, cubico, cuadratico, peak_cubico, peak_cuadratico):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tiempos_3 = [i / 100 for i in range(301)]
    tiempos_2 = tiempos_3[100:]
    figura, ejes = plt.subplots(figsize=(8, 4.6), layout="constrained")
    ejes.plot(tiempos_3, [evaluar_polinomio(t, cubico) for t in tiempos_3], label="Grado 3")
    ejes.plot(tiempos_2, [evaluar_polinomio(t, cuadratico) for t in tiempos_2],
              "--", color="#b45309", label="Grado 2")
    ejes.scatter(range(4), [caudal[t] for t in range(4)], color="#222222",
                 label="Medias diarias GloFAS", zorder=3)
    for t, coeficientes, color in [(peak_cubico, cubico, "#1f77b4"),
                                    (peak_cuadratico, cuadratico, "#b45309")]:
        ejes.scatter(t, evaluar_polinomio(t, coeficientes), marker="x", color=color, zorder=4)
    ejes.set(xlabel="Días desde el 22 de junio de 2023 (GMT)", ylabel="Caudal (m³/s)")
    ejes.grid(alpha=0.25)
    ejes.legend(loc="lower right")
    resultados = RAIZ / "results"
    resultados.mkdir(exist_ok=True)
    figura.savefig(resultados / "p2_peak_caudal.png", dpi=155)
    plt.close(figura)

def main():
    caudal = leer_caudal()
    nodos_3 = [0, 1, 2, 3]
    valores_3 = [caudal[t] for t in nodos_3]
    matriz = vandermonde(nodos_3)
    cubico = resolver_sistema(matriz, valores_3)
    print("P2.1 — Sistema de Vandermonde")
    for fila, valor in zip(matriz, valores_3):
        print(f"{fila} | {valor:.4f} m³/s")
    imprimir_coeficientes(cubico, "a", "m³/s")

    print("\nP2.2 — Evaluación en 2.5000 días")
    print(f"Vandermonde: {evaluar_polinomio(2.5, cubico):.4f} m³/s")
    print(f"Lagrange:    {lagrange(2.5, nodos_3, valores_3):.4f} m³/s")

    primera = derivar(cubico)
    segunda = derivar(primera)
    raices = raices_cuadraticas(*primera)
    print("\nP2.3 — Derivada del cúbico y raíces")
    imprimir_coeficientes(primera, "d", "(m³/s)/día")
    for t in raices:
        curvatura = evaluar_polinomio(t, segunda)
        print(f"Raíz: {t:.4f} días, segunda derivada: {curvatura:+.4f} (m³/s)/día²")
    peak_cubico = next(t for t in raices if 0 <= t <= 3 and evaluar_polinomio(t, segunda) < 0)
    maximo_cubico = evaluar_polinomio(peak_cubico, cubico)
    print(f"Peak cúbico: {peak_cubico:.4f} días, {maximo_cubico:.4f} m³/s")
    print(fecha_peak(peak_cubico))

    nodos_2 = [1, 2, 3]
    cuadratico = resolver_sistema(vandermonde(nodos_2), [caudal[t] for t in nodos_2])
    a, b = derivar(cuadratico)
    peak_cuadratico = -b / a
    maximo_cuadratico = evaluar_polinomio(peak_cuadratico, cuadratico)
    print("\nP2.4 — Comparación con el polinomio cuadrático")
    imprimir_coeficientes(cuadratico, "b", "m³/s")
    print(f"Peak cuadrático: {peak_cuadratico:.4f} días, {maximo_cuadratico:.4f} m³/s")
    print(fecha_peak(peak_cuadratico))
    diferencia_horas = (peak_cuadratico - peak_cubico) * 24
    print(f"Diferencia cuadrático - cúbico: {diferencia_horas:+.4f} h, "
          f"{maximo_cuadratico - maximo_cubico:+.4f} m³/s")
    graficar(caudal, cubico, cuadratico, peak_cubico, peak_cuadratico)

if __name__ == "__main__":
    main()