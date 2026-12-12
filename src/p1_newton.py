import csv
import math
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
NODOS_P1 = [39, 42, 45, 51, 54]
HORA_FALTANTE_H = 48
LLUVIA_RESPALDO_MM = 82.4

def leer_lluvia():
    lluvia = {}
    with (RAIZ / "data/lluvia_talca.csv").open(encoding="utf-8", newline="") as archivo:
        for fila in csv.DictReader(archivo):
            valor = fila["precipitacion_acumulada_mm"]
            lluvia[int(fila["t_h"])] = float(valor) if valor else None
    return lluvia

def diferencias_divididas(nodos, valores):
    cantidad = len(nodos)
    tabla = [[valor] for valor in valores]
    # cada orden usa las diferencias calculadas en el orden anterior
    for orden in range(1, cantidad):
        for fila in range(cantidad - orden):
            numerador = tabla[fila + 1][orden - 1] - tabla[fila][orden - 1]
            denominador = nodos[fila + orden] - nodos[fila]
            tabla[fila].append(numerador / denominador)
    return tabla

def evaluar_newton(t, nodos, tabla):
    resultado = tabla[0][0]
    producto = 1.0
    for orden in range(1, len(nodos)):
        producto *= t - nodos[orden - 1]
        resultado += tabla[0][orden] * producto
    return resultado

def estimar_lluvia_faltante(lluvia):
    nodos_regresivos = NODOS_P1[::-1]
    valores = [lluvia[nodo] for nodo in nodos_regresivos]
    tabla = diferencias_divididas(nodos_regresivos, valores)
    return evaluar_newton(HORA_FALTANTE_H, nodos_regresivos, tabla)

def imprimir_tabla(tabla, nodos):
    for nodo, fila in zip(nodos, tabla):
        celdas = [f"{fila[0]:.4f} mm"]
        for orden, valor in enumerate(fila[1:], start=1):
            celdas.append(f"{valor:.4e} mm/h^{orden}")
        print(f"{nodo:.4f} h | " + " | ".join(celdas))

def main():
    lluvia = leer_lluvia()
    nodos = NODOS_P1
    tabla = diferencias_divididas(nodos, [lluvia[nodo] for nodo in nodos])
    estimado = estimar_lluvia_faltante(lluvia)
    progresivo = evaluar_newton(HORA_FALTANTE_H, nodos, tabla)
    nodos_ampliados = nodos + [57]
    ampliada = diferencias_divididas(
        nodos_ampliados, [lluvia[nodo] for nodo in nodos_ampliados]
    )
    producto = math.prod(HORA_FALTANTE_H - nodo for nodo in nodos)
    error_estimado = ampliada[0][5] * producto
    error_real = LLUVIA_RESPALDO_MM - estimado
    error_relativo = 100 * abs(error_real) / LLUVIA_RESPALDO_MM

    print("P1.1 — Diferencias divididas hasta orden 4")
    imprimir_tabla(tabla, nodos)
    print("\nP1.2 — Evaluación de las dos formas")
    print(f"Newton regresivo en 48 h: {estimado:.4f} mm")
    print(f"Newton progresivo en 48 h: {progresivo:.4f} mm")
    print("\nP1.3 — Diferencias divididas con el nodo adicional")
    imprimir_tabla(ampliada, nodos_ampliados)
    print(f"Producto de los cinco factores: {producto:.4f} h^5")
    print(f"Error estimado (corrección): {error_estimado:+.4f} mm")
    print("\nP1.4 — Comparación con el respaldo")
    print(f"Error real (respaldo - cálculo): {error_real:+.4f} mm")
    print(f"Error absoluto: {abs(error_real):.4f} mm")
    print(f"Error relativo: {error_relativo:.4f} %")

    resultados = RAIZ / "results"
    resultados.mkdir(exist_ok=True)
    with (resultados / "p1_diferencias.csv").open("w", encoding="utf-8", newline="") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(["t_h", "P_mm"] + [f"orden_{k}_mm_h{k}" for k in range(1, 6)])
        for nodo, fila in zip(nodos_ampliados, ampliada):
            escritor.writerow([nodo] + [f"{valor:.4e}" for valor in fila])

if __name__ == "__main__":
    main()