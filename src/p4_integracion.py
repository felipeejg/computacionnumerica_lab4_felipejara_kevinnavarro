import csv
from p2_vandermonde_lagrange import RAIZ, leer_caudal

SEGUNDOS_POR_DIA = 86_400
M3_POR_MM3 = 1_000_000
DIA_INICIAL = 0
DIA_FINAL = 12
CAUDAL_BASE_M3_S = 268.15
CAPACIDAD_COLBUN_MM3 = 1544

def integrar_por_bloques(caudal, inicio, fin, h_segundos, pesos, factor):
    cantidad_tramos = len(pesos) - 1
    if (fin - inicio) % cantidad_tramos != 0:
        raise ValueError("El intervalo debe contener un número entero de bloques.")

    bloques = []
    total_m3 = 0.0
    for izquierda in range(inicio, fin, cantidad_tramos):
        suma_ponderada = 0.0
        for i, peso in enumerate(pesos):
            suma_ponderada += peso * caudal[izquierda + i]
        volumen_m3 = h_segundos * factor * suma_ponderada
        derecha = izquierda + cantidad_tramos
        bloques.append((izquierda, derecha, suma_ponderada, volumen_m3 / M3_POR_MM3))
        total_m3 += volumen_m3
    return bloques, total_m3 / M3_POR_MM3

def main():
    caudal = leer_caudal()
    reglas = [
        ("Trapecio", [1, 1], 1 / 2),
        ("Simpson 1/3", [1, 4, 1], 1 / 3),
        ("Simpson 3/8", [1, 3, 3, 1], 3 / 8),
        ("Newton-Cotes n=4", [7, 32, 12, 32, 7], 2 / 45),
    ]
    totales = {}
    resultados = RAIZ / "results"
    resultados.mkdir(exist_ok=True)
    with (resultados / "p4_volumenes.csv").open("w", encoding="utf-8", newline="") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(["regla", "inicio_dias", "fin_dias",
                           "suma_ponderada_m3_s", "volumen_Mm3"])
        for inciso, (nombre, pesos, factor) in enumerate(reglas, start=1):
            bloques, total = integrar_por_bloques(
                caudal, DIA_INICIAL, DIA_FINAL, SEGUNDOS_POR_DIA, pesos, factor
            )
            print(f"P4.{inciso} — {nombre}")
            for izquierda, derecha, suma, volumen in bloques:
                print(f"[{izquierda}, {derecha}] días: {suma:.4f} m³/s, {volumen:.4f} Mm³")
                escritor.writerow([nombre, izquierda, derecha, f"{suma:.4f}", f"{volumen:.4f}"])
            totales[nombre] = total
            print(f"Total: {total:.4f} Mm³\n")
            escritor.writerow([f"{nombre} — total", DIA_INICIAL, DIA_FINAL, "", f"{total:.4f}"])

        duracion_segundos = (DIA_FINAL - DIA_INICIAL) * SEGUNDOS_POR_DIA
        caudal_base = CAUDAL_BASE_M3_S * duracion_segundos / M3_POR_MM3
        exceso = totales["Simpson 1/3"] - caudal_base
        proporcion = 100 * exceso / CAPACIDAD_COLBUN_MM3
        print("P4.5 — Exceso sobre el caudal base")
        print(f"Volumen base: {caudal_base:.4f} Mm³")
        print(f"Exceso: {exceso:.4f} Mm³")
        print(f"Fracción de una capacidad de Colbún: {proporcion:.4f} %")
        escritor.writerow(["Volumen base", DIA_INICIAL, DIA_FINAL, "", f"{caudal_base:.4f}"])
        escritor.writerow(["Exceso según Simpson 1/3", DIA_INICIAL, DIA_FINAL, "", f"{exceso:.4f}"])

if __name__ == "__main__":
    main()