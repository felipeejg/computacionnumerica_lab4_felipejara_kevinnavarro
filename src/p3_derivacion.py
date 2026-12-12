import csv
from p1_newton import RAIZ, leer_lluvia
from p2_vandermonde_lagrange import leer_caudal

AREA_TALCA_KM2 = 232
METROS_POR_MM = 0.001
M2_POR_KM2 = 1_000_000
LLUVIA_HORARIA_MM = {77: 141.5, 79: 148.7}

def tres_puntos_central(serie, t, h):
    #el punto central tiene peso cero
    return (serie[t + h] - serie[t - h]) / (2 * h)

def main():
    lluvia = leer_lluvia()
    caudal = leer_caudal()
    lluvia_h3 = {}
    for t in [6, 18, 30, 54, 78]:
        lluvia_h3[t] = tres_puntos_central(lluvia, t, 3)
    intensidad_h1 = tres_puntos_central(LLUVIA_HORARIA_MM, 78, 1)
    instante_maximo = max(lluvia_h3, key=lluvia_h3.get)
    tasa_volumen = lluvia_h3[instante_maximo] * METROS_POR_MM * AREA_TALCA_KM2 * M2_POR_KM2
    tasas_caudal = {}
    for t in range(1, 8):
        tasas_caudal[t] = tres_puntos_central(caudal, t, 1)

    print("P3.1 — Intensidad con h = 3 h")
    for t, tasa in lluvia_h3.items():
        print(f"t = {t:.4f} h: {tasa:.4f} mm/h")
    print(f"Mayor intensidad de la tabla a t = {instante_maximo:.4f} h.")
    print("\nP3.2 — Intensidad con h = 1 h")
    print(f"t = 78.0000 h: {intensidad_h1:.4f} mm/h")
    print(f"Cambio respecto a h = 3 h: {intensidad_h1 - lluvia_h3[78]:+.4f} mm/h")
    print("\nP3.3 — Tasa de volumen sobre Talca")
    print(f"Tasa volumétrica con h = 3 h: {tasa_volumen:.4f} m³/h")
    print("\nP3.4 — Variación del caudal")
    for t, tasa in tasas_caudal.items():
        print(f"t = {t:.4f} días: {tasa:+.4f} (m³/s)/día")
    print(f"Mayor subida: t = {max(tasas_caudal, key=tasas_caudal.get):.4f} días.")
    print(f"Mayor bajada: t = {min(tasas_caudal, key=tasas_caudal.get):.4f} días.")
    for t in range(1, 7):
        if tasas_caudal[t] * tasas_caudal[t + 1] < 0:
            print(f"Cambio de signo entre {t:.4f} y {t + 1:.4f} días.")

    resultados = RAIZ / "results"
    resultados.mkdir(exist_ok=True)
    with (resultados / "p3_intensidad.csv").open("w", encoding="utf-8", newline="") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(["t_h", "paso_h", "intensidad_mm_h"])
        for t, tasa in lluvia_h3.items():
            escritor.writerow([t, 3, f"{tasa:.4f}"])
        escritor.writerow([78, 1, f"{intensidad_h1:.4f}"])
    with (resultados / "p3_variacion_caudal.csv").open("w", encoding="utf-8", newline="") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(["t_dias", "paso_dias", "variacion_m3_s_por_dia"])
        for t, tasa in tasas_caudal.items():
            escritor.writerow([t, 1, f"{tasa:.4f}"])

if __name__ == "__main__":
    main()