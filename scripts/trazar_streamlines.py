"""Traza las líneas de corriente de cada campo exportado.

Para cada auto se trazan líneas sobre los 3 campos resueltos
(80, 121 y 161 km/h) y sobre 6 campos interpolados entre ellos
(mezcla lineal de los U muestreados, que es una interpolación
entre estados estacionarios, no un transitorio: véase
docs/modelo.md). En total 9 pasos de velocidad por auto, que es
lo que anima el vídeo sin saltos. Escribe un .npz por auto en
resultados/streamlines/<coche>.npz con las líneas de cada paso
(como arrays de longitud variable guardados en listas de objetos)
y la fracción de reflujo de cada paso.

Uso:  python3 scripts/trazar_streamlines.py [coche]
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from aerodinamica.geometria import COCHES, construir_aleron, construir_poligono
from aerodinamica.streamlines import fraccion_reflujo, quitar_solido, trazar_campo
from scripts.generar_casos import VELOCIDADES

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados"

# Velocidades del vídeo en km/h (9 pasos entre 80 y 161 km/h).
PASOS_KMH = [80, 90, 100, 110, 121, 131, 141, 151, 161]


def _campo_interpolado(clave, kmh_objetivo):
    """Devuelve (xs, ys, U, u_inf) del campo a una velocidad dada.

    Parámetros: clave (clave de COCHES) y kmh_objetivo (km/h).
    Si coincide con una velocidad resuelta, devuelve ese campo;
    si no, mezcla linealmente los dos campos resueltos vecinos
    (ponderada por la velocidad). La mezcla es entre estados
    estacionarios y se documenta como tal. Devuelve también
    u_inf en m/s (interpolada igual).
    """
    puntos = [(kmh, u) for kmh, u in VELOCIDADES]
    campos = {}
    for kmh, u in puntos:
        d = np.load(RES / "campos" / f"{clave}_{kmh}.npz")
        campos[kmh] = (d["xs"], d["ys"], d["U"], float(d["u_inf"][0]))
    if kmh_objetivo in campos:
        xs, ys, U, u_inf = campos[kmh_objetivo]
        return xs, ys, U.copy(), u_inf
    vecinos = sorted(puntos)
    for (k0, u0), (k1, u1) in zip(vecinos, vecinos[1:]):
        if k0 <= kmh_objetivo <= k1:
            a = (kmh_objetivo - k0) / (k1 - k0)
            xs, ys, U0, _ = campos[k0]
            _, _, U1, _ = campos[k1]
            U = (1 - a) * U0 + a * U1
            return xs, ys, U, (1 - a) * u0 + a * u1
    raise ValueError(f"{kmh_objetivo} km/h fuera del barrido")


def _solidos_de(clave):
    """Polígonos del sólido de un auto (carrocería y alerón), en metros.

    Parámetros: clave (clave de COCHES). Devuelve la lista de
    polígonos (n, 2) que forman el sólido: la carrocería siempre
    y el alerón solo en el GT3.
    """
    poligonos = [construir_poligono(COCHES[clave])]
    aleron = construir_aleron(COCHES[clave])
    if aleron is not None:
        poligonos.append(aleron)
    return poligonos


def trazar_coche(clave):
    """Traza las líneas de los 9 pasos de un auto y escribe su .npz.

    Parámetros: clave (clave de COCHES). Devuelve la ruta del .npz
    escrito. Cada paso guarda sus líneas como un array de objetos
    (cada línea un array (m, 2) en metros) y su reflujo. Antes de
    guardar, las líneas se parten en el sólido (quitar_solido):
    ninguna línea guardada entra en la carrocería ni en el alerón.
    """
    L = COCHES[clave]["longitud"]
    salida = RES / "streamlines"
    salida.mkdir(parents=True, exist_ok=True)
    datos = {"kmh": np.array(PASOS_KMH, dtype=float)}
    for kmh in PASOS_KMH:
        xs, ys, U, u_inf = _campo_interpolado(clave, kmh)
        lineas, n_semillas = trazar_campo(xs, ys, U, u_inf, L)
        lineas = quitar_solido(lineas, _solidos_de(clave))
        datos[f"lineas_{kmh}"] = np.array(lineas, dtype=object)
        datos[f"reflujo_{kmh}"] = np.array([fraccion_reflujo(xs, ys, U, L, L + 2.0)])
        print(f"{clave} {kmh} km/h: {len(lineas)} líneas de {n_semillas} "
              f"semillas, reflujo={datos[f'reflujo_{kmh}'][0]:.3f}")
    ruta = salida / f"{clave}.npz"
    np.savez_compressed(ruta, **datos)
    return ruta


def main():
    """Traza todos los autos (o solo el indicado en argv[1]).

    Sin parámetros. Devuelve None.
    """
    solo = sys.argv[1] if len(sys.argv) > 1 else None
    for clave in COCHES:
        if solo and solo != clave:
            continue
        trazar_coche(clave)


if __name__ == "__main__":
    main()
