"""Exporta los campos U resueltos a rejillas regulares (.npz).

Lee cada caso resuelto (centros + U del último tiempo) y lo
muestrea en la rejilla común x en [-3.5, 9.5] m cada 0.05 m,
y en [0, 3] m cada 0.05 m, que es la que usan las líneas de
corriente y el render del vídeo. Escribe un .npz por caso en
resultados/campos/<caso>.npz con xs, ys, U, N y u_inf.

Uso:  python3 scripts/exportar_campo.py [caso]
Sin argumento exporta todos los casos con tiempo escrito.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from aerodinamica.campo import cargar_caso
from aerodinamica.geometria import COCHES, construir_aleron, construir_poligono
from scripts.generar_casos import VELOCIDADES

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados" / "campos"

# Rejilla común de muestreo en metros (paso 0.05 m: 341 x 121 nodos).
XS = np.round(np.arange(-4.5, 12.51, 0.05), 2)
YS = np.round(np.arange(0.0, 6.01, 0.05), 2)

# Velocidad de corriente libre por caso (m/s), por la etiqueta km/h.
U_INF = {kmh: u for kmh, u in VELOCIDADES}


def mascara_solido(clave, xs, ys):
    """Devuelve la máscara (ny, nx) de nodos dentro del auto.

    Parámetros: clave (clave de COCHES), xs e ys (nodos de la
    rejilla en metros). Devuelve un array booleano True dentro de
    la carrocería (y del alerón si lo hay). Se usa para que el
    relleno de la rejilla no meta fluido dentro del sólido.
    """
    from matplotlib.path import Path
    xx, yy = np.meshgrid(xs, ys)
    puntos = np.column_stack([xx.ravel(), yy.ravel()])
    dentro = Path(construir_poligono(COCHES[clave])).contains_points(puntos)
    aleron = construir_aleron(COCHES[clave])
    if aleron is not None:
        dentro |= Path(aleron).contains_points(puntos)
    return dentro.reshape(len(ys), len(xs))


def exportar_caso(nombre):
    """Exporta un caso a resultados/campos/<nombre>.npz.

    Parámetros: nombre (tipo malibu_80). Devuelve la ruta del .npz
    escrito. Lanza ValueError si el caso no tiene tiempos con U.
    """
    kmh = int(nombre.rsplit("_", 1)[1])
    clave = nombre.rsplit("_", 1)[0]
    solido = mascara_solido(clave, XS, YS)
    U, N, tiempo = cargar_caso(REPO / "openfoam" / nombre, XS, YS, solido=solido)
    RES.mkdir(parents=True, exist_ok=True)
    ruta = RES / f"{nombre}.npz"
    np.savez_compressed(ruta, xs=XS, ys=YS, U=U, N=N,
                        u_inf=np.array([U_INF[kmh]]), tiempo=np.array([tiempo]))
    rap = np.hypot(U[:, :, 0], U[:, :, 1])
    print(f"{nombre}: t={tiempo} |U| media={rap.mean():.2f} m/s "
          f"max={rap.max():.2f} nodos sin celdas={int((N == 0).sum())}")
    return ruta


def main():
    """Exporta todos los casos (o solo el indicado en argv[1]).

    Sin parámetros: recorre los 12 casos esperados y exporta los
    que tengan tiempo escrito. Devuelve None.
    """
    solo = sys.argv[1] if len(sys.argv) > 1 else None
    for clave in COCHES:
        for kmh, _ in VELOCIDADES:
            nombre = f"{clave}_{kmh}"
            if solo and solo != nombre:
                continue
            caso = REPO / "openfoam" / nombre
            if not caso.exists():
                print(f"{nombre}: sin caso, se salta")
                continue
            exportar_caso(nombre)


if __name__ == "__main__":
    main()
