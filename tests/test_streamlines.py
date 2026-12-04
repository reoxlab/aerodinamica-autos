"""Tests de las líneas de corriente y de los campos exportados.

Comprueban que cada auto tiene su .npz de líneas con 9 pasos, que
cada paso tiene al menos 10 líneas, que todas las líneas están
dentro del dominio de la rejilla y que los campos exportados
tienen velocidades finitas y nodos vacíos solo dentro del sólido.
"""

import numpy as np
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados"

PASOS = [80, 90, 100, 110, 121, 131, 141, 151, 161]


def test_streamlines_presentes():
    """Cada auto tiene 9 pasos y cada paso al menos 10 líneas.

    Sin parámetros. Una ausencia indicaría que el trazador no
    encontró flujo (campo vacío o semillas mal situadas).
    """
    for coche in ("malibu", "corolla", "altima", "gt3"):
        d = np.load(RES / "streamlines" / f"{coche}.npz", allow_pickle=True)
        assert list(d["kmh"]) == PASOS
        for kmh in PASOS:
            lineas = d[f"lineas_{kmh}"]
            assert len(lineas) >= 10, f"{coche} {kmh}: solo {len(lineas)} líneas"
            total_puntos = sum(len(l) for l in lineas)
            assert total_puntos > 1000, f"{coche} {kmh}: líneas demasiado cortas"


def test_streamlines_dentro_del_dominio():
    """Todas las líneas están dentro de la rejilla de muestreo.

    Sin parámetros. Comprueba x en [-4.5, 12.5] e y en [0, 6] para
    las líneas del paso de 161 km/h de cada auto.
    """
    for coche in ("malibu", "corolla", "altima", "gt3"):
        d = np.load(RES / "streamlines" / f"{coche}.npz", allow_pickle=True)
        for linea in d["lineas_161"]:
            assert linea[:, 0].min() >= -4.5 and linea[:, 0].max() <= 12.5
            assert linea[:, 1].min() >= 0.0 and linea[:, 1].max() <= 6.0


def test_campos_finitos():
    """Los 12 campos exportados tienen velocidades finitas.

    Sin parámetros. Comprueba que no hay NaN ni inf en U y que la
    velocidad máxima no supera 2.5 veces la de corriente libre
    (un valor mayor indicaría divergencia del solver).
    """
    for coche in ("malibu", "corolla", "altima", "gt3"):
        for kmh in (80, 121, 161):
            d = np.load(RES / "campos" / f"{coche}_{kmh}.npz")
            U = d["U"]
            assert np.isfinite(U).all(), f"{coche}_{kmh}: U con NaN/inf"
            u_inf = float(d["u_inf"][0])
            rap = np.hypot(U[:, :, 0], U[:, :, 1])
            assert rap.max() < 2.5 * u_inf, \
                f"{coche}_{kmh}: |U| max={rap.max():.1f} >> U_inf={u_inf}"

def test_sin_rayas_de_cero():
    """El campo no tiene nodos a cero en el fluido lejos del auto.

    Sin parámetros. En la zona de corriente libre (x < -2 m,
    y > 2 m) todos los nodos deben tener velocidad: un nodo a
    cero ahí sería un hueco del muestreo (la rejilla más fina
    que la malla) y mataría las líneas de corriente. Dentro del
    sólido sí hay ceros, pero esa zona no se comprueba aquí.
    """
    for coche in ("malibu", "corolla", "altima", "gt3"):
        d = np.load(RES / "campos" / f"{coche}_80.npz")
        xs, ys, U = d["xs"], d["ys"], d["U"]
        sel_x = xs < -2.0
        sel_y = ys > 2.0
        zona = U[np.ix_(sel_y, sel_x)]
        rap = np.hypot(zona[:, :, 0], zona[:, :, 1])
        assert (rap > 0).all(), f"{coche}: {(rap == 0).sum()} nodos a cero en corriente libre"
