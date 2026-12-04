"""Tests de los resultados de arrastre (Cd y escalado ~v²).

Leen resultados/cd.csv (producido por scripts/calcular_cd.py a
partir de los forces.dat reales) y comprueban: 12 filas, Cd en
rango físico plausible, Cd casi constante con la velocidad en
cada auto (lo que equivale a Fx ∝ v²) y reflujo medido en [0, 1].
"""

import csv
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
CSV = REPO / "resultados" / "cd.csv"


def _leer_csv():
    """Lee resultados/cd.csv y devuelve la lista de filas (dicts).

    Sin parámetros. Lanza FileNotFoundError si falta el CSV (hay
    que correr calcular_cd.py antes que los tests).
    """
    with open(CSV, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def test_cd_csv_completo():
    """El CSV tiene 12 filas (4 autos x 3 velocidades).

    Sin parámetros. Comprueba el conteo y que cada auto tiene sus
    3 velocidades (80, 121 y 161 km/h).
    """
    filas = _leer_csv()
    assert len(filas) == 12
    for coche in ("malibu", "corolla", "altima", "gt3"):
        sub = [f for f in filas if f["coche"] == coche]
        assert sorted(float(f["kmh"]) for f in sub) == [80.0, 121.0, 161.0]


def test_cd_en_rango_fisico():
    """Todos los Cd están entre 0.05 y 1.5.

    Sin parámetros. Un Cd fuera de ese rango indicaría un error
    de unidades, de área de referencia o de convergencia.
    """
    for fila in _leer_csv():
        cd = float(fila["cd"])
        assert 0.05 < cd < 1.5, f"{fila['coche']} {fila['kmh']}: Cd={cd}"


def test_escalado_v_cuadrado():
    """El Cd varía menos del 25 % con la velocidad en cada auto.

    Sin parámetros. Cd constante equivale a Fx ∝ v²: la fuerza a
    161 km/h debe ser ~4 veces la de 80 km/h (ratio de
    velocidades al cuadrado = 4.0). Se exige que el Cd máximo y
    el mínimo de cada auto difieran menos del 25 % del Cd medio.
    """
    filas = _leer_csv()
    for coche in ("malibu", "corolla", "altima", "gt3"):
        cds = np.array([float(f["cd"]) for f in filas if f["coche"] == coche])
        assert (cds.max() - cds.min()) / cds.mean() < 0.25, \
            f"{coche}: Cd varía {(cds.max() - cds.min()) / cds.mean():.2%}"
        fxs = {float(f["kmh"]): float(f["fx_N"]) for f in filas if f["coche"] == coche}
        ratio = fxs[161.0] / fxs[80.0]
        assert 3.0 < ratio < 5.0, f"{coche}: Fx(161)/Fx(80)={ratio:.2f}, esperado ~4"


def test_reflujo_en_rango():
    """La fracción de reflujo medida está en [0, 1] y no es NaN.

    Sin parámetros. Comprueba que el indicador de la burbuja de
    recirculación se calculó para los 12 casos.
    """
    for fila in _leer_csv():
        r = float(fila["reflujo"])
        assert 0.0 <= r <= 1.0, f"{fila['coche']} {fila['kmh']}: reflujo={r}"
