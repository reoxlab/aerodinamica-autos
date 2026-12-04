"""Tests del lector de forces.dat y del cálculo del Cd.

Regresión de la revisión Hydrogen 2026-12-03: el lector sumaba
columnas equivocadas (px + vy en lugar de px + vx) porque
asumía vectores de 4 componentes; forces.dat lleva 3 por vector.
"""

import numpy as np

from aerodinamica.fuerzas import (coeficiente_arrastre, leer_forces_dat,
                                  leer_forces_promedio, leer_forces_serie)

# forces.dat sintético: t, presión (px py pz), viscosa (vx vy vz),
# momento de presión (3) y momento viscoso (3).
MUESTRA = """# Forces
# Time forces(pressure viscous) moments(pressure viscous)
0 ((0 0 0) (0 0 0)) ((0 0 0) (0 0 0))
100 ((10 20 30) (1 2 3)) ((0 0 0) (0 0 0))
200 ((12 22 32) (1.5 2.5 3.5)) ((0 0 0) (0 0 0))
300 ((14 24 34) (2 3 4)) ((0 0 0) (0 0 0))
"""


def test_serie_suma_componentes_correctas(tmp_path):
    """Fx = px + vx y Fy = py + vy, con vectores de 3 componentes.

    Parámetros: tmp_path (directorio temporal de pytest). Con la
    muestra, en t=100: Fx = 10 + 1 = 11 y Fy = 20 + 2 = 22. El
    bug anterior daba Fx = px + vy = 12 y Fy = py + vz = 23.
    """
    ruta = tmp_path / "forces.dat"
    ruta.write_text(MUESTRA)
    t, fx, fy = leer_forces_serie(ruta)
    assert list(t) == [0.0, 100.0, 200.0, 300.0]
    assert list(fx) == [0.0, 11.0, 13.5, 16.0]
    assert list(fy) == [0.0, 22.0, 24.5, 27.0]


def test_promedio_ultimas_tres(tmp_path):
    """El Cd usa el promedio de las 3 últimas escrituras.

    Parámetros: tmp_path (directorio temporal de pytest). La media
    de Fx en t=100, 200 y 300 es (11 + 13.5 + 16) / 3 = 13.5.
    """
    ruta = tmp_path / "forces.dat"
    ruta.write_text(MUESTRA)
    t, fx, fy = leer_forces_promedio(ruta, n_ultimas=3)
    assert t == 300.0
    assert fx == 13.5
    assert fy == 24.5


def test_cd_coherente():
    """Cd = (Fx/0.1) / (0.5·rho·U²·H) con los valores esperados.

    Sin parámetros. Con Fx = 13.5 N en la rebanada de 0.1 m,
    U = 22.352 m/s y H = 1.47 m, el Cd debe ser 13.5/0.1 /
    (0.5·1.225·22.352²·1.47) ≈ 0.30.
    """
    cd = coeficiente_arrastre(13.5, 22.352, 1.47)
    esperado = 135.0 / (0.5 * 1.225 * 22.352 ** 2 * 1.47)
    assert abs(cd - esperado) < 1e-12
    assert 0.29 < cd < 0.31
