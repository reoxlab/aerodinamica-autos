"""Cálculo del coeficiente de arrastre Cd a partir de forces.dat.

Lee el fichero forces.dat que escribe el functionObject `forces` de
OpenFOAM (fuerza de presión + viscosa sobre la carrocería y el
alerón) y calcula el Cd por unidad de profundidad: la rebanada 2D
tiene ESPESOR_M de espesor, así que la fuerza por metro de profundidad
es Fx / 0.2 y el área frontal de referencia es la altura frontal
por 1 m de ancho. Fórmulas en docs/modelo.md.
"""

import re
from pathlib import Path

import numpy as np

from aerodinamica.geometria import ESPESOR_M

# Densidad del aire en kg/m³ (estándar, 15 °C, 1 atm).
RHO = 1.225


def leer_forces_serie(ruta):
    """Lee un forces.dat y devuelve las series de fuerzas.

    Parámetros: ruta (fichero forces.dat). Devuelve (t, fx, fy):
    arrays con el tiempo (iteraciones) y las fuerzas totales
    (presión + viscosa) en N de cada escritura. El formato es:
    tiempo, fuerza de presión (3 componentes), fuerza viscosa
    (3 componentes), momento de presión (3) y momento viscoso
    (3). Lanza ValueError si no hay líneas de datos.
    """
    filas = []
    for linea in Path(ruta).read_text().splitlines():
        linea = linea.strip()
        if not linea or linea.startswith("#"):
            continue
        # Los vectores vienen entre paréntesis: ((px py pz) (vx vy vz)).
        partes = linea.replace("(", " ").replace(")", " ").split()
        if len(partes) < 7:
            continue
        filas.append([float(v) for v in partes[:7]])
    if not filas:
        raise ValueError(f"{ruta}: sin líneas de datos")
    arr = np.array(filas)
    t = arr[:, 0]
    # Columnas tras quitar los paréntesis: t, px, py, pz, vx, vy,
    # vz, mpx, mpy, mpz, mvx, mvy, mvz. Fx = px + vx (1 y 4),
    # Fy = py + vy (2 y 5): los vectores tienen 3 componentes.
    fx = arr[:, 1] + arr[:, 4]
    fy = arr[:, 2] + arr[:, 5]
    return t, fx, fy


def leer_forces_dat(ruta):
    """Lee un forces.dat y devuelve (tiempo, Fx, Fy) del último paso.

    Parámetros: ruta (fichero forces.dat). Devuelve (t, fx, fy):
    tiempo en iteraciones y fuerzas totales (presión + viscosa) en
    N sobre los parches indicados. Es la última fila de
    leer_forces_serie; el Cd del proyecto promedia las 3 últimas
    filas (véase leer_forces_promedio), más estable que un solo
    paso. Lanza ValueError si no hay líneas de datos.
    """
    t, fx, fy = leer_forces_serie(ruta)
    return float(t[-1]), float(fx[-1]), float(fy[-1])


def leer_forces_promedio(ruta, n_ultimas=3):
    """Fuerzas medias de las n últimas escrituras de forces.dat.

    Parámetros: ruta (fichero forces.dat) y n_ultimas (número de
    escrituras finales a promediar, 3 por defecto). Devuelve
    (t, fx, fy): tiempo de la última escritura y fuerzas medias
    en N. Promediar la cola estabiliza el Cd frente a la
    oscilación residual de SIMPLE entre iteraciones.
    """
    t, fx, fy = leer_forces_serie(ruta)
    n = min(n_ultimas, len(fx))
    return float(t[-1]), float(fx[-n:].mean()), float(fy[-n:].mean())


def buscar_forces_dat(caso):
    """Localiza el forces.dat más reciente de un caso resuelto.

    Parámetros: caso (directorio del caso). Devuelve la ruta al
    forces.dat del mayor tiempo de postProcessing/forces. Lanza
    FileNotFoundError si no hay ninguno.
    """
    base = Path(caso) / "postProcessing" / "forces"
    candidatos = sorted(base.glob("*/forces.dat")) if base.exists() else []
    if not candidatos:
        raise FileNotFoundError(f"{caso}: sin postProcessing/forces/*/forces.dat")
    return candidatos[-1]


def coeficiente_arrastre(fx_rebanada, u_inf, altura_frontal):
    """Calcula el Cd por unidad de profundidad, adimensional.

    Parámetros: fx_rebanada (fuerza de arrastre en x sobre la
    rebanada de ESPESOR_M, en N), u_inf (velocidad de corriente
    libre en m/s) y altura_frontal (m). Devuelve
    Cd = 2 * (Fx / ESPESOR_M) / (RHO * u_inf² * altura_frontal).
    """
    fx_por_metro = fx_rebanada / ESPESOR_M
    q = 0.5 * RHO * u_inf ** 2
    return float(fx_por_metro / (q * altura_frontal))


def fuerza_arrastre_por_metro(cd, u_inf, altura_frontal):
    """Fuerza de arrastre por metro de profundidad, en N/m.

    Parámetros: cd (adimensional), u_inf (m/s) y altura_frontal
    (m). Devuelve 0.5 * RHO * u_inf² * altura_frontal * cd. Es la
    inversa de coeficiente_arrastre; sirve para comprobar el
    escalado ~v² en los tests.
    """
    return 0.5 * RHO * u_inf ** 2 * altura_frontal * cd
