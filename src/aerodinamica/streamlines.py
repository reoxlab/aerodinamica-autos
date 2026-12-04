"""Líneas de corriente (streamlines) sobre el campo de velocidad real.

Integración RK4 clásica en longitud de arco sobre dx/ds = U/|U|,
con interpolación bilineal del campo muestreado en rejilla regular.
La integración es vectorizada sobre todas las semillas a la vez
(NumPy), así que trazar decenas de líneas cuesta milisegundos.

Semillas: una fila aguas arriba (delante del auto) más una fila en
la estela (detrás del auto), esta última integrada en ambos sentidos
para que las líneas entren en la burbuja de recirculación y muestren
los vórtices: una línea que solo viene de aguas arriba rodea la
burbuja sin entrar en ella.

Criterios de parada (documentados en docs/modelo.md): rapidez local
menor que UMBRAL_FRACCION * U_inf (aire parado o sólido), salida de
la rejilla, o MAX_PASOS pasos de DS metros.
"""

import numpy as np

# Paso de integración en longitud de arco, en metros (menor que el
# paso de la rejilla de muestreo, 0.05 m).
DS = 0.02
# Tope de pasos por línea (24 m de línea como máximo).
MAX_PASOS = 1200
# Fracción de la velocidad de corriente libre bajo la cual la línea
# se detiene (aire parado, estela profunda o sólido).
UMBRAL_FRACCION = 0.02
# Longitud mínima de línea para conservarla, en metros.
LONG_MIN_M = 0.5


def velocidad_bilineal_lote(xs, ys, U, x, y):
    """Interpola (Ux, Uy) en muchos puntos a la vez, en m/s.

    Parámetros: xs, ys (nodos de la rejilla en metros), U (ny, nx, 2)
    en m/s, x e y (arrays (n,) con los puntos en metros). Devuelve
    (ux, uy), dos arrays (n,) en m/s; fuera de la rejilla devuelve
    (0, 0). Los nodos del sólido valen cero, así que la interpolación
    frena la línea al acercarse al muro.
    """
    nx, ny = len(xs), len(ys)
    dx = xs[1] - xs[0]
    dy = ys[1] - ys[0]
    fx = (x - xs[0]) / dx
    fy = (y - ys[0]) / dy
    fuera = (fx < 0) | (fx > nx - 1) | (fy < 0) | (fy > ny - 1)
    fx = np.clip(fx, 0, nx - 1.001)
    fy = np.clip(fy, 0, ny - 1.001)
    i = fx.astype(int)
    j = fy.astype(int)
    ax = fx - i
    ay = fy - j
    u00 = U[j, i]
    u10 = U[j, i + 1]
    u01 = U[j + 1, i]
    u11 = U[j + 1, i + 1]
    w00 = (1 - ax) * (1 - ay)
    w10 = ax * (1 - ay)
    w01 = (1 - ax) * ay
    w11 = ax * ay
    ux = u00[:, 0] * w00 + u10[:, 0] * w10 + u01[:, 0] * w01 + u11[:, 0] * w11
    uy = u00[:, 1] * w00 + u10[:, 1] * w10 + u01[:, 1] * w01 + u11[:, 1] * w11
    ux = np.where(fuera, 0.0, ux)
    uy = np.where(fuera, 0.0, uy)
    return ux, uy


def _direccion_lote(xs, ys, U, x, y, umbral):
    """Vector unitario del flujo en muchos puntos, o (0, 0) si no hay.

    Parámetros: como velocidad_bilineal_lote, más umbral (rapidez
    mínima en m/s para seguir). Devuelve (dx, dy) unitarios; (0, 0)
    donde la rapidez local es menor que el umbral o el punto está
    fuera de la rejilla.
    """
    ux, uy = velocidad_bilineal_lote(xs, ys, U, x, y)
    rap = np.hypot(ux, uy)
    ok = rap >= umbral
    dx = np.where(ok, np.divide(ux, rap, out=np.zeros_like(ux), where=ok), 0.0)
    dy = np.where(ok, np.divide(uy, rap, out=np.zeros_like(uy), where=ok), 0.0)
    return dx, dy


def integrar_lote(xs, ys, U, semillas, u_inf, sentido=1.0):
    """Integra líneas de corriente desde muchas semillas, en metros.

    Parámetros: xs, ys, U (campo en rejilla), semillas (n, 2) en
    metros, u_inf (velocidad de corriente libre en m/s, fija el
    umbral de parada) y sentido (+1 aguas abajo, -1 aguas arriba).
    Devuelve una lista de arrays (m, 2) en metros, una por semilla
    que superó LONG_MIN_M (la semilla es el primer punto). La
    integración es RK4 en longitud de arco con paso DS y se detiene
    por línea cuando el flujo local cae bajo el umbral, sale de la
    rejilla o llega a MAX_PASOS pasos. Si alguna subetapa del RK4
    cae en sólido, estancamiento o fuera de la rejilla, el paso no
    es válido y la línea se detiene sin avanzar (no se
    re-normaliza el paso parcial).
    """
    umbral = UMBRAL_FRACCION * u_inf
    n = len(semillas)
    pos = np.array(semillas, dtype=float)
    vivas = np.ones(n, dtype=bool)
    puntos = [[tuple(p)] for p in semillas]
    for _ in range(MAX_PASOS):
        if not vivas.any():
            break
        idx = np.where(vivas)[0]
        x = pos[idx, 0]
        y = pos[idx, 1]
        d1x, d1y = _direccion_lote(xs, ys, U, x, y, umbral)
        d2x, d2y = _direccion_lote(xs, ys, U, x + 0.5 * DS * d1x * sentido,
                                   y + 0.5 * DS * d1y * sentido, umbral)
        d3x, d3y = _direccion_lote(xs, ys, U, x + 0.5 * DS * d2x * sentido,
                                   y + 0.5 * DS * d2y * sentido, umbral)
        d4x, d4y = _direccion_lote(xs, ys, U, x + DS * d3x * sentido,
                                   y + DS * d3y * sentido, umbral)
        # Si alguna subetapa cae en sólido, estancamiento o fuera de
        # la rejilla, el paso RK4 no es válido: la línea se detiene
        # AQUÍ sin avanzar. (Antes se re-normalizaba el paso
        # parcial y la línea penetraba un DS dentro del sólido.)
        valida = ((np.hypot(d1x, d1y) > 0) & (np.hypot(d2x, d2y) > 0)
                  & (np.hypot(d3x, d3y) > 0) & (np.hypot(d4x, d4y) > 0))
        paso_x = (d1x + 2 * d2x + 2 * d3x + d4x) / 6.0
        paso_y = (d1y + 2 * d2y + 2 * d3y + d4y) / 6.0
        norma = np.hypot(paso_x, paso_y)
        sigue = (norma > 1e-12) & valida
        paso_x = np.where(sigue, paso_x / np.where(sigue, norma, 1.0), 0.0)
        paso_y = np.where(sigue, paso_y / np.where(sigue, norma, 1.0), 0.0)
        pos[idx, 0] += sentido * DS * paso_x
        pos[idx, 1] += sentido * DS * paso_y
        for k, j in enumerate(idx):
            if sigue[k]:
                puntos[j].append((pos[j, 0], pos[j, 1]))
            else:
                vivas[j] = False
        vivas[idx[~sigue]] = False
    lineas = []
    for pts in puntos:
        arr = np.array(pts, dtype=float)
        if len(arr) < 2:
            continue
        longitudes = np.hypot(np.diff(arr[:, 0]), np.diff(arr[:, 1])).sum()
        if longitudes >= LONG_MIN_M:
            lineas.append(arr)
    return lineas


def trazar_campo(xs, ys, U, u_inf, longitud_coche):
    """Traza las líneas de corriente de un campo completo, en metros.

    Parámetros: xs, ys, U (campo en rejilla), u_inf (velocidad de
    corriente libre en m/s) y longitud_coche (m, para situar la fila
    de semillas de la estela). Devuelve (lineas, n_semillas):
    lineas es la lista de polilíneas (m, 2) en metros y n_semillas
    el número de semillas lanzadas. Semillas aguas arriba en
    x = xs[0] + 0.2 m, y de 0.15 a 2.9 m cada 0.13 m (hacia
    adelante); semillas de estela en x = longitud + 0.4 m, y de
    0.15 a 1.30 m cada 0.15 m (hacia adelante y hacia atrás).
    """
    semillas_up = np.column_stack([
        np.full(22, xs[0] + 0.2),
        np.linspace(0.15, 2.90, 22),
    ])
    lineas = integrar_lote(xs, ys, U, semillas_up, u_inf, sentido=1.0)
    semillas_estela = np.column_stack([
        np.full(8, longitud_coche + 0.4),
        np.linspace(0.15, 1.30, 8),
    ])
    lineas += integrar_lote(xs, ys, U, semillas_estela, u_inf, sentido=1.0)
    hacia_atras = integrar_lote(xs, ys, U, semillas_estela, u_inf, sentido=-1.0)
    lineas += [np.flip(l, axis=0) for l in hacia_atras]
    return lineas, len(semillas_up) + 2 * len(semillas_estela)


def fraccion_reflujo(xs, ys, U, x0, x1, y1=1.20):
    """Fracción de la ventana de estela con flujo invertido (Ux < 0).

    Parámetros: xs, ys, U (campo en rejilla), x0 y x1 (ventana de
    estela en metros, x0 detrás del auto), y1 (altura máxima de la
    ventana en metros). Devuelve la fracción en [0, 1] de nodos de
    la ventana con Ux < 0: un indicador medido del tamaño de la
    burbuja de recirculación. Los nodos del sólido (U = 0) no
    cuentan como reflujo (Ux = 0, no < 0).
    """
    sel_x = (xs >= x0) & (xs <= x1)
    sel_y = (ys >= 0.05) & (ys <= y1)
    ventana = U[np.ix_(sel_y, sel_x)][:, :, 0]
    return float((ventana < 0).mean())
