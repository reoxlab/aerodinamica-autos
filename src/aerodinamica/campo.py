"""Lectura de campos OpenFOAM y muestreo en rejilla regular.

Lee los centros de celda (writeCellCentres, ficheros ascii Ccx/Ccy)
y el campo U del último tiempo escrito (binario, writeFormat binary),
y los promedia en una rejilla cartesiana regular (x, y) para trazar
líneas de corriente y pintar el campo de color del vídeo. Los nodos
de la rejilla sin celdas (dentro del sólido) quedan a velocidad cero,
así que las líneas de corriente se detienen al tocar la carrocería.
"""

import re
from pathlib import Path

import numpy as np


def leer_lista_binaria(ruta):
    """Lee una lista de escalares binaria de OpenFOAM (little-endian).

    Parámetros: ruta (fichero con internalField nonuniform
    List<scalar> en binario). Devuelve un array (n,) con los
    valores. Lanza ValueError si el formato no es el esperado.
    """
    raw = Path(ruta).read_bytes()
    m = re.search(rb"internalField\s+nonuniform List<scalar>\s*\n(\d+)\s*\n\(", raw)
    if m is None:
        raise ValueError(f"{ruta}: no es una lista binaria de escalares")
    n = int(m.group(1))
    arr = np.frombuffer(raw, dtype="<f8", count=n, offset=m.end())
    if arr.size != n:
        raise ValueError(f"{ruta}: se esperaban {n} escalares, fichero truncado")
    return arr.copy()


def leer_lista_ascii(ruta):
    """Lee una lista de escalares ascii de OpenFOAM y devuelve un array.

    Parámetros: ruta (fichero con internalField nonuniform List<scalar>).
    Devuelve un array (n,) en las unidades del fichero. Si el
    fichero es binario (writeFormat binary), usa el lector binario.
    Lanza ValueError si no encuentra el formato esperado.
    """
    try:
        texto = Path(ruta).read_text()
    except UnicodeDecodeError:
        return leer_lista_binaria(ruta)
    inicio = texto.index("internalField")
    a = texto.index("(", inicio)
    b = texto.index(")", a)
    return np.fromstring(texto[a + 1:b], sep=" ")


def leer_u_binario(ruta):
    """Lee un campo U binario de OpenFOAM y devuelve un array (n, 3).

    Parámetros: ruta (fichero U con internalField nonuniform
    List<vector> en binario little-endian). Devuelve las velocidades
    por celda en m/s, en el orden global de la malla. Lanza
    ValueError si el fichero no es binario o está truncado.
    """
    raw = Path(ruta).read_bytes()
    m = re.search(rb"internalField\s+nonuniform List<vector>\s*\n(\d+)\s*\n\(", raw)
    if m is None:
        raise ValueError(f"{ruta}: no es un U binario con internalField nonuniform")
    n = int(m.group(1))
    arr = np.frombuffer(raw, dtype="<f8", count=n * 3, offset=m.end())
    if arr.size != n * 3:
        raise ValueError(f"{ruta}: se esperaban {n} vectores, fichero truncado")
    return arr.reshape(n, 3).copy()


def ultimo_tiempo(caso):
    """Devuelve el nombre del último tiempo escrito de un caso.

    Parámetros: caso (directorio del caso OpenFOAM). Devuelve el
    nombre (str) del mayor directorio numérico con fichero U, o
    None si no hay ninguno. Los directorios de tiempo son números
    (iteraciones de simpleFoam).
    """
    candidatos = []
    for hijo in Path(caso).iterdir():
        if hijo.is_dir() and (hijo / "U").exists():
            try:
                candidatos.append((float(hijo.name), hijo.name))
            except ValueError:
                pass
    if not candidatos:
        return None
    return max(candidatos)[1]


def _rellenar_vacios(U, N, solido):
    """Rellena los nodos de fluido sin celdas con el promedio vecinal.

    Parámetros: U (ny, nx, 2) con la velocidad media por nodo, N
    (ny, nx) con celdas por nodo y solido (ny, nx) booleano (True
    dentro del sólido). Devuelve U con los nodos de fluido vacíos
    rellenados. Sin este paso, la rejilla (5 cm) deja huecos donde
    las celdas (1.5-3 cm) no caen en ningún nodo y las líneas de
    corriente mueren en rayas de velocidad cero. El relleno es un
    promedio de los vecinos con datos (ventana 3x3, hasta 8
    pasadas); los nodos del sólido nunca se rellenan (quedan a
    cero, como corresponde: ahí no hay fluido).
    """
    U = U.copy()
    vacio = (N == 0) & (~solido)
    for _ in range(8):
        if not vacio.any():
            break
        # Ventanas 3x3 sin envoltura en los bordes (relleno con
        # ceros/Falso: los bordes del dominio no se mezclan).
        Up = np.pad(U, ((1, 1), (1, 1), (0, 0)))
        Tp = np.pad((N > 0), ((1, 1), (1, 1)))
        suma = np.zeros_like(U)
        cuenta = np.zeros(U.shape[:2], dtype=int)
        for dj in range(3):
            for di in range(3):
                if dj == 1 and di == 1:
                    continue
                ventana_u = Up[dj:dj + U.shape[0], di:di + U.shape[1]]
                ventana_t = Tp[dj:dj + U.shape[0], di:di + U.shape[1]]
                suma += np.where(ventana_t[:, :, None], ventana_u, 0.0)
                cuenta += ventana_t
        rellenar = vacio & (cuenta > 0)
        U[rellenar] = suma[rellenar] / cuenta[rellenar][:, None]
        N = N.copy()
        N[rellenar] = 1
        vacio = (N == 0) & (~solido)
    return U, N


def muestrear_rejilla(centros, velocidades, xs, ys, solido=None):
    """Promedia (Ux, Uy) en una rejilla regular (xs, ys), en m/s.

    Parámetros: centros (n, 3) con los centros de celda en metros,
    velocidades (n, 3) en m/s, xs e ys (nodos de la rejilla en
    metros) y solido (ny, nx) booleano opcional (True dentro del
    sólido). Devuelve (U, N): U es un array (len(ys), len(xs), 2)
    con la velocidad media por nodo y N el número de celdas por
    nodo. Cada celda contribuye al nodo más cercano (sin solapes:
    con paso de rejilla mayor que la celda, cada celda cae en un
    solo nodo). Los nodos de fluido sin celdas se rellenan con el
    promedio de sus vecinos con datos (véase _rellenar_vacios);
    los nodos del sólido quedan a cero. Supuesto: el campo es 2D
    (la losa z se ignora; todas las celdas comparten el mismo
    (x, y)).
    """
    # Solo celdas dentro de la rejilla: las de fuera se descartan
    # (antes, np.clip las apilaba sobre los nodos frontera).
    dentro = ((centros[:, 0] >= xs[0]) & (centros[:, 0] <= xs[-1])
              & (centros[:, 1] >= ys[0]) & (centros[:, 1] <= ys[-1]))
    centros = centros[dentro]
    velocidades = velocidades[dentro]
    ix = np.clip(np.round((centros[:, 0] - xs[0]) / (xs[1] - xs[0])).astype(int), 0, len(xs) - 1)
    iy = np.clip(np.round((centros[:, 1] - ys[0]) / (ys[1] - ys[0])).astype(int), 0, len(ys) - 1)
    plano = iy * len(xs) + ix
    n_nodos = len(xs) * len(ys)
    conteo = np.bincount(plano, minlength=n_nodos).reshape(len(ys), len(xs))
    sx = np.bincount(plano, weights=velocidades[:, 0], minlength=n_nodos).reshape(len(ys), len(xs))
    sy = np.bincount(plano, weights=velocidades[:, 1], minlength=n_nodos).reshape(len(ys), len(xs))
    U = np.zeros((len(ys), len(xs), 2))
    con_datos = conteo > 0
    U[:, :, 0][con_datos] = sx[con_datos] / conteo[con_datos]
    U[:, :, 1][con_datos] = sy[con_datos] / conteo[con_datos]
    if solido is None:
        solido = np.zeros((len(ys), len(xs)), dtype=bool)
    U, conteo = _rellenar_vacios(U, conteo, solido)
    # Los nodos del sólido quedan a cero aunque una celda fluida
    # muy cercana al muro haya caído en ellos al muestrear.
    U[solido] = 0.0
    return U, conteo


def cargar_caso(caso, xs, ys, solido=None):
    """Carga el campo del último tiempo de un caso en la rejilla dada.

    Parámetros: caso (directorio del caso), xs e ys (nodos de la
    rejilla en metros) y solido (ny, nx) booleano opcional (True
    dentro del sólido, para que el relleno no meta fluido dentro
    del auto). Devuelve (U, N, tiempo): U (ny, nx, 2) en m/s, N
    (ny, nx) con celdas por nodo y tiempo (str) usado. Usa los
    centros escritos por writeCellCentres en el tiempo 0
    (ficheros 0/Ccx y 0/Ccy, ascii o binarios) y el U binario del
    último tiempo.
    """
    caso = Path(caso)
    tiempo = ultimo_tiempo(caso)
    if tiempo is None:
        raise ValueError(f"{caso}: sin tiempos escritos con U")
    cx = leer_lista_ascii(caso / "0" / "Ccx")
    cy = leer_lista_ascii(caso / "0" / "Ccy")
    centros = np.column_stack([cx, cy, np.zeros_like(cx)])
    vel = leer_u_binario(caso / tiempo / "U")
    U, N = muestrear_rejilla(centros, vel, xs, ys, solido=solido)
    return U, N, tiempo
