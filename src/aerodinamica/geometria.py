"""Geometrías laterales 2D simplificadas de los cuatro autos.

Cada auto es un polígono cerrado (x, y) en metros, con x = 0 en el
paragolpes delantero, y = 0 en el suelo. NO son CAD reales: son
perfiles simplificados inspirados en las siluetas de los cuatro autos
del reel de referencia, con las dimensiones declaradas en
docs/modelo.md. El polígono se extruye en z (espesor ESPESOR_M) para
generar el STL que usa snappyHexMesh.

El 911 GT3 lleva además un alerón trasero como segundo sólido del
mismo STL, unido a la carrocería por una aleta central (sin piezas
flotantes, para que la malla sea válida).
"""

import math

import numpy as np

# Espesor de la extrusión 2D en metros (una rebanada del túnel).
ESPESOR_M = 0.1
# Altura mínima del borde inferior de la carrocería en los pasos de
# rueda (el neumático casi roza el suelo), en metros.
Y_RUEDA_M = 0.03

# Parámetros de cada perfil: longitud, altura máxima de carrocería,
# altura libre al suelo, batalla, posiciones de los ejes (desde el
# paragolpes delantero), altura del capó, altura de la cajuela y
# fracciones de la longitud donde empiezan/terminan capó y techo.
# Longitudes y alturas en metros; son valores redondeados de las fichas
# públicas de cada modelo, declarados como aproximados en docs/modelo.md.
COCHES = {
    "malibu": {
        "nombre": "Chevrolet Malibu",
        "longitud": 4.92,
        "altura": 1.47,
        "libre_suelo": 0.14,
        "eje_delantero": 0.95,
        "eje_trasero": 3.78,
        "h_capo": 0.84,
        "h_cajuela": 0.98,
        "f_capo_fin": 0.38,
        "f_techo_ini": 0.47,
        "f_techo_fin": 0.72,
        "f_cajuela_ini": 0.86,
    },
    "corolla": {
        "nombre": "Toyota Corolla",
        "longitud": 4.63,
        "altura": 1.44,
        "libre_suelo": 0.14,
        "eje_delantero": 0.90,
        "eje_trasero": 3.60,
        "h_capo": 0.82,
        "h_cajuela": 0.96,
        "f_capo_fin": 0.36,
        "f_techo_ini": 0.46,
        "f_techo_fin": 0.70,
        "f_cajuela_ini": 0.85,
    },
    "altima": {
        "nombre": "Nissan Altima",
        "longitud": 4.90,
        "altura": 1.45,
        "libre_suelo": 0.14,
        "eje_delantero": 0.95,
        "eje_trasero": 3.77,
        "h_capo": 0.83,
        "h_cajuela": 0.97,
        "f_capo_fin": 0.37,
        "f_techo_ini": 0.46,
        "f_techo_fin": 0.71,
        "f_cajuela_ini": 0.86,
    },
    "gt3": {
        "nombre": "Porsche 911 GT3",
        "longitud": 4.57,
        "altura": 1.28,
        "libre_suelo": 0.10,
        "eje_delantero": 0.85,
        "eje_trasero": 3.31,
        "h_capo": 0.78,
        "h_cajuela": 0.92,
        "f_capo_fin": 0.34,
        "f_techo_ini": 0.44,
        "f_techo_fin": 0.62,
        "f_cajuela_ini": 0.82,
        # Alerón: cuerda, altura del borde de ataque y posición del
        # borde de salida medida desde la trasera, en metros.
        "aleron_cuerda": 0.38,
        "aleron_y": 1.16,
        "aleron_desde_trasera": 0.12,
    },
}

# Radio visual de las ruedas en metros (solo dibujo; la CFD usa los
# huecos del polígono, no ruedas separadas).
RADIO_RUEDA_M = 0.33


def construir_poligono(p):
    """Construye el polígono cerrado (n, 2) de un perfil, en metros.

    Parámetros: p (dict de parámetros de COCHES). Devuelve un array
    (n, 2) con los vértices en sentido antihorario, empezando en el
    paragolpes delantero inferior. El borde superior sigue
    morro-capó-parabrisas-techo-medallón-cajuela-trasera; el borde
    inferior vuelve de atrás hacia adelante a la altura libre al
    suelo, con dos huecos rectangulares (pasos de rueda) que bajan
    hasta Y_RUEDA_M en las posiciones de los ejes. Supuesto: el
    parabrisas y el medallón son segmentos rectos entre capó/techo y
    techo/cajuela; no se modelan retrovisores, manijas ni bajos.
    """
    L = p["longitud"]
    c = p["libre_suelo"]
    H = p["altura"]
    superior = [
        (0.00, c),
        (0.03, 0.60),
        (0.16 * L, p["h_capo"]),
        (p["f_capo_fin"] * L, p["h_capo"] + 0.04),
        (p["f_techo_ini"] * L, H),
        (p["f_techo_fin"] * L, H),
        (p["f_cajuela_ini"] * L, p["h_cajuela"]),
        (0.985 * L, p["h_cajuela"]),
        (L, c + 0.06),
        (L, c),
    ]
    # Borde inferior de atrás hacia adelante, con los pasos de rueda.
    ancho_hueco = 0.72
    inferior = []
    for eje in (p["eje_trasero"], p["eje_delantero"]):
        x_fin = eje + ancho_hueco / 2.0
        x_ini = eje - ancho_hueco / 2.0
        inferior.append((x_fin, c))
        inferior.append((x_fin, Y_RUEDA_M))
        inferior.append((x_ini, Y_RUEDA_M))
        inferior.append((x_ini, c))
    # Sin vértice final (0.00, c): el polígono se cierra solo del
    # último vértice al primero, y ese cierre ES el tramo inferior
    # delantero. Duplicarlo creaba una arista de longitud cero y
    # triángulos degenerados en el STL.
    puntos = superior + inferior
    return np.array(puntos, dtype=float)


def construir_aleron(p):
    """Construye el polígono del alerón del GT3 con su aleta, en metros.

    Parámetros: p (dict de parámetros del GT3). Devuelve un array
    (n, 2) antihorario: aleta vertical desde la cajuela hasta el
    plano del alerón, plano superior del alerón, borde de salida,
    plano inferior y vuelta a la cajuela. Sin alerón (otros coches)
    devuelve None. Supuesto: alerón horizontal, sin ángulo de ataque.
    """
    if "aleron_cuerda" not in p:
        return None
    L = p["longitud"]
    x_salida = L - p["aleron_desde_trasera"]
    x_ataque = x_salida - p["aleron_cuerda"]
    y = p["aleron_y"]
    y_cajuela = p["h_cajuela"]
    x_aleta = 0.5 * (x_ataque + x_salida)
    return np.array([
        (x_aleta - 0.02, y_cajuela),
        (x_aleta - 0.02, y),
        (x_ataque, y),
        (x_salida, y + 0.04),
        (x_salida, y),
        (x_aleta + 0.02, y),
        (x_aleta + 0.02, y_cajuela),
    ], dtype=float)


def area_poligono(puntos):
    """Calcula el área de un polígono con la fórmula de la lazada, en m².

    Parámetros: puntos (n, 2) con los vértices en orden. Devuelve el
    área en m² (valor absoluto; el signo indica la orientación).
    """
    x = puntos[:, 0]
    y = puntos[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _triangular_tapa(puntos):
    """Triangula un polígono simple por recorte de orejas (ear clipping).

    Parámetros: puntos (n, 2) con los vértices en orden (antihorario
    o no). Devuelve una lista de triángulos (i, j, k) con índices
    a `puntos`, que cubren el polígono sin solapes. El abanico
    desde el centroide falla en polígonos cóncavos (el centroide
    puede caer fuera, como en el alerón en T del GT3); el recorte
    de orejas funciona en cualquier polígono simple. Supuesto:
    polígono sin autointersecciones y sin vértices duplicados.
    """
    pts = [tuple(map(float, p)) for p in puntos]
    n = len(pts)
    # Área con signo: si es negativa, el orden es horario.
    area2 = sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1]
                for i in range(n))
    vivos = list(range(n))
    if area2 < 0:
        vivos.reverse()

    def cruz(a, b, c):
        """Producto cruzado z de (b - a) x (c - a), en m²."""
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    def dentro_triangulo(p, a, b, c):
        """True si el punto p está dentro del triángulo abc (o en su borde)."""
        c1 = cruz(a, b, p)
        c2 = cruz(b, c, p)
        c3 = cruz(c, a, p)
        return (c1 >= -1e-12) and (c2 >= -1e-12) and (c3 >= -1e-12)

    triangulos = []
    while len(vivos) > 3:
        m = len(vivos)
        cortado = False
        for k in range(m):
            i0, i1, i2 = vivos[(k - 1) % m], vivos[k], vivos[(k + 1) % m]
            a, b, c = pts[i0], pts[i1], pts[i2]
            if cruz(a, b, c) <= 1e-12:
                continue
            if any(dentro_triangulo(pts[j], a, b, c)
                   for j in vivos if j not in (i0, i1, i2)):
                continue
            triangulos.append((i0, i1, i2))
            vivos.pop(k)
            cortado = True
            break
        if not cortado:
            raise ValueError("no se pudo triangular el polígono (¿autointersección?)")
    triangulos.append((vivos[0], vivos[1], vivos[2]))
    return triangulos


def _triangulos_extrusion(puntos, z0, z1):
    """Genera los triángulos del sólido extruido de un polígono.

    Parámetros: puntos (n, 2) antihorario en metros, z0 y z1 (caras
    de la extrusión en metros). Devuelve una lista de triángulos
    (a, b, c), cada uno un array (3, 3) en metros, con las normales
    hacia afuera: laterales por las aristas, tapa superior con
    normal +z y tapa inferior con normal -z (triangulación por
    recorte de orejas, válida también en polígonos cóncavos como
    los pasos de rueda o el alerón en T). Supuesto: polígono
    simple (sin autointersecciones).
    """
    tris = []
    n = len(puntos)
    for i in range(n):
        a = puntos[i]
        b = puntos[(i + 1) % n]
        a0 = np.array([a[0], a[1], z0])
        b0 = np.array([b[0], b[1], z0])
        a1 = np.array([a[0], a[1], z1])
        b1 = np.array([b[0], b[1], z1])
        tris.append(np.array([a0, b0, b1]))
        tris.append(np.array([a0, b1, a1]))
    for (i, j, k) in _triangular_tapa(puntos):
        a1 = np.array([puntos[i][0], puntos[i][1], z1])
        b1 = np.array([puntos[j][0], puntos[j][1], z1])
        c1 = np.array([puntos[k][0], puntos[k][1], z1])
        a0 = np.array([puntos[i][0], puntos[i][1], z0])
        b0 = np.array([puntos[j][0], puntos[j][1], z0])
        c0 = np.array([puntos[k][0], puntos[k][1], z0])
        tris.append(np.array([a1, b1, c1]))
        tris.append(np.array([a0, c0, b0]))
    return tris


def escribir_stl(ruta, clave):
    """Escribe el STL ASCII del auto (carrocería + alerón si lo hay).

    Parámetros: ruta (fichero de salida), clave (clave de COCHES).
    Devuelve la lista de nombres de sólidos escritos (["car"] o
    ["car", "wing"]). El STL cubre z en [0, ESPESOR_M]. Supuesto:
    los sólidos son disjuntos salvo la aleta, que toca la cajuela.
    """
    p = COCHES[clave]
    solidos = [("car", construir_poligono(p))]
    aleron = construir_aleron(p)
    if aleron is not None:
        solidos.append(("wing", aleron))
    lineas = []
    for nombre, puntos in solidos:
        lineas.append(f"solid {nombre}")
        for tri in _triangulos_extrusion(puntos, 0.0, ESPESOR_M):
            normal = np.cross(tri[1] - tri[0], tri[2] - tri[0])
            norma = float(np.linalg.norm(normal))
            normal = normal / norma if norma > 0 else np.array([0.0, 0.0, 1.0])
            lineas.append(
                "  facet normal %.6e %.6e %.6e" % (normal[0], normal[1], normal[2])
            )
            lineas.append("    outer loop")
            for v in tri:
                lineas.append("      vertex %.6e %.6e %.6e" % (v[0], v[1], v[2]))
            lineas.append("    endloop")
            lineas.append("  endfacet")
        lineas.append(f"endsolid {nombre}")
    with open(ruta, "w", encoding="utf-8") as f:
        f.write("\n".join(lineas) + "\n")
    return [nombre for nombre, _ in solidos]


def altura_frontal(clave):
    """Devuelve la altura frontal de la carrocería en metros.

    Parámetros: clave (clave de COCHES). Devuelve p["altura"], que es
    el área frontal por metro de ancho usada en el Cd (sin el alerón:
    su área es despreciable frente a la carrocería y se documenta).
    """
    return COCHES[clave]["altura"]
