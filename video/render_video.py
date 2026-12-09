"""Render del vídeo 1080x1920 v1.1.0 del proyecto aerodinamica-autos (Reox Lab).

Lee resultados/campos/*.npz (campo U resuelto por auto y velocidad),
resultados/streamlines/*.npz (líneas de corriente RK4) y
resultados/cd.csv, y compone 45,0 s exactos (30 fps, 1350 fotogramas)
siguiendo el esqueleto maestro v1.1.0:

  - Capas fijas: logo v2 gráfico en cabecera junto a REOX LAB,
    pastilla «Modelado con OpenFOAM» bajo la cabecera (y = 130–178),
    simulación a cuadro completo 9:16 y zonas seguras libres.
  - 0–3 s:   Gancho en movimiento desde t=0 con la pregunta en 1 línea.
  - 3–10 s:  Referencia a 80 km/h señalando la estela detrás de cada auto.
  - 10–20 s: Cambio de 80 a 161 km/h (la estela crece, Cd se mantiene).
  - 20–24 s: Núcleo técnico fijo (líneas reales OpenFOAM + malla).
  - 24–36 s: Contraste a 161 km/h (reflujo 56 % vs 91–93 %).
  - 36–42 s: Veredicto con cifras medidas (Cd 2D 0,79 vs 1,42–1,47; v²).
  - 42–45 s: Tarjeta final única sobre fondo vino #80001E.

Incluye pista de audio real (música propia CC0 1.0 sintetizada en
variante ambiente armónico suave para fluidos) mezclada con ffmpeg (AAC).
El vídeo interpola entre los 3 campos resueltos por auto (9 pasos de
velocidad): mezcla entre estados estacionarios documentada en
docs/modelo.md, no un transitorio.

Uso:  python3 video/render_video.py [--fps 30] [--duracion 45]
      [--salida out/aerodinamica-autos-9x16-v110.mp4]
"""

import argparse
import csv
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import wave

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from aerodinamica.geometria import (COCHES, RADIO_RUEDA_M,
                                    construir_aleron, construir_poligono)

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados"
GENERAR_CASOS = REPO / "scripts" / "generar_casos.py"

# Vídeo vertical 9:16 (45,0 s exactos a 30 fps).
ANCHO, ALTO = 1080, 1920
FPS = 30
DURACION_S = 45

# Cabecera (marca + pastilla + titular) y zona segura inferior libre.
H_CABECERA = 260
H_PIE = 140

# Ventana de visualización del túnel en metros (escala uniforme en x e y).
X0, X1 = -1.2, 6.35
Y0, Y1 = 0.0, 2.65

# Colores de marca Reox Lab.
VINO = (128, 0, 30)
DORADO = (204, 167, 87)
CARBON = (19, 19, 21)
PANEL = (32, 30, 36)
BORDE = (61, 57, 68)
CIAN = (77, 212, 232)
BLANCO = (255, 255, 255)
CREMA = (247, 242, 234)
GRIS = (189, 184, 179)

# Paradas de la escala de color de |U|/U_inf: (ratio, RGB).
ESCALA = [
    (0.00, (11, 30, 58)),
    (0.30, (20, 80, 140)),
    (0.60, (31, 138, 140)),
    (0.85, (204, 167, 87)),
    (1.00, (232, 232, 232)),
    (1.40, (192, 57, 43)),
]

# Rutas de fuentes en Skynet (Montserrat variable + respaldo DejaVu).
FUENTE = Path(os.environ.get("MONTSERRAT", "~/.fonts/Montserrat-Variable.ttf")).expanduser()
DEJAVU_SANS = {
    False: "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    True: "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
}
DEJAVU_MONO = {
    False: "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    True: "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf",
}

# Rutas candidatas del logotipo gráfico v2 en Skynet o dentro del repo.
RUTAS_LOGO = (
    Path("/home/rixuko/logo-v2.png"),
    REPO / "assets" / "logo-v2.png",
    Path.home() / "logo-v2.png",
)

# Pasos de velocidad del vídeo en km/h (los 9 de streamlines).
PASOS_KMH = [80, 90, 100, 110, 121, 131, 141, 151, 161]
# Orden de las franjas (3 sedanes arriba y el GT3 abajo).
ORDEN = ["malibu", "corolla", "altima", "gt3"]


def fmt_decimal(valor, decimales=2):
    """Formatea valor numérico con coma decimal española.

    Parámetros: valor (float o int) y decimales (int). Devuelve una
    cadena con coma decimal en lugar de punto.
    """
    return f"{valor:.{decimales}f}".replace(".", ",")


def escala_color(ratio):
    """Mapea |U|/U_inf a RGB con la escala de color del proyecto.

    Parámetros: ratio (array o float, adimensional, recortado a
    [0, 1.4]). Devuelve un array (..., 3) uint8 interpolado
    linealmente entre las paradas de ESCALA.
    """
    r = np.clip(np.asarray(ratio, dtype=float), 0.0, 1.40)
    puntos = np.array([p for p, _ in ESCALA])
    canales = np.array([c for _, c in ESCALA], dtype=float)
    salida = np.zeros(r.shape + (3,))
    for k in range(3):
        salida[..., k] = np.interp(r, puntos, canales[:, k])
    return salida.astype(np.uint8)


def kmh_en(t):
    """Velocidad del viento en km/h en el instante t del vídeo de 45 s.

    Parámetros: t (segundos desde el inicio). Devuelve km/h: 80
    durante gancho y referencia (0–10 s), rampa lineal 80 -> 161
    entre 10 y 20 s, y 161 desde 20 s en adelante.
    """
    if t < 10.0:
        return 80.0
    if t < 20.0:
        return 80.0 + (161.0 - 80.0) * (t - 10.0) / 10.0
    return 161.0


def indice_paso(kmh):
    """Índice del paso de velocidad más cercano a kmh.

    Parámetros: kmh (km/h). Devuelve el índice en PASOS_KMH del
    paso más cercano (campo y líneas a usar en ese instante).
    """
    return int(np.argmin([abs(p - kmh) for p in PASOS_KMH]))


@lru_cache(maxsize=64)
def cargar_fuente(tam, peso=400, mono=False):
    """Carga Montserrat (o DejaVu Mono) al tamaño y peso pedidos.

    Parámetros: tam (píxeles), peso (400 normal, 600 seminegrita,
    700 negrita) y mono (bool, usa DejaVuSansMono si es True).
    Devuelve un ImageFont.
    """
    if mono:
        return ImageFont.truetype(DEJAVU_MONO[peso >= 700], tam)
    if FUENTE.is_file():
        fuente = ImageFont.truetype(str(FUENTE), tam)
        try:
            nombre = "Bold" if peso >= 700 else ("SemiBold" if peso >= 600 else "Regular")
            fuente.set_variation_by_name(nombre)
        except Exception:
            pass
        return fuente
    return ImageFont.truetype(DEJAVU_SANS[peso >= 700], tam)


@lru_cache(maxsize=4)
def logo_v2(tamano):
    """Carga el gráfico dorado logo v2 y recorta el fondo oscuro sin halo residual.

    Parámetros: tamano (lado en píxeles). Devuelve una Image RGBA
    cuadrada lista para componer sobre cabecera vino o tarjeta final.
    """
    ruta = next((r for r in RUTAS_LOGO if r.is_file()), None)
    if ruta is None:
        raise FileNotFoundError(f"No se encontró logo-v2.png en {RUTAS_LOGO}")
    imagen = Image.open(ruta).convert("RGB").crop((275, 260, 1355, 1340))
    imagen = imagen.resize((tamano, tamano), Image.Resampling.LANCZOS)
    pixeles = np.array(imagen, dtype=np.float32)
    alfa = np.clip((pixeles[:, :, 1] - 26.0) / 50.0, 0.0, 1.0)
    fondo = np.array([34.0, 12.0, 24.0], dtype=np.float32)
    frente = np.where(
        alfa[:, :, None] > 0.02,
        np.clip((pixeles - fondo * (1.0 - alfa[:, :, None])) / np.maximum(alfa[:, :, None], 0.02),
                0.0, 255.0),
        0.0,
    )
    if tamano <= 80:
        frente = np.clip(frente * 1.25, 0.0, 255.0)
        alfa = np.clip(alfa * 1.15, 0.0, 1.0)
    rgba = np.dstack((frente.astype(np.uint8), (alfa * 255).astype(np.uint8)))
    return Image.fromarray(rgba, mode="RGBA")


@lru_cache(maxsize=1)
def capa_cabecera():
    """Genera la capa fija RGBA con logo v2, marca REOX LAB y pastilla bajo cabecera.

    Sin parámetros. Ubica el emblema gráfico v2 en (48, 32..106),
    REOX LAB al lado y la pastilla «Modelado con OpenFOAM» bajo la
    cabecera en y = 128..176 (dentro de y ≈ 130–200), dejando la
    franja inferior libre de texto.
    """
    capa = Image.new("RGBA", (ANCHO, ALTO), (0, 0, 0, 0))
    d = ImageDraw.Draw(capa)
    # Emblema con el gráfico logo v2 dorado en la esquina superior izquierda.
    d.rounded_rectangle((48, 32, 122, 106), radius=16, fill=(36, 8, 18, 255),
                        outline=DORADO, width=2)
    marca = logo_v2(60)
    capa.paste(marca, (55, 39), marca)
    d.text((140, 48), "REOX LAB", font=cargar_fuente(34, 700), fill=DORADO)
    d.text((352, 54), "/  AERODINÁMICA", font=cargar_fuente(23, 700), fill=GRIS)
    # Pastilla fija de herramienta bajo la cabecera (y = 128–176).
    d.rounded_rectangle((48, 128, 424, 176), radius=24, fill=(32, 27, 34, 245),
                        outline=DORADO, width=2)
    d.text((236, 152), "Modelado con OpenFOAM", font=cargar_fuente(21, 600),
           fill=CREMA, anchor="mm")
    return capa


def leer_cd():
    """Lee resultados/cd.csv y devuelve {coche: [(kmh, cd, fx_N, reflujo), ...]}.

    Sin parámetros. Devuelve un dict con las 3 tuplas por auto,
    ordenadas por kmh. Lanza FileNotFoundError si falta el CSV.
    """
    datos = {}
    ruta = RES / "cd.csv"
    if not ruta.is_file():
        raise FileNotFoundError(f"Falta el archivo de resultados medidos: {ruta}")
    with open(ruta, newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            datos.setdefault(fila["coche"], []).append(
                (float(fila["kmh"]), float(fila["cd"]),
                 float(fila["fx_N"]), float(fila["reflujo"])))
    for clave in datos:
        datos[clave].sort()
    return datos


def cd_en(datos_cd, clave, kmh):
    """Interpola el Cd de un auto a una velocidad dada.

    Parámetros: datos_cd (salida de leer_cd), clave (clave de
    COCHES) y kmh (km/h). Devuelve el Cd interpolado linealmente
    entre los puntos medidos.
    """
    puntos = datos_cd[clave]
    xs = [p[0] for p in puntos]
    ys = [p[1] for p in puntos]
    return float(np.interp(kmh, xs, ys))


def reflujo_161(datos_cd, clave):
    """Devuelve el reflujo medido a 161 km/h para un auto desde datos_cd.

    Parámetros: datos_cd (salida de leer_cd) y clave (clave de COCHES).
    Devuelve la fracción en [0, 1] medida a 161 km/h.
    """
    for kmh, _, _, reflujo in datos_cd[clave]:
        if abs(kmh - 161.0) < 0.5:
            return reflujo
    return datos_cd[clave][-1][3]


def _campo_a(clave, kmh_objetivo):
    """Devuelve (xs, ys, U, u_inf) del campo a una velocidad dada.

    Parámetros: clave (clave de COCHES) y kmh_objetivo (km/h). Si
    coincide con una velocidad resuelta devuelve ese campo; si no,
    mezcla linealmente los dos campos resueltos vecinos. Mezcla entre
    estados estacionarios, documentada en docs/modelo.md.
    """
    resueltos = [(80, 22.352), (121, 33.528), (161, 44.704)]
    campos = {}
    for kmh, _ in resueltos:
        ruta = RES / "campos" / f"{clave}_{kmh}.npz"
        if not ruta.is_file():
            raise FileNotFoundError(f"Falta el campo CFD medido: {ruta}")
        d = np.load(ruta)
        campos[kmh] = (d["xs"], d["ys"], d["U"], float(d["u_inf"][0]))
    if kmh_objetivo in campos:
        xs, ys, U, u_inf = campos[kmh_objetivo]
        return xs, ys, U.copy(), u_inf
    for (k0, u0), (k1, u1) in zip(resueltos, resueltos[1:]):
        if k0 <= kmh_objetivo <= k1:
            a = (kmh_objetivo - k0) / (k1 - k0)
            xs, ys, U0, _ = campos[k0]
            _, _, U1, _ = campos[k1]
            return xs, ys, (1 - a) * U0 + a * U1, (1 - a) * u0 + a * u1
    raise ValueError(f"{kmh_objetivo} km/h fuera del barrido")


def fondo_franja(clave, paso):
    """Prepara la imagen de fondo (campo de color) de una franja.

    Parámetros: clave (clave de COCHES) y paso (índice en
    PASOS_KMH). Devuelve una Image RGB del tamaño de una franja,
    con |U|/U_inf del campo recortado a la ventana de
    visualización (X0..X1, Y0..Y1) y suavizado.
    """
    kmh = PASOS_KMH[paso]
    xs, ys, U, u_inf = _campo_a(clave, kmh)
    sel_x = (xs >= X0) & (xs <= X1)
    sel_y = (ys >= Y0) & (ys <= Y1)
    recorte = U[np.ix_(sel_y, sel_x)]
    rap = np.hypot(recorte[:, :, 0], recorte[:, :, 1])
    rgb = escala_color(rap / u_inf)
    img = Image.fromarray(np.flipud(rgb), mode="RGB")
    alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
    img = img.resize((ANCHO, alto_franja), Image.BICUBIC)
    return img.filter(ImageFilter.GaussianBlur(1.2))


def _a_px(x, y, y_franja):
    """Convierte metros (x, y) a píxeles de franja.

    Parámetros: x e y (metros en la ventana de visualización) e
    y_franja (píxel superior de la franja en el fotograma).
    Devuelve (px, py) en píxeles del fotograma, con escala uniforme.
    """
    escala = ANCHO / (X1 - X0)
    alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
    px = int((x - X0) * escala)
    py = int(y_franja + alto_franja - y * escala)
    return px, py


def _recortar_segmento(a, b):
    """Recorta un segmento al rectángulo de la ventana, en metros.

    Parámetros: a y b (extremos del segmento, arrays (2,) en
    metros). Devuelve (c, d) con el tramo dentro de X0..X1 x
    Y0..Y1, o None si el segmento queda fuera por completo.
    """
    d = b - a
    t0, t1 = 0.0, 1.0
    for p, q in ((-d[0], a[0] - X0), (d[0], X1 - a[0]),
                 (-d[1], a[1] - Y0), (d[1], Y1 - a[1])):
        if abs(p) < 1e-15:
            if q < 0:
                return None
        else:
            t = q / p
            if p < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
            if t0 > t1:
                return None
    return (a + t0 * d, a + t1 * d)


def recortar_a_ventana(linea):
    """Recorta una polilínea a la ventana de visualización, en metros.

    Parámetros: linea (array (m, 2) en metros). Devuelve una lista
    de polilíneas (arrays (k, 2)) con solo los tramos dentro del
    rectángulo X0..X1 x Y0..Y1 mediante Liang-Barsky.
    """
    trozos = []
    actual = []
    for i in range(len(linea) - 1):
        recorte = _recortar_segmento(linea[i], linea[i + 1])
        if recorte is None:
            if actual:
                trozos.append(np.array(actual, dtype=float))
                actual = []
            continue
        c, d = recorte
        if not actual or not np.allclose(c, actual[-1]):
            if actual:
                trozos.append(np.array(actual, dtype=float))
            actual = [c]
        actual.append(d)
    if actual:
        trozos.append(np.array(actual, dtype=float))
    return [t for t in trozos if len(t) >= 2]


@lru_cache(maxsize=1)
def nucleo_openfoam():
    """Extrae 6 líneas clave reales del caso OpenFOAM en scripts/generar_casos.py.

    Sin parámetros. Lee scripts/generar_casos.py e invoca sus funciones
    generadoras para extraer las líneas literales del diccionario
    (solver, modelo de turbulencia, malla base, refinamiento, iteraciones
    y velocidades del barrido). Devuelve una lista de pares (linea, color).
    """
    import scripts.generar_casos as gc

    texto_script = GENERAR_CASOS.read_text(encoding="utf-8")
    bloque = gc._block_mesh_dict()
    snappy = gc._snappy_dict("gt3")
    linea_hex = next(l.strip() for l in bloque.splitlines() if "hex (0 1 2 3 4 5 6 7)" in l)
    linea_surf = next(l.strip() for l in snappy.splitlines() if "level (2 2);" in l)
    linea_box = next(l.strip() for l in snappy.splitlines() if "levels ((1e15 1));" in l)
    linea_vel = next(l.strip() for l in texto_script.splitlines() if l.startswith("VELOCIDADES ="))
    assert "simpleFoam" in texto_script and "kOmegaSST" in texto_script

    return [
        ("application     simpleFoam;", "#A6E22E"),
        ("model           kOmegaSST;", "#66D9EF"),
        (linea_hex, "#F8F8F2"),
        (f"car {{ {linea_surf} }}   // malla superficie 1,5 cm", "#CCA757"),
        (f"caja {{ {linea_box} }}  // caja estela 3 cm", "#CCA757"),
        (f"endTime {gc.N_ITER};  {linea_vel}", "#FD971F"),
    ]


_CACHE_LINEAS_BLANCAS = {}


def _fondo_con_lineas_blancas(clave, paso, fondo, lineas):
    """Devuelve el fondo de franja con las líneas base blancas pre-dibujadas.

    Parámetros: clave (str), paso (int), fondo (Image RGB de la franja)
    y lineas (lista de polilíneas). Cachea la imagen resultante para no
    recalcular Liang-Barsky sobre todas las líneas en cada fotograma.
    """
    llave = (clave, paso, id(fondo), len(lineas))
    entrada = _CACHE_LINEAS_BLANCAS.get(llave)
    if entrada is not None and entrada[0] is fondo:
        return entrada[1]
    img_base = fondo.copy()
    if lineas:
        idx = ORDEN.index(clave)
        alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
        y_franja = H_CABECERA + idx * alto_franja
        dib = ImageDraw.Draw(img_base)
        for linea in lineas:
            if len(linea) < 2:
                continue
            for trozo in recortar_a_ventana(linea):
                pts = [(px, py - y_franja) for px, py in (_a_px(x, y, y_franja) for x, y in trozo)]
                if len(pts) >= 2:
                    dib.line(pts, fill=BLANCO, width=2)
    _CACHE_LINEAS_BLANCAS[llave] = (fondo, img_base)
    return img_base


def dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas,
                   etiqueta_der=None, resaltar_estela=False, borde_destacado=False):
    """Dibuja una franja (un auto) sobre el fotograma.

    Parámetros: img (Image PIL), draw (ImageDraw RGBA), clave (clave
    de COCHES), paso (índice en PASOS_KMH), t (segundos), datos_cd
    (salida de leer_cd), fondos (dict de imágenes de fondo), lineas
    (lista de polilíneas del paso), etiqueta_der (texto opcional a
    la derecha en la parte superior de la franja), resaltar_estela
    (bool, dibuja la ventana de estela [L, L+2] m) y borde_destacado
    (bool, resalta la franja con borde dorado).
    """
    idx = ORDEN.index(clave)
    alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
    y_franja = H_CABECERA + idx * alto_franja
    img.paste(_fondo_con_lineas_blancas(clave, paso, fondos[(clave, paso)], lineas),
              (0, y_franja))

    # Separador entre franjas.
    draw.line([(0, y_franja), (ANCHO, y_franja)], fill=CARBON, width=4)

    kmh = kmh_en(t)
    fase_vel = 0.10 + 0.25 * (kmh / 161.0)
    for k, linea in enumerate(lineas):
        if len(linea) < 2:
            continue
        n = len(linea)
        cabeza = int((((t * fase_vel) + 0.37 * k) % 1.0) * n)
        cola = max(0, cabeza - max(3, n // 6))
        if cabeza > cola:
            for trozo in recortar_a_ventana(linea[cola:cabeza + 1]):
                pts = [_a_px(x, y, y_franja) for x, y in trozo]
                if len(pts) >= 2:
                    draw.line(pts, fill=DORADO, width=4)

    # Ventana de estela detrás del auto [L, L+2] m x [0.05, 1.20] m (sin invadir el sólido).
    if resaltar_estela:
        L = COCHES[clave]["longitud"]
        wx0, wy1 = _a_px(L + 0.04, 1.20, y_franja)
        wx1, wy0 = _a_px(min(X1 - 0.05, L + 2.0), 0.05, y_franja)
        color_estela = DORADO if clave == "gt3" else CIAN
        fill_estela = (204, 167, 87, 36) if clave == "gt3" else (77, 212, 232, 28)
        draw.rectangle([wx0, wy1, wx1, wy0], fill=fill_estela)
        for px in range(wx0, wx1, 18):
            draw.line([(px, wy1), (min(wx1, px + 10), wy1)], fill=color_estela, width=3)
            draw.line([(px, wy0), (min(wx1, px + 10), wy0)], fill=color_estela, width=3)
        for py in range(wy1, wy0, 18):
            draw.line([(wx0, py), (wx0, min(wy0, py + 10))], fill=color_estela, width=3)
            draw.line([(wx1, py), (wx1, min(wy0, py + 10))], fill=color_estela, width=3)
        draw.text((wx0 + 8, wy1 - 28), "Estela", font=cargar_fuente(22, 700),
                  fill=color_estela, stroke_width=2, stroke_fill=CARBON)

    # Silueta blanca del auto (mismo polígono que la CFD).
    poligono = construir_poligono(COCHES[clave])
    silueta = [_a_px(x, y, y_franja) for x, y in poligono]
    draw.polygon(silueta, fill=BLANCO, outline=BLANCO)
    aleron = construir_aleron(COCHES[clave])
    if aleron is not None:
        silueta_aleron = [_a_px(x, y, y_franja) for x, y in aleron]
        draw.polygon(silueta_aleron, fill=BLANCO, outline=BLANCO)

    # Ruedas oscuras con buje dorado (solo dibujo, en los huecos).
    p = COCHES[clave]
    escala = ANCHO / (X1 - X0)
    for eje in (p["eje_delantero"], p["eje_trasero"]):
        cx, cy = _a_px(eje, RADIO_RUEDA_M, y_franja)
        r = int(RADIO_RUEDA_M * escala)
        draw.ellipse([cx - r, cy - r, cx + r, cy + r], fill=CARBON, outline=BLANCO, width=2)
        draw.ellipse([cx - 8, cy - 8, cx + 8, cy + 8], fill=DORADO)

    # Línea de suelo dorada dentro de la franja (sin invadir la zona segura inferior).
    _, y_suelo = _a_px(0, 0, y_franja)
    draw.line([(0, y_suelo - 2), (ANCHO, y_suelo - 2)], fill=DORADO, width=3)

    # Nombre en la parte superior izquierda de la franja (fuera del sólido).
    fuente_nombre = cargar_fuente(34, 700)
    draw.text((28, y_franja + 12), COCHES[clave]["nombre"], font=fuente_nombre,
              fill=BLANCO, stroke_width=2, stroke_fill=CARBON)

    if etiqueta_der:
        fuente_der = cargar_fuente(29, 700)
        color_der = DORADO if (clave == "gt3" or "Cd" in etiqueta_der) else CREMA
        ancho_der = draw.textlength(etiqueta_der, font=fuente_der)
        draw.text((ANCHO - ancho_der - 28, y_franja + 14), etiqueta_der,
                  font=fuente_der, fill=color_der, stroke_width=2, stroke_fill=CARBON)

    if borde_destacado:
        draw.rectangle([2, y_franja + 2, ANCHO - 3, y_franja + alto_franja - 3],
                       outline=DORADO, width=4)


def _dibujar_cabecera_escena(draw, titular, velocidad_txt=None, barra_escala=False):
    """Dibuja el titular de escena, la velocidad opcional y la barra de escala en cabecera.

    Parámetros: draw (ImageDraw RGBA), titular (str de 1 línea),
    velocidad_txt (str opcional a la derecha) y barra_escala (bool,
    muestra la escala |U|/U_inf junto a la pastilla en Escena 5).
    """
    if velocidad_txt:
        f_vel = cargar_fuente(48, 700)
        w_vel = draw.textlength(velocidad_txt, font=f_vel)
        draw.text((ANCHO - w_vel - 48, 42), velocidad_txt, font=f_vel, fill=DORADO)
    if barra_escala:
        bx0, by0, bx1, by1 = 620, 144, 960, 166
        grad = escala_color(np.linspace(0.0, 1.4, bx1 - bx0))
        for i in range(bx1 - bx0):
            c = tuple(int(v) for v in grad[i])
            draw.line([(bx0 + i, by0), (bx0 + i, by1)], fill=c, width=1)
        draw.rectangle([bx0 - 1, by0 - 1, bx1 + 1, by1 + 1], outline=BORDE, width=2)
        f_esc = cargar_fuente(20, 600)
        draw.text((bx0 - 14, 155), "|U|/U∞  0", font=f_esc, fill=GRIS, anchor="rm")
        draw.text((bx1 + 12, 155), "1,4", font=f_esc, fill=CREMA, anchor="lm")
    f_tit = cargar_fuente(44, 700)
    draw.text((48, 196), titular, font=f_tit, fill=BLANCO)


def _dibujar_malla_nucleo(draw, x0, y0, x1, y1):
    """Dibuja el esquema real de malla blockMesh + snappyHexMesh sobre el perfil GT3.

    Parámetros: draw (ImageDraw RGBA) y caja (x0, y0, x1, y1) en píxeles.
    Muestra la malla base de 6 cm, la caja de estela nivel 1 (3 cm) y
    el refinamiento nivel 2 (1,5 cm) alrededor del Porsche 911 GT3.
    """
    draw.rounded_rectangle([x0, y0, x1, y1], radius=16, fill=(17, 18, 23, 255),
                           outline=BORDE, width=2)
    mx0, mx1 = -0.9, 6.2
    escala_x = (x1 - x0 - 32) / (mx1 - mx0)
    esc = escala_x
    my0 = 0.0
    my1 = (y1 - y0 - 82) / esc
    ox = x0 + 16
    oy = y1 - 36

    def a_malla(x, y):
        return int(ox + (x - mx0) * esc), int(oy - (y - my0) * esc)

    # Nivel 0: malla base blockMesh (paso visual proporcional a 6 cm -> cada 0,18 m = 3 celdas).
    for gx in np.arange(mx0, mx1 + 0.01, 0.18):
        px, _ = a_malla(gx, 0)
        draw.line([(px, oy - int(my1 * esc)), (px, oy)], fill=(44, 48, 58, 255), width=1)
    for gy in np.arange(0.0, my1 + 0.01, 0.18):
        _, py = a_malla(0, gy)
        draw.line([(ox, py), (ox + int((mx1 - mx0) * esc), py)], fill=(44, 48, 58, 255), width=1)

    # Nivel 1: caja de refinamiento snappyHexMesh [-0.5, 6.1] x [0, min(1.8, my1)] (3 cm).
    y_caja = min(1.8, my1 - 0.04)
    bx0, by1 = a_malla(-0.5, y_caja)
    bx1, by0 = a_malla(6.1, 0.0)
    for gx in np.arange(-0.5, 6.11, 0.09):
        px, _ = a_malla(gx, 0)
        draw.line([(px, by1), (px, by0)], fill=(54, 86, 102, 220), width=1)
    for gy in np.arange(0.0, y_caja + 0.01, 0.09):
        _, py = a_malla(0, gy)
        draw.line([(bx0, py), (bx1, py)], fill=(54, 86, 102, 220), width=1)
    draw.rectangle([bx0, by1, bx1, by0], outline=CIAN, width=2)

    # Nivel 2: refinamiento en superficie alrededor del GT3 (1,5 cm).
    L = COCHES["gt3"]["longitud"]
    y_sup = min(1.45, y_caja - 0.06)
    sx0, sy1 = a_malla(-0.15, y_sup)
    sx1, sy0 = a_malla(L + 0.15, 0.0)
    for gx in np.arange(-0.15, L + 0.16, 0.045):
        px, _ = a_malla(gx, 0)
        draw.line([(px, sy1), (px, sy0)], fill=(120, 96, 52, 200), width=1)
    for gy in np.arange(0.0, y_sup + 0.01, 0.045):
        _, py = a_malla(0, gy)
        draw.line([(sx0, py), (sx1, py)], fill=(120, 96, 52, 200), width=1)
    draw.rectangle([sx0, sy1, sx1, sy0], outline=DORADO, width=2)

    # Silueta GT3 sobre la malla.
    poli = [a_malla(x, y) for x, y in construir_poligono(COCHES["gt3"])]
    draw.polygon(poli, fill=BLANCO, outline=BLANCO)
    aleron = construir_aleron(COCHES["gt3"])
    if aleron is not None:
        draw.polygon([a_malla(x, y) for x, y in aleron], fill=BLANCO, outline=BLANCO)
    draw.text((x0 + 16, y0 + 12), "Malla blockMesh + snappyHexMesh (Porsche 911 GT3)",
              font=cargar_fuente(20, 700), fill=CREMA)
    draw.text((x0 + 16, y1 - 28),
              "Base 6 cm  ·  caja estela 3 cm (nivel 1)  ·  superficie 1,5 cm (nivel 2)",
              font=cargar_fuente(20, 600), fill=GRIS)


def _dibujar_nucleo_tecnico(img, draw):
    """Dibuja la tarjeta fija del núcleo técnico (20–24 s) sobre la simulación viva.

    Parámetros: img (Image PIL) y draw (ImageDraw RGBA). Muestra 6 líneas
    reales del caso OpenFOAM junto con el esquema de malla de 6 / 3 / 1,5 cm.
    """
    overlay = Image.new("RGBA", img.size, (0, 0, 0, 0))
    od = ImageDraw.Draw(overlay)
    x0, y0, x1, y1 = 44, 420, 1036, 1380
    od.rounded_rectangle([x0, y0, x1, y1], radius=26, fill=(20, 20, 25, 240),
                         outline=(204, 167, 87, 240), width=3)
    od.rounded_rectangle([x0, y0, x1, y0 + 68], radius=26, fill=(56, 36, 43, 248))
    od.rectangle([x0, y0 + 36, x1, y0 + 68], fill=(56, 36, 43, 248))
    compuesta = Image.alpha_composite(img.convert("RGBA"), overlay)
    img.paste(compuesta.convert("RGB"))

    fd = ImageDraw.Draw(img, "RGBA")
    fd.text((x0 + 28, y0 + 20), "scripts/generar_casos.py  ·  OpenFOAM 13",
            font=cargar_fuente(24, 700, mono=True), fill=DORADO)
    f_cod = cargar_fuente(20, 700, mono=True)
    for idx, (texto, color) in enumerate(nucleo_openfoam()):
        fd.text((x0 + 28, y0 + 92 + idx * 46), texto, font=f_cod, fill=color)
    fd.line([(x0 + 28, y0 + 382), (x1 - 28, y0 + 382)], fill=(75, 65, 70, 255), width=2)
    _dibujar_malla_nucleo(fd, x0 + 28, y0 + 402, x1 - 28, y1 - 84)
    fd.rounded_rectangle([x0 + 110, y1 - 66, x1 - 110, y1 - 18], radius=16,
                         fill=PANEL, outline=BORDE, width=2)
    fd.text((ANCHO // 2, y1 - 42),
            "Archivo completo en el repo y enlazado en la descripción",
            font=cargar_fuente(21, 600), fill=CREMA, anchor="mm")


def _dibujar_veredicto(draw, t, datos_cd, veredicto):
    """Dibuja la escena 6 (36–42 s): respuesta medida a la pregunta inicial.

    Parámetros: draw (ImageDraw RGBA), t (segundos), datos_cd (dict
    leído de cd.csv) y veredicto (resumen medido de construir_veredicto).
    En 36–39 s muestra el Cd 2D medio comparado; en 39–42 s muestra el
    reflujo (56 % vs 91–93 %) y el escalado v² (arrastre x4).
    """
    mejor_cd = veredicto["mejor_cd"]
    sedanes_min = veredicto["sedanes_cd_min"]
    sedanes_max = veredicto["sedanes_cd_max"]
    reflujo_gt3 = round(veredicto["reflujo_gt3"] * 100)
    ref_sed_min = round(veredicto["reflujo_sed_min"] * 100)
    ref_sed_max = round(veredicto["reflujo_sed_max"] * 100)

    if t < 39.0:
        draw.rounded_rectangle([48, 280, 1032, 608], radius=24, fill=PANEL,
                               outline=DORADO, width=3)
        draw.text((84, 314), "Coeficiente de arrastre 2D medido",
                  font=cargar_fuente(26, 700), fill=DORADO)
        draw.text((84, 370), f"Cd (2D) = {fmt_decimal(mejor_cd)}",
                  font=cargar_fuente(76, 700), fill=BLANCO)
        draw.text((84, 486),
                  f"Porsche 911 GT3  ·  frente a {fmt_decimal(sedanes_min)}–{fmt_decimal(sedanes_max)} en los sedanes",
                  font=cargar_fuente(27, 600), fill=GRIS)

        draw.rounded_rectangle([48, 640, 1032, 1460], radius=24, fill=PANEL,
                               outline=BORDE, width=2)
        draw.text((84, 676), "Cd medio medido por perfil (80–161 km/h)",
                  font=cargar_fuente(28, 700), fill=CREMA)
        max_cd = max(veredicto["cd_medio"].values())
        for idx, clave in enumerate(ORDEN):
            by = 760 + idx * 165
            cd_m = veredicto["cd_medio"][clave]
            es_gt3 = clave == "gt3"
            nombre = COCHES[clave]["nombre"]
            draw.text((84, by), nombre, font=cargar_fuente(30, 700),
                      fill=DORADO if es_gt3 else BLANCO)
            txt_cd = fmt_decimal(cd_m, 2)
            f_val = cargar_fuente(34, 700)
            w_val = draw.textlength(txt_cd, font=f_val)
            draw.text((996 - w_val, by - 4), txt_cd, font=f_val,
                      fill=DORADO if es_gt3 else CREMA)
            ancho_max = 890
            ancho_bar = int(ancho_max * cd_m / max_cd)
            draw.rounded_rectangle([84, by + 54, 84 + ancho_max, by + 98],
                                   radius=12, fill=(24, 24, 29, 255))
            draw.rounded_rectangle([84, by + 54, 84 + ancho_bar, by + 98],
                                   radius=12, fill=DORADO if es_gt3 else (68, 108, 140))
    else:
        draw.rounded_rectangle([48, 280, 1032, 372], radius=20, fill=PANEL,
                               outline=BORDE, width=2)
        draw.text((ANCHO // 2, 326),
                  f"Porsche 911 GT3:  Cd (2D) {fmt_decimal(mejor_cd)}  vs  "
                  f"{fmt_decimal(sedanes_min)}–{fmt_decimal(sedanes_max)} en sedanes",
                  font=cargar_fuente(27, 700), fill=DORADO, anchor="mm")

        draw.rounded_rectangle([48, 404, 1032, 920], radius=24, fill=PANEL,
                               outline=DORADO, width=3)
        draw.text((84, 438), "Estela a 161 km/h (aire en reflujo)",
                  font=cargar_fuente(26, 700), fill=DORADO)
        draw.text((84, 492), f"Reflujo {reflujo_gt3} %",
                  font=cargar_fuente(76, 700), fill=BLANCO)
        draw.text((84, 608),
                  f"GT3 frente a {ref_sed_min}–{ref_sed_max} % en los tres sedanes",
                  font=cargar_fuente(27, 600), fill=GRIS)

        # Barras de reflujo medidas.
        draw.text((84, 686), "Sedanes", font=cargar_fuente(24, 600), fill=CREMA)
        draw.rounded_rectangle([240, 684, 980, 722], radius=10, fill=(24, 24, 29, 255))
        draw.rounded_rectangle([240, 684, 240 + int(740 * veredicto["reflujo_sed_max"]), 722],
                               radius=10, fill=(68, 108, 140))
        draw.text((84, 758), "911 GT3", font=cargar_fuente(24, 700), fill=DORADO)
        draw.rounded_rectangle([240, 756, 980, 794], radius=10, fill=(24, 24, 29, 255))
        draw.rounded_rectangle([240, 756, 240 + int(740 * veredicto["reflujo_gt3"]), 794],
                               radius=10, fill=DORADO)
        draw.text((84, 836), "La estela del GT3 es mucho más limpia y estrecha.",
                  font=cargar_fuente(24, 600), fill=CREMA)

        draw.rounded_rectangle([48, 956, 1032, 1510], radius=24, fill=PANEL,
                               outline=BORDE, width=2)
        draw.text((84, 992), "Al duplicar la velocidad (80 → 161 km/h)",
                  font=cargar_fuente(26, 700), fill=CIAN)
        draw.text((84, 1048), "Arrastre ×4", font=cargar_fuente(76, 700), fill=BLANCO)
        draw.text((84, 1164), "Crece con el cuadrado de la velocidad (v²)",
                  font=cargar_fuente(28, 600), fill=GRIS)
        malibu_80, malibu_161 = veredicto["fx_malibu"]
        gt3_80, gt3_161 = veredicto["fx_gt3"]
        draw.text((84, 1252),
                  f"Malibu: {fmt_decimal(malibu_80, 1)} N → {fmt_decimal(malibu_161, 1)} N   ·   "
                  f"GT3: {fmt_decimal(gt3_80, 1)} N → {fmt_decimal(gt3_161, 1)} N",
                  font=cargar_fuente(25, 600), fill=CREMA)
        draw.text((84, 1316), "Cd casi constante en cada auto (variación < 0,5 %).",
                  font=cargar_fuente(25, 600), fill=GRIS)

    draw.text((ANCHO // 2, 1626),
              "Aviso: geometrías simplificadas, no CAD reales · Cd 2D",
              font=cargar_fuente(23, 600), fill=GRIS, anchor="mm")


@lru_cache(maxsize=1)
def _tarjeta_final():
    """Compone la escena 7 (42–45 s): tarjeta final única sobre fondo vino #80001E.

    Sin parámetros. Diseño único Reox Lab: fondo vino, marco dorado,
    logo v2 centrado, «¡Suscríbete!» en dorado, lema en blanco y
    «@reoxlab» en dorado.
    """
    img = Image.new("RGB", (ANCHO, ALTO), VINO)
    d = ImageDraw.Draw(img)
    d.rounded_rectangle((52, 260, 1028, 1540), radius=46, fill=VINO,
                        outline=DORADO, width=4)
    marca = logo_v2(220)
    img.paste(marca, ((ANCHO - marca.width) // 2, 360), marca)
    d.text((ANCHO // 2, 680), "¡Suscríbete!", font=cargar_fuente(68, 700),
           fill=DORADO, anchor="mt")
    d.text((ANCHO // 2, 860), "Ciencia y tecnología", font=cargar_fuente(62, 700),
           fill=BLANCO, anchor="mt")
    d.text((ANCHO // 2, 956), "sin humo", font=cargar_fuente(68, 700),
           fill=BLANCO, anchor="mt")
    d.text((ANCHO // 2, 1180), "@reoxlab", font=cargar_fuente(52, 700),
           fill=DORADO, anchor="mt")
    return img


def construir_veredicto(datos_cd):
    """Calcula el resumen del veredicto a partir de resultados/cd.csv.

    Parámetros: datos_cd (salida de leer_cd). Devuelve un dict con
    las cifras medidas reales (Cd medio por auto, reflujo a 161 km/h,
    fuerzas a 80 y 161 km/h) sin inventar valores.
    """
    cd_medio = {clave: float(np.mean([p[1] for p in datos_cd[clave]])) for clave in ORDEN}
    reflujos = {clave: reflujo_161(datos_cd, clave) for clave in ORDEN}
    sedanes = [c for c in ORDEN if c != "gt3"]
    fx_por_coche = {
        clave: (datos_cd[clave][0][2], datos_cd[clave][-1][2])
        for clave in ORDEN
    }
    return {
        "mejor": min(reflujos, key=reflujos.get),
        "mejor_cd": cd_medio["gt3"],
        "sedanes_cd_min": min(cd_medio[c] for c in sedanes),
        "sedanes_cd_max": max(cd_medio[c] for c in sedanes),
        "cd_medio": cd_medio,
        "reflujo_gt3": reflujos["gt3"],
        "reflujo_sed_min": min(reflujos[c] for c in sedanes),
        "reflujo_sed_max": max(reflujos[c] for c in sedanes),
        "reflujos": reflujos,
        "fx_malibu": fx_por_coche["malibu"],
        "fx_gt3": fx_por_coche["gt3"],
    }


def dibujar_fotograma(t, datos_cd, fondos, datos_lineas, veredicto):
    """Compone un fotograma completo del vídeo en el instante t (0 <= t < 45 s).

    Parámetros: t (segundos), datos_cd (salida de leer_cd), fondos
    (dict de fondos precalculados), datos_lineas (dict clave ->
    .npz de líneas cargado) y veredicto (dict de construir_veredicto).
    Devuelve una Image RGB 1080x1920 siguiendo las 7 escenas del
    esqueleto maestro v1.1.0.
    """
    if t >= 42.0:
        return _tarjeta_final()

    img = Image.new("RGB", (ANCHO, ALTO), CARBON)
    img.paste(capa_cabecera(), (0, 0), capa_cabecera())
    draw = ImageDraw.Draw(img, "RGBA")

    kmh = kmh_en(t)
    paso = indice_paso(kmh)

    if t < 3.0:
        _dibujar_cabecera_escena(draw, "¿Qué auto corta mejor el aire?",
                                 velocidad_txt=f"{kmh:.0f} km/h")
        for clave in ORDEN:
            lineas = list(datos_lineas[clave][f"lineas_{PASOS_KMH[paso]}"])
            dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas)
    elif t < 10.0:
        _dibujar_cabecera_escena(draw, "Estela detrás de cada auto",
                                 velocidad_txt=f"{kmh:.0f} km/h")
        for clave in ORDEN:
            lineas = list(datos_lineas[clave][f"lineas_{PASOS_KMH[paso]}"])
            dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas,
                           resaltar_estela=True)
    elif t < 20.0:
        _dibujar_cabecera_escena(draw, "El viento sube de 80 a 161 km/h",
                                 velocidad_txt=f"{kmh:.0f} km/h")
        for clave in ORDEN:
            lineas = list(datos_lineas[clave][f"lineas_{PASOS_KMH[paso]}"])
            cd = cd_en(datos_cd, clave, kmh)
            dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas,
                           etiqueta_der=f"Cd {fmt_decimal(cd, 2)}")
    elif t < 24.0:
        _dibujar_cabecera_escena(draw, "Núcleo técnico · OpenFOAM 13",
                                 velocidad_txt="161 km/h")
        for clave in ORDEN:
            lineas = list(datos_lineas[clave][f"lineas_{PASOS_KMH[paso]}"])
            dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas)
        _dibujar_nucleo_tecnico(img, draw)
    elif t < 36.0:
        _dibujar_cabecera_escena(draw, "Misma escala a 161 km/h",
                                 velocidad_txt="161 km/h", barra_escala=True)
        for clave in ORDEN:
            lineas = list(datos_lineas[clave][f"lineas_{PASOS_KMH[paso]}"])
            pct = round(reflujo_161(datos_cd, clave) * 100)
            dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas,
                           etiqueta_der=f"Reflujo {pct} %",
                           resaltar_estela=(t >= 28.0),
                           borde_destacado=(t >= 30.0 and clave == "gt3"))
        if t >= 30.0:
            alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
            y_gt3 = H_CABECERA + 3 * alto_franja
            draw.rounded_rectangle([350, y_gt3 + 58, 1052, y_gt3 + 104], radius=14,
                                   fill=(20, 20, 25, 230), outline=DORADO, width=2)
            draw.text((701, y_gt3 + 81),
                      "Estela más limpia: GT3 56 % vs 91–93 % sedanes",
                      font=cargar_fuente(22, 700), fill=DORADO, anchor="mm")
    else:
        _dibujar_cabecera_escena(draw, "Gana el Porsche 911 GT3")
        _dibujar_veredicto(draw, t, datos_cd, veredicto)

    # Limpia cualquier reborde de 1–2 px en el borde inferior de la cuarta franja.
    if t < 36.0:
        draw.rectangle([0, ALTO - H_PIE, ANCHO, ALTO], fill=CARBON)

    return img


def soundtrack(ruta, duracion=DURACION_S):
    """Sintetiza música propia CC0 1.0 (ambiente armónico suave) en WAV mono 48 kHz.

    Parámetros: ruta (Path del WAV de salida) y duracion (segundos,
    por defecto 45). Variante fluida adaptada de pong-ia/render.py:
    ataque suave, armónicos cálidos y envolvente de entrada/salida.
    """
    rate = 48000
    n_muestras = int(round(rate * duracion))
    signal = np.zeros(n_muestras, dtype=np.float64)
    melody = (48, 55, 60, 63, 50, 57, 62, 65, 46, 53, 58, 62, 43, 50, 55, 58)
    t = np.arange(rate * 2, dtype=np.float64) / rate
    for i in range(int(duracion / 0.55) + 2):
        freq = 440.0 * 2.0 ** ((melody[i % len(melody)] - 69) / 12.0)
        env = np.minimum(t * 16.0, 1.0) * np.exp(-2.6 * t) * np.clip((2.0 - t) * 8.0, 0.0, 1.0)
        note = env * (
            np.sin(2.0 * np.pi * freq * t)
            + 0.22 * np.sin(4.0 * np.pi * freq * t)
            + 0.08 * np.sin(6.0 * np.pi * freq * t)
        )
        start = int(rate * 0.55 * i)
        if start >= n_muestras:
            break
        end = min(n_muestras, start + len(note))
        signal[start:end] += 0.12 * note[:end - start]
    fade_in = min(n_muestras, int(rate * 0.6))
    fade_out = min(n_muestras, int(rate * 1.5))
    signal[:fade_in] *= np.linspace(0.0, 1.0, fade_in)
    signal[-fade_out:] *= np.linspace(1.0, 0.0, fade_out)
    pico = float(np.max(np.abs(signal)))
    if pico > 0.85:
        signal *= 0.85 / pico
    pcm = np.clip(np.round(signal * 32767.0), -32768, 32767).astype("<i2")
    with wave.open(str(ruta), "wb") as track:
        track.setparams((1, 2, rate, 0, "NONE", "not compressed"))
        track.writeframes(pcm.tobytes())


def main():
    """Renderiza el vídeo completo de 45,0 s y lo mezcla con música CC0 en ffmpeg.

    Parámetros de línea de comandos: --fps, --duracion y --salida.
    Precalcula los 36 fondos (4 autos x 9 pasos), compone cada
    fotograma, sintetiza la pista CC0 y lo escribe en MP4 (h264 + AAC).
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("--fps", type=int, default=FPS)
    parser.add_argument("--duracion", type=float, default=DURACION_S)
    parser.add_argument("--salida",
                        default=str(REPO / "out" / "aerodinamica-autos-9x16-v110.mp4"))
    args = parser.parse_args()

    datos_cd = leer_cd()
    veredicto = construir_veredicto(datos_cd)
    print(f"veredicto: GT3 Cd {fmt_decimal(veredicto['mejor_cd'], 2)} vs "
          f"sedanes {fmt_decimal(veredicto['sedanes_cd_min'], 2)}–"
          f"{fmt_decimal(veredicto['sedanes_cd_max'], 2)} | "
          f"reflujo {round(veredicto['reflujo_gt3']*100)} % vs "
          f"{round(veredicto['reflujo_sed_min']*100)}–{round(veredicto['reflujo_sed_max']*100)} %")

    fondos = {}
    for clave in ORDEN:
        for paso in range(len(PASOS_KMH)):
            fondos[(clave, paso)] = fondo_franja(clave, paso)
        print(f"fondos listos: {clave}")

    datos_lineas = {}
    for clave in ORDEN:
        ruta_lin = RES / "streamlines" / f"{clave}.npz"
        if not ruta_lin.is_file():
            raise FileNotFoundError(f"Faltan las líneas de corriente medidas: {ruta_lin}")
        datos_lineas[clave] = np.load(ruta_lin, allow_pickle=True)

    salida = Path(args.salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    temporal = salida.with_suffix(".tmp.mp4")

    with tempfile.TemporaryDirectory() as directorio:
        audio = Path(directorio) / "musica-cc0.wav"
        soundtrack(audio, duracion=args.duracion)
        cmd = [
            "ffmpeg", "-y", "-loglevel", "error",
            "-f", "rawvideo", "-pixel_format", "rgb24",
            "-video_size", f"{ANCHO}x{ALTO}", "-framerate", str(args.fps), "-i", "pipe:0",
            "-i", str(audio),
            "-map", "0:v", "-map", "1:a",
            "-c:v", "libx264", "-preset", "medium", "-crf", "20",
            "-pix_fmt", "yuv420p",
            "-c:a", "aac", "-b:a", "128k",
            "-t", f"{args.duracion:.3f}",
            "-movflags", "+faststart", str(temporal),
        ]
        proceso = subprocess.Popen(cmd, stdin=subprocess.PIPE)
        n_frames = int(round(args.duracion * args.fps))
        for i in range(n_frames):
            t = i / args.fps
            frame = dibujar_fotograma(t, datos_cd, fondos, datos_lineas, veredicto)
            proceso.stdin.write(frame.tobytes())
            if i % 150 == 0:
                print(f"fotograma {i}/{n_frames} (t={t:.1f} s)", flush=True)
        proceso.stdin.close()
        proceso.wait()
        if proceso.returncode != 0:
            raise RuntimeError(f"ffmpeg terminó con código {proceso.returncode}")
    temporal.replace(salida)
    print(f"vídeo escrito: {salida}")


if __name__ == "__main__":
    main()
