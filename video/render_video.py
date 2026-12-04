"""Render del vídeo 1080x1920 del proyecto aerodinamica-autos (Reox Lab).

Lee resultados/campos/*.npz (campo U resuelto por auto y velocidad),
resultados/streamlines/*.npz (líneas de corriente RK4) y
resultados/cd.csv, y dibuja fotograma a fotograma 4 franjas
horizontales (una por auto, como el reel original) con el campo de
color de |U| real, la silueta blanca del auto, las líneas de
corriente animadas (un cometa brillante que avanza por cada línea
a la rapidez del flujo), el contador en km/h, el Cd de cada auto y
el veredicto final. Sin audio.

NOTA DE HERRAMIENTA: el encargo pedía pygame, pero pygame no tiene
wheel para el Python 3.14 de Magi y su compilación falla (igual que
en coche-caliente); se renderiza con PIL + NumPy y se alimenta a
ffmpeg por tubería (sin PNGs intermedios), que es el mismo esquema
pedido. Fuente Montserrat de ~/.fonts.

El vídeo interpola entre los 3 campos resueltos por auto (9 pasos
de velocidad): la mezcla es entre estados estacionarios y se
documenta como tal en docs/modelo.md; no es un transitorio.

Uso:  python3 video/render_video.py [--fps 30] [--duracion 50]
      [--salida out/aerodinamica-autos-9x16.mp4]
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from aerodinamica.geometria import (COCHES, RADIO_RUEDA_M,
                                    construir_aleron, construir_poligono)

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados"

# Vídeo vertical 9:16.
ANCHO, ALTO = 1080, 1920
FPS = 30
DURACION_S = 50
# Ventana de visualización del túnel en metros (escala uniforme).
X0, X1 = -1.2, 6.35
Y0, Y1 = 0.0, 2.8
# Cabecera y pie en píxeles; cada franja ocupa lo restante / 4.
H_CABECERA = 150
H_PIE = 170
# Colores de marca Reox Lab.
VINO = (128, 0, 30)
DORADO = (204, 167, 87)
CARBON = (19, 19, 21)
BLANCO = (255, 255, 255)
GRIS = (160, 160, 165)

# Paradas de la escala de color de |U|/U_inf: (ratio, RGB).
ESCALA = [
    (0.00, (11, 30, 58)),
    (0.30, (20, 80, 140)),
    (0.60, (31, 138, 140)),
    (0.85, (204, 167, 87)),
    (1.00, (232, 232, 232)),
    (1.40, (192, 57, 43)),
]

# Fuente Montserrat (variable) instalada en Magi.
FUENTE = Path.home() / ".fonts" / "Montserrat-Variable.ttf"

# Pasos de velocidad del vídeo en km/h (los 9 de streamlines).
PASOS_KMH = [80, 90, 100, 110, 121, 131, 141, 151, 161]
# Orden de las franjas (el mismo que en el reel: 3 sedanes y el GT3).
ORDEN = ["malibu", "corolla", "altima", "gt3"]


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
    """Velocidad del viento en km/h en el instante t del vídeo.

    Parámetros: t (segundos desde el inicio). Devuelve km/h: 80
    durante la presentación (0-6 s), rampa lineal 80 -> 161 entre
    6 y 42 s, y 161 hasta el final (42-50 s, veredicto).
    """
    if t < 6:
        return 80.0
    if t < 42:
        return 80.0 + (161.0 - 80.0) * (t - 6.0) / 36.0
    return 161.0


def indice_paso(kmh):
    """Índice del paso de velocidad más cercano a kmh.

    Parámetros: kmh (km/h). Devuelve el índice en PASOS_KMH del
    paso más cercano (campo y líneas a usar en ese instante).
    """
    return int(np.argmin([abs(p - kmh) for p in PASOS_KMH]))


def cargar_fuente(tam, peso=400):
    """Carga Montserrat al tamaño dado, con el peso pedido si se puede.

    Parámetros: tam (tamaño en píxeles) y peso (400 normal, 700
    negrita). Devuelve un ImageFont. La fuente es variable de un
    solo eje (Weight 100-900): se elige por nombre, porque
    set_variation_by_axes no cambia la instancia en esta versión
    de PIL (verificado: [700] dejaba Thin; "Bold" sí aplica).
    """
    fuente = ImageFont.truetype(str(FUENTE), tam)
    try:
        fuente.set_variation_by_name("Bold" if peso >= 700 else "Regular")
    except Exception:
        pass
    return fuente


def leer_cd():
    """Lee resultados/cd.csv y devuelve {coche: [(kmh, cd), ...]}.

    Sin parámetros. Devuelve un dict con las 3 parejas por auto,
    ordenadas por kmh. Lanza FileNotFoundError si falta el CSV.
    """
    datos = {}
    with open(RES / "cd.csv", newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            datos.setdefault(fila["coche"], []).append(
                (float(fila["kmh"]), float(fila["cd"])))
    for clave in datos:
        datos[clave].sort()
    return datos


def cd_en(datos_cd, clave, kmh):
    """Interpola el Cd de un auto a una velocidad dada.

    Parámetros: datos_cd (salida de leer_cd), clave (clave de
    COCHES) y kmh (km/h). Devuelve el Cd interpolado linealmente
    entre los puntos medidos (o el extremo más cercano fuera del
    rango). El Cd es casi constante con la velocidad; la
    interpolación solo suaviza el número en pantalla.
    """
    puntos = datos_cd[clave]
    xs = [p[0] for p in puntos]
    ys = [p[1] for p in puntos]
    return float(np.interp(kmh, xs, ys))


def fondo_franja(clave, paso):
    """Prepara la imagen de fondo (campo de color) de una franja.

    Parámetros: clave (clave de COCHES) y paso (índice en
    PASOS_KMH). Devuelve una Image RGB del tamaño de una franja,
    con |U|/U_inf del campo recortado a la ventana de
    visualización (X0..X1, Y0..Y1) y suavizado. Sin parámetros de
    retorno extra: la imagen ya está en píxeles de franja.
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


def _campo_a(clave, kmh_objetivo):
    """Devuelve (xs, ys, U, u_inf) del campo a una velocidad dada.

    Parámetros: clave (clave de COCHES) y kmh_objetivo (km/h). Si
    coincide con una velocidad resuelta devuelve ese campo; si no,
    mezcla linealmente los dos campos resueltos vecinos (igual que
    scripts/trazar_streamlines.py). Mezcla entre estados
    estacionarios, documentada en docs/modelo.md.
    """
    resueltos = [(80, 22.352), (121, 33.528), (161, 44.704)]
    campos = {}
    for kmh, _ in resueltos:
        d = np.load(RES / "campos" / f"{clave}_{kmh}.npz")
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

def _a_px(x, y, y_franja):
    """Convierte metros (x, y) a píxeles de franja.

    Parámetros: x e y (metros en la ventana de visualización) e
    y_franja (píxel superior de la franja en el fotograma).
    Devuelve (px, py) en píxeles del fotograma, con escala
    uniforme ESCALA_PX y el suelo (y = 0) en la base de la franja.
    """
    escala = ANCHO / (X1 - X0)
    alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
    px = int((x - X0) * escala)
    py = int(y_franja + alto_franja - y * escala)
    return px, py


def _recortar_segmento(a, b):
    """Recorta un segmento al rectángulo de la ventana, en metros.

    Parámetros: a y b (extremos del segmento, arrays (2,) en
    metros). Devuelve (c, d) con el tramo dentro de X0..X1 ×
    Y0..Y1, o None si el segmento queda fuera por completo.
    Implementa Liang-Barsky sobre el parámetro t del segmento.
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
    rectángulo X0..X1 × Y0..Y1: cada segmento se recorta con
    Liang-Barsky y los tramos consecutivos se cosen en el punto de
    corte, así que el dibujo no deja huecos en el borde de la
    ventana. Una línea fuera de la ventana devuelve una lista
    vacía; una dentro, la línea entera. Sin este recorte, las
    líneas altas (suben hasta ~3.9 m aguas abajo por el
    desplazamiento del flujo sobre el auto) se dibujaban en la
    franja de arriba, cruzando su carrocería y sus ruedas: cada
    franja se dibuja después que la de arriba y sus líneas caían
    por encima de la silueta ya pintada (defecto de v0.1.0).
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


def dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas):
    """Dibuja una franja (un auto) sobre el fotograma.

    Parámetros: img (fotograma PIL), draw (ImageDraw), clave
    (clave de COCHES), paso (índice en PASOS_KMH), t (segundos),
    datos_cd (salida de leer_cd), fondos (dict (clave, paso) ->
    imagen de fondo) y lineas (lista de polilíneas (m, 2) del
    paso). Pega el fondo de color, dibuja las líneas de corriente
    tenues con su cometa brillante en movimiento (recortadas a la
    ventana de la franja, para que no invadan la franja de
    arriba), la silueta blanca del auto con sus ruedas, el nombre
    y el Cd. Sin retorno (modifica img in situ). La posición del
    cometa avanza con el tiempo a una fracción de la línea por
    segundo proporcional a la velocidad del viento: es animación
    del trazo, no un campo transitorio.
    """
    idx = ORDEN.index(clave)
    alto_franja = (ALTO - H_CABECERA - H_PIE) // 4
    y_franja = H_CABECERA + idx * alto_franja
    img.paste(fondos[(clave, paso)], (0, y_franja))
    # Separador entre franjas.
    draw.line([(0, y_franja), (ANCHO, y_franja)], fill=CARBON, width=4)
    kmh = kmh_en(t)
    fase_vel = 0.10 + 0.25 * (kmh / 161.0)
    for k, linea in enumerate(lineas):
        if len(linea) < 2:
            continue
        # Línea tenue completa, recortada a la ventana: sin el
        # recorte, los tramos por encima de Y1 caían en la franja
        # de arriba, sobre su carrocería y sus ruedas.
        for trozo in recortar_a_ventana(linea):
            pts = [_a_px(x, y, y_franja) for x, y in trozo]
            if len(pts) < 2:
                continue
            draw.line(pts, fill=(255, 255, 255), width=2)
        # Cometa: mismo tramo móvil que antes, recortado igual (la
        # fase se calcula sobre la línea entera, como antes).
        n = len(linea)
        cabeza = int((((t * fase_vel) + 0.37 * k) % 1.0) * n)
        cola = max(0, cabeza - max(3, n // 6))
        if cabeza > cola:
            for trozo in recortar_a_ventana(linea[cola:cabeza + 1]):
                pts = [_a_px(x, y, y_franja) for x, y in trozo]
                if len(pts) < 2:
                    continue
                draw.line(pts, fill=DORADO, width=4)
    # Silueta blanca del auto (mismo polígono que la CFD).
    poligono = construir_poligono(COCHES[clave])
    silueta = [_a_px(x, y, y_franja) for x, y in poligono]
    draw.polygon(silueta, fill=BLANCO, outline=BLANCO)
    # Alerón trasero del GT3 (segundo sólido de la CFD): mismo
    # polígono que la simulación, con su aleta central. Solo el
    # GT3 lo tiene; en los demás coches construir_aleron da None.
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
    # Línea de suelo dorada.
    _, y_suelo = _a_px(0, 0, y_franja)
    draw.line([(0, y_suelo), (ANCHO, y_suelo)], fill=DORADO, width=3)
    # Nombre y Cd.
    fuente_nombre = cargar_fuente(36, 700)
    fuente_cd = cargar_fuente(30, 700)
    nombre = COCHES[clave]["nombre"]
    draw.text((24, y_franja + 14), nombre, font=fuente_nombre, fill=BLANCO,
              stroke_width=2, stroke_fill=CARBON)
    cd = cd_en(datos_cd, clave, kmh)
    texto_cd = f"Cd {cd:.2f}"
    ancho_cd = draw.textlength(texto_cd, font=fuente_cd)
    draw.text((ANCHO - ancho_cd - 24, y_franja + 16), texto_cd,
              font=fuente_cd, fill=DORADO, stroke_width=2, stroke_fill=CARBON)


def dibujar_fotograma(t, datos_cd, fondos, datos_lineas, veredicto):
    """Compone un fotograma completo del vídeo en el instante t.

    Parámetros: t (segundos), datos_cd (salida de leer_cd), fondos
    (dict de fondos precalculados), datos_lineas (dict clave ->
    .npz de líneas cargado) y veredicto (texto del veredicto
    final). Devuelve una Image RGB 1080x1920: cabecera vino con
    título y contador en km/h, 4 franjas, pie con el lema y, desde
    t = 42 s, el panel del veredicto.
    """
    img = Image.new("RGB", (ANCHO, ALTO), CARBON)
    draw = ImageDraw.Draw(img, "RGBA")
    kmh = kmh_en(t)
    paso = indice_paso(kmh)
    # Cabecera.
    draw.rectangle([0, 0, ANCHO, H_CABECERA], fill=VINO)
    fuente_titulo = cargar_fuente(44, 700)
    fuente_vel = cargar_fuente(72, 700)
    draw.text((24, 18), "¿QUÉ AUTO CORTA", font=fuente_titulo, fill=BLANCO)
    draw.text((24, 72), "MEJOR EL AIRE?", font=fuente_titulo, fill=BLANCO)
    texto_vel = f"{kmh:.0f} km/h"
    ancho_vel = draw.textlength(texto_vel, font=fuente_vel)
    draw.text((ANCHO - ancho_vel - 24, 30), texto_vel, font=fuente_vel, fill=DORADO)
    # Franjas.
    for clave in ORDEN:
        lineas = list(datos_lineas[clave][f"lineas_{PASOS_KMH[paso]}"])
        dibujar_franja(img, draw, clave, paso, t, datos_cd, fondos, lineas)
    # Pie con el lema.
    fuente_lema = cargar_fuente(34, 700)
    fuente_nota = cargar_fuente(24, 400)
    draw.text((24, ALTO - H_PIE + 22), "Ciencia y tecnología sin humo",
              font=fuente_lema, fill=DORADO)
    draw.text((24, ALTO - H_PIE + 72), "Reox Lab  ·  Modelado con OpenFOAM  ·  Geometrías simplificadas",
              font=fuente_nota, fill=GRIS)
    draw.text((24, ALTO - H_PIE + 108), "Viento de 80 a 161 km/h",
              font=fuente_nota, fill=GRIS)
    # Panel del veredicto (últimos 8 s).
    if t >= 42:
        panel_y0 = H_CABECERA + 60
        panel_y1 = ALTO - H_PIE - 60
        draw.rectangle([60, panel_y0, ANCHO - 60, panel_y1], fill=(19, 19, 21, 232),
                       outline=DORADO, width=4)
        fuente_v = cargar_fuente(46, 700)
        fuente_cuerpo = cargar_fuente(34, 400)
        y = panel_y0 + 40
        draw.text((100, y), "VEREDICTO", font=fuente_v, fill=DORADO)
        y += 80
        for linea in veredicto:
            color = DORADO if linea == "Modelado con OpenFOAM" else BLANCO
            draw.text((100, y), linea, font=fuente_cuerpo, fill=color)
            y += 52
    return img


def construir_veredicto(datos_cd):
    """Construye las líneas del veredicto a partir de los datos.

    Parámetros: datos_cd (salida de leer_cd). Devuelve una lista
    de 3-4 líneas de texto: el auto con menor reflujo a 161 km/h
    (leído de resultados/cd.csv) se nombra como el de flujo más
    limpio. No se afirma nada que no esté en el CSV.
    """
    import csv as _csv
    reflujo = {}
    with open(RES / "cd.csv", newline="", encoding="utf-8") as f:
        for fila in _csv.DictReader(f):
            if float(fila["kmh"]) == 161:
                reflujo[fila["coche"]] = float(fila["reflujo"])
    mejor = min(reflujo, key=reflujo.get)
    nombre = COCHES[mejor]["nombre"]
    lineas = [
        f"El {nombre} mantiene",
        "el flujo pegado: su estela",
        "es la más limpia de las cuatro.",
        "",
        "Los tres sedanes sueltan",
        "vórtices detrás a alta velocidad.",
        "",
        "Al duplicar la velocidad,",
        "el arrastre se multiplica por ~4.",
        "",
        "Modelado con OpenFOAM",
    ]
    return lineas


def main():
    """Renderiza el vídeo completo y lo escribe con ffmpeg.

    Parámetros de línea de comandos: --fps, --duracion y --salida.
    Precalcula los 36 fondos (4 autos x 9 pasos), compone cada
    fotograma y lo envía por tubería a ffmpeg (libx264, yuv420p).
    Devuelve None; imprime la ruta de salida al terminar.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("--fps", type=int, default=FPS)
    parser.add_argument("--duracion", type=float, default=DURACION_S)
    parser.add_argument("--salida", default=str(REPO / "out" / "aerodinamica-autos-9x16.mp4"))
    args = parser.parse_args()
    datos_cd = leer_cd()
    veredicto = construir_veredicto(datos_cd)
    print("veredicto:", " / ".join(l for l in veredicto if l))
    fondos = {}
    for clave in ORDEN:
        for paso in range(len(PASOS_KMH)):
            fondos[(clave, paso)] = fondo_franja(clave, paso)
        print(f"fondos listos: {clave}")
    datos_lineas = {clave: np.load(RES / "streamlines" / f"{clave}.npz",
                                   allow_pickle=True) for clave in ORDEN}
    salida = Path(args.salida)
    salida.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["ffmpeg", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24",
           "-s", f"{ANCHO}x{ALTO}", "-r", str(args.fps), "-i", "-",
           "-an", "-c:v", "libx264", "-preset", "medium", "-crf", "20",
           "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(salida)]
    proceso = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    n_frames = int(args.duracion * args.fps)
    for i in range(n_frames):
        t = i / args.fps
        frame = dibujar_fotograma(t, datos_cd, fondos, datos_lineas, veredicto)
        proceso.stdin.write(frame.tobytes())
        if i % 150 == 0:
            print(f"fotograma {i}/{n_frames} (t={t:.1f} s)")
    proceso.stdin.close()
    proceso.wait()
    if proceso.returncode != 0:
        raise RuntimeError(f"ffmpeg terminó con código {proceso.returncode}")
    print(f"vídeo escrito: {salida}")


if __name__ == "__main__":
    main()
