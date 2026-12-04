#!/usr/bin/env python3
"""Genera la tarjeta de suscripción final y la añade al vídeo.

Regla permanente de Reox Lab (2026-12-03): todos los vídeos llevan
una tarjeta de suscripción al final, corta, con el lema
«Ciencia y tecnología sin humo» y el nombre de la cuenta
(@reoxlab), solo al final, nunca en medio. Sin voz genérica:
el vídeo sigue sin audio de voz.

Flujo: dibuja un fotograma 1080x1920 con PIL (Montserrat, colores
Reox Lab), crea un segmento de 3 s con ffmpeg y lo concatena al
vídeo principal (50 s) para producir el vídeo final de 53 s.

Uso:
    python3 video/tarjeta_suscripcion.py [entrada] [salida]
Por defecto: out/aerodinamica-autos-9x16.mp4 -> mismo archivo
(se escribe primero a un temporal y luego se mueve).
"""

import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

# Raíz del repo (el padre del directorio que contiene este script).
RAIZ = Path(__file__).resolve().parents[1]
# Directorio de salida del vídeo.
SALIDA_DIR = RAIZ / "out"
# Duración de la tarjeta en segundos.
DURACION_TARJETA = 3
# Ancho y alto del fotograma (vertical 9:16).
ANCHO, ALTO = 1080, 1920

# Colores de marca Reox Lab (RGB).
VINO = (128, 0, 30)
DORADO = (204, 167, 87)
CARBON = (19, 19, 21)
BLANCO = (255, 255, 255)
GRIS = (170, 170, 170)

# Ruta de la fuente Montserrat (variable, instalada en Magi).
FUENTE = Path.home() / ".fonts" / "Montserrat-Variable.ttf"


def cargar_fuente(tamano, peso):
    """Carga la fuente Montserrat con el tamaño y peso pedidos.

    Parámetros: tamano (int, píxeles), peso (int, 400 regular o
    700 negrita; la fuente variable usa el nombre "Bold" para el
    peso 700). Devuelve un objeto ImageFont.
    """
    fuente = ImageFont.truetype(str(FUENTE), tamano)
    if peso >= 700:
        fuente.set_variation_by_name("Bold")
    return fuente


def dibujar_tarjeta(ruta_png):
    """Dibuja el fotograma de la tarjeta y lo guarda como PNG.

    Parámetros: ruta_png (Path, destino del fotograma).
    El diseño: fondo carbón, franja vino arriba, «Suscríbete» en
    dorado, «@reoxlab» en blanco y el lema abajo. Todo en español,
    sin unidades imperiales ni texto en inglés.
    """
    img = Image.new("RGB", (ANCHO, ALTO), CARBON)
    draw = ImageDraw.Draw(img)
    # Franja vino superior.
    draw.rectangle([0, 0, ANCHO, 180], fill=VINO)
    draw.text((60, 48), "REOX LAB", font=cargar_fuente(64, 700),
              fill=BLANCO)
    # Llamada a suscribirse (centro).
    fuente_titulo = cargar_fuente(110, 700)
    texto = "Suscríbete"
    ancho = draw.textlength(texto, font=fuente_titulo)
    draw.text(((ANCHO - ancho) / 2, 700), texto,
              font=fuente_titulo, fill=DORADO)
    # Nombre de la cuenta.
    fuente_cuenta = cargar_fuente(84, 700)
    texto = "@reoxlab"
    ancho = draw.textlength(texto, font=fuente_cuenta)
    draw.text(((ANCHO - ancho) / 2, 860), texto,
              font=fuente_cuenta, fill=BLANCO)
    # Línea divisoria dorada.
    draw.rectangle([ANCHO // 2 - 120, 1020, ANCHO // 2 + 120, 1026],
                   fill=DORADO)
    # Lema.
    fuente_lema = cargar_fuente(44, 400)
    texto = "Ciencia y tecnología sin humo"
    ancho = draw.textlength(texto, font=fuente_lema)
    draw.text(((ANCHO - ancho) / 2, 1080), texto,
              font=fuente_lema, fill=GRIS)
    img.save(ruta_png)
    print("tarjeta:", ruta_png)


def correr_ffmpeg(argumentos):
    """Ejecuta ffmpeg con los argumentos dados y falla si hay error.

    Parámetros: argumentos (lista de str, sin el nombre del
    programa). Imprime el comando para dejar rastro en el log.
    """
    print("ffmpeg", " ".join(argumentos))
    subprocess.run(["ffmpeg", "-y"] + argumentos, check=True)


def anadir_tarjeta(entrada, salida):
    """Añade la tarjeta de 3 s al final del vídeo principal.

    Parámetros: entrada (Path, vídeo principal de 50 s),
    salida (Path, vídeo final de 53 s). Genera el fotograma de
    la tarjeta, un segmento de vídeo de 3 s sin audio y concatena
    ambos con re-codificación (mismo códec, resolución y fps) en
    un archivo temporal, que luego se mueve a la salida.
    """
    tarjeta_png = SALIDA_DIR / "tarjeta-suscripcion.png"
    tarjeta_mp4 = SALIDA_DIR / "tarjeta-suscripcion.mp4"
    lista = SALIDA_DIR / "concat-tarjeta.txt"
    temporal = SALIDA_DIR / "final-con-tarjeta.mp4"
    dibujar_tarjeta(tarjeta_png)
    correr_ffmpeg(["-loop", "1", "-i", str(tarjeta_png),
                   "-t", str(DURACION_TARJETA),
                   "-vf", "format=yuv420p", "-r", "30",
                   "-c:v", "libx264", "-pix_fmt", "yuv420p",
                   str(tarjeta_mp4)])
    lista.write_text(f"file '{entrada.resolve()}'\n"
                     f"file '{tarjeta_mp4.resolve()}'\n",
                     encoding="utf-8")
    correr_ffmpeg(["-f", "concat", "-safe", "0", "-i", str(lista),
                   "-c:v", "libx264", "-crf", "23",
                   "-pix_fmt", "yuv420p", "-r", "30", str(temporal)])
    temporal.replace(salida)
    for resto in (tarjeta_png, tarjeta_mp4, lista):
        resto.unlink(missing_ok=True)
    print("vídeo final:", salida)


def main():
    """Punto de entrada: resuelve entrada/salida y añade la tarjeta.

    Parámetros de línea de comandos: [entrada] [salida], ambos
    opcionales; por defecto el vídeo de out/ se reescribe con la
    tarjeta al final.
    """
    entrada = Path(sys.argv[1]) if len(sys.argv) > 1 else \
        SALIDA_DIR / "aerodinamica-autos-9x16.mp4"
    salida = Path(sys.argv[2]) if len(sys.argv) > 2 else entrada
    anadir_tarjeta(entrada, salida)


if __name__ == "__main__":
    main()
