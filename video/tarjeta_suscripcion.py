#!/usr/bin/env python3
"""Genera la tarjeta de suscripción final única Reox Lab (fondo vino #80001E).

Regla permanente de Reox Lab (2026-12-03): todos los vídeos llevan
una tarjeta de suscripción al final (42–45 s), corta, con fondo
vino #80001E, logo v2 centrado, «¡Suscríbete!» en dorado, el lema
«Ciencia y tecnología sin humo» en blanco y «@reoxlab» en dorado,
solo al final, nunca en medio.

Uso:
    python3 video/tarjeta_suscripcion.py [entrada] [salida]
Nota: render_video.py v1.1.0 ya integra la tarjeta final de 3 s y la
pista de audio CC0 directamente en out/aerodinamica-autos-9x16-v110.mp4.
Este módulo conserva la función dibujar_tarjeta() actualizada al
diseño vino único y permite generar un PNG o anexarla si se invoca.
"""

import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parent))
import render_video as rv

# Raíz del repo (el padre del directorio que contiene este script).
RAIZ = Path(__file__).resolve().parents[1]
# Directorio de salida del vídeo.
SALIDA_DIR = RAIZ / "out"
# Duración de la tarjeta en segundos.
DURACION_TARJETA = 3
# Ancho y alto del fotograma (vertical 9:16).
ANCHO, ALTO = rv.ANCHO, rv.ALTO

# Colores de marca Reox Lab (RGB).
VINO = rv.VINO
DORADO = rv.DORADO
BLANCO = rv.BLANCO


def cargar_fuente(tamano, peso):
    """Carga la fuente Montserrat con el tamaño y peso pedidos.

    Parámetros: tamano (int, píxeles) y peso (int, 400 regular o
    700 negrita). Devuelve un objeto ImageFont.
    """
    return rv.cargar_fuente(tamano, peso)


def dibujar_tarjeta(ruta_png):
    """Dibuja la tarjeta final vino único (#80001E) y la guarda como PNG.

    Parámetros: ruta_png (Path, destino del fotograma). Diseño:
    fondo vino #80001E, marco dorado, logo v2 centrado, «¡Suscríbete!»
    en dorado, lema «Ciencia y tecnología sin humo» en blanco y
    «@reoxlab» en dorado.
    """
    img = rv._tarjeta_final()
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
    """Añade la tarjeta vino de 3 s al final de un vídeo principal de 42 s.

    Parámetros: entrada (Path, vídeo principal de 42 s) y salida
    (Path, vídeo final de 45 s). Genera el fotograma vino, crea el
    segmento de 3 s y lo concatena conservando flujo y pista de audio.
    """
    tarjeta_png = SALIDA_DIR / "tarjeta-suscripcion.png"
    tarjeta_mp4 = SALIDA_DIR / "tarjeta-suscripcion.mp4"
    lista = SALIDA_DIR / "concat-tarjeta.txt"
    temporal = SALIDA_DIR / "final-con-tarjeta.mp4"
    dibujar_tarjeta(tarjeta_png)
    correr_ffmpeg(["-loop", "1", "-i", str(tarjeta_png),
                   "-f", "lavfi", "-i", "anullsrc=channel_layout=mono:sample_rate=48000",
                   "-t", str(DURACION_TARJETA),
                   "-vf", "format=yuv420p", "-r", "30",
                   "-c:v", "libx264", "-pix_fmt", "yuv420p",
                   "-c:a", "aac", "-b:a", "128k", "-shortest",
                   str(tarjeta_mp4)])
    lista.write_text(f"file '{entrada.resolve()}'\n"
                     f"file '{tarjeta_mp4.resolve()}'\n",
                     encoding="utf-8")
    correr_ffmpeg(["-f", "concat", "-safe", "0", "-i", str(lista),
                   "-c:v", "libx264", "-crf", "20",
                   "-pix_fmt", "yuv420p", "-r", "30",
                   "-c:a", "aac", "-b:a", "128k", str(temporal)])
    temporal.replace(salida)
    for resto in (tarjeta_png, tarjeta_mp4, lista):
        resto.unlink(missing_ok=True)
    print("vídeo final:", salida)


def main():
    """Punto de entrada: resuelve entrada/salida y añade la tarjeta.

    Parámetros de línea de comandos: [entrada] [salida], ambos
    opcionales; por defecto toma out/aerodinamica-autos-9x16-v110.mp4.
    """
    entrada = Path(sys.argv[1]) if len(sys.argv) > 1 else \
        SALIDA_DIR / "aerodinamica-autos-9x16-v110.mp4"
    salida = Path(sys.argv[2]) if len(sys.argv) > 2 else entrada
    anadir_tarjeta(entrada, salida)


if __name__ == "__main__":
    main()
