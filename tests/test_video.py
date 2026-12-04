"""Tests del render del vídeo.

Comprueban que un fotograma compuesto a mitad del vídeo tiene el
tamaño 1080x1920, contiene líneas de corriente visibles (píxeles
brillantes fuera de la silueta del auto) y que el vídeo final
existe con la resolución y duración pedidas (ffprobe).
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "video"))

REPO = Path(__file__).resolve().parents[1]
VIDEO = REPO / "out" / "aerodinamica-autos-9x16.mp4"


def test_fotograma_con_streamlines():
    """Un fotograma a t=25 s muestra líneas de corriente visibles.

    Sin parámetros. Compone el fotograma con los datos reales y
    otro idéntico sin líneas, y compara los píxeles casi blancos
    en las franjas (excluyendo el rectángulo de la silueta del
    auto). La diferencia debe superar 500 píxeles: es la luz que
    aportan las líneas tenues y los cometas. El fondo de color
    por sí solo es igual en ambos fotogramas, así que no puede
    falsear el test.
    """
    import render_video as rv
    datos_cd = rv.leer_cd()
    veredicto = rv.construir_veredicto(datos_cd)
    fondos = {(c, p): rv.fondo_franja(c, p) for c in rv.ORDEN
              for p in range(len(rv.PASOS_KMH))}
    datos_lineas = {c: np.load(REPO / "resultados" / "streamlines" / f"{c}.npz",
                               allow_pickle=True) for c in rv.ORDEN}
    img = rv.dibujar_fotograma(25.0, datos_cd, fondos, datos_lineas, veredicto)
    assert img.size == (1080, 1920)
    vacias = {c: {f"lineas_{k}": np.array([], dtype=object)
                  for k in rv.PASOS_KMH} for c in rv.ORDEN}
    img_sin = rv.dibujar_fotograma(25.0, datos_cd, fondos, vacias, veredicto)

    def brillantes_franjas(imagen):
        """Píxeles casi blancos en las franjas, sin la silueta."""
        arr = np.asarray(imagen).astype(int)
        brillante = (arr[:, :, 0] > 200) & (arr[:, :, 1] > 200) & (arr[:, :, 2] > 200)
        alto_franja = (1920 - rv.H_CABECERA - rv.H_PIE) // 4
        mascara = brillante.copy()
        for k in range(4):
            y0 = rv.H_CABECERA + k * alto_franja
            mascara[y0 + 120:y0 + alto_franja - 40, 650:1080] = False
        return int(mascara.sum())

    diferencia = brillantes_franjas(img) - brillantes_franjas(img_sin)
    assert diferencia > 500, \
        f"las líneas solo aportan {diferencia} píxeles brillantes"


def test_video_final():
    """El vídeo final es 1080x1920 y dura entre 45 y 60 s.

    Sin parámetros. Usa ffprobe sobre out/aerodinamica-autos-9x16.mp4.
    """
    assert VIDEO.exists(), "falta el vídeo final (correr video/render_video.py)"
    salida = subprocess.run(
        ["ffprobe", "-v", "error", "-select_streams", "v:0",
         "-show_entries", "stream=width,height,duration",
         "-of", "csv=p=0", str(VIDEO)],
        capture_output=True, text=True, check=True).stdout.strip()
    ancho, alto, duracion = salida.split(",")
    assert (int(ancho), int(alto)) == (1080, 1920), salida
    assert 45.0 <= float(duracion) <= 60.0, salida
