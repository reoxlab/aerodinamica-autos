"""Tests del render del vídeo v1.1.0 (esqueleto maestro 45 s).

Comprueban la presencia de líneas de corriente visibles, el gancho en
movimiento desde t = 0 con logo v2 y pastilla bajo cabecera, el núcleo
técnico real de OpenFOAM en 20–24 s, el veredicto con cifras medidas
(Cd 0,79) en 36–42 s, la tarjeta final vino único solo en los últimos
3 s, la pista de audio CC0 y el archivo MP4 final (1080x1920, 30 fps,
45,0 s exactos, h264 + AAC) mediante ffprobe.
"""

import json
import subprocess
import sys
import wave
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "video"))

REPO = Path(__file__).resolve().parents[1]
VIDEO = REPO / "out" / "aerodinamica-autos-9x16-v110.mp4"


def _cargar_datos_render():
    """Carga datos_cd, veredicto, fondos y streamlines una sola vez."""
    import render_video as rv
    datos_cd = rv.leer_cd()
    veredicto = rv.construir_veredicto(datos_cd)
    fondos = {(c, p): rv.fondo_franja(c, p) for c in rv.ORDEN
              for p in range(len(rv.PASOS_KMH))}
    datos_lineas = {c: np.load(REPO / "resultados" / "streamlines" / f"{c}.npz",
                               allow_pickle=True) for c in rv.ORDEN}
    return rv, datos_cd, veredicto, fondos, datos_lineas


def _fraccion_vino(arr):
    """Devuelve la fracción de píxeles con el color vino #80001E."""
    dist = np.abs(arr.astype(int) - np.array([128, 0, 30]))
    return float(np.all(dist < 8, axis=2).mean())


def test_fotograma_con_streamlines():
    """Un fotograma a t=25 s muestra líneas de corriente visibles.

    Sin parámetros. Compone el fotograma con los datos reales y
    otro idéntico sin líneas, y compara los píxeles casi blancos
    en las franjas (excluyendo el rectángulo de la silueta del
    auto). La diferencia debe superar 500 píxeles: es la luz que
    aportan las líneas tenues y los cometas.
    """
    rv, datos_cd, veredicto, fondos, datos_lineas = _cargar_datos_render()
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


def test_primer_fotograma_en_movimiento():
    """El fotograma 0 muestra la simulación en movimiento, logo v2 y pastilla bajo cabecera.

    Sin parámetros. Comprueba que t = 0 s no es una portada vino estática,
    que las 4 franjas cambian entre t = 0 y t = 0,5 s, que el logo v2 y la
    pastilla bajo cabecera están presentes y que la franja inferior queda libre.
    """
    rv, datos_cd, veredicto, fondos, datos_lineas = _cargar_datos_render()
    f0 = np.asarray(rv.dibujar_fotograma(0.0, datos_cd, fondos, datos_lineas, veredicto))
    f1 = np.asarray(rv.dibujar_fotograma(0.5, datos_cd, fondos, datos_lineas, veredicto))
    assert f0.shape == (1920, 1080, 3)
    assert _fraccion_vino(f0) < 0.05
    # Las franjas de simulación cambian activamente entre t = 0 y t = 0,5 s.
    assert np.any(f0[rv.H_CABECERA:1920 - rv.H_PIE] != f1[rv.H_CABECERA:1920 - rv.H_PIE])
    # Logo v2 gráfico en cabecera y pastilla bajo cabecera (y = 128..176).
    capa = np.asarray(rv.capa_cabecera())
    emblema = capa[36:102, 52:118]
    assert np.count_nonzero(emblema[:, :, 3] > 200) > 1200
    assert np.any(emblema[:, :, 0] > 180)
    pastilla = capa[128:177, 48:424, 3]
    assert np.count_nonzero(pastilla > 200) > 5000
    # Zona segura inferior libre de texto/cabecera.
    assert np.all(f0[1920 - rv.H_PIE:, :] == np.array(rv.CARBON, dtype=np.uint8))


def test_nucleo_tecnico():
    """El núcleo técnico (20–24 s) muestra 1–6 líneas reales del caso OpenFOAM y la malla.

    Sin parámetros. Verifica que las líneas provienen de scripts/generar_casos.py,
    que el fragmento queda fijo entre t = 20,5 y t = 22,5 s y que la simulación
    sigue viva alrededor de la tarjeta.
    """
    rv, datos_cd, veredicto, fondos, datos_lineas = _cargar_datos_render()
    filas = rv.nucleo_openfoam()
    assert 1 <= len(filas) <= 6
    texto_unido = "\n".join(linea for linea, _ in filas)
    src = (REPO / "scripts" / "generar_casos.py").read_text(encoding="utf-8")
    assert "simpleFoam" in texto_unido and "simpleFoam" in src
    assert "kOmegaSST" in texto_unido and "kOmegaSST" in src
    assert "(300 100 1)" in texto_unido and "level (2 2);" in texto_unido

    f20 = np.asarray(rv.dibujar_fotograma(20.5, datos_cd, fondos, datos_lineas, veredicto))
    f22 = np.asarray(rv.dibujar_fotograma(22.5, datos_cd, fondos, datos_lineas, veredicto))
    # La simulación alrededor de la tarjeta sigue en movimiento.
    assert np.any(f20[rv.H_CABECERA:405] != f22[rv.H_CABECERA:405])
    # La zona interior de la tarjeta de código es fija (casi idéntica salvo ligera transparencia).
    assert np.mean(f20[440:1420, 60:1020] == f22[440:1420, 60:1020]) > 0.90


def test_veredicto_cd():
    """El veredicto (36–42 s) usa los valores medidos de Cd (0,79) y reflujo (56 %).

    Sin parámetros. Comprueba los valores calculados desde resultados/cd.csv
    y verifica el render de ambos bloques del veredicto (t = 37,5 y 40,5 s).
    """
    rv, datos_cd, veredicto, fondos, datos_lineas = _cargar_datos_render()
    assert veredicto["mejor"] == "gt3"
    assert veredicto["mejor_cd"] == pytest.approx(0.790, abs=0.005)
    assert veredicto["sedanes_cd_min"] == pytest.approx(1.415, abs=0.005)
    assert veredicto["sedanes_cd_max"] == pytest.approx(1.470, abs=0.005)
    assert veredicto["reflujo_gt3"] == pytest.approx(0.564, abs=0.005)
    assert rv.fmt_decimal(veredicto["mejor_cd"], 2) == "0,79"

    f37 = np.asarray(rv.dibujar_fotograma(37.5, datos_cd, fondos, datos_lineas, veredicto))
    f40 = np.asarray(rv.dibujar_fotograma(40.5, datos_cd, fondos, datos_lineas, veredicto))
    assert f37.shape == (1920, 1080, 3)
    assert f40.shape == (1920, 1080, 3)
    assert np.any(f37 != f40)
    assert _fraccion_vino(f37) < 0.05


def test_tarjeta_final_solo_ultimos_3s():
    """La tarjeta final vino #80001E aparece únicamente en los últimos 3 s (42–45 s).

    Sin parámetros. Verifica que t = 41,9 s no es tarjeta vino y que
    t = 42,0 s y t = 43,5 s tienen fondo vino único e idéntico.
    """
    rv, datos_cd, veredicto, fondos, datos_lineas = _cargar_datos_render()
    antes = np.asarray(rv.dibujar_fotograma(41.9, datos_cd, fondos, datos_lineas, veredicto))
    cierre_ini = np.asarray(rv.dibujar_fotograma(42.0, datos_cd, fondos, datos_lineas, veredicto))
    cierre_med = np.asarray(rv.dibujar_fotograma(43.5, datos_cd, fondos, datos_lineas, veredicto))
    assert _fraccion_vino(antes) < 0.10
    assert _fraccion_vino(cierre_ini) > 0.70
    np.testing.assert_array_equal(cierre_ini, cierre_med)


def test_soundtrack_cc0(tmp_path):
    """La pista CC0 sintetizada dura 45,0 s exactos a 48 kHz mono sin saturar.

    Parámetros: tmp_path (fixture pytest). Genera un WAV y valida
    formato, duración exacta y amplitud.
    """
    import render_video as rv
    ruta = tmp_path / "musica.wav"
    rv.soundtrack(ruta, duracion=45)
    with wave.open(str(ruta), "rb") as archivo:
        assert archivo.getnchannels() == 1
        assert archivo.getsampwidth() == 2
        assert archivo.getframerate() == 48000
        assert archivo.getnframes() == 48000 * 45
        muestras = np.frombuffer(archivo.readframes(archivo.getnframes()), dtype="<i2")
    assert np.max(np.abs(muestras)) > 1000
    assert np.max(np.abs(muestras)) <= 32767


def test_video_final():
    """El vídeo final es 1080x1920, 30 fps, 45,0 s exactos, h264 y con audio.

    Sin parámetros. Inspecciona out/aerodinamica-autos-9x16-v110.mp4 con ffprobe.
    """
    assert VIDEO.is_file(), f"falta el vídeo final ({VIDEO})"
    info = json.loads(subprocess.check_output(
        ["ffprobe", "-v", "error", "-show_streams", "-show_format",
         "-of", "json", str(VIDEO)],
        text=True,
    ))
    video = next((s for s in info["streams"] if s["codec_type"] == "video"), None)
    audio = next((s for s in info["streams"] if s["codec_type"] == "audio"), None)
    assert video is not None, "falta pista de vídeo"
    assert audio is not None, "falta pista de audio"
    assert video["codec_name"] == "h264"
    assert (video["width"], video["height"], video["avg_frame_rate"]) == (1080, 1920, "30/1")
    assert int(video["nb_frames"]) == 1350
    assert float(video["duration"]) == pytest.approx(45.0, abs=0.05)
    assert float(info["format"]["duration"]) == pytest.approx(45.0, abs=0.05)
    assert int(audio["channels"]) >= 1
