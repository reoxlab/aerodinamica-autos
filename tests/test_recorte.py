"""Tests del recorte de líneas: ni el sólido ni la franja vecina.

Impiden la regresión del defecto de v0.1.0 (líneas de corriente
cruzando la carrocería y las ruedas en las franjas de los
sedanes): las líneas no entran en el sólido en los datos, y en
los fotogramas renderizados ninguna línea cae sobre la carrocería
ni sobre las ruedas.
"""

import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "video"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from aerodinamica.geometria import (COCHES, RADIO_RUEDA_M,
                                    construir_aleron, construir_poligono)

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados"
PASOS = [80, 90, 100, 110, 121, 131, 141, 151, 161]


def test_recortar_a_ventana_unidad():
    """El recorte a la ventana corta, conserva y descarta como debe.

    Sin parámetros. Una línea dentro queda entera, una fuera no
    deja nada y una que cruza el borde superior deja un tramo que
    termina justo en Y1 (sin salirse de la ventana).
    """
    import render_video as rv

    dentro = np.array([[-1.0, 0.5], [0.0, 1.0], [2.0, 1.5]])
    trozos = rv.recortar_a_ventana(dentro)
    assert len(trozos) == 1
    assert np.allclose(trozos[0], dentro)

    fuera = np.array([[-1.0, 3.0], [2.0, 3.5], [5.0, 3.2]])
    assert rv.recortar_a_ventana(fuera) == []

    cruza = np.array([[-1.0, 2.0], [2.0, 3.5], [6.0, 2.0]])
    trozos = rv.recortar_a_ventana(cruza)
    assert len(trozos) == 2
    for trozo in trozos:
        assert trozo[:, 1].max() <= rv.Y1 + 1e-9
        assert trozo[:, 0].min() >= rv.X0 - 1e-9
        assert trozo[:, 0].max() <= rv.X1 + 1e-9
    assert abs(trozos[0][:, 1].max() - rv.Y1) < 1e-9


def test_quitar_solido_unidad():
    """quitar_solido parte una línea que cruza un cuadrado, en metros.

    Sin parámetros. Una línea horizontal que atraviesa el cuadrado
    unidad queda en dos tramos fuera de él, una línea exterior
    queda entera y una que empieza dentro arranca en el borde.
    """
    from aerodinamica.streamlines import quitar_solido

    cuadrado = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    cruza = np.array([[-1.0, 0.5], [0.0, 0.5], [0.5, 0.5],
                      [1.0, 0.5], [2.0, 0.5]])
    trozos = quitar_solido([cruza], [cuadrado])
    assert len(trozos) == 2
    for trozo in trozos:
        assert trozo[:, 0].max() <= 0.0 + 1e-9 or trozo[:, 0].min() >= 1.0 - 1e-9

    fuera = np.array([[-1.0, 2.0], [0.0, 2.0], [2.0, 2.0]])
    trozos = quitar_solido([fuera], [cuadrado])
    assert len(trozos) == 1
    assert np.allclose(trozos[0], fuera)

    dentro = np.array([[0.5, 0.5], [0.5, 2.0], [0.5, 3.0]])
    trozos = quitar_solido([dentro], [cuadrado])
    assert len(trozos) == 1
    assert trozos[0][0, 1] >= 1.0 - 1e-9


def test_lineas_fuera_del_solido():
    """Ningún vértice de línea cae dentro de la carrocería ni del alerón.

    Sin parámetros. Revisa los 4 autos y los 9 pasos: cada vértice
    fuera de los polígonos del sólido. En v0.1.0 una línea de
    estela del GT3 rozaba el techo ~2 mm por dentro (4-6 vértices).
    """
    from matplotlib.path import Path

    for clave in ("malibu", "corolla", "altima", "gt3"):
        poligonos = [construir_poligono(COCHES[clave])]
        aleron = construir_aleron(COCHES[clave])
        if aleron is not None:
            poligonos.append(aleron)
        d = np.load(RES / "streamlines" / f"{clave}.npz", allow_pickle=True)
        for kmh in PASOS:
            for k, linea in enumerate(d[f"lineas_{kmh}"]):
                for poli in poligonos:
                    dentro = Path(poli).contains_points(linea)
                    assert not dentro.any(), \
                        f"{clave} {kmh} línea {k}: {int(dentro.sum())} vértices dentro del sólido"


def _mascaras_franja(rv, clave):
    """Máscaras de píxeles de la franja de un auto, en el fotograma.

    Parámetros: rv (módulo render_video) y clave (clave de COCHES).
    Devuelve (cuerpo, ruedas, bujes): tres arrays booleanos
    (1920, 1080) con la silueta de la carrocería (+ alerón), los
    discos de las ruedas sin el anillo del borde y los bujes
    dorados. Las máscaras se dibujan con el mismo polígono y el
    mismo _a_px que el render, así que coinciden con lo pintado.
    """
    alto_franja = (rv.ALTO - rv.H_CABECERA - rv.H_PIE) // 4
    idx = rv.ORDEN.index(clave)
    y_franja = rv.H_CABECERA + idx * alto_franja
    escala = rv.ANCHO / (rv.X1 - rv.X0)
    cuerpo_img = Image.new("L", (rv.ANCHO, rv.ALTO), 0)
    dib = ImageDraw.Draw(cuerpo_img)
    poligono = construir_poligono(COCHES[clave])
    dib.polygon([rv._a_px(x, y, y_franja) for x, y in poligono], fill=1)
    aleron = construir_aleron(COCHES[clave])
    if aleron is not None:
        dib.polygon([rv._a_px(x, y, y_franja) for x, y in aleron], fill=1)
    cuerpo = np.asarray(cuerpo_img).astype(bool)
    ruedas_img = Image.new("L", (rv.ANCHO, rv.ALTO), 0)
    dib = ImageDraw.Draw(ruedas_img)
    bujes_img = Image.new("L", (rv.ANCHO, rv.ALTO), 0)
    dib_bujes = ImageDraw.Draw(bujes_img)
    p = COCHES[clave]
    r = int(RADIO_RUEDA_M * escala)
    for eje in (p["eje_delantero"], p["eje_trasero"]):
        cx, cy = rv._a_px(eje, RADIO_RUEDA_M, y_franja)
        dib.ellipse([cx - r + 3, cy - r + 3, cx + r - 3, cy + r - 3], fill=1)
        dib_bujes.ellipse([cx - 14, cy - 14, cx + 14, cy + 14], fill=1)
    ruedas = np.asarray(ruedas_img).astype(bool)
    bujes = np.asarray(bujes_img).astype(bool)
    return cuerpo, ruedas, bujes


def test_fotogramas_sin_lineas_sobre_el_auto():
    """En fotogramas a 10 y 25 s ninguna línea cae sobre el auto.

    Sin parámetros. Compone los fotogramas con los datos reales y
    comprueba por franja: cero píxeles dorados (cometa) dentro de
    la silueta de la carrocería salvo los bujes, y cero píxeles
    blancos o dorados dentro de los discos de las ruedas salvo los
    bujes. En v0.1.0 las líneas altas de la franja de abajo se
    dibujaban sobre la carrocería y las ruedas de la de arriba
    (miles de píxeles dorados dentro de la silueta).
    """
    import render_video as rv

    datos_cd = rv.leer_cd()
    veredicto = rv.construir_veredicto(datos_cd)
    fondos = {(c, p): rv.fondo_franja(c, p) for c in rv.ORDEN
              for p in range(len(rv.PASOS_KMH))}
    datos_lineas = {c: np.load(RES / "streamlines" / f"{c}.npz",
                               allow_pickle=True) for c in rv.ORDEN}
    for t in (10.0, 25.0):
        img = rv.dibujar_fotograma(t, datos_cd, fondos, datos_lineas, veredicto)
        arr = np.asarray(img).astype(int)
        dorado = ((np.abs(arr[:, :, 0] - 204) < 30)
                  & (np.abs(arr[:, :, 1] - 167) < 30)
                  & (np.abs(arr[:, :, 2] - 87) < 30))
        blanco = (arr[:, :, 0] > 200) & (arr[:, :, 1] > 200) & (arr[:, :, 2] > 200)
        for clave in rv.ORDEN:
            cuerpo, ruedas, bujes = _mascaras_franja(rv, clave)
            n_dorado_cuerpo = int((dorado & cuerpo & ~bujes).sum())
            assert n_dorado_cuerpo == 0, \
                f"t={t} s {clave}: {n_dorado_cuerpo} píxeles dorados sobre la carrocería"
            n_linea_ruedas = int(((blanco | dorado) & ruedas & ~bujes).sum())
            assert n_linea_ruedas == 0, \
                f"t={t} s {clave}: {n_linea_ruedas} píxeles de línea sobre las ruedas"
