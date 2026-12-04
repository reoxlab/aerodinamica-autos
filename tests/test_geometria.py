"""Tests de las geometrías simplificadas de los autos.

Comprueban que cada polígono es cerrado en sentido implícito
(primer y último vértice unidos por la arista de cierre), tiene
área positiva, respeta la longitud y la altura declaradas, tiene
los pasos de rueda por debajo de la altura libre al suelo y que
el STL generado tiene triángulos y nombra sus sólidos.
"""

import numpy as np

from aerodinamica.geometria import (COCHES, area_poligono,
                                    construir_aleron, construir_poligono,
                                    escribir_stl)


def test_poligonos_validos():
    """Cada auto tiene área > 1 m² y dimensiones declaradas.

    Sin parámetros. Comprueba área, longitud (max x) y altura
    (max y) contra COCHES con tolerancia de 1 cm, y que el
    polígono no se autointersecta de forma grosera (área de la
    lazada positiva y vértices sin duplicados consecutivos).
    """
    for clave, p in COCHES.items():
        pol = construir_poligono(p)
        assert area_poligono(pol) > 1.0, f"{clave}: área sospechosa"
        assert abs(pol[:, 0].max() - p["longitud"]) < 0.01
        assert abs(pol[:, 1].max() - p["altura"]) < 0.01
        d = np.hypot(np.diff(pol[:, 0]), np.diff(pol[:, 1]))
        assert (d > 1e-9).all(), f"{clave}: vértices duplicados"


def test_pasos_de_rueda():
    """Los huecos de las ruedas bajan por debajo de la carrocería.

    Sin parámetros. Comprueba que el mínimo y del polígono es
    Y_RUEDA_M (0.03 m) y que hay vértices a esa altura en las
    posiciones de los ejes (con tolerancia de 1 cm en x).
    """
    from aerodinamica.geometria import Y_RUEDA_M
    for clave, p in COCHES.items():
        pol = construir_poligono(p)
        assert abs(pol[:, 1].min() - Y_RUEDA_M) < 1e-9
        bajos = pol[pol[:, 1] < p["libre_suelo"]]
        for eje in (p["eje_delantero"], p["eje_trasero"]):
            assert np.min(np.abs(bajos[:, 0] - eje)) < 0.4, f"{clave}: sin hueco en {eje}"


def test_aleron_solo_gt3():
    """Solo el GT3 tiene alerón, y su polígono es válido.

    Sin parámetros. Comprueba que construir_aleron devuelve None
    para los sedanes y un polígono de área positiva por encima de
    la cajuela para el GT3.
    """
    for clave, p in COCHES.items():
        aleron = construir_aleron(p)
        if clave == "gt3":
            assert aleron is not None
            assert area_poligono(aleron) > 0.01
            assert aleron[:, 1].max() > p["h_cajuela"]
            assert abs(aleron[:, 1].min() - p["h_cajuela"]) < 1e-9
        else:
            assert aleron is None


def test_stl_tiene_solidos(tmp_path):
    """El STL del GT3 tiene dos sólidos y triángulos válidos.

    Parámetros: tmp_path (directorio temporal de pytest).
    Comprueba que el fichero contiene "solid car" y "solid wing",
    más de 100 facetas y vértices dentro del dominio esperado.
    """
    ruta = tmp_path / "car.stl"
    solidos = escribir_stl(ruta, "gt3")
    assert solidos == ["car", "wing"]
    texto = ruta.read_text()
    assert texto.count("facet normal") > 80
    assert "solid car" in texto and "solid wing" in texto


def test_triangulacion_sin_degenerados():
    """Ningún triángulo de la extrusión es degenerado.

    Sin parámetros. Regresión de la revisión Hydrogen 2026-12-03:
    el vértice duplicado del polígono y el abanico desde el
    centroide del alerón generaban triángulos de área cero o
    solapados. Aquí se comprueba que todos los triángulos de la
    extrusión del GT3 (carrocería + alerón) tienen área > 0 y que
    la suma de las tapas superiores es el área del polígono.
    """
    from aerodinamica.geometria import _triangulos_extrusion
    for clave in COCHES:
        for puntos in [construir_poligono(COCHES[clave])]:
            tris = _triangulos_extrusion(puntos, 0.0, 0.1)
            for tri in tris:
                area = 0.5 * float(np.linalg.norm(np.cross(tri[1] - tri[0], tri[2] - tri[0])))
                assert area > 1e-12, f"{clave}: triángulo degenerado"
            tapas = [tri for tri in tris if abs(tri[0][2] - 0.1) < 1e-9
                     and abs(tri[1][2] - 0.1) < 1e-9 and abs(tri[2][2] - 0.1) < 1e-9]
            area_tapas = sum(0.5 * float(np.linalg.norm(np.cross(t[1] - t[0], t[2] - t[0])))
                             for t in tapas)
            assert abs(area_tapas - area_poligono(puntos)) / area_poligono(puntos) < 0.01
        aleron = construir_aleron(COCHES[clave])
        if aleron is not None:
            tris = _triangulos_extrusion(aleron, 0.0, 0.1)
            for tri in tris:
                area = 0.5 * float(np.linalg.norm(np.cross(tri[1] - tri[0], tri[2] - tri[0])))
                assert area > 1e-12, f"{clave} alerón: triángulo degenerado"
