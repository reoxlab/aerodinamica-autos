"""Calcula el Cd de cada caso y escribe resultados/cd.csv.

Lee el forces.dat de cada caso resuelto, toma la fuerza de arrastre
del último tiempo y calcula el Cd por unidad de profundidad (véase
src/aerodinamica/fuerzas.py). También calcula la fracción de reflujo
en la estela a partir del campo exportado, como indicador medido
del tamaño de la burbuja de recirculación.

Uso:  python3 scripts/calcular_cd.py
Escribe resultados/cd.csv y resultados/cd_resumen.txt.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from aerodinamica.fuerzas import (buscar_forces_dat, coeficiente_arrastre,
                                  leer_forces_promedio)
from aerodinamica.geometria import COCHES, altura_frontal
from aerodinamica.streamlines import fraccion_reflujo
from scripts.generar_casos import VELOCIDADES

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "resultados"


def calcular_todo():
    """Calcula el Cd y el reflujo de los 12 casos y escribe el CSV.

    Sin parámetros. Devuelve la lista de filas (dicts) con coche,
    kmh, u_inf, fx, cd y reflujo. Los casos sin forces.dat o sin
    campo exportado se saltan con un aviso (no se inventan).
    """
    filas = []
    for clave in COCHES:
        L = COCHES[clave]["longitud"]
        for kmh, u_inf in VELOCIDADES:
            nombre = f"{clave}_{kmh}"
            caso = REPO / "openfoam" / nombre
            if not caso.exists():
                print(f"{nombre}: sin caso, se salta")
                continue
            try:
                _, fx, _ = leer_forces_promedio(buscar_forces_dat(caso))
            except (FileNotFoundError, ValueError) as e:
                print(f"{nombre}: sin fuerzas ({e}), se salta")
                continue
            cd = coeficiente_arrastre(fx, u_inf, altura_frontal(clave))
            reflujo = float("nan")
            npz = RES / "campos" / f"{nombre}.npz"
            if npz.exists():
                d = np.load(npz)
                reflujo = fraccion_reflujo(d["xs"], d["ys"], d["U"], L, L + 2.0)
            filas.append({
                "coche": clave, "kmh": kmh, "u_inf": u_inf,
                "fx_N": fx, "cd": cd, "reflujo": reflujo,
            })
            print(f"{nombre}: Fx={fx:.2f} N  Cd={cd:.3f}  reflujo={reflujo:.3f}")
    return filas


def main():
    """Escribe resultados/cd.csv y el resumen de texto.

    Sin parámetros. Devuelve None. El CSV lleva una fila por caso
    con coche, kmh, u_inf_m_s, fx_N (rebanada de 0.1 m), cd y
    reflujo (fracción de la ventana de estela con Ux < 0).
    """
    filas = calcular_todo()
    RES.mkdir(parents=True, exist_ok=True)
    lineas = ["coche,kmh,u_inf_m_s,fx_N,cd,reflujo"]
    for f in filas:
        lineas.append(f"{f['coche']},{f['kmh']},{f['u_inf']:.3f},"
                      f"{f['fx_N']:.4f},{f['cd']:.4f},{f['reflujo']:.4f}")
    (RES / "cd.csv").write_text("\n".join(lineas) + "\n")
    resumen = []
    for clave in COCHES:
        sub = [f for f in filas if f["coche"] == clave]
        if not sub:
            continue
        cds = [f["cd"] for f in sub]
        resumen.append(
            f"{COCHES[clave]['nombre']}: Cd medio={np.mean(cds):.3f} "
            f"(min {min(cds):.3f}, max {max(cds):.3f}), "
            f"reflujo a 161 km/h={sub[-1]['reflujo']:.3f}")
    (RES / "cd_resumen.txt").write_text("\n".join(resumen) + "\n")
    print("\n".join(resumen))
    print(f"escrito: {RES / 'cd.csv'} ({len(filas)} filas)")


if __name__ == "__main__":
    main()
