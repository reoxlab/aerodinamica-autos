"""Genera los casos 2D de OpenFOAM 13 (uno por auto y velocidad).

Dominio (plano x-y, rebanada delgada 3D de 0.1 m de espesor): x en
[-5, 13] m con el morro en x = 0, y en [0, 6] m. Malla base
blockMesh de 300 x 100 x 1 (6 cm) y snappyHexMesh con refinamiento
nivel 2 en la superficie del auto (1.5 cm) y nivel 1 en la caja
que cubre el auto y su estela (3 cm). La rebanada es 3D porque
snappyHexMesh rechaza parches `empty` (lo exige la relajación
tras el snap): delante y detrás son parches `patch` con
condición `slip`, así que el flujo es invariante en z (cuasi-2D).
Solver simpleFoam, incompresible, k-omega SST, estacionario,
1500 iteraciones. El Cd usa el promedio de las 3 últimas
escrituras de forces.dat (1300, 1400 y 1500; más estable que un
solo paso frente a la oscilación residual de SIMPLE).

Barrido reducido justificado (véase docs/modelo.md): 3 velocidades
por auto (50, 75 y 100 MPH = 80, 121 y 161 km/h) en lugar de 5:
el Cd es casi independiente de la velocidad y el vídeo interpola
linealmente entre los tres campos resueltos. Son 12 corridas.

Uso:  python3 scripts/generar_casos.py [--solo malibu_80]
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from aerodinamica.geometria import COCHES, ESPESOR_M, escribir_stl

REPO = Path(__file__).resolve().parents[1]
OF = REPO / "openfoam"

# Dominio del túnel en metros: x de entrada a salida, y de suelo a
# techo, z el espesor de la rebanada 2D.
X_MIN, X_MAX = -5.0, 13.0
Y_MAX = 6.0
# Celdas de la malla base (6 cm en x e y, 1 en z).
NX, NY = 300, 100
# Velocidades del barrido: (km/h de etiqueta, m/s exactos).
# 50 MPH = 22.352 m/s, 75 MPH = 33.528 m/s, 100 MPH = 44.704 m/s.
VELOCIDADES = [(80, 22.352), (121, 33.528), (161, 44.704)]
# Iteraciones estacionarias de simpleFoam por caso.
N_ITER = 1500
# Intensidad turbulenta de entrada (1 %) y longitud de mezcla (m).
I_TURB = 0.01
L_MEZCLA = 0.10
# Viscosidad cinemática del aire a 15 °C en m²/s.
NU = 1.48e-5
# Densidad del aire en kg/m³ (la usa el functionObject forces).
RHO = 1.225


def _k_omega(u_inf):
    """Devuelve (k, omega) de entrada para una velocidad dada.

    Parámetros: u_inf (velocidad de corriente libre en m/s).
    Devuelve (k en m²/s², omega en 1/s): k = 1.5 (I U)² y
    omega = sqrt(k) / (Cmu^0.25 * L_MEZCLA) con Cmu = 0.09.
    """
    k = 1.5 * (I_TURB * u_inf) ** 2
    omega = math.sqrt(k) / (0.09 ** 0.25 * L_MEZCLA)
    return k, omega


def _cabecera(objeto, clase="dictionary"):
    """Devuelve la cabecera FoamFile de un diccionario OpenFOAM.

    Parámetros: objeto (nombre del objeto) y clase (clase FoamFile).
    Devuelve el texto de la cabecera.
    """
    return (
        "FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
        f"    class       {clase};\n    object      {objeto};\n}}\n"
    )


def _block_mesh_dict():
    """Devuelve el texto de system/blockMeshDict del túnel 2D.

    Sin parámetros. Malla base de NX x NY x 1 celdas con parches
    inlet, outlet, ground, top y frontAndBack (patch; con slip en
    los campos, porque snappyHexMesh no admite empty).
    """
    return _cabecera("blockMeshDict") + f"""
convertToMeters 1;
vertices
(
    ({X_MIN} 0 0)
    ({X_MAX} 0 0)
    ({X_MAX} {Y_MAX} 0)
    ({X_MIN} {Y_MAX} 0)
    ({X_MIN} 0 {ESPESOR_M})
    ({X_MAX} 0 {ESPESOR_M})
    ({X_MAX} {Y_MAX} {ESPESOR_M})
    ({X_MIN} {Y_MAX} {ESPESOR_M})
);
blocks
(
    hex (0 1 2 3 4 5 6 7) ({NX} {NY} 1) simpleGrading (1 1 1)
);
edges
(
);
boundary
(
    inlet
    {{
        type patch;
        faces
        (
            (0 4 7 3)
        );
    }}
    outlet
    {{
        type patch;
        faces
        (
            (1 2 6 5)
        );
    }}
    ground
    {{
        type wall;
        faces
        (
            (0 1 5 4)
        );
    }}
    top
    {{
        type patch;
        faces
        (
            (3 7 6 2)
        );
    }}
    frontAndBack
    {{
        type patch;
        faces
        (
            (0 3 2 1)
            (4 5 6 7)
        );
    }}
);
mergePatchPairs
(
);
"""


def _snappy_dict(clave):
    """Devuelve el texto de system/snappyHexMeshDict para un auto.

    Parámetros: clave (clave de COCHES). Refinamiento nivel 2 en
    las superficies del STL y en una caja que cubre el auto y su
    estela (hasta 2.5 m detrás), sin capas límite (funciones de
    pared en su lugar). locationInMesh en fluido, arriba a la
    izquierda del dominio.
    """
    p = COCHES[clave]
    L = p["longitud"]
    regiones = "            car\n            {\n                name car;\n            }\n"
    if "aleron_cuerda" in p:
        regiones += "            wing\n            {\n                name wing;\n            }\n"
    sup = "    car\n    {\n        level (2 2);\n    }\n"
    if "aleron_cuerda" in p:
        sup += "    wing\n    {\n        level (2 2);\n    }\n"
    return _cabecera("snappyHexMeshDict") + f"""
castellatedMesh true;
snap true;
addLayers false;
geometry
{{
    car
    {{
        type triSurfaceMesh;
        file "car.stl";
        regions
        {{
{regiones}        }}
    }}
    caja
    {{
        type searchableBox;
        min (-0.5 0 0);
        max ({L + 2.5} 1.8 {ESPESOR_M});
    }}
}};
castellatedMeshControls
{{
    maxLocalCells 200000;
    maxGlobalCells 400000;
    minRefinementCells 10;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 2;
    features
    (
    );
    refinementSurfaces
    {{
{sup}    }}
    resolveFeatureAngle 30;
    refinementRegions
    {{
        caja
        {{
            mode inside;
            levels ((1e15 1));
        }}
    }}
    locationInMesh ({X_MIN + 1} 5.0 {ESPESOR_M / 2});
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 30;
    nRelaxIter 5;
}}
addLayersControls
{{
    relativeSizes true;
    layers
    {{
    }}
    expansionRatio 1.0;
    finalLayerThickness 0.3;
    minThickness 0.1;
    nGrow 0;
}}
meshQualityControls
{{
    maxNonOrtho 65;
    maxBoundarySkewness 20;
    maxInternalSkewness 4;
    maxConcave 80;
    minVol 1e-13;
    minTetQuality 1e-15;
    minArea -1;
    minTwist 0.02;
    minDeterminant 0.001;
    minFaceWeight 0.02;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
}}
writeFlags
(
    scalarLevels
    layerSets
    layerFields
);
mergeTolerance 1e-6;
"""

def _campo(nombre, clase, dimensiones, interno, bordes):
    """Devuelve el texto de un campo de 0/ con sus contornos.

    Parámetros: nombre (nombre del campo), clase (volVectorField o
    volScalarField), dimensiones (texto de dimensions), interno
    (valor de internalField) y bordes (dict parche -> texto de la
    condición). Devuelve el texto completo del fichero.
    """
    texto = _cabecera(nombre, clase)
    texto += f"dimensions      {dimensiones};\n\ninternalField   {interno};\n\nboundaryField\n{{\n"
    for parche, condicion in bordes.items():
        texto += f"    {parche}\n    {{\n{condicion}    }}\n"
    texto += "}\n"
    return texto


def _escribir_campos_0(caso, clave, u_inf):
    """Escribe los campos iniciales de 0/ para un caso.

    Parámetros: caso (directorio del caso), clave (clave de COCHES)
    y u_inf (velocidad de corriente libre en m/s). Escribe U, p, k,
    omega y nut con: entrada de velocidad fija, salida a presión
    cero, noSlip + funciones de pared en suelo y carrocería,
    slip en el techo y delante/detrás. El parche wing solo
    se escribe para el GT3 (es el único con alerón): en los demás
    autos ese parche no existe en la malla y OpenFOAM abortaría
    al leer un contorno para un parche inexistente.
    """
    k_in, omega_in = _k_omega(u_inf)
    parches_pared = ["ground", "car"]
    if "aleron_cuerda" in COCHES[clave]:
        parches_pared.append("wing")
    bordes_u = {
        "inlet": f"        type            fixedValue;\n        value           uniform ({u_inf} 0 0);\n",
        "outlet": "        type            zeroGradient;\n",
        "top": "        type            slip;\n",
        "frontAndBack": "        type            slip;\n",
    }
    bordes_p = {
        "inlet": "        type            zeroGradient;\n",
        "outlet": "        type            fixedValue;\n        value           uniform 0;\n",
        "top": "        type            zeroGradient;\n",
        "frontAndBack": "        type            zeroGradient;\n",
    }
    bordes_k = {
        "inlet": f"        type            fixedValue;\n        value           uniform {k_in:.6g};\n",
        "outlet": "        type            zeroGradient;\n",
        "top": "        type            zeroGradient;\n",
        "frontAndBack": "        type            zeroGradient;\n",
    }
    bordes_omega = {
        "inlet": f"        type            fixedValue;\n        value           uniform {omega_in:.6g};\n",
        "outlet": "        type            zeroGradient;\n",
        "top": "        type            zeroGradient;\n",
        "frontAndBack": "        type            zeroGradient;\n",
    }
    bordes_nut = {
        "inlet": "        type            calculated;\n        value           uniform 0;\n",
        "outlet": "        type            calculated;\n        value           uniform 0;\n",
        "top": "        type            calculated;\n        value           uniform 0;\n",
        "frontAndBack": "        type            calculated;\n        value           uniform 0;\n",
    }
    for parche in parches_pared:
        bordes_u[parche] = "        type            noSlip;\n"
        bordes_p[parche] = "        type            zeroGradient;\n"
        bordes_k[parche] = "        type            kqRWallFunction;\n        value           uniform 0;\n"
        bordes_omega[parche] = "        type            omegaWallFunction;\n        value           uniform 0;\n"
        bordes_nut[parche] = "        type            nutkWallFunction;\n        value           uniform 0;\n"
    cero = caso / "0"
    cero.mkdir(parents=True, exist_ok=True)
    (cero / "U").write_text(_campo("U", "volVectorField", "[0 1 -1 0 0 0 0]",
                                   f"uniform ({u_inf} 0 0)", bordes_u))
    (cero / "p").write_text(_campo("p", "volScalarField", "[0 2 -2 0 0 0 0]",
                                   "uniform 0", bordes_p))
    (cero / "k").write_text(_campo("k", "volScalarField", "[0 2 -2 0 0 0 0]",
                                   f"uniform {k_in:.6g}", bordes_k))
    (cero / "omega").write_text(_campo("omega", "volScalarField", "[0 0 -1 0 0 0 0]",
                                       f"uniform {omega_in:.6g}", bordes_omega))
    (cero / "nut").write_text(_campo("nut", "volScalarField", "[0 2 -1 0 0 0 0]",
                                     "uniform 0", bordes_nut))


def _escribir_constant(caso):
    """Escribe constant/transportProperties y momentumTransport.

    Parámetros: caso (directorio del caso). Aire newtoniano
    incompresible con nu = NU y modelo RAS kOmegaSST. Sin
    parámetros de retorno (escribe los ficheros).
    """
    const = caso / "constant"
    const.mkdir(parents=True, exist_ok=True)
    (const / "transportProperties").write_text(
        _cabecera("transportProperties")
        + "transportModel  Newtonian;\n\n"
        f"nu              [0 2 -1 0 0 0 0] {NU:.6g};\n"
    )
    (const / "momentumTransport").write_text(
        _cabecera("momentumTransport")
        + "simulationType  RAS;\n\nRAS\n{\n    model           kOmegaSST;\n\n"
        "    turbulence      on;\n\n    printCoeffs     on;\n}\n"
    )


def _escribir_system(caso, clave):
    """Escribe system/controlDict, fvSchemes y fvSolution.

    Parámetros: caso (directorio del caso) y clave (clave de
    COCHES). controlDict con simpleFoam, 600 iteraciones, solo el
    último tiempo escrito, y el functionObject forces sobre la
    carrocería (y el alerón si lo hay) cada 50 iteraciones.
    fvSchemes con linearUpwind para U y upwind para k/omega;
    fvSolution con GAMG para p y control de residuos a 1e-5.
    """
    sistema = caso / "system"
    sistema.mkdir(parents=True, exist_ok=True)
    parches = '"car"'
    if "aleron_cuerda" in COCHES[clave]:
        parches = '"car" "wing"'
    (sistema / "controlDict").write_text(
        _cabecera("controlDict")
        + "application     simpleFoam;\n\n"
        "startFrom       startTime;\n\nstartTime       0;\n\n"
        "stopAt          endTime;\n\n"
        f"endTime         {N_ITER};\n\ndeltaT          1;\n\n"
        "writeControl    timeStep;\n\nwriteInterval   1500;\n\n"
        "purgeWrite      0;\n\nwriteFormat     binary;\n\n"
        "writePrecision  10;\n\nwriteCompression off;\n\n"
        "timeFormat      general;\n\nrunTimeModifiable true;\n\n"
        "functions\n{\n"
        "    forces\n    {\n"
        "        type            forces;\n"
        "        libs            (\"libforces.so\");\n"
        "        writeControl    timeStep;\n"
        "        writeInterval   100;\n"
        f"        patches         ({parches});\n"
        "        rho             rhoInf;\n"
        f"        rhoInf          {RHO};\n"
        "        CofR            (2.0 0 0.1);\n"
        "    }\n}\n"
    )
    (sistema / "fvSchemes").write_text(
        _cabecera("fvSchemes")
        + """
ddtSchemes
{
    default         steadyState;
}
gradSchemes
{
    default         Gauss linear;
    grad(U)         Gauss linear;
}
divSchemes
{
    default         none;
    div(phi,U)      Gauss linearUpwind grad(U);
    div(phi,k)      Gauss upwind;
    div(phi,omega)  Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes
{
    default         Gauss linear corrected;
}
interpolationSchemes
{
    default         linear;
}
snGradSchemes
{
    default         corrected;
}
wallDist
{
    method          meshWave;
}
"""
    )
    (sistema / "fvSolution").write_text(
        _cabecera("fvSolution")
        + """
solvers
{
    p
    {
        solver          GAMG;
        tolerance       1e-7;
        relTol          0.01;
        smoother        GaussSeidel;
    }
    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-8;
        relTol          0.1;
    }
}
SIMPLE
{
    nNonOrthogonalCorrectors 0;
    pRefCell        0;
    pRefValue       0;
    residualControl
    {
        p               1e-5;
        U               1e-5;
        "(k|omega)"     1e-5;
    }
}
relaxationFactors
{
    fields
    {
        p               0.3;
    }
    equations
    {
        U               0.7;
        k               0.7;
        omega           0.7;
    }
}
"""
    )


def generar_caso(clave, kmh, u_inf):
    """Genera un caso completo en openfoam/<clave>_<kmh>/.

    Parámetros: clave (clave de COCHES), kmh (etiqueta de velocidad
    en km/h) y u_inf (velocidad en m/s). Escribe el STL en
    constant/triSurface/car.stl, system/ (blockMesh, snappy,
    control, schemes, solution), constant/ y 0/. Devuelve la ruta
    del caso. Borra el caso previo si existe.
    """
    nombre = f"{clave}_{kmh}"
    caso = OF / nombre
    if caso.exists():
        import shutil
        shutil.rmtree(caso)
    (caso / "constant" / "triSurface").mkdir(parents=True)
    (caso / "system").mkdir(parents=True)
    escribir_stl(caso / "constant" / "triSurface" / "car.stl", clave)
    (caso / "system" / "blockMeshDict").write_text(_block_mesh_dict())
    (caso / "system" / "snappyHexMeshDict").write_text(_snappy_dict(clave))
    _escribir_constant(caso)
    _escribir_system(caso, clave)
    _escribir_campos_0(caso, clave, u_inf)
    return caso


def main():
    """Genera todos los casos (o solo el indicado en argv[1]).

    Sin parámetros: genera los 12 casos (4 autos x 3 velocidades)
    e imprime el resumen. Con un argumento, genera solo ese caso
    (nombre tipo malibu_80). Devuelve None.
    """
    solo = sys.argv[1] if len(sys.argv) > 1 else None
    hechos = []
    for clave in COCHES:
        for kmh, u_inf in VELOCIDADES:
            nombre = f"{clave}_{kmh}"
            if solo and solo != nombre:
                continue
            generar_caso(clave, kmh, u_inf)
            hechos.append(nombre)
    for nombre in hechos:
        print("generado:", nombre)
    print(f"total: {len(hechos)} casos en {OF}")


if __name__ == "__main__":
    main()
