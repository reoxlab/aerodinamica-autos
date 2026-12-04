#!/bin/bash
# Corre los casos OpenFOAM 13 del proyecto aerodinamica-autos.
#
# Uso: ./scripts/correr_openfoam.sh [caso]
# Sin argumento corre los 12 casos en orden (4 autos x 3
# velocidades). Cada caso deja sus logs en
# openfoam/<caso>/log.blockMesh, log.snappyHexMesh, log.checkMesh,
# log.simpleFoam y log.writeCellCentres. El entorno de OpenFOAM 13
# se carga explícito en cada invocación (quirk de shells no
# interactivos en Magi). Cualquier paso que falle aborta el script
# con mensaje y código distinto de cero (nada de fallos
# silenciosos: un caso sin malla no se resuelve).
cd "$(dirname "$0")/.."

export HWLOC_COMPONENTS=-gl
. /opt/openfoam13/etc/bashrc

correr_caso() {
    local caso="$1"
    echo "=== $caso ==="
    (cd "openfoam/$caso" && blockMesh > log.blockMesh 2>&1) \
        || { echo "FALLO blockMesh en $caso"; exit 1; }
    (cd "openfoam/$caso" && snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) \
        || { echo "FALLO snappyHexMesh en $caso"; exit 1; }
    (cd "openfoam/$caso" && checkMesh > log.checkMesh 2>&1) \
        || { echo "FALLO checkMesh en $caso"; exit 1; }
    grep -E "Mesh OK|Failed|Number of cells" "openfoam/$caso/log.checkMesh" || true
    (cd "openfoam/$caso" && postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1) \
        || { echo "FALLO writeCellCentres en $caso"; exit 1; }
    (cd "openfoam/$caso" && simpleFoam > log.simpleFoam 2>&1) \
        || { echo "FALLO simpleFoam en $caso"; exit 1; }
    grep -E "Final residual|ExecutionTime" "openfoam/$caso/log.simpleFoam" | tail -4 || true
    echo "$caso: terminado"
}

if [ $# -eq 1 ]; then
    correr_caso "$1"
else
    for d in openfoam/*/; do
        correr_caso "$(basename "$d")"
    done
fi
