"""Configuración común de los tests: añade src/ al path de Python.

Sin parámetros. Hace importable el paquete aerodinamica desde los
tests sin instalarlo.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
