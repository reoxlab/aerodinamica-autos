"""Aerodinámica de autos (Reox Lab): CFD 2D + líneas de corriente."""

from aerodinamica.geometria import COCHES
from aerodinamica.streamlines import trazar_campo
from aerodinamica.fuerzas import coeficiente_arrastre

__all__ = ["COCHES", "trazar_campo", "coeficiente_arrastre"]
