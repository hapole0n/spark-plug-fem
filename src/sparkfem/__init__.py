"""Axisymmetric finite elements for a spark plug: voltage map, breakdown of the gap, heat of the insulator nose."""

from .geometry import Plug, plug_mesh
from .mesh import Mesh, make_mesh

__all__ = ["Mesh", "Plug", "make_mesh", "plug_mesh"]
__version__ = "1.0.0"
