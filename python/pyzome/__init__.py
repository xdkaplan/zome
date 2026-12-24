"""pyzome: exact Zome geometry, mesh topology, and serialization.

Inside pyzome only zome is spoken: exact keys, struts, panels.
See README.md for conventions (vZome scaling/frame, .mesh.json parity,
strut sizes 0/1/2).
"""
from . import directions, geometry, serialize, topology
from .topology import Mesh

__all__ = ["geometry", "topology", "serialize", "directions", "Mesh"]
__version__ = "0.1.0"
