import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from pyzome import Mesh, serialize
from test_topology import icosahedron

VECTORS = os.path.join(os.path.dirname(__file__), "..", "..", "..",
                       "conformance", "vectors.json")


def test_mesh_json_roundtrip():
    mesh = icosahedron()
    data = serialize.to_mesh_json(mesh)
    assert data["field"] == "golden"
    assert data["vertices"][0][0][2] == 1  # trailing divisor
    back = serialize.from_mesh_json(data)
    assert back.keys == mesh.keys
    assert back.faces == mesh.faces
    assert back.struts == []


def test_conformance_mesh_roundtrip():
    with open(VECTORS) as fh:
        vectors = json.load(fh)
    mesh = serialize.from_mesh_json(vectors["mesh_round_trip"]["mesh_json"])
    assert len(mesh.keys) == 56 and len(mesh.faces) == 79
    chk = mesh.checks()
    assert chk["euler"] == 2 and chk["bad_edges"] == 0
    # legacy -> mesh.json -> back -> legacy: exact key equality
    mesh2 = serialize.from_mesh_json(serialize.to_mesh_json(mesh))
    assert mesh2.keys == mesh.keys and mesh2.faces == mesh.faces
    legacy = serialize.to_legacy(mesh)
    mesh3 = serialize.from_legacy(legacy)
    assert mesh3.keys == mesh.keys and mesh3.faces == mesh.faces


def test_nonintegral_rejected():
    data = {"field": "golden",
            "vertices": [[[1, 0, 2], [0, 0, 1], [0, 0, 1]]],
            "edges": [], "faces": []}
    try:
        serialize.from_mesh_json(data)
    except ValueError:
        return
    raise AssertionError("non-integral vertex accepted")
