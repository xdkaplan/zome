import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from pyzome import Mesh, geometry as G


def icosahedron():
    keys = sorted(G.R_STEPS)
    xyz = G.keys_xyz(keys)
    faces = []
    for i in range(12):
        for j in range(i + 1, 12):
            for k in range(j + 1, 12):
                d = [G.sub(keys[j], keys[i]), G.sub(keys[k], keys[j]),
                     G.sub(keys[i], keys[k])]
                if all(G.STEPS.get(x) == 'B0' for x in d):
                    f = (i, j, k)
                    n = np.cross(xyz[j] - xyz[i], xyz[k] - xyz[i])
                    if float(n @ xyz[i]) < 0:
                        f = (i, k, j)
                    faces.append(f)
    return Mesh(keys, faces)


def test_icosahedron_checks():
    mesh = icosahedron()
    assert len(mesh.faces) == 20
    chk = mesh.checks()
    assert chk["euler"] == 2
    assert chk["bad_edges"] == 0 and chk["bad_vertices"] == 0
    assert len(mesh.edges()) == 30
    assert mesh.self_intersections() == 0


def test_merge_coplanar_square():
    # Two triangles forming a square panel split on a diagonal:
    # perpendicular blue steps b1, b2 give quad 0, b1, b1+b2, b2.
    blues = sorted(G.B_STEPS)
    b1 = blues[0]
    b2 = next(b for b in blues
              if abs(float(G.key_xyz(b1) @ G.key_xyz(b))) < 1e-9)
    keys = [(0,) * 6, b1, G.add(b1, b2), b2]
    mesh = Mesh(keys, [(0, 1, 2), (0, 2, 3)])
    merged = mesh.merged()
    assert len(merged.faces) == 1
    assert len(merged.faces[0]) == 4
    assert sorted(merged.keys) == sorted(keys)


def test_compact_and_struts():
    mesh = icosahedron()
    mesh2 = Mesh(mesh.keys + [(9, 9, 9, 9, 9, 9)], mesh.faces,
                 [(0, 1)])
    compact = mesh2.compact()
    assert len(compact.keys) == 12
    assert compact.struts == [(0, 1)]
