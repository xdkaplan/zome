import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from pyzome import geometry as G


def test_families_and_lengths():
    assert len(G.R_STEPS) == 12
    assert len(G.Y_STEPS) == 20
    assert len(G.B_STEPS) == 30
    assert len(G.steps_table(1)) == 124
    assert len(G.steps_table(2)) == 186
    assert len(G.STEPS) == 186  # default max_size=2
    for v, t in G.STEPS.items():
        length = float(np.linalg.norm(G.key_xyz(v)))
        assert abs(length - G.LENGTHS[t]) < 1e-9, (t, length)
    assert abs(G.LENGTHS["B0"] - 2.0) < 1e-12
    assert abs(G.LENGTHS["Y0"] - math.sqrt(3.0)) < 1e-12
    assert abs(G.LENGTHS["R0"] - math.sqrt(1.0 + G.PHI ** 2)) < 1e-12


def test_exact_arithmetic():
    for v in G.STEPS:
        assert G.div_phi(G.mul_phi(v)) == v
        assert G.scale_phi(v, 2) == G.mul_phi(G.mul_phi(v))
        assert G.neg(v) in G.STEPS
        assert G.STEPS[G.neg(v)] == G.STEPS[v]


def test_frame_rotation():
    for v in G.STEPS:
        assert G.rotate_q_inverse(G.rotate_q(v)) == v
    # Q is a proper rotation: lengths preserved, xyz maps as (-y,x,z)
    k = (1, 2, 3, 4, 5, 6)
    x, y, z = G.key_xyz(k)
    assert np.allclose(G.key_xyz(G.rotate_q(k)), [-y, x, z])


def test_triangle_types():
    assert len(G.triangle_types(1)) == 15   # 14 up to similarity
    assert len(G.triangle_types(2)) == 32
    named = {tuple(sorted(x.split("-"))) for x in
             ["B0-Y0-Y0", "B0-R1-Y0", "B1-R0-R0", "B1-Y0-Y0", "R0-R1-Y1",
              "B0-B0-B0", "B0-B1-B1", "B0-Y1-Y1", "B1-R1-Y0"]}
    assert named <= set(G.triangle_types(1))


def test_expand_and_cycles():
    nodes = G.expand_nodes([(0,) * 6], steps=1, max_size=1)
    assert len(nodes) == 125  # origin + 124 steps
    cycles = G.panel_cycles(nodes, max_corners=3, max_size=1)
    assert cycles
    for cyc, types in cycles:
        assert len(cyc) == 3 and len(types) == 3


def test_edge_type():
    origin = (0,) * 6
    for v, t in G.STEPS.items():
        assert G.edge_type(origin, v) == t
    assert G.edge_type(origin, (1, 0, 0, 0, 0, 0)) is None
