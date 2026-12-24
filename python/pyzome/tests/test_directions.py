import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from pyzome import directions as D
from pyzome import geometry as G


def test_counts_and_families():
    # 12/20/30 directed axes, each exactly one name, covering the
    # geometry families exactly.
    assert len(D.AXIS_STEPS) == 62
    assert len(D.STEP_NAMES) == 62
    for shape, color in D.COLOR.items():
        named = {s for n, s in D.AXIS_STEPS.items() if n[0] == shape}
        assert named == G.FAMILIES[color], shape
    assert sum(1 for n in D.AXIS_STEPS if n[0] == "P") == 12
    assert sum(1 for n in D.AXIS_STEPS if n[0] == "T") == 20
    assert sum(1 for n in D.AXIS_STEPS if n[0] == "R") == 30


def test_antipode_and_axes():
    for name, step in D.AXIS_STEPS.items():
        anti = D.antipode(name)
        assert D.step_for_name(anti) == G.neg(step)
        assert D.antipode(anti) == D.format_name(
            *D.parse_name(name)[:3], D.parse_name(name)[3])
    # Chart X/Y/Z labels, in the pyzome (vZome) frame.
    assert D.step_for_name("R2+1") == (2, 0, 0, 0, 0, 0)    # +X, B0
    assert D.step_for_name("R5+1") == (0, 0, 2, 0, 0, 0)    # +Y
    assert D.step_for_name("R13+1") == (0, 0, 0, 0, 2, 0)   # +Z


def test_name_roundtrip_and_sizes():
    # Every directed step at sizes 0..2 round-trips; Zomod length
    # is size + 1 (short/medium/long = sizes 0/1/2).
    for step, label in G.STEPS.items():
        name = D.name_for_step(step)
        shape, index, sign, length = D.parse_name(name)
        assert D.COLOR[shape] == label[0]
        assert length - 1 == int(label[1])
        assert D.step_for_name(name) == step
    # Chart form defaults to length 1 / size 0; explicit size agrees.
    assert D.step_for_name("R+14") == D.step_for_name("R14+1")
    assert D.step_for_name("R+14", size=2) == D.step_for_name("R14+3")
    assert D.name_for_step(G.scale_phi(D.step_for_name("P0+1"), 2)) == "P0+3"
    for bad in ("D00+1", "P6+1", "T10+1", "R15+1", "R14", "X+1", "R14+0"):
        try:
            D.parse_name(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"accepted bad name {bad!r}")
    try:
        D.name_for_step((1, 0, 0, 0, 0, 0))
    except ValueError:
        pass
    else:
        raise AssertionError("accepted non-strut step")


def test_manual_dodecahedron():
    # Zomod 1.5.1 manual dodecahedron script (S = strut, M = move;
    # both advance the current position). Bottom pentagon first.
    bottom = ["R14+1", "R12+1", "R10+1", "R13-1", "R11-1"]
    pos = (0,) * 6
    cycle = [pos]
    for name in bottom:
        pos = G.add(pos, D.step_for_name(name))
        cycle.append(pos)
    assert pos == (0,) * 6  # pentagon closes exactly
    assert D.boundary_word(cycle[:-1]) == bottom

    script = """MT1-2
    SR14+1 SR12+1 SR10+1 SR13-1 SR11-1
    SR3+1 SR7+1 SR9-1 SR2-1
    MR2+1 SR6+1 SR8-1 SR1-1
    MR1+1 SR5+1 SR7-1 SR0-1
    MR0+1 SR9+1 SR6-1 SR4-1
    MR4+1 SR8+1 SR5-1
    MR5+1 SR1+1 SR10-1
    SR0-1 MR0+1 SR13+1
    SR4-1 MR4+1 SR11+1
    SR3-1 MR3+1 SR14-1
    SR2-1 MR2+1 SR12-1"""
    pos = (0,) * 6
    balls, struts = [], []
    for tok in script.split():
        step = D.step_for_name(tok[1:])
        if tok[0] == "S":
            balls.append(pos)
            struts.append(tok[1:])
        pos = G.add(pos, step)
    # A dodecahedron: 20 balls, 30 struts, two edges on each of the
    # fifteen rectangular axes (the manual's own check).
    assert len(struts) == 30
    assert len(set(balls)) == 20
    axes = [D.parse_name(s)[1] for s in struts]
    assert sorted(axes) == sorted(list(range(15)) * 2)
