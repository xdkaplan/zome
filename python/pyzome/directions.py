"""Zomod/Zomic direction names for exact strut steps.

Every directed strut axis has a name from Will Ackel's Zomod
direction indexing, still used by vZome's Zomic scripting: a shape
letter (P = pentagon/red, T = triangle/yellow, R = rectangle/blue),
an axis index, and a sign. The antipode of an axis is the same index
with the opposite sign. In Zomod script syntax a step is written
shape+index+sign+length, e.g. ``R14+1`` or ``R13-1``; the chart/key
form is sign+index, e.g. ``R+14``. Both forms parse here; the
canonical form returned is the Zomod token with length.

Lengths: Zomod length 1/2/3 is short/medium/long, successive lengths
differing by phi. That maps to pyzome sizes 0/1/2 (size k is phi^k
times size 0), i.e. ``size = length - 1``. Lengths outside 1..3 are
accepted and map to sizes outside 0..2 by the same offset.

Scope: P/T/R only (12/20/30 directed axes). Green diamond (D) axes
and the orange/purple orbits that reuse their indices on the key
chart are not part of the zome spec (see ../../spec/conventions.md),
so they are deliberately not named here rather than half-derived.

Provenance: the index-to-axis mapping is the factual Zomod indexing
as implemented in vZome's Zomic naming convention
(com.vzome.core.zomic.ZomicNamingConvention, mapping arrays into
IcosahedralSymmetry orientations) and documented in the Zomod 1.5.1
manual axis guide. It was extracted as data and reimplemented here;
no vZome code is copied. The table below is in the pyzome (vZome)
frame: R2 is +X, R5 is +Y, R13 is +Z, matching the X/Y/Z labels on
the key chart. Verified against the manual's dodecahedron script,
which walks 20 distinct balls and 30 struts and closes its bottom
pentagon (see tests/test_directions.py).
"""
import re

from . import geometry as _g

# Positive-sense size-0 step key vectors by shape letter and axis
# index. Negative sense is the exact negation.
_POSITIVE = {
    "P": [  # pentagon / red, 6 axes, 12 directed
        (0, 1, 1, 0, 0, 0),    # P0
        (0, 0, 0, 1, 1, 0),    # P1
        (1, 0, 0, 0, 0, 1),    # P2
        (0, 1, -1, 0, 0, 0),   # P3
        (1, 0, 0, 0, 0, -1),   # P4
        (0, 0, 0, 1, -1, 0),   # P5
    ],
    "T": [  # triangle / yellow, 10 axes, 20 directed
        (-1, 1, 0, 1, 0, 0),   # T0
        (1, 0, 1, 0, 1, 0),    # T1
        (0, 1, 0, 0, -1, 1),   # T2
        (0, 1, 0, 0, 1, -1),   # T3
        (1, 0, 1, 0, -1, 0),   # T4
        (1, -1, 0, 1, 0, 0),   # T5
        (0, 0, -1, 1, 0, 1),   # T6
        (1, 0, -1, 0, 1, 0),   # T7
        (1, 0, -1, 0, -1, 0),  # T8
        (0, 0, -1, 1, 0, -1),  # T9
    ],
    "R": [  # rectangle / blue, 15 axes, 30 directed
        (1, 0, 0, 1, -1, 1),   # R0
        (0, 1, -1, 1, 1, 0),   # R1
        (2, 0, 0, 0, 0, 0),    # R2 = +X
        (0, 1, -1, 1, -1, 0),  # R3
        (1, 0, 0, 1, 1, -1),   # R4
        (0, 0, 2, 0, 0, 0),    # R5 = +Y
        (-1, 1, 1, 0, 0, 1),   # R6
        (0, 1, 1, -1, 1, 0),   # R7
        (0, 1, 1, -1, -1, 0),  # R8
        (-1, 1, 1, 0, 0, -1),  # R9
        (-1, 0, 0, 1, 1, -1),  # R10
        (-1, 0, 0, 1, -1, 1),  # R11
        (1, -1, 1, 0, 0, 1),   # R12
        (0, 0, 0, 0, 2, 0),    # R13 = +Z
        (-1, 1, -1, 0, 0, 1),  # R14
    ],
}

SHAPES = tuple(_POSITIVE)
# pyzome colour letter for each Zomod shape letter.
COLOR = {"P": "R", "T": "Y", "R": "B"}

# Signed axis name ("R+10" / "R-10") -> size-0 step key vector.
AXIS_STEPS = {}
for _shape, _steps in _POSITIVE.items():
    for _index, _step in enumerate(_steps):
        AXIS_STEPS[f"{_shape}+{_index}"] = _step
        AXIS_STEPS[f"{_shape}-{_index}"] = _g.neg(_step)

# Size-0 step key vector -> signed axis name.
STEP_NAMES = {step: name for name, step in AXIS_STEPS.items()}

_TOKEN = re.compile(r"^([PTR])(?:(\d+)([+-])(\d+)|([+-])(\d+))$")


def parse_name(name):
    """Parse a Zomod direction name.

    Accepts the script token form ``R14+1`` (shape, index, sign,
    length) and the chart form ``R+14`` (shape, sign, index; length
    defaults to 1). Returns (shape, index, sign, length) with sign
    +1/-1. Raises ValueError on anything else, including D/green
    names, which are out of scope (see module docstring).
    """
    m = _TOKEN.match(name.strip().upper())
    if not m:
        raise ValueError(f"not a Zomod direction name: {name!r}")
    shape = m.group(1)
    if m.group(2) is not None:
        index, sign, length = int(m.group(2)), m.group(3), int(m.group(4))
    else:
        sign, index, length = m.group(5), int(m.group(6)), 1
    if index >= len(_POSITIVE[shape]):
        raise ValueError(
            f"{shape} axis index {index} out of range "
            f"0..{len(_POSITIVE[shape]) - 1}")
    if length < 1:
        raise ValueError(f"Zomod length must be >= 1: {name!r}")
    return shape, index, 1 if sign == "+" else -1, length


def format_name(shape, index, sign, length=1):
    """Canonical Zomod token, e.g. format_name('R', 14, +1) -> 'R14+1'."""
    if shape not in _POSITIVE:
        raise ValueError(f"unknown shape letter: {shape!r}")
    if not 0 <= index < len(_POSITIVE[shape]):
        raise ValueError(f"{shape} axis index {index} out of range")
    if sign not in (1, -1):
        raise ValueError(f"sign must be +1 or -1: {sign!r}")
    if length < 1:
        raise ValueError(f"Zomod length must be >= 1: {length!r}")
    return f"{shape}{index}{'+' if sign > 0 else '-'}{length}"


def antipode(name):
    """The opposite direction: same axis and length, flipped sign."""
    shape, index, sign, length = parse_name(name)
    return format_name(shape, index, -sign, length)


def step_for_name(name, size=None):
    """Exact step key vector for a Zomod direction name.

    Size comes from the name's length (size = length - 1) unless
    ``size`` is given, in which case it must agree with any length
    in the name. Chart-form names (``R+14``) default to size 0.
    """
    shape, index, sign, length = parse_name(name)
    named_size = length - 1
    if size is None:
        size = named_size
    elif size != named_size and _TOKEN.match(name.strip().upper()).group(2):
        raise ValueError(
            f"size {size} disagrees with length {length} in {name!r}")
    step = _POSITIVE[shape][index]
    if sign < 0:
        step = _g.neg(step)
    return _g.scale_phi(step, size)


def name_for_step(step):
    """Canonical Zomod token for an exact step key vector.

    The step may be any size (phi^k times a size-0 axis step); the
    token's length is size + 1. Raises ValueError if the vector is
    not a P/T/R strut step at any size in -2..6.
    """
    step = tuple(step)
    for size in range(-2, 7):
        base = _g.scale_phi(step, -size)
        name = STEP_NAMES.get(base)
        if name is not None:
            if size < 0:
                raise ValueError(
                    f"step {step} is size {size}; Zomod lengths start "
                    "at 1 (size 0)")
            shape, sign, index = name[0], name[1], int(name[2:])
            return format_name(shape, index, 1 if sign == "+" else -1,
                               size + 1)
    raise ValueError(f"not a P/T/R strut step: {step!r}")


def name_between(ka, kb):
    """Zomod token for the directed strut from key ka to key kb."""
    return name_for_step(_g.sub(tuple(kb), tuple(ka)))


def boundary_word(keys, close=True):
    """Zomod tokens around a cycle of keys, in order.

    ``keys`` is a sequence of node keys; consecutive pairs (plus
    last-to-first when ``close``) must each be a strut step. The
    result is the boundary word of the cycle, e.g. the bottom
    pentagon of the manual's dodecahedron is
    ['R14+1', 'R12+1', 'R10+1', 'R13-1', 'R11-1'].
    """
    keys = [tuple(k) for k in keys]
    if len(keys) < 2:
        raise ValueError("boundary word needs at least 2 keys")
    pairs = list(zip(keys, keys[1:]))
    if close:
        pairs.append((keys[-1], keys[0]))
    return [name_between(a, b) for a, b in pairs]
