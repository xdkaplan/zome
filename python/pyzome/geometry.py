"""pyzome geometry: exact Zome arithmetic in the golden field.

Conventions (vZome parity, adopted 2026-12-23):
  - A node key is 6 ints (p1,q1,p2,q2,p3,q3); coordinate i is exactly
    p_i + q_i*phi. No scale prefactor: blue B0 = 2, yellow Y0 = sqrt(3),
    red R0 = sqrt(1+phi^2) ~= 1.902. (The legacy solver multiplied by
    a ~= 0.52573 so red = 1; keys are identical, xyz rescale by 1/a.)
  - Frame is the vZome frame. Legacy solver keys map here by the proper
    rotation Q(x,y,z) = (-y,x,z), applied exactly on keys
    (see rotate_q / rotate_q_inverse). Step families below are the
    legacy families under Q, so lengths and relative chirality are
    unchanged; corrected yellow (2026-12-22) is preserved.
  - Strut sizes: size k is phi^k times size 0. The panel alphabet is
    similarity-compressed (see ../../spec/conventions.md): scaled copies are
    implied, so max_size is a parameter. Default max_size=2 gives
    186 directed steps (62 axes x sizes 0/1/2); max_size=1 gives the
    legacy 124.
The module is dense: a usable node class is a seed set plus a bounded
number of strut steps, never "all module points near the target".
"""
import itertools
import math

import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0
ZERO, ONE, PHIC, INV = (0, 0), (1, 0), (0, 1), (-1, 1)  # 0, 1, phi, 1/phi
DEFAULT_MAX_SIZE = 2


def key_xyz(key):
    """Exact key -> float xyz in raw golden-field units."""
    return np.array([key[2 * i] + key[2 * i + 1] * PHI for i in range(3)])


def keys_xyz(keys):
    return np.array([key_xyz(k) for k in keys], dtype=float)


def add(k, v):
    return tuple(k[i] + v[i] for i in range(6))


def sub(u, v):
    return tuple(u[i] - v[i] for i in range(6))


def neg(v):
    return tuple(-x for x in v)


def mul_phi(v):
    out = []
    for i in range(3):
        p, q = v[2 * i], v[2 * i + 1]
        out += [q, p + q]
    return tuple(out)


def div_phi(v):
    out = []
    for i in range(3):
        p, q = v[2 * i], v[2 * i + 1]
        out += [q - p, p]
    return tuple(out)


def scale_phi(v, k):
    """v * phi^k for integer k (may be negative)."""
    for _ in range(abs(k)):
        v = mul_phi(v) if k > 0 else div_phi(v)
    return v


def rotate_q(key):
    """Legacy solver frame -> vZome frame: Q(x,y,z) = (-y,x,z), exact."""
    x, y, z = key[0:2], key[2:4], key[4:6]
    return (-y[0], -y[1], x[0], x[1], z[0], z[1])


def rotate_q_inverse(key):
    """vZome frame -> legacy solver frame."""
    x, y, z = key[0:2], key[2:4], key[4:6]
    return (y[0], y[1], -x[0], -x[1], z[0], z[1])


def _vec(comps):
    out = []
    for c in comps:
        out += list(c)
    return tuple(out)


def _signed(c, s):
    return (s * c[0], s * c[1])


def _cyclic(comps):
    return [comps, (comps[1], comps[2], comps[0]), (comps[2], comps[0], comps[1])]


def _family(comps):
    """All sign variants of cyclic permutations; ZERO stays unsigned."""
    out = set()
    nz = [c for c in comps if c != ZERO]
    for perm in _cyclic(comps):
        for signs in itertools.product((1, -1), repeat=len(nz)):
            it = iter(signs)
            out.add(_vec([ZERO if c == ZERO else _signed(c, next(it))
                          for c in perm]))
    return out


def _b_steps(r_steps):
    out = set()
    for u in r_steps:
        for v in r_steps:
            if abs(float(key_xyz(u) @ key_xyz(v)) - PHI) < 1e-9:
                out.add(div_phi(add(u, v)))
    return out


# Legacy-frame families, then rotated into the vZome frame.
_R = _family((ZERO, ONE, PHIC))                       # 12, length sqrt(1+phi^2)
_Y = _family((ZERO, PHIC, INV)) | {                   # corrected Y, 20, length sqrt(3)
    _vec([_signed(ONE, s) for s in signs])
    for signs in itertools.product((1, -1), repeat=3)
}
_B = _b_steps(_R)                                     # 30, length 2

R_STEPS = {rotate_q(v) for v in _R}
Y_STEPS = {rotate_q(v) for v in _Y}
B_STEPS = {rotate_q(v) for v in _B}
FAMILIES = {"R": R_STEPS, "Y": Y_STEPS, "B": B_STEPS}

BASE_LENGTHS = {"R": math.sqrt(1.0 + PHI ** 2), "Y": math.sqrt(3.0), "B": 2.0}


def steps_table(max_size=DEFAULT_MAX_SIZE):
    """Directed step key-vector -> type label ('R0'..'B2'), sizes 0..max_size."""
    table = {}
    for color, fam in FAMILIES.items():
        for v in fam:
            for k in range(max_size + 1):
                table[scale_phi(v, k)] = f"{color}{k}"
    return table


def lengths(max_size=DEFAULT_MAX_SIZE):
    return {f"{c}{k}": PHI ** k * BASE_LENGTHS[c]
            for c in "RYB" for k in range(max_size + 1)}


STEPS = steps_table()
LENGTHS = lengths()


def edge_type(ka, kb, max_size=DEFAULT_MAX_SIZE):
    """Strut type between two keys, or None if not a strut at these sizes."""
    table = STEPS if max_size == DEFAULT_MAX_SIZE else steps_table(max_size)
    d = sub(tuple(kb), tuple(ka))
    return table.get(d) or table.get(neg(d))


def expand_nodes(seed_keys, steps=1, max_size=DEFAULT_MAX_SIZE):
    """Seed keys plus `steps` strut steps. Returns sorted key list."""
    seen = set(seed_keys)
    frontier = list(seen)
    step_list = list(steps_table(max_size))
    for _ in range(steps):
        new = []
        for k in frontier:
            for s in step_list:
                nk = add(k, s)
                if nk not in seen:
                    seen.add(nk)
                    new.append(nk)
        frontier = new
    return sorted(seen)


def panel_cycles(node_keys, max_corners=4, max_size=DEFAULT_MAX_SIZE):
    """All triangle/quad cycles in the strut graph on node_keys.

    Returns list of (corner_keys_tuple, edge_types_tuple) with corners in
    cycle order. Quads must be planar and strictly convex in their plane.
    Enumerates geometric cycles (reducible quads included; they are
    acceptable panels, merely absent from the compressed alphabet).
    """
    table = steps_table(max_size)
    index = {k: i for i, k in enumerate(node_keys)}
    xyz = {k: key_xyz(k) for k in node_keys}
    nbrs = {}
    for k in node_keys:
        lst = []
        for s, t in table.items():
            nk = add(k, s)
            if nk in index:
                lst.append((nk, t))
        nbrs[k] = lst
    out, seen = [], set()
    for k0 in node_keys:
        for k1, t01 in nbrs[k0]:
            if index[k1] <= index[k0]:
                continue
            for k2, t12 in nbrs[k1]:
                if index[k2] <= index[k0] or k2 == k1:
                    continue
                d = sub(k0, k2)
                if d in table:
                    cyc = (k0, k1, k2)
                    if cyc not in seen:
                        seen.add(cyc)
                        out.append((cyc, (t01, t12, table[d])))
                if max_corners < 4:
                    continue
                for k3, t23 in nbrs[k2]:
                    if k3 in (k0, k1, k2) or index[k3] <= index[k0]:
                        continue
                    d30 = sub(k0, k3)
                    if d30 not in table:
                        continue
                    pts = [xyz[k] for k in (k0, k1, k2, k3)]
                    vol = float(np.dot(pts[1] - pts[0],
                                       np.cross(pts[2] - pts[0], pts[3] - pts[0])))
                    if abs(vol) > 1e-9:
                        continue
                    crosses = []
                    for i in range(4):
                        e1 = pts[(i + 1) % 4] - pts[i]
                        e2 = pts[(i + 2) % 4] - pts[(i + 1) % 4]
                        crosses.append(np.cross(e1, e2))
                    if any(float(crosses[0] @ c) <= 1e-12 for c in crosses[1:]):
                        continue
                    cyc = (k0, k1, k2, k3)
                    if cyc not in seen:
                        seen.add(cyc)
                        out.append((cyc, (t01, t12, t23, table[d30])))
    return out


def triangle_types(max_size=1):
    """Edge-type multisets of all triangles with a corner at the origin.

    At max_size=1 there are 15 multisets, 14 up to similarity
    (B1B1B1 is B0B0B0 scaled by phi); at max_size=2, 32 multisets.
    """
    table = steps_table(max_size)
    types = set()
    for v1, t1 in table.items():
        for v2, t2 in table.items():
            d = sub(v2, v1)
            if d in table:
                types.add(tuple(sorted((t1, t2, table[d]))))
    return sorted(types)
