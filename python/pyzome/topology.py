"""pyzome topology: the mesh kernel / CAD API.

A Mesh is exact vertex keys plus faces (and optionally explicit struts
not implied by faces). Inside pyzome only zome is spoken: no targets,
no SDF, no solver concepts, no floats as identity. Float xyz is a
derived view (Mesh.xyz), never the record.
"""
import collections
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np

from . import geometry as G


@dataclass
class Mesh:
    keys: list          # list of 6-int tuples, vZome frame
    faces: list         # list of tuples of vertex indices
    struts: list = field(default_factory=list)  # extra (i,j) beyond face edges

    def __post_init__(self):
        self.keys = [tuple(int(x) for x in k) for k in self.keys]
        self.faces = [tuple(int(i) for i in f) for f in self.faces]
        self.struts = [tuple(int(i) for i in s) for s in self.struts]

    @property
    def xyz(self):
        return G.keys_xyz(self.keys)

    def edges(self):
        """All undirected edges: face boundaries plus explicit struts."""
        out = set()
        for f in self.faces:
            for i in range(len(f)):
                out.add(tuple(sorted((f[i], f[(i + 1) % len(f)]))))
        for a, b in self.struts:
            out.add(tuple(sorted((a, b))))
        return sorted(out)

    def checks(self):
        return mesh_checks(self.faces)

    def self_intersections(self):
        return self_intersections(self.faces, self.xyz)

    def merged(self, stats=None):
        return merge_coplanar(self, stats=stats)

    def compact(self):
        """Drop unreferenced vertices, remap indices."""
        used = sorted({i for f in self.faces for i in f}
                      | {i for s in self.struts for i in s})
        mp = {v: i for i, v in enumerate(used)}
        return Mesh([self.keys[v] for v in used],
                    [tuple(mp[i] for i in f) for f in self.faces],
                    [tuple(mp[i] for i in s) for s in self.struts])


def mesh_checks(faces):
    """faces: list of corner-index tuples. Edge/vertex manifold + Euler."""
    directed = collections.Counter()
    undirected = collections.Counter()
    verts = set()
    for f in faces:
        verts.update(f)
        for i in range(len(f)):
            a, b = f[i], f[(i + 1) % len(f)]
            directed[(a, b)] += 1
            undirected[tuple(sorted((a, b)))] += 1
    bad_edges = sum(1 for c in undirected.values() if c != 2)
    bad_directed = sum(1 for (a, b), c in directed.items()
                       if c != 1 or directed[(b, a)] != 1)
    bad_verts = 0
    link = collections.defaultdict(list)
    for f in faces:
        for i in range(len(f)):
            link[f[i]].append((f[i - 1], f[(i + 1) % len(f)]))
    for v, pairs in link.items():
        nxt, ok = {}, True
        for a, b in pairs:
            if a in nxt:
                ok = False
            nxt[a] = b
        if ok:
            start, cur, count = pairs[0][0], pairs[0][0], 0
            while cur in nxt and count <= len(pairs):
                cur = nxt[cur]
                count += 1
                if cur == start:
                    break
            ok = cur == start and count == len(pairs)
        if not ok:
            bad_verts += 1
    euler = len(verts) - len(undirected) + len(faces)
    return dict(vertices=len(verts), edges=len(undirected), faces=len(faces),
                euler=euler, bad_edges=bad_edges, bad_directed=bad_directed,
                bad_vertices=bad_verts)


# --- self-intersection (ported from rewrite/solve.py) ---

def _panels_intersect(ca, cb, xyz):
    def tris(c):
        return [(c[0], c[a], c[a + 1]) for a in range(1, len(c) - 1)]
    for ta in tris(ca):
        for tb in tris(cb):
            if len(set(ta) & set(tb)) >= 2:
                continue
            if _tri_tri_intersect(xyz[list(ta)], xyz[list(tb)]):
                return True
    return False


def self_intersections(faces, xyz):
    """Count intersecting panel pairs (proper intersections only;
    touching at shared nodes / coplanar neighbours excluded)."""
    from scipy.spatial import cKDTree
    if not faces:
        return 0
    cens = np.array([xyz[list(f)].mean(0) for f in faces])
    # panel diameter can reach B2 ~= 5.24 at size 2; centroid radius must
    # cover two panel radii, hence 6.0 (legacy size<=1 code used 2.5 in
    # red=1 units, i.e. ~4.75 here; 6.0 is safely above both).
    cnt = 0
    for a, b in cKDTree(cens).query_pairs(6.0):
        if _panels_intersect(faces[a], faces[b], xyz):
            cnt += 1
    return cnt


# --- exact coplanar merge (ported from rewrite/exact_merge.py) ---

def _add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def _sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def _mul(x, y):
    return (x[0] * y[0] + x[1] * y[1],
            x[0] * y[1] + x[1] * y[0] + x[1] * y[1])


def _cross(u, v):
    return [_sub(_mul(u[1], v[2]), _mul(u[2], v[1])),
            _sub(_mul(u[2], v[0]), _mul(u[0], v[2])),
            _sub(_mul(u[0], v[1]), _mul(u[1], v[0]))]


def _dot(u, v):
    s = (0, 0)
    for i in range(3):
        s = _add(s, _mul(u[i], v[i]))
    return s


def _pairs(keys):
    return [[(k[0], k[1]), (k[2], k[3]), (k[4], k[5])] for k in keys]


def exact_plane_key(keys, f, K=None):
    """Canonical exact plane (n,d) in Q(phi), scale/sign invariant."""
    if K is None:
        K = _pairs(keys)
    n = [(0, 0)] * 3
    for a, b in zip(f, f[1:] + f[:1]):
        c = _cross(K[a], K[b])
        n = [_add(n[i], c[i]) for i in range(3)]
    d = _dot(n, K[f[0]])
    for v in f:
        assert _dot(n, K[v]) == d, 'face not exactly planar'
    for c in n + [d]:
        if c != (0, 0):
            a, b = c
            norm = a * a + a * b - b * b
            ic = (Fraction(a + b, norm), Fraction(-b, norm))

            def mulq(x, y):
                return (x[0] * y[0] + x[1] * y[1],
                        x[0] * y[1] + x[1] * y[0] + x[1] * y[1])
            return tuple(mulq((Fraction(x[0]), Fraction(x[1])), ic)
                         for x in n + [d])
    raise ValueError('degenerate face')


def coplanar_pairs(mesh):
    """Exact coplanar edge-adjacent face pairs [(edge,(i,j)), ...]."""
    K = _pairs(mesh.keys)
    keys = [exact_plane_key(mesh.keys, f, K) for f in mesh.faces]
    ef = collections.defaultdict(list)
    for i, f in enumerate(mesh.faces):
        for a, b in zip(f, f[1:] + f[:1]):
            ef[tuple(sorted((a, b)))].append(i)
    return [(e, tuple(idx)) for e, idx in ef.items()
            if len(idx) == 2 and keys[idx[0]] == keys[idx[1]]]


def _face_area(V, f):
    n = np.zeros(3)
    for a, b in zip(f, f[1:] + f[:1]):
        n += np.cross(V[a], V[b])
    return 0.5 * np.linalg.norm(n)


def merge_coplanar(mesh, stats=None):
    """Exact complete coplanar merge. Returns a compacted Mesh.

    Pinch / multi-cycle components keep their faces unmerged and are
    recorded in stats["pinch_components"]; otherwise 0 exact coplanar
    edge-adjacent pairs remain (asserted)."""
    V, F = mesh.xyz, [list(f) for f in mesh.faces]
    K = _pairs(mesh.keys)
    keys = [exact_plane_key(mesh.keys, f, K) for f in F]
    edge_faces = collections.defaultdict(list)
    for i, f in enumerate(F):
        for a, b in zip(f, f[1:] + f[:1]):
            edge_faces[tuple(sorted((a, b)))].append(i)
    adj = collections.defaultdict(list)
    for e, idx in edge_faces.items():
        if len(idx) == 2 and keys[idx[0]] == keys[idx[1]]:
            adj[idx[0]].append(idx[1])
            adj[idx[1]].append(idx[0])
    seen, out, sources, pinch_count = set(), [], [], 0
    for i in range(len(F)):
        if i in seen:
            continue
        stack, comp = [i], []
        seen.add(i)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        if len(comp) == 1:
            out.append(F[comp[0]])
            sources.append([comp[0]])
            continue
        directed = collections.Counter()
        for ci in comp:
            f = F[ci]
            for a, b in zip(f, f[1:] + f[:1]):
                directed[(a, b)] += 1
        bnd = [e for e in directed if directed[(e[1], e[0])] == 0]
        nxt, pinch = {}, None
        for a, b in bnd:
            if a in nxt:
                pinch = a
                break
            nxt[a] = b
        cycle = None
        if pinch is None:
            start = bnd[0][0]
            cycle, cur = [start], nxt[start]
            while cur != start and cur in nxt and cur not in cycle:
                cycle.append(cur)
                cur = nxt[cur]
            if cur != start or len(cycle) != len(bnd):
                cycle = None
        if cycle is None:
            pinch_count += 1
            if stats is not None:
                stats.setdefault("pinch_components", []).append(
                    dict(faces=list(comp),
                         pinch_vertex=None if pinch is None else int(pinch)))
            out.extend(F[ci] for ci in comp)
            sources.extend([ci] for ci in comp)
            continue
        area = _face_area(V, cycle)
        s = sum(_face_area(V, F[ci]) for ci in comp)
        assert abs(area - s) < 1e-4, (area, s)
        out.append(cycle)
        sources.append(list(comp))
    merged = Mesh(mesh.keys, out, mesh.struts).compact()
    pairs = coplanar_pairs(merged)
    if stats is not None:
        stats["coplanar_pairs"] = len(pairs)
        stats["face_sources"] = sources
    if not pinch_count:
        assert not pairs, ('coplanar pairs remain', pairs[:5])
    return merged
def _tri_tri_intersect(Pt, Qt):
    """Proper triangle intersection: touching at a point/edge (shared node,
    coplanar neighbours) does not count; crossing or area overlap does."""
    def plane(T):
        n = np.cross(T[1] - T[0], T[2] - T[0])
        ln = np.linalg.norm(n)
        return n / ln if ln > 0 else n
    nP, nQ = plane(Pt), plane(Qt)
    dP = (Pt - Qt[0]) @ nQ
    dQ = (Qt - Pt[0]) @ nP
    eps = 1e-10
    if np.all(dP > eps) or np.all(dP < -eps):
        return False
    if np.all(dQ > eps) or np.all(dQ < -eps):
        return False
    if np.all(np.abs(dP) <= eps):  # coplanar: 2D overlap area
        # project to plane basis, Sutherland-Hodgman clip Pt by Qt
        tmp = np.array([1.0, 0, 0]) if abs(nP[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = np.cross(nP, tmp); e1 /= np.linalg.norm(e1)
        e2 = np.cross(nP, e1)
        poly = [(float(p @ e1), float(p @ e2)) for p in Pt]
        clip = [(float(p @ e1), float(p @ e2)) for p in Qt]
        # orient clip CCW
        area2 = sum(clip[i][0] * clip[(i + 1) % 3][1] -
                    clip[(i + 1) % 3][0] * clip[i][1] for i in range(3))
        if area2 < 0:
            clip = clip[::-1]
        for i in range(3):
            a, b = clip[i], clip[(i + 1) % 3]
            def inside(p):
                return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) >= -1e-12
            def inter(p, q):
                d1 = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
                d2 = (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])
                t = d1 / (d1 - d2) if d1 != d2 else 0.0
                return (p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]))
            new_poly = []
            for j in range(len(poly)):
                cur, prv = poly[j], poly[j - 1]
                if inside(cur):
                    if not inside(prv):
                        new_poly.append(inter(prv, cur))
                    new_poly.append(cur)
                elif inside(prv):
                    new_poly.append(inter(prv, cur))
            poly = new_poly
            if not poly:
                return False
        area = abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] -
                       poly[(i + 1) % len(poly)][0] * poly[i][1]
                       for i in range(len(poly)))) / 2
        return area > 1e-9
    # non-coplanar: overlap of the two plane-intersection segments
    def segment(T, d):
        pts = []
        for i in range(3):
            a, b = T[i], T[(i + 1) % 3]
            da, db = d[i], d[(i + 1) % 3]
            if abs(da) <= eps:
                pts.append(a)
            if da * db < 0:
                pts.append(a + (b - a) * (da / (da - db)))
        return pts
    sP, sQ = segment(Pt, dP), segment(Qt, dQ)
    if len(sP) < 2 or len(sQ) < 2:
        return False
    direction = np.cross(nP, nQ)
    ln = np.linalg.norm(direction)
    if ln < eps:
        return False
    direction /= ln
    def interval(pts):
        vals = [float(p @ direction) for p in pts]
        return min(vals), max(vals)
    a0, a1 = interval(sP)
    b0, b1 = interval(sQ)
    return min(a1, b1) - max(a0, b0) > 1e-9


