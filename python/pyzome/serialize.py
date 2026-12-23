"""pyzome serialize: file IO only. Bytes in, bytes out; no computation.

Native format is vZome .mesh.json parity:
  {"field": "golden",
   "vertices": [[[a,b,div],[a,b,div],[a,b,div]], ...],
   "edges": [[i,j], ...],
   "faces": [[i,j,k,...], ...]}
Each coordinate is the exact golden number (a + b*phi)/div. pyzome keys
have div=1, so a key (p1,q1,p2,q2,p3,q3) serializes as
[[p1,q1,1],[p2,q2,1],[p3,q3,1]]. Loading accepts any div that divides
exactly (keys stay integral); non-integral vertices are rejected rather
than rounded.

Legacy solver format {k, f, v} (red=1 scaling, solver frame) is read
and written via load_legacy/dump_legacy, applying the exact frame
rotation Q / Q^-1. The legacy float `v` array is ignored on read and
regenerated (legacy scale) on write.
"""
import json
import math

from . import geometry as G
from .topology import Mesh

LEGACY_A = math.sqrt((5.0 - math.sqrt(5.0)) / 10.0)  # legacy red=1 factor


def to_mesh_json(mesh):
    return {
        "field": "golden",
        "vertices": [[[k[0], k[1], 1], [k[2], k[3], 1], [k[4], k[5], 1]]
                     for k in mesh.keys],
        "edges": [list(e) for e in mesh.edges()],
        "faces": [list(f) for f in mesh.faces],
    }


def from_mesh_json(data):
    if data.get("field", "golden") != "golden":
        raise ValueError(f"unsupported field {data.get('field')!r}")
    keys = []
    for v in data["vertices"]:
        key = []
        for a, b, div in v:
            if a % div or b % div:
                raise ValueError(f"non-integral vertex coordinate {[a, b, div]}")
            key += [a // div, b // div]
        keys.append(tuple(key))
    faces = [tuple(f) for f in data.get("faces", [])]
    face_edges = set()
    for f in faces:
        for i in range(len(f)):
            face_edges.add(tuple(sorted((f[i], f[(i + 1) % len(f)]))))
    struts = [tuple(e) for e in data.get("edges", [])
              if tuple(sorted(e)) not in face_edges]
    return Mesh(keys, faces, struts)


def dump(mesh, path):
    with open(path, "w") as fh:
        json.dump(to_mesh_json(mesh), fh)


def load(path):
    with open(path) as fh:
        return from_mesh_json(json.load(fh))


def from_legacy(data):
    """Legacy {k,f,v} dict (solver frame) -> Mesh (vZome frame)."""
    keys = [G.rotate_q(tuple(k)) for k in data["k"]]
    return Mesh(keys, [tuple(f) for f in data["f"]],
                [tuple(s) for s in data.get("struts", [])])


def to_legacy(mesh):
    """Mesh (vZome frame) -> legacy {k,f,v} dict (solver frame, red=1)."""
    keys = [G.rotate_q_inverse(k) for k in mesh.keys]
    v = [[LEGACY_A * (k[2 * i] + k[2 * i + 1] * G.PHI) for i in range(3)]
         for k in keys]
    out = {"k": [list(k) for k in keys],
           "f": [list(f) for f in mesh.faces], "v": v}
    if mesh.struts:
        out["struts"] = [list(s) for s in mesh.struts]
    return out


def load_legacy(path):
    with open(path) as fh:
        return from_legacy(json.load(fh))


def dump_legacy(mesh, path):
    with open(path, "w") as fh:
        json.dump(to_legacy(mesh), fh)
