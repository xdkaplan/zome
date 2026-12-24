# pyzome

Exact Zome geometry, mesh topology, and serialization in Python.
Inside pyzome only zome is spoken: exact keys, struts, panels.
No targets, no SDF, no solver concepts, no floats as identity.

The Python port of the zome spec (see `../../spec/conventions.md`),
and its reference implementation. Consumers — solvers, editors,
fabrication tools — depend on pyzome; pyzome depends on none of them.
Extracted 2026-12-23 from the Zome-LPSAT solver.

## Layout

```
pyzome/
  geometry.py    exact phi arithmetic, step families, panel cycles
  topology.py    mesh kernel / CAD API: Mesh, checks, exact coplanar
                 merge, self-intersection
  serialize.py   file IO only: vZome .mesh.json, legacy {k,f,v}
  directions.py  Zomod/Zomic direction names (P/T/R axis indices,
                 boundary words) for exact steps
  tests/         unit tests (seconds-fast, no solver)
```

## Conventions (vZome parity)

- **Scaling:** raw golden field. A node key is 6 ints
  `(p1,q1,p2,q2,p3,q3)`; coordinate i is exactly `p_i + q_i*phi`.
  Blue B0 = 2, yellow Y0 = sqrt(3), red R0 = sqrt(1+phi^2) ~= 1.902.
  The legacy solver multiplied xyz by a ~= 0.52573 so red = 1; keys are
  identical, xyz rescale by 1/a.
- **Frame:** vZome frame natively. Legacy solver keys map here by the
  proper rotation Q(x,y,z) = (-y,x,z), applied exactly on keys
  (`geometry.rotate_q` / `rotate_q_inverse`). Existing legacy mesh
  JSONs therefore import through `serialize.load_legacy`, which applies
  Q; their keys change, their shape does not.
- **Format:** native serialization is vZome `.mesh.json`:
  `{"field": "golden", "vertices": [[[a,b,div] x3], ...],
  "edges": [[i,j], ...], "faces": [[i,...], ...]}` where each
  coordinate is the exact golden number `(a + b*phi)/div`. pyzome keys
  serialize with div=1. Loading rejects non-integral vertices rather
  than rounding them.
- **Strut sizes:** size k is phi^k times size 0. The panel alphabet is
  similarity-compressed (see `../../spec/conventions.md`), so scaled copies
  are implied and `max_size` is a parameter. Default `max_size=2`:
  186 directed steps. `max_size=1` reproduces the legacy 124.
  Reducible quads are acceptable panels; they are absent from the
  compressed alphabet only because their triangles already cover them.

## Tests

```
python -m pyzome.tests.run_tests   # no pytest needed
```

12 tests, ~1.3s: geometry families/lengths/arithmetic/frame,
triangle types (15 multisets at sizes 0/1, 14 up to similarity;
32 at sizes 0/1/2), icosahedron topology, exact merge, mesh.json and
legacy round-trips with exact key equality.

## Deliberately left out

- Solver code (pricing, LP, exact, islands, SDF/targets): zome-lpsat.
- `exact_G` fit metric: it speaks target/SDF, so it is solver-side.
- Fabrication manifests and float merge: output/application layer;
  exact merge is in topology, fabrication can build on it later.
- Orbit color classification: presentation, belongs with viewers/CAD.
- Solver code of any kind: consumers live in their own repos.
