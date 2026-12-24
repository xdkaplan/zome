# Zome spec: conventions

Version 0.1.0. This document is the contract every port implements.
Conformance is checked against `../conformance/vectors.json`.

## Golden field arithmetic

Coordinates live in the golden field ℚ(φ), φ = (1+√5)/2, φ² = φ+1.
A node key is 6 integers `(p1,q1,p2,q2,p3,q3)`; coordinate *i* is
exactly `p_i + q_i·φ`. Keys are identity; floats are derived, never
stored as identity. Multiplication by φ: `(p,q) → (q, p+q)` per axis.
Division by φ: `(p,q) → (q−p, p)` per axis.

## Scaling (raw golden field, vZome parity)

No scale prefactor. Base strut lengths:

| Type | Meaning | Length |
|---|---|---|
| B0 | blue, 2-fold, 30 directions | 2 |
| Y0 | yellow, 3-fold, 20 directions | √3 ≈ 1.7321 |
| R0 | red, 5-fold, 12 directions | √(1+φ²) ≈ 1.9021 |

Direction vectors (before scaling): B = cyclic permutations and signs
of (2,0,0) and (1/φ, φ, 1); Y = (1,1,1) and (0, φ, 1/φ);
R = (0, 1, φ). Green and other orbits are not part of this spec.

## Frame

The vZome frame is native. (The legacy Zome-LPSAT solver frame maps
here by the proper rotation Q(x,y,z) = (−y,x,z), applied exactly on
keys; legacy mesh JSONs import through that rotation.)

## Strut sizes

Size *k* is φ^k times size 0; labels are colour+size (B0, Y1, R2).
Standard sizes are 0, 1, 2. Directed step counts: max_size 1 → 124
(62 axes × 2 sizes); max_size 2 → 186 (62 × 3). `max_size` is a
parameter, default 2.

## Direction names (Zomod/Zomic indexing)

Every directed strut axis has a name from Will Ackel's Zomod
direction indexing, still used by vZome's Zomic scripting: a shape
letter (P = pentagon/red, T = triangle/yellow, R = rectangle/blue),
an axis index (P 0–5, T 0–9, R 0–14), and a sign; the antipode is
the same index with opposite sign. In Zomod script syntax a step is
shape+index+sign+length (e.g. `R14+1`, `R13-1`); on the key chart
it is sign+index (e.g. `R+14`). Zomod length 1/2/3 is
short/medium/long and maps to sizes 0/1/2 (`size = length − 1`).
In this frame R2 = +X, R5 = +Y, R13 = +Z. A cycle of keys therefore
has a boundary word of direction names, e.g. a dodecahedron face is
`R14+1 R12+1 R10+1 R13-1 R11-1`. Green diamond (D) axes and the
orange/purple orbits reusing their indices are not part of this
spec and are not named. Ports implement the mapping as data
extracted from the Zomod manual axis guide / vZome Zomic naming
convention; the index assignment itself is Ackel's.

## Panels and the alphabet

A panel is a planar polygon whose edges are exact struts and which
closes. The panel alphabet is similarity-compressed: shapes are
listed up to scale, so scaled copies are implied (wherever B0B0B0
exists, B1B1B1 and B2B2B2 exist). Reducible quads — those with a
diagonal that is itself a strut — are acceptable panels; they are
absent from the compressed alphabet only because their triangles
already cover them.

Alphabet summary (generated enumeration): all planar quads at sizes
0–2: 140 (90 reducible, 50 irreducible, all irreducible convex).
S29 = two-size irreducible kit: 12 triangles + 17 quads. S64 = all
sizes irreducible: 14 + 50. S73 = two-size all planar: 12 + 61.
Triangle edge multisets: 15 at sizes 0/1 (14 up to similarity),
32 at sizes 0/1/2. Full tables live with the solver project
(PANEL_ALPHABET.md); the conformance vectors pin the step tables
and triangle types.

## Mesh format (.mesh.json, vZome parity)

```json
{"field": "golden",
 "vertices": [[[a,b,div],[a,b,div],[a,b,div]], ...],
 "edges": [[i,j], ...],
 "faces": [[i,j,k,...], ...]}
```

Each coordinate is the exact golden number `(a + b·φ)/div`. Keys in
this spec serialize with div=1: key `(p1,q1,p2,q2,p3,q3)` becomes
`[[p1,q1,1],[p2,q2,1],[p3,q3,1]]`. Loading rejects non-integral
vertices rather than rounding. Explicit struts beyond face edges
round-trip through `edges`.

Legacy solver format `{"k": [...keys], "f": [...faces], "v": [...xyz]}`
is supported by ports as an import/export convenience only; it is not
the native format.

## Topology

A mesh is exact keys plus faces (and optional explicit struts).
Validity — Euler characteristic, edge balance, manifold checks,
self-intersection, exact coplanar merging — is core behavior.
Serialization is bytes in / bytes out only: no geometry decisions.
