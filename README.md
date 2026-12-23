# zome

Exact golden-field geometry and mesh topology for icosahedral module
systems: a language-neutral specification, conformance test vectors,
and implementations ("ports") in multiple languages.

This is an independent, clean-room implementation of the underlying
mathematics — icosahedral symmetry, the golden field ℚ(φ), exact
algebraic coordinates. Conventions (scaling, frame, mesh format) are
compatible with [vZome](https://www.vzome.com/) so files interchange.
Not affiliated with or endorsed by Zometool or vZome.

## Layout

```
spec/           the contract: conventions every port must follow
conformance/    language-neutral test vectors (JSON)
python/pyzome/  Python port (reference implementation)
```

Planned: a Rust port for CAD use. Consumers live in their own repos
(e.g. the Zome-LPSAT solver depends on pyzome; it does not contain it).

## The abstraction

Inside the core, only zome is spoken: exact keys, struts, panels.
No targets, no SDF, no solver concepts, no floats as identity.
A node key is 6 integers `(p1,q1,p2,q2,p3,q3)`; coordinate *i* is
exactly `p_i + q_i·φ` in raw golden-field units. Everything else —
solvers, editors, fabrication tools — references zome objects through
this core and keeps its own concerns outside.

See [spec/conventions.md](spec/conventions.md) for the full contract
and [conformance/vectors.json](conformance/vectors.json) for the
vectors a port must reproduce, integer for integer.

## License

MIT. See [LICENSE](LICENSE). The core is genuinely public work:
anyone may use, vendor, or port it, including commercially.
