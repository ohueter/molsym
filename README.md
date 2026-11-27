# molsym

Molecular symmetry point group and irreducible representation objects supporting algebraic operations for Python.

This package is under development. Names and functionality are likely to change.

Currently supported point groups: C1, Cs, Ci, Cn, Cnv, Cnh, Dn, Dnh, Dnd and Sn for any n
(eg. `PointGroup('D5h')` or `PointGroup('Dnh', n=5)`), and the cubic and icosahedral groups
T, Td, Th, O, Oh, I and Ih. The named classes `C1`, `C2v`, `D3`, `D2h` and `D6h` are
shorthands. Linear groups (C∞v, D∞h) are not supported.

A point group is defined in `pointgroup.py` by its generators only (`_GENERATORS`); its
classes, their order, its irreps, characters and Mulliken symbols are all derived from them,
in exact arithmetic (see Exactness below).
Point groups with up to 1000 symmetry operations are supported (n ≤ 250 for Dnh and Dnd),
but large ones take long to derive: D24h (96 operations) about 0.2 seconds, D48h (192
operations) about one second and C128 about twelve; groups with n ≤ 12 less than 0.1 seconds.

Installation and tests
----------------------
molsym needs Python 3.9 or newer and has no runtime dependencies.

```bash
pip install -e '.[test]'
pytest
pytest --cov    # with line and branch coverage report
```

Conventions
-----------
**Character tables** are derived from the multiplication table of the symmetry operations
with Dixon's method (exact, in modular arithmetic; `molsym/character_table.py`). For C1, C2v,
D3, D2h and D6h they reproduce the tables of
[Gernot Katzer](http://www.gernot-katzers-spice-pages.com/character_tables/), whose
axis conventions molsym uses.

**Exactness**: no floating point number decides whether two things are equal.
* The point groups are generated from operations in exact arithmetic (`molsym/exact.py`).
  An operation of a group with a principal axis is a rotation about z by a rational fraction
  of a turn, optionally combined with the reflections y → −y and z → −z: its angle is stored,
  not its cosine. An operation of a cubic or icosahedral group is a matrix with entries
  a + b√5, a and b rational. Each group is its multiplication table of integers.
* The characters are kept as the multiplicities of the eigenvalues exp(2πik/o) of each
  operation (of order o) in each irrep, which are integers. Mulliken symbols, products of
  irreps and `lower` are computed from them, the latter two in modular arithmetic.
* Floats are used to show operations and characters, and where they are given: the matrix
  or axis of a `SymmetryOperation`, an orientation, and the characters passed to `reduce`.

**Axes**: z is the principal axis. C2′ axes and σv planes contain the x axis; the other
C2 axes perpendicular to z are C2″, the other planes containing z are σd. Cubic groups have
their C2, C4 or S4 axes along x, y and z and a C3 axis along (1, 1, 1); icosahedral groups
have C2 axes along x, y and z, C3 along (1, 1, 1) and C5 along (0, 1, φ), φ = (1 + √5)/2.

**Columns** (one per class of symmetry operations, as given by `[str(c) for c in pg.classes]`)
follow one rule: proper before improper operations; within each, E (or i) first, then the
operations about z by their rotation angle (C6, C3, C2, C3², C6⁵; S6, S3, S3⁵ = σh C3², S6⁵,
and σh = S1, a full turn, last), then those perpendicular to z, along x first. Examples:

| Group | Classes |
|-------|---------|
| C1    | E |
| C2v   | E, C2, σv, σd |
| D3    | E, 2C3, 3C2′ |
| D2h   | E, C2, C2′, C2″, i, σh, σv, σd |
| D6h   | E, 2C6, 2C3, C2, 3C2′, 3C2″, i, 2S6, 2S3, σh, 3σv, 3σd |
| D3h   | E, 2C3, 3C2′, 2S3, σh, 3σv |
| D5h   | E, 2C5, 2C5², 5C2′, 2S5, 2S5³, σh, 5σv |
| D4d   | E, 2C4, C2, 4C2′, 2S8, 2S8³, 4σd |
| C6h   | E, C6, C3, C2, C3², C6⁵, i, S6, S3, S3⁵, S6⁵, σh |
| C5h   | E, C5, C5², C5³, C5⁴, S5, S5⁷, S5³, S5⁹, σh |

In C2v and D2h, where every class is a single operation, C2 is C2(z), C2′ is C2(x), C2″ is
C2(y), σh is σ(xy), σv is σ(xz) and σd is σ(yz).

Cubic and icosahedral groups have no principal axis and follow their own rule: proper
before improper operations; within each, E (or i) first, then by decreasing n and increasing
power k of C_n^k and S_n^k (σ = S1), operations about x, y, z first. C2 and σh are about or
perpendicular to x, y and z, C2′ and σd the others:

| Group | Classes |
|-------|---------|
| Td    | E, 8C3, 3C2, 6S4, 6σd |
| Oh    | E, 6C4, 8C3, 3C2, 6C2′, i, 8S6, 6S4, 3σh, 6σd |
| Ih    | E, 12C5, 12C5², 20C3, 15C2, i, 12S10, 12S10³, 20S6, 15σh |

Other references order the columns differently: Katzer for example has D3h as E, 2C3, 3C2′,
σh, 2S3, 3σv and D4d as E, 2S8, 2C4, 2S8³, C2, 4C2′, 4σd, others D6h as … i, 2S3, 2S6, σh,
3σd, 3σv. Characters taken from such a table must be reordered before they are passed to
`PointGroup.reduce()` or `IrreducibleRepresentation()`.

**Groups** are generated from their generators (`PointGroup.generators`): C_n(z), plus
σ(xz) for Cnv, σh for Cnh, C2(x) for Dn, C2(x) and σh for Dnh; S_2n(z) and C2(x) for Dnd;
C2(z) and C3(1, 1, 1) for T, S4(z) and C3 for Td, C4(z) and C3 for O, C2(z), C3 and
C5(0, 1, φ) for I, and i in addition for Th, Oh and Ih.
`PointGroup.operations` holds all symmetry operations, and `PointGroup.classes` their
classes of conjugate operations in column order. Each `ConjugacyClass` has a `label` and a
`representative`, its operation of lowest power (C5² rather than C5³, S5³ rather than S5⁷),
preferring axes and planes along x and y (C2(x) for 3C2′, C2(y) for 3C2″), and contains its
operations, the representative first:

```python
>>> from molsym import PointGroup
>>> d6h = PointGroup('D6h')
>>> print(*d6h.classes)
E 2C6 2C3 C2 3C2′ 3C2″ i 2S6 2S3 σh 3σv 3σd
>>> print(*d6h.classes[7])
S6(z) S6^5(z)

```

**Characters** are tuples, one number per column: ints where they are integers, else
floats or complex numbers rounded to 12 digits (e.g. 2cos72° = 0.61803398875 in C5v,
exp(2πi/3) = (-0.5+0.866025403784j) in C3), which `reduce` handles up to a rounding error,
using the complex conjugate of the irreps' characters. Products of irreps and `lower` do not
use these rounded numbers. `PointGroup.symop_multiplicity`
holds the number of operations in each class, `PointGroup.order` the group order.
The dimension of an irrep is its character under E (`IrreducibleRepresentation.dimension`);
`IrreducibleRepresentation.degenerate` is true for dimensions above one.

**Irreps** are named by lowercase Mulliken symbols (`a1g`, `e2u`, …); lookup by attribute
(`d6h.e1g`), call (`d6h('e1g')`) or named class (`D6h('e1g')`) is case-insensitive.
The symbols follow Mulliken's rules (J. Chem. Phys. 23, 1997 (1955)), decided by the
characters under these operations:
* A, B: symmetric or antisymmetric under the principal rotation C_n(z); in groups with
  S_2n(z) but not i (S4, D2d, D4d, …) under S_2n. E is two-dimensional.
* D2, D2h: B1, B2, B3 are symmetric under C2(z), C2(y), C2(x).
* Subscripts 1, 2 of A and B: symmetric or antisymmetric under C2(x) (C2′), or if there is
  none, under σ(xz) (σv). E_k, if there are several E: the principal rotation (C_n or
  S_2n) of order m acts on it as a rotation by 2πk/m.
* Separably degenerate E (in Cn, Cnh, Sn): a pair of complex conjugate one-dimensional
  irreps, named by the E symbol with `a` or `b` appended. The principal rotation multiplies
  the `a` irrep by exp(+2πik/m), the `b` irrep by exp(−2πik/m): `ea`, `eb` in C3, `e1a`,
  `e1b`, `e2a`, `e2b` in C5, `ega`, `egb` in S6, `eppa`, `eppb` in C3h. They are
  one-dimensional (`dimension == 1`), and `ea * ea` is `eb` in C3.
* g, u: symmetric or antisymmetric under i; without i, ′ and ″ under σh. Primes are
  spelled `p` and `pp` (`a1p` for A1′, `a1pp` for A1″), so that every symbol works as an
  attribute name (`d3h.a1pp`). Lookup by call also accepts primes: `d3h("a1''")`,
  `d3h('A1″')` and `d3h('a1pp')` are the same irrep.

In the cubic and icosahedral groups, the letters are A, E, T, G and H for dimensions 1
to 5 (E also for the complex pair `ea`, `eb` of T and Th). If there are two irreps of the
same letter and g/u, subscript 1 goes to the one with the larger character under the
principal operation P, the proper rotation of highest order (C3, C4 or C5), or S4 in Td:
T1 and T2 in O have χ(C4) = 1 and −1. This gives eg. `t1u` for x, y, z in Oh and `t2` in Td;
in Ih the four- and five-dimensional irreps are `gg`, `gu`, `hg` and `hu`.

Their canonical order is the row order of the character table: g before u (′ before ″),
then A, B, E, T, G, H, then by subscript, then `a` before `b`. It starts with the totally symmetric irrep
(`PointGroup.ts`). Every list returned by molsym is sorted in this order.

**Operations**:
* `x * y` is the direct product. It is a single irrep if at least one factor is
  one-dimensional, and a list of irreps (with multiplicities) if both are degenerate.
* `x + y` is the direct sum, always a list.
* `x * [...]` and `[...] * x` multiply every element of the list by `x`;
  `x + [...]` and `[...] + x` add `x` to the list.
* `x ** n` is the n-fold direct product; `x ** 0` is the totally symmetric irrep.
* Irreps of different point groups are lowered to the group that is a subgroup of the others
  in standard orientation, and combined there: `d6h.e1u * c2v.a2` is `[b1, b2]` of C2v, the
  C2v whose σv contains x, which is a σv plane of D6h. If there is no such group, combining
  them raises `ValueError`; use `lower()` with an orientation instead.

**Lowering of symmetry**:
* `x.lower(H)` gives the irreps of the subgroup H that x correlates with, and
  `G.correlation(H)` the correlation table of all irreps of G; `H.is_subgroup_of(G)` tells
  whether H is a subgroup.
* By default both groups are in their standard orientation (see Axes). Other orientations
  are given by the directions in G that the z and x axes of H point to,
  `orientation=(z_to, x_to)`. Where the standard orientation is no subgroup, or a different
  one, this is needed, eg. for D3d in Oh, or for the C2v whose σv planes are σd of D6h:

```python
>>> oh, d3d = PointGroup('Oh'), PointGroup('D3d')
>>> print(*oh.t2g.lower(PointGroup('D4h')))
b2g eg
>>> print(*oh.t2g.lower(d3d, orientation=((1, 1, 1), (1, 0, -1))))
a1g eg
>>> d6h, c2v = PointGroup('D6h'), PointGroup('C2v')
>>> print(*d6h.b1u.lower(c2v), *d6h.b1u.lower(c2v, orientation=((0, 0, 1), (0, 1, 0))))
b1 b2

```

* `G.orientations(H)` finds them: it lists one orientation for each different correlation
  table, the standard orientation first if H fits in it. Orientations that give the same
  table are listed once. C2v, for example, fits in Oh with its C2 along a C4 axis and σ(xz)
  in a σh or a σd plane, or with its C2 along a C2′ axis and σ(xz) in a σh or a σd plane:

```python
>>> oh.orientations(d3d)
[((1, 1, 1), (1, 0, -1))]
>>> for orientation in oh.orientations(c2v):
...     print(*orientation, ':', *oh.eg.lower(c2v, orientation))
(0, 0, 1) (1, 0, 0) : a1 a1
(0, 0, 1) (1, 1, 0) : a1 a2
(1, 0, 1) (0, 1, 0) : a1 b2
(1, 0, 1) (1, 0, -1) : a1 b1

```

**Symmetry operations** (`SymmetryOperation`) are orthogonal 3×3 matrices acting on
Cartesian coordinates:
* `SymmetryOperation.rotation(axis, n, k)` is C_n^k, a rotation by 2πk/n following the
  right-hand rule (counterclockwise when looking down the axis towards the origin).
* `SymmetryOperation.improper_rotation(axis, n, k)` is S_n^k = σ^k C_n^k, with σ the
  reflection in the plane perpendicular to the axis; S1 = σ and S2 = i.
* `SymmetryOperation.reflection(normal)`, `.inversion()` and `.identity()`.
* `a * b` applies `b` first: `(a * b)(v) == a(b(v))`.
* Operations are equal if their matrix entries round to the same points of a grid of 1e-8,
  so rounding errors cancel out (`C6**6 == E`) and operations can be collected in sets.
  Only an entry on a boundary of the grid (about one in 10^7) can make two matrices of one
  operation differ. The point groups do not depend on this: a `SymmetryOperation` is how
  their exact operations are shown, and applied to coordinates.
* `str()` gives the Schoenflies symbol with its axis, e.g. `C6^5(z)`, `S3^5(z)`, `σ(xz)`.
  Axes point in the direction whose first non-zero component is positive, so a rotation
  by 60° about −z is `C6^5(z)`. Improper rotations use odd powers: `S3^5`, not `S3^2`,
  which is `C3^2`.

```python
>>> from molsym import SymmetryOperation
>>> c4 = SymmetryOperation.rotation((0, 0, 1), 4)
>>> c4((1, 0, 0))
(0.0, 1.0, 0.0)
>>> print(SymmetryOperation.reflection((0, 0, 1)) * c4)
S4(z)

```

These conventions are checked by `tests/test_character_tables.py`, which compares the
derived tables with Katzer's, derives characters of x, y, z, rotations and the benzene σ
and π orbitals from 3×3 matrices of the symmetry operations and reduces them.
`tests/test_derivation.py` checks the derivation directly from generators, from Ci to Ih,
`tests/test_cubic.py` the irreps of x, y, z, rotations and d orbitals in the cubic groups,
and `tests/test_exact.py` the exact operations against their matrices.

Resources used for creating this package:
* J.M. Hollas, "Symmetry in Molecules," Chapman&Hall, London (1972)
* J.D. Dixon, "High speed computation of group characters," Numer. Math. 10, 446 (1967)
* R.S. Mulliken, "Report on Notation for the Spectra of Polyatomic Molecules,"
  J. Chem. Phys. 23, 1997 (1955)
* [Gernot Katzer, "Character Tables for Point Groups used in Chemistry"](http://www.gernot-katzers-spice-pages.com/character_tables/)


Examples
--------
```python
>>> from molsym import *
>>> d2h = D2h()
>>> print(repr(d2h))
D2h()

>>> print(d2h.b2g * d2h.b1u)
b3u

>>> print(d2h.b2g**2)
ag

>>> print(repr(d2h.b1g))
IrreducibleRepresentation(pg=D2h(), irrep=(1, 1, -1, -1, 1, 1, -1, -1))

>>> print(D2h('b2g') * D2h('b1u'))
b3u

>>> d6h = PointGroup('D6h')
>>> print(repr(d6h))
PointGroup(pg="dnh", n=6)

>>> product = d6h.e1g**2
>>> print(*(str(x) for x in product))
a1g a2g e2g

>>> product = d6h.e2u + d6h.e1g * d6h.e2u * d6h.e2u + d6h.a1g
>>> print(*(str(x) for x in product))
a1g b1g b2g e1g e1g e1g e2u

```
