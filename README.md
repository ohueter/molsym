# molsym

Molecular symmetry point group and irreducible representation objects supporting algebraic operations for Python.

This package is under development. Names and functionality are likely to change.

Currently supported point groups: C1, Cs, Ci, and Cn, Cnv, Cnh, Dn, Dnh, Dnd, Sn for any n
(eg. `PointGroup('D5h')` or `PointGroup('Dnh', n=5)`); the named classes `C1`, `C2v`, `D3`,
`D2h` and `D6h` are shorthands. The cubic and icosahedral groups are not supported yet.

A point group is defined in `pointgroup.py` by its generators only (`_GENERATORS`); its
classes, their order, its irreps, characters and Mulliken symbols are all derived from them.
D48h (192 operations) takes about a second, smaller groups much less.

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
**Character tables** are derived from the classes of symmetry operations with Dixon's
method (exact, in modular arithmetic; `molsym/character_table.py`). For C1, C2v, D3, D2h and
D6h they reproduce the tables of
[Gernot Katzer](http://www.gernot-katzers-spice-pages.com/character_tables/), whose
axis conventions molsym uses.

**Axes**: z is the principal axis. C2′ axes and σv planes contain the x axis; the other
C2 axes perpendicular to z are C2″, the other planes containing z are σd.

**Columns** (one per class of symmetry operations, as given by `[str(c) for c in pg.classes]`)
follow one rule: proper before improper operations; within each, E (or i) first, then the
operations about z by their power k/n (C6 = C6¹, C3 = C6², C2 = C6³; S6, S3, σh = S1), then
those perpendicular to z, along x first. Examples:

| Group | Classes |
|-------|---------|
| C1    | E |
| C2v   | E, C2, σv(xz), σd(yz) |
| D3    | E, 2C3, 3C2′ |
| D2h   | E, C2(z), C2′(x), C2″(y), i, σh(xy), σv(xz), σd(yz) |
| D6h   | E, 2C6, 2C3, C2, 3C2′, 3C2″, i, 2S6, 2S3, σh, 3σv, 3σd |
| D3h   | E, 2C3, 3C2′, 2S3, σh, 3σv |
| D5h   | E, 2C5, 2C5², 5C2′, 2S5, 2S5³, σh, 5σv |
| D4d   | E, 2C4, C2, 4C2′, 2S8, 2S8³, 4σd |

Other references order the columns differently: Katzer for example has D3h as E, 2C3, 3C2′,
σh, 2S3, 3σv and D4d as E, 2S8, 2C4, 2S8³, C2, 4C2′, 4σd, others D6h as … i, 2S3, 2S6, σh,
3σd, 3σv. Characters taken from such a table must be reordered before they are passed to
`PointGroup.reduce()` or `IrreducibleRepresentation()`.

**Groups** are generated from their generators (`PointGroup.generators`): C_n(z), plus
σ(xz) for Cnv, σh for Cnh, C2(x) for Dn, C2(x) and σh for Dnh; S_2n(z) and C2(x) for Dnd.
`PointGroup.operations` holds all symmetry operations, and `PointGroup.classes` their
classes of conjugate operations in column order. Each `ConjugacyClass` has a `label` and a
`representative`, its first operation in column order, preferring axes and planes along x
and y (e.g. C2(x) for 3C2′, C2(y) for 3C2″, S5³ rather than S5⁷), and contains its operations:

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
using the complex conjugate of the irreps' characters. `PointGroup.symop_multiplicity`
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
  attribute name (`d3h.a1pp`).

Their canonical order is the row order of the character table: g before u (′ before ″),
then A, B, E, then by subscript, then `a` before `b`. It starts with the totally symmetric irrep
(`PointGroup.ts`). Every list returned by molsym is sorted in this order.

**Operations**:
* `x * y` is the direct product. It is a single irrep if at least one factor is
  one-dimensional, and a list of irreps (with multiplicities) if both are degenerate.
* `x + y` is the direct sum, always a list.
* `x * [...]` and `[...] * x` multiply every element of the list by `x`;
  `x + [...]` and `[...] + x` add `x` to the list.
* `x ** n` is the n-fold direct product; `x ** 0` is the totally symmetric irrep.
* Irreps of different point groups cannot be combined (`NotImplementedError`);
  there is no automatic lowering of symmetry yet.

**Symmetry operations** (`SymmetryOperation`) are orthogonal 3×3 matrices acting on
Cartesian coordinates:
* `SymmetryOperation.rotation(axis, n, k)` is C_n^k, a rotation by 2πk/n following the
  right-hand rule (counterclockwise when looking down the axis towards the origin).
* `SymmetryOperation.improper_rotation(axis, n, k)` is S_n^k = σ^k C_n^k, with σ the
  reflection in the plane perpendicular to the axis; S1 = σ and S2 = i.
* `SymmetryOperation.reflection(normal)`, `.inversion()` and `.identity()`.
* `a * b` applies `b` first: `(a * b)(v) == a(b(v))`.
* Operations are equal if their matrix entries agree to about 1e-8, so rounding errors
  cancel out (`C6**6 == E`) and operations can be collected in sets.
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
`tests/test_derivation.py` checks the derivation also for groups molsym does not define
yet, from Ci to Ih.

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

TODO / Backlog
--------------
    * `PointGroup`:
        * cubic and icosahedral point groups (T, Td, Th, O, Oh, I, Ih): their characters are
          derived correctly already, generators and Mulliken symbols (`T`, `G`, `H`) are missing

    * `IrreducibleRepresentation`:
        * aliases for symbols with primes, so that `d3h("a1'")` and `d3h('a1′')` give `d3h.a1p`
          (do this last, once everything else is done)
        * lowering of symmetry when multiplied with an irrep from a different point group, if possible.
