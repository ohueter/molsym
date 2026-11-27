# molsym

Molecular symmetry point group and irreducible representation objects supporting algebraic operations for Python.

This package is under development. Names and functionality are likely to change.

Currently supported point groups:
C1, C2v, D3, D2h, D6h.

Additional point groups can be easily added in `pointgroup.py`.
Only point groups with real characters are supported for now.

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
**Character tables** are those of
[Gernot Katzer](http://www.gernot-katzers-spice-pages.com/character_tables/):
the same irreps, characters, column order and axis conventions.

**Axes**: z is the principal axis. C2′ axes and σv planes contain the x axis,
C2″ axes and σd planes contain the y axis.

**Columns** (one per class of symmetry operations, in this order):

| Group | Classes |
|-------|---------|
| C1    | E |
| C2v   | E, C2, σv(xz), σd(yz) |
| D3    | E, 2C3, 3C2′ |
| D2h   | E, C2(z), C2′(x), C2″(y), i, σh(xy), σv(xz), σd(yz) |
| D6h   | E, 2C6, 2C3, C2, 3C2′, 3C2″, i, 2S6, 2S3, σh, 3σv, 3σd |

Some references order the improper classes differently, e.g. D6h as … i, 2S3, 2S6, σh, 3σd, 3σv.
Characters taken from such a table must be reordered before they are passed to
`PointGroup.reduce()` or `IrreducibleRepresentation()`.

**Characters** are tuples of integers, one per column. `PointGroup.symop_multiplicity`
holds the number of operations in each class, `PointGroup.order` the group order.

**Irreps** are named by lowercase Mulliken symbols (`a1g`, `e2u`, …); lookup by attribute
(`d6h.e1g`), call (`d6h('e1g')`) or named class (`D6h('e1g')`) is case-insensitive.
Their canonical order is the row order of the character table, starting with the totally
symmetric irrep (`PointGroup.ts`). Every list returned by molsym is sorted in this order.

**Operations**:
* `x * y` is the direct product. It is a single irrep if at least one factor is
  one-dimensional, and a list of irreps (with multiplicities) if both are degenerate.
* `x + y` is the direct sum, always a list.
* `x * [...]` and `[...] * x` multiply every element of the list by `x`;
  `x + [...]` and `[...] + x` add `x` to the list.
* `x ** n` is the n-fold direct product; `x ** 0` is the totally symmetric irrep.
* Irreps of different point groups cannot be combined (`NotImplementedError`);
  there is no automatic lowering of symmetry yet.

These conventions are checked by `tests/test_character_tables.py`, which derives
characters of x, y, z, rotations and the benzene σ and π orbitals from 3×3 matrices
of the symmetry operations and reduces them.

Resources used for creating this package:
* J.M. Hollas, "Symmetry in Molecules," Chapman&Hall, London (1972)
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
IrreducibleRepresentation(pg=D2h(), irrep=(1, 1, -1, -1, 1, 1, -1, -1), degenerate=False)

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
        * implement comparison methods by group order and self.n
              x.__lt__(y), x<=y calls x.__le__(y), x==y calls x.__eq__(y), x!=y calls x.__ne__(y),
              x>y calls x.__gt__(y), and x>=y calls x.__ge__(y).
        * in __init__:
              * check lower bound for n depending on point group
        * generate irreps and character table from the generating symmetry operations

    * `IrreducibleRepresentation`:
        * remove `degenerate` parameter, not neccessary:
            Degeneracy = Dimension = character of symmetry operation `E`
            simply reduce every Representation before multiplication, then
            degeneracy does not matter anymore
        * implement correct Mulliken symbols:
            1-dimensional characters `A` und `B`
            2-dimensional charakters `E`
            3-, 4-, 5-dimensional charakters `T`, `G`, `H`
        * lowering of symmetry when multiplied with an irrep from a different point group, if possible.
        * complex characters (e.g. C3, C4h): complex conjugate in `PointGroup.reduce`,
          and handling of separably degenerate E pairs

    * `SymmetryOperation` class
        * analytic implementation of symmetry operation application
        * can then be used to generate all point groups
