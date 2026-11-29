"""
Correctness tests for the character tables, independent of how they are stored.

* CLASSES gives each column of every table a name and a representative 3x3 matrix.
  This makes the column order of the tables explicit, and lets
  the tests derive characters of physical basis functions (x, y, z, rotations, benzene
  orbitals) from geometry and check them against the textbook irreps.
* PRODUCTS are hand-written direct product tables; groups with inversion are built as
  G x Ci from the table of the rotational subgroup G and the g/u parity rule.
* CHARACTERS holds G. Katzer's tables: the derived tables must reproduce them exactly.
"""
import itertools
from collections import Counter
from math import cos, radians, sin

import pytest

from pymolsym import PointGroup


# --- symmetry operations as 3x3 matrices -------------------------------------------

def _rot(deg):
    """Proper rotation about z."""
    c, s = cos(radians(deg)), sin(radians(deg))
    return ((c, -s, 0), (s, c, 0), (0, 0, 1))


def _c2(phi):
    """Two-fold rotation about the in-plane axis at angle phi from x."""
    c, s = cos(radians(2 * phi)), sin(radians(2 * phi))
    return ((c, s, 0), (s, -c, 0), (0, 0, -1))


def _mirror(phi):
    """Reflection in the vertical plane containing z and the direction at angle phi from x."""
    c, s = cos(radians(2 * phi)), sin(radians(2 * phi))
    return ((c, s, 0), (s, -c, 0), (0, 0, 1))


def _matmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def _det(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
INV = ((-1, 0, 0), (0, -1, 0), (0, 0, -1))
SIGMA_H = ((1, 0, 0), (0, 1, 0), (0, 0, -1))


def _s(deg):
    """Improper rotation: rotation about z followed by reflection in the xy plane."""
    return _matmul(SIGMA_H, _rot(deg))


# Column order of the character tables in pointgroup.py, with one representative per class.
# The tables and their column order follow G. Katzer's character tables, including the
# axis conventions: z is the principal axis, C2' axes and σv planes contain the x axis,
# C2'' axes and σd planes the y axis (in benzene: C2' through the atoms). Other references order the improper
# classes as i times the proper classes, e.g. D6h ... i 2S3 2S6 σh 3σd 3σv; characters
# taken from such a table must be reordered before they are passed to reduce().
CLASSES = {
    'C1': [('E', E)],
    'C2v': [('E', E), ('C2', _rot(180)), ('σv(xz)', _mirror(0)), ('σd(yz)', _mirror(90))],
    'D3': [('E', E), ('2C3', _rot(120)), ('3C2', _c2(0))],
    'D2h': [('E', E), ('C2(z)', _rot(180)), ("C2'(x)", _c2(0)), ('C2"(y)', _c2(90)),
            ('i', INV), ('σh(xy)', SIGMA_H), ('σv(xz)', _mirror(0)), ('σd(yz)', _mirror(90))],
    'D6h': [('E', E), ('2C6', _rot(60)), ('2C3', _rot(120)), ('C2', _rot(180)),
            ("3C2'", _c2(0)), ("3C2''", _c2(30)), ('i', INV), ('2S6', _s(60)), ('2S3', _s(120)),
            ('σh', SIGMA_H), ('3σv', _mirror(0)), ('3σd', _mirror(30))],
}
GROUPS = list(CLASSES)


def _integer(x):
    assert abs(x - round(x)) < 1e-9, x
    return round(x)


def characters_of(name, chi):
    """Characters of a representation, given chi(matrix) for one operation of each class."""
    return tuple(_integer(chi(m)) for _, m in CLASSES[name])


def reduced(name, chi):
    return [str(x) for x in PointGroup(name).reduce(characters_of(name, chi))]


def test_class_representatives_are_orthogonal_matrices():
    for name, classes in CLASSES.items():
        for label, m in classes:
            mmt = _matmul(m, tuple(zip(*m)))
            assert all(abs(mmt[i][j] - E[i][j]) < 1e-9 for i in range(3) for j in range(3)), (name, label)


@pytest.mark.parametrize('name', GROUPS)
def test_generated_classes_contain_the_representatives(name):
    """Column k of the generated group contains the operation used for column k here."""
    from pymolsym import SymmetryOperation
    classes = PointGroup(name).classes
    assert len(classes) == len(CLASSES[name])
    for k, (label, matrix) in enumerate(CLASSES[name]):
        assert SymmetryOperation(matrix) in classes[k], (name, label)


@pytest.mark.parametrize('name', GROUPS)
def test_class_sizes_match_class_labels(name):
    sizes = tuple(int(label[0]) if label[0].isdigit() else 1 for label, _ in CLASSES[name])
    assert PointGroup(name).symop_multiplicity == sizes


# --- group theory --------------------------------------------------------------

@pytest.mark.parametrize('name', GROUPS)
def test_great_orthogonality(name):
    pg = PointGroup(name)
    irreps = list(pg.elements.values())
    assert len(irreps) == len(pg.symop_multiplicity)  # as many irreps as classes
    for a, b in itertools.product(irreps, irreps):
        dot = sum(g * x * y for g, x, y in zip(pg.symop_multiplicity, a.irrep, b.irrep))
        assert dot == (pg.order if a is b else 0), (str(a), str(b))


@pytest.mark.parametrize('name', GROUPS)
def test_products_preserve_dimension(name):
    pg = PointGroup(name)
    for a, b in itertools.product(pg.elements.values(), repeat=2):
        assert sum(x.irrep[0] for x in a * b) == a.irrep[0] * b.irrep[0]


@pytest.mark.parametrize('name', GROUPS)
def test_dimension_is_character_of_identity(name):
    pg = PointGroup(name)
    for irrep in pg.elements.values():
        assert irrep.dimension == irrep.irrep[0]
        assert irrep.degenerate == (irrep.dimension > 1)
    # sum of squared dimensions equals the group order
    assert sum(irrep.dimension ** 2 for irrep in pg.elements.values()) == pg.order


# --- basis functions ---------------------------------------------------------------

def _trace(m):
    return m[0][0] + m[1][1] + m[2][2]


@pytest.mark.parametrize('name, expected', [
    ('C1', ['a', 'a', 'a']),
    ('C2v', ['a1', 'b1', 'b2']),
    ('D3', ['a2', 'e']),
    ('D2h', ['b1u', 'b2u', 'b3u']),
    ('D6h', ['a2u', 'e1u']),
])
def test_translations(name, expected):
    """(x, y, z) is a polar vector: chi(R) = tr(R)."""
    assert reduced(name, _trace) == expected


@pytest.mark.parametrize('name, expected', [
    ('C1', ['a', 'a', 'a']),
    ('C2v', ['a2', 'b1', 'b2']),
    ('D3', ['a2', 'e']),
    ('D2h', ['b1g', 'b2g', 'b3g']),
    ('D6h', ['a2g', 'e1g']),
])
def test_rotations(name, expected):
    """(Rx, Ry, Rz) is an axial vector: chi(R) = det(R) tr(R)."""
    assert reduced(name, lambda m: _det(m) * _trace(m)) == expected


# Groups whose class representatives keep every coordinate axis (diagonal matrices),
# so that x, y, z, Rx, Ry, Rz each span a one-dimensional representation.
@pytest.mark.parametrize('name, axis, polar, axial', [
    ('C2v', 0, 'b1', 'b2'),
    ('C2v', 1, 'b2', 'b1'),
    ('C2v', 2, 'a1', 'a2'),
    ('D2h', 0, 'b3u', 'b3g'),
    ('D2h', 1, 'b2u', 'b2g'),
    ('D2h', 2, 'b1u', 'b1g'),
])
def test_single_axes(name, axis, polar, axial):
    assert reduced(name, lambda m: m[axis][axis]) == [polar]
    assert reduced(name, lambda m: _det(m) * m[axis][axis]) == [axial]


@pytest.mark.parametrize('name, expected', [('D3', 'a2'), ('D6h', 'a2u')])
def test_z_axis(name, expected):
    assert reduced(name, lambda m: m[2][2]) == [expected]


BENZENE = [(cos(radians(60 * k)), sin(radians(60 * k)), 0) for k in range(6)]


def _apply(m, p):
    return tuple(sum(m[i][j] * p[j] for j in range(3)) for i in range(3))


def _unmoved(m):
    return [p for p in BENZENE if all(abs(a - b) < 1e-9 for a, b in zip(_apply(m, p), p))]


def test_benzene_sigma():
    """One radial function per carbon atom: chi(R) = number of atoms left in place."""
    assert Counter(reduced('D6h', lambda m: len(_unmoved(m)))) == \
        Counter(['a1g', 'e2g', 'b1u', 'e1u'])


def test_benzene_pi():
    """One p_z orbital per carbon atom: unmoved atoms contribute +-1 depending on z."""
    assert Counter(reduced('D6h', lambda m: len(_unmoved(m)) * m[2][2])) == \
        Counter(['a2u', 'b2g', 'e1g', 'e2u'])


# --- labels ------------------------------------------------------------------------

def _column(name, label):
    return [l for l, _ in CLASSES[name]].index(label)


@pytest.mark.parametrize('name', GROUPS)
def test_dimension_matches_mulliken_letter(name):
    for symbol, irrep in PointGroup(name).elements.items():
        assert irrep.irrep[0] == {'a': 1, 'b': 1, 'e': 2}[symbol[0]], symbol


@pytest.mark.parametrize('name', ['D2h', 'D6h'])
def test_g_u_labels_match_inversion(name):
    i = _column(name, 'i')
    for symbol, irrep in PointGroup(name).elements.items():
        sign = 1 if symbol.endswith('g') else -1
        assert irrep.irrep[i] == sign * irrep.irrep[0], symbol


@pytest.mark.parametrize('name, principal', [('C2v', 'C2'), ('D3', '2C3'), ('D6h', '2C6')])
def test_a_b_labels_match_principal_axis(name, principal):
    k = _column(name, principal)
    for symbol, irrep in PointGroup(name).elements.items():
        if symbol[0] in 'ab':
            assert irrep.irrep[k] == (1 if symbol[0] == 'a' else -1), symbol


def test_d2h_b_labels_match_c2_axes():
    """In D2h, b1/b2/b3 are symmetric with respect to C2(z)/C2(y)/C2(x)."""
    axes = {'1': 'C2(z)', '2': 'C2"(y)', '3': "C2'(x)"}
    for symbol, irrep in PointGroup('D2h').elements.items():
        if symbol[0] == 'b':
            for number, axis in axes.items():
                expected = 1 if symbol[1] == number else -1
                assert irrep.irrep[_column('D2h', axis)] == expected, (symbol, axis)


# --- direct products ---------------------------------------------------------------

# (identity of the rotational subgroup, its non-trivial products, has inversion)
PRODUCTS = {
    'C1': ('a', {}, False),
    'C2v': ('a1', {
        ('a2', 'a2'): 'a1', ('b1', 'b1'): 'a1', ('b2', 'b2'): 'a1',
        ('a2', 'b1'): 'b2', ('a2', 'b2'): 'b1', ('b1', 'b2'): 'a2',
    }, False),
    'D3': ('a1', {
        ('a2', 'a2'): 'a1', ('a2', 'e'): 'e', ('e', 'e'): 'a1 a2 e',
    }, False),
    'D2h': ('a', {  # D2 x Ci
        ('b1', 'b1'): 'a', ('b2', 'b2'): 'a', ('b3', 'b3'): 'a',
        ('b1', 'b2'): 'b3', ('b1', 'b3'): 'b2', ('b2', 'b3'): 'b1',
    }, True),
    'D6h': ('a1', {  # D6 x Ci
        ('a2', 'a2'): 'a1', ('a2', 'b1'): 'b2', ('a2', 'b2'): 'b1', ('a2', 'e1'): 'e1', ('a2', 'e2'): 'e2',
        ('b1', 'b1'): 'a1', ('b1', 'b2'): 'a2', ('b1', 'e1'): 'e2', ('b1', 'e2'): 'e1',
        ('b2', 'b2'): 'a1', ('b2', 'e1'): 'e2', ('b2', 'e2'): 'e1',
        ('e1', 'e1'): 'a1 a2 e2', ('e1', 'e2'): 'b1 b2 e1', ('e2', 'e2'): 'a1 a2 e2',
    }, True),
}


def expected_product(name, x, y):
    identity, table, has_inversion = PRODUCTS[name]
    (bx, px), (by, py) = [(s[:-1], s[-1]) if has_inversion else (s, '') for s in (x, y)]
    if bx == identity:
        base = [by]
    elif by == identity:
        base = [bx]
    else:
        base = (table.get((bx, by)) or table[(by, bx)]).split()
    parity = ('g' if px == py else 'u') if has_inversion else ''
    return Counter(b + parity for b in base)


def counts(irreps):
    return Counter(str(x) for x in irreps)


@pytest.mark.parametrize('name', GROUPS)
def test_product_table(name):
    pg = PointGroup(name)
    for (sx, x), (sy, y) in itertools.product(pg.elements.items(), repeat=2):
        assert counts(x * y) == expected_product(name, sx, sy), (sx, sy)


@pytest.mark.parametrize('name', GROUPS)
def test_commutativity(name):
    for x, y in itertools.product(PointGroup(name).elements.values(), repeat=2):
        assert counts(x * y) == counts(y * x)


@pytest.mark.parametrize('name', GROUPS)
def test_associativity(name):
    for x, y, z in itertools.product(PointGroup(name).elements.values(), repeat=3):
        assert counts((x * y) * z) == counts(x * (y * z))


@pytest.mark.parametrize('name', GROUPS)
def test_distributivity(name):
    for x, y, z in itertools.product(PointGroup(name).elements.values(), repeat=3):
        assert counts(x * (y + z)) == counts(x * y) + counts(x * z)
        assert counts((y + z) * x) == counts(y * x) + counts(z * x)


@pytest.mark.parametrize('name', GROUPS)
def test_totally_symmetric_is_identity(name):
    pg = PointGroup(name)
    for x in pg.elements.values():
        assert pg.ts * x == x
        assert x * pg.ts == x


@pytest.mark.parametrize('name', GROUPS)
def test_square_contains_totally_symmetric_once(name):
    """For real irreps, x * x contains the totally symmetric irrep exactly once."""
    pg = PointGroup(name)
    for x in pg.elements.values():
        assert counts(x * x)[str(pg.ts)] == 1


@pytest.mark.parametrize('name', GROUPS)
def test_list_results_are_sorted(name):
    pg = PointGroup(name)
    order = list(pg.elements.values())
    for x, y, z in itertools.product(order, repeat=3):
        result = list(x * y * z + x)
        assert result == sorted(result, key=order.index)


# --- pinned tables -----------------------------------------------------------------

CHARACTERS = {
    'C1': {
        'a': (1,),
    },
    'C2v': {
        'a1': (1, 1, 1, 1),
        'a2': (1, 1, -1, -1),
        'b1': (1, -1, 1, -1),
        'b2': (1, -1, -1, 1),
    },
    'D3': {
        'a1': (1, 1, 1),
        'a2': (1, 1, -1),
        'e': (2, -1, 0),
    },
    'D2h': {
        'ag': (1, 1, 1, 1, 1, 1, 1, 1),
        'b1g': (1, 1, -1, -1, 1, 1, -1, -1),
        'b2g': (1, -1, -1, 1, 1, -1, 1, -1),
        'b3g': (1, -1, 1, -1, 1, -1, -1, 1),
        'au': (1, 1, 1, 1, -1, -1, -1, -1),
        'b1u': (1, 1, -1, -1, -1, -1, 1, 1),
        'b2u': (1, -1, -1, 1, -1, 1, -1, 1),
        'b3u': (1, -1, 1, -1, -1, 1, 1, -1),
    },
    'D6h': {
        'a1g': (1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
        'a2g': (1, 1, 1, 1, -1, -1, 1, 1, 1, 1, -1, -1),
        'b1g': (1, -1, 1, -1, 1, -1, 1, 1, -1, -1, -1, 1),
        'b2g': (1, -1, 1, -1, -1, 1, 1, 1, -1, -1, 1, -1),
        'e1g': (2, 1, -1, -2, 0, 0, 2, -1, 1, -2, 0, 0),
        'e2g': (2, -1, -1, 2, 0, 0, 2, -1, -1, 2, 0, 0),
        'a1u': (1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1),
        'a2u': (1, 1, 1, 1, -1, -1, -1, -1, -1, -1, 1, 1),
        'b1u': (1, -1, 1, -1, 1, -1, -1, -1, 1, 1, 1, -1),
        'b2u': (1, -1, 1, -1, -1, 1, -1, -1, 1, 1, -1, 1),
        'e1u': (2, 1, -1, -2, 0, 0, -2, 1, -1, 2, 0, 0),
        'e2u': (2, -1, -1, 2, 0, 0, -2, 1, 1, -2, 0, 0),
    },
}


@pytest.mark.parametrize('name', GROUPS)
def test_pinned_character_table(name):
    pg = PointGroup(name)
    # same irreps, same canonical order, same characters
    assert [(s, x.irrep) for s, x in pg.elements.items()] == list(CHARACTERS[name].items())
    assert all(type(x) is int for irrep in pg.elements.values() for x in irrep.irrep)
    assert len(CLASSES[name]) == len(pg.symop_multiplicity)
    assert pg.order == sum(pg.symop_multiplicity)


@pytest.mark.parametrize('name, ts', [('C1', 'a'), ('C2v', 'a1'), ('D3', 'a1'), ('D2h', 'ag'), ('D6h', 'a1g')])
def test_totally_symmetric_comes_first(name, ts):
    pg = PointGroup(name)
    assert str(pg.ts) == ts == next(iter(pg.elements))
    assert all(c == 1 for c in pg.ts.irrep)
