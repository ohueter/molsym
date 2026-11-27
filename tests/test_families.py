"""
Tests for the point group families with real characters for any n (Cnv, Dn, Dnh, Dnd), and
for the general rule that labels and orders their classes.
"""
import itertools
from math import cos, pi

import pytest

from molsym import PointGroup, SymmetryOperation as Op

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)

ORDER = {'Cnv': 2, 'Dn': 2, 'Dnh': 4, 'Dnd': 4}  # group order / n
FAMILIES = [(family, n) for family in ORDER for n in range(2, 11)]


def group(family, n):
    return PointGroup(family, n=n)


@pytest.mark.parametrize('family, n', FAMILIES)
def test_family_sweep(family, n):
    pg = group(family, n)
    assert pg.order == ORDER[family] * n == sum(pg.symop_multiplicity)
    assert len({c.label for c in pg.classes}) == len(pg.classes)
    assert len(pg.elements) == len(pg.classes)
    assert all(x == 1 for x in pg.ts.irrep) and next(iter(pg.elements.values())) is pg.ts
    assert sum(irrep.dimension ** 2 for irrep in pg.elements.values()) == pg.order
    for a, b in itertools.product(pg.elements.values(), repeat=2):
        product = sum(g * x * y for g, x, y in zip(pg.symop_multiplicity, a.irrep, b.irrep))
        assert product == pytest.approx(pg.order if a is b else 0, abs=1e-9)


@pytest.mark.parametrize('family, n', FAMILIES)
def test_products_reduce(family, n):
    pg = group(family, n)
    for a, b in itertools.product(pg.elements.values(), repeat=2):
        product = list(a * b)
        assert sum(x.dimension for x in product) == a.dimension * b.dimension
        assert product == list(b * a)


# column headers of tables derived by the general rule; where they differ from Katzer's
# tables, only in the order of the columns
HEADERS = {
    'Cs': 'E σh',
    'Ci': 'E i',
    'C2': 'E C2',
    'C2h': 'E C2 i σh',
    'D2': 'E C2 C2′ C2″',
    'C3v': 'E 2C3 3σv',
    'C4v': 'E 2C4 C2 2σv 2σd',
    'C5v': 'E 2C5 2C5² 5σv',
    'D2d': 'E C2 2C2′ 2S4 2σd',
    'D3d': 'E 2C3 3C2′ i 2S6 3σd',
    'D3h': 'E 2C3 3C2′ 2S3 σh 3σv',
    'D4h': 'E 2C4 C2 2C2′ 2C2″ i 2S4 σh 2σv 2σd',
    'D5h': 'E 2C5 2C5² 5C2′ 2S5 2S5³ σh 5σv',
    'D4d': 'E 2C4 C2 4C2′ 2S8 2S8³ 4σd',
    'D6d': 'E 2C6 2C3 C2 6C2′ 2S12 2S4 2S12⁵ 6σd',
}

SYMBOLS = {
    'Cs': 'ap app',
    'C2': 'a b',
    'C2h': 'ag bg au bu',
    'D2': 'a b1 b2 b3',
    'C5v': 'a1 a2 e1 e2',
    'D2d': 'a1 a2 b1 b2 e',
    'D3h': 'a1p a2p ep a1pp a2pp epp',
    'D4h': 'a1g a2g b1g b2g eg a1u a2u b1u b2u eu',
    'D5h': 'a1p a2p e1p e2p a1pp a2pp e1pp e2pp',
    'D5d': 'a1g a2g e1g e2g a1u a2u e1u e2u',
    'D6d': 'a1 a2 b1 b2 e1 e2 e3 e4 e5',
}


@pytest.mark.parametrize('name', HEADERS)
def test_headers(name):
    assert ' '.join(map(str, PointGroup(name).classes)) == HEADERS[name]


@pytest.mark.parametrize('name', SYMBOLS)
def test_symbols(name):
    assert ' '.join(PointGroup(name).elements) == SYMBOLS[name]


def test_representatives_prefer_the_coordinate_axes():
    assert [str(c.representative) for c in PointGroup('D6h').classes][4:6] == ['C2(x)', 'C2(y)']
    assert str(PointGroup('D3d').classes[-1].representative) == 'σ(yz)'  # σd contains y
    assert str(PointGroup('D5h').classes[5].representative) == 'S5^3(z)'  # not S5^7


@pytest.mark.parametrize('n', [2, 3, 4, 5, 6])
def test_all_vertical_planes_of_dnd_are_sigma_d(n):
    planes = [c for c in group('Dnd', n).classes if c.representative.describe().kind == 'σ']
    assert [c.label for c in planes] == ['σd']
    assert len(planes[0]) == n


def test_principal_rotations_about_z_come_by_power():
    assert [c.label for c in group('Dnh', 8).classes][:5] == ['E', 'C8', 'C4', 'C8³', 'C2']


# --- irrational characters ----------------------------------------------------------

def test_irrational_characters_are_floats():
    c5v = PointGroup('C5v')
    assert c5v.e1.irrep == (2, round(2 * cos(2 * pi / 5), 12), round(2 * cos(4 * pi / 5), 12), 0)
    assert all(type(x) is int for x in c5v.a2.irrep)


def test_irrational_products():
    d5h = PointGroup('D5h')
    assert [str(x) for x in d5h.e1p * d5h.e1p] == ['a1p', 'a2p', 'e2p']
    assert [str(x) for x in d5h.e1p * d5h.e2pp] == ['e1pp', 'e2pp']
    assert str(d5h.a2pp * d5h.e1p) == 'e1pp'
    assert [str(x) for x in d5h.e2p ** 3] == ['e1p', 'e2p', 'e2p', 'e2p']


def test_reduce_irrational_representation():
    c5v = PointGroup('C5v')
    # x, y, z: E + A1
    characters = [3, 1 + 2 * 0.309016994375, 1 - 2 * 0.809016994375, 1]
    assert [str(x) for x in c5v.reduce(characters)] == ['a1', 'e1']
    with pytest.raises(ArithmeticError):
        c5v.reduce([3, 1.5, 1, 1])


def test_geometry_of_d5h():
    """Characters of x, y and z from the matrices of the representatives."""
    d5h = PointGroup('D5h')
    trace = [c.representative.trace for c in d5h.classes]
    assert [str(x) for x in d5h.reduce(trace)] == ['e1p', 'a2pp']


def test_reduce_rejects_characters_that_are_slightly_off():
    c5v = PointGroup('C5v')
    characters = [3, 1 + 2 * 0.309016994375 + 1e-4, 1 - 2 * 0.809016994375, 1]
    with pytest.raises(ArithmeticError):
        c5v.reduce(characters)


def test_identity_is_no_generator():
    assert PointGroup('C1').generators == ()
    assert PointGroup('Cs').generators == (Op.reflection(Z),)
