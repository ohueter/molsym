"""
Tests for the point group families for any n (Cn, Cnv, Cnh, Dn, Dnh, Dnd, Sn), for the
general rule that labels and orders their classes, and for irrational and complex characters.
"""
import itertools
from cmath import exp
from math import cos, pi

import pytest

from pymolsym import PointGroup, SymmetryOperation as Op

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)

ORDER = {'Cn': 1, 'Cnv': 2, 'Cnh': 2, 'Dn': 2, 'Dnh': 4, 'Dnd': 4, 'Sn': 1}  # group order / n
FAMILIES = [(family, n) for family in ORDER for n in range(2, 11)
            if not (family == 'Sn' and (n < 4 or n % 2))]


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
        product = sum(g * x * y.conjugate() for g, x, y in zip(pg.symop_multiplicity, a.irrep, b.irrep))
        assert product == pytest.approx(pg.order if a is b else 0, abs=1e-9)


@pytest.mark.parametrize('name, order', [('C24', 24), ('S24', 24), ('C25v', 50), ('D25', 50), ('C29h', 58),
                                         ('D20d', 80), ('D25h', 100), ('C60', 60)])
def test_larger_n(name, order):
    # these could not be built: rounding errors of products made equal operations differ
    pg = PointGroup(name)
    assert pg.order == order == sum(pg.symop_multiplicity)
    assert sum(irrep.dimension ** 2 for irrep in pg.elements.values()) == order
    assert all(x == 1 for x in pg.ts.irrep)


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
    # improper operations by rotation angle, σh (a full turn) last: S3⁵ = σh C3², S5⁷ = σh C5²
    'C3h': 'E C3 C3² S3 S3⁵ σh',
    'C4h': 'E C4 C2 C4³ i S4 S4³ σh',
    'C5h': 'E C5 C5² C5³ C5⁴ S5 S5⁷ S5³ S5⁹ σh',
    'C6h': 'E C6 C3 C2 C3² C6⁵ i S6 S3 S3⁵ S6⁵ σh',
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


# --- complex characters -------------------------------------------------------------

COMPLEX_SYMBOLS = {
    'C3': 'a ea eb',
    'C4': 'a b ea eb',
    'C5': 'a e1a e1b e2a e2b',
    'C6': 'a b e1a e1b e2a e2b',
    'S4': 'a b ea eb',
    'S6': 'ag ega egb au eua eub',
    'S8': 'a b e1a e1b e2a e2b e3a e3b',
    'C3h': 'ap epa epb app eppa eppb',
    'C4h': 'ag bg ega egb au bu eua eub',
    'C6h': 'ag bg e1ga e1gb e2ga e2gb au bu e1ua e1ub e2ua e2ub',
}


@pytest.mark.parametrize('name', COMPLEX_SYMBOLS)
def test_complex_symbols(name):
    assert ' '.join(PointGroup(name).elements) == COMPLEX_SYMBOLS[name]


@pytest.mark.parametrize('name', COMPLEX_SYMBOLS)
def test_separable_pairs_are_complex_conjugates(name):
    pg = PointGroup(name)
    for symbol, irrep in pg.elements.items():
        if symbol.startswith('e') and symbol.endswith('a'):
            partner = pg.elements[symbol[:-1] + 'b']
            assert all(complex(y) == pytest.approx(complex(x).conjugate()) for x, y in zip(irrep.irrep, partner.irrep))
            assert irrep.dimension == 1 and not irrep.degenerate


@pytest.mark.parametrize('name, principal, k', [('C3', 'C3', {'ea': 1}), ('C5', 'C5', {'e1a': 1, 'e2a': 2}),
                                               ('S4', 'S4', {'ea': 1}), ('S8', 'S8', {'e1a': 1, 'e3a': 3})])
def test_a_component_turns_counterclockwise(name, principal, k):
    """The principal rotation of order m multiplies the a component by exp(+2πik/m)."""
    pg = PointGroup(name)
    column = [c.label for c in pg.classes].index(principal)
    m = pg.classes[column].representative.order
    for symbol, power in k.items():
        assert complex(pg.elements[symbol].irrep[column]) == pytest.approx(exp(2j * pi * power / m))


def test_complex_products():
    c3 = PointGroup('C3')
    assert c3.ea * c3.ea is c3.eb
    assert c3.ea * c3.eb is c3.a
    assert c3.ea ** 3 is c3.a
    c6h = PointGroup('C6h')
    assert c6h.e1ga * c6h.e1ga is c6h.e2ga
    assert c6h.e1ga * c6h.e1gb is c6h.ag
    assert c6h.e1ga * c6h.e2ua is c6h.bu


def test_reduce_complex_representation():
    c3 = PointGroup('C3')
    # x, y, z: z is a, x ± iy are ea and eb
    assert [str(x) for x in c3.reduce([3, 0, 0])] == ['a', 'ea', 'eb']
    assert [str(x) for x in c3.reduce(c3.ea.irrep)] == ['ea']
    with pytest.raises(ArithmeticError):
        c3.reduce([1, 1j, -1j])


def test_complex_irrep_repr_round_trips():
    from pymolsym import IrreducibleRepresentation  # noqa: F401, used by eval
    c3 = PointGroup('C3')
    assert eval(repr(c3.ea)) == c3.ea
