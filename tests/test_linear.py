"""
Tests for the linear point groups C∞v and D∞h (pymolsym.linear).

Lowering is checked against characters that are computed independently, from the 3x3
matrices of the operations of the subgroup: z belongs to Σ+ (Σu+), a rotation about z to
Σ− (Σg−), and the real and imaginary part of (x + iy)^k to E_k, which is g for even and u
for odd k.
"""
import copy
import itertools
import pickle
from math import inf

import pytest

from pymolsym import IrreducibleRepresentation, PointGroup
from pymolsym.linear import LinearIrrep, LinearPointGroup, is_linear
from pymolsym.pointgroup import _orientation_key, _rotation, flatten

SUBGROUPS = ['C1', 'Cs', 'Ci', 'C2', 'C3', 'C7', 'C2v', 'C3v', 'C6v', 'C2h', 'C3h', 'C6h', 'S4', 'S6', 'S8',
             'D2', 'D3', 'D6', 'D2h', 'D3h', 'D5h', 'D6h', 'D2d', 'D3d', 'D4d', 'D7d', 'D12h']
KMAX = 7


def print_all(irreps):
    return ' '.join(map(str, irreps))


@pytest.fixture(scope='module')
def dinfh():
    return PointGroup('D∞h')


@pytest.fixture(scope='module')
def cinfv():
    return PointGroup('C∞v')


# --- the groups ------------------------------------------------------------------------

@pytest.mark.parametrize('name, pg, text', [
    ('C∞v', 'cinfv', 'C∞v'), ('Cinfv', 'cinfv', 'C∞v'), ('cINFv', 'cinfv', 'C∞v'),
    ('D∞h', 'dinfh', 'D∞h'), ('Dinfh', 'dinfh', 'D∞h'), ('d∞H', 'dinfh', 'D∞h'),
])
def test_names(name, pg, text):
    group = PointGroup(name)
    assert type(group) is LinearPointGroup and isinstance(group, PointGroup)
    assert group == LinearPointGroup(name) == PointGroup(text) and hash(group) == hash(PointGroup(text))
    assert (group.pg, group.n, str(group)) == (pg, None, text)
    assert repr(group) == 'LinearPointGroup(pg="{}", n=None)'.format(pg) and eval(repr(group)) == group
    assert is_linear(name) and not is_linear('C2v') and not is_linear(None)


def test_not_a_linear_group():
    with pytest.raises(ValueError, match="'D6h' is not a linear point group"):
        LinearPointGroup('D6h')
    assert PointGroup('D∞h') != PointGroup('C∞v') and PointGroup('D∞h') != PointGroup('D6h')


def test_infinite_properties(cinfv, dinfh):
    assert cinfv.classes == ('E', '2C(φ)', '∞σv') and cinfv.symop_multiplicity == (1, 2, inf)
    assert dinfh.classes == ('E', '2C(φ)', '∞C2′', 'i', '2S(φ)', '∞σv')
    assert dinfh.symop_multiplicity == (1, 2, inf, 1, 2, inf) and dinfh.order == cinfv.order == inf
    for group in (cinfv, dinfh):
        with pytest.raises(ValueError, match='infinitely many symmetry operations'):
            group.operations
        with pytest.raises(ValueError, match='infinitely many symmetry operations'):
            group.generators
        with pytest.raises(NotImplementedError, match='is not implemented: its characters depend on the angle φ'):
            group.reduce((1, 1, 1))


def test_copy_and_pickle(dinfh):
    for clone in (copy.copy(dinfh), copy.deepcopy(dinfh), pickle.loads(pickle.dumps(dinfh))):
        assert type(clone) is LinearPointGroup and clone == dinfh and clone.e1u == dinfh.e1u
    assert pickle.loads(pickle.dumps(dinfh.e2g)) == dinfh.e2g
    assert copy.deepcopy([dinfh.a2u]) == [dinfh.a2u]


# --- irreps ----------------------------------------------------------------------------

def test_irreps(cinfv, dinfh):
    assert print_all(cinfv.elements) == print_all(cinfv.irreps()) == 'a1 a2 e1 e2 e3'
    assert print_all(dinfh.elements) == 'a1g a2g e1g e2g e3g a1u a2u e1u e2u e3u'
    assert [irrep.greek for irrep in cinfv.irreps(6)] == ['Σ+', 'Σ−', 'Π', 'Δ', 'Φ', 'Γ', 'E5', 'E6']
    assert [irrep.greek for irrep in dinfh.irreps(1)] == ['Σg+', 'Σg−', 'Πg', 'Σu+', 'Σu−', 'Πu']
    assert cinfv.ts is cinfv.a1 and dinfh.ts is dinfh.a1g and dinfh.irreps(9) == sorted(dinfh.irreps(9)[::-1])
    assert all(type(irrep) is LinearIrrep and isinstance(irrep, IrreducibleRepresentation) for irrep in dinfh.irreps())
    assert [(i.dimension, i.degenerate) for i in cinfv.irreps(1)] == [(1, False), (1, False), (2, True)]
    assert len({*dinfh.irreps(5), *dinfh.irreps(5)}) == 14
    assert eval(repr(dinfh.e2u), {'LinearPointGroup': LinearPointGroup}) is not None
    assert repr(dinfh.e2u) == 'LinearPointGroup(pg="dinfh", n=None)(\'e2u\')'


def test_characters(cinfv, dinfh):
    assert [irrep.irrep for irrep in cinfv.irreps(2)] == [
        (1, 1, 1), (1, 1, -1), (2, '2cos(φ)', 0), (2, '2cos(2φ)', 0)]
    assert {str(irrep): irrep.irrep for irrep in dinfh.irreps(2)} == {
        'a1g': (1, 1, 1, 1, 1, 1), 'a2g': (1, 1, -1, 1, 1, -1),
        'e1g': (2, '2cos(φ)', 0, 2, '-2cos(φ)', 0), 'e2g': (2, '2cos(2φ)', 0, 2, '2cos(2φ)', 0),
        'a1u': (1, 1, -1, -1, -1, 1), 'a2u': (1, 1, 1, -1, -1, -1),
        'e1u': (2, '2cos(φ)', 0, -2, '2cos(φ)', 0), 'e2u': (2, '2cos(2φ)', 0, -2, '-2cos(2φ)', 0)}


@pytest.mark.parametrize('symbol, expected', [
    ('a1g', 'a1g'), ('A2U', 'a2u'), ('e12g', 'e12g'), ('Σg+', 'a1g'), ('Σ+g', 'a1g'), ('Σu−', 'a2u'), ('Σu-', 'a2u'),
    ('sigma_g_plus', 'a1g'), ('SIGMA_U_MINUS', 'a2u'), ('sigma_minus_g', 'a2g'), ('Πu', 'e1u'), ('pi_u', 'e1u'),
    ('Δg', 'e2g'), ('delta_g', 'e2g'), ('Φu', 'e3u'), ('phi_u', 'e3u'), ('Γg', 'e4g'), ('gamma g', 'e4g'),
])
def test_symbols_of_dinfh(dinfh, symbol, expected):
    irrep = dinfh(symbol)
    assert str(irrep) == expected and dinfh.symbol(irrep) == expected
    assert dinfh.irrep(symbol) is irrep is dinfh(expected) is dinfh(irrep.greek)
    if symbol.replace('_', '').isalnum() and symbol.isascii():
        assert getattr(dinfh, symbol) is irrep


@pytest.mark.parametrize('symbol, expected', [
    ('a1', 'a1'), ('Σ+', 'a1'), ('sigma_minus', 'a2'), ('Π', 'e1'), ('pi', 'e1'), ('Δ', 'e2'), ('e5', 'e5')])
def test_symbols_of_cinfv(cinfv, symbol, expected):
    assert str(cinfv(symbol)) == expected and cinfv(symbol) is cinfv(cinfv(symbol).greek)


@pytest.mark.parametrize('symbol', ['e1', 'a1', 'Π', 'Πg+', 'Σg', 'sigma_g', 'x', 'e0g', 'e01g', 'b1g', ''])
def test_unknown_symbols_of_dinfh(dinfh, symbol):
    with pytest.raises(AttributeError, match='does not exist in point group D∞h'):
        dinfh(symbol)
    with pytest.raises(KeyError):
        dinfh.irrep(symbol)
    assert not hasattr(dinfh, 'e1') and not hasattr(dinfh, '_private')


def test_unknown_symbols_of_cinfv(cinfv):
    for symbol in ['e1g', 'Σg+', 'Σ', 'pi_plus', 'a3']:
        with pytest.raises(AttributeError, match='does not exist in point group C∞v'):
            cinfv(symbol)


# --- products --------------------------------------------------------------------------

def test_products(cinfv, dinfh):
    assert cinfv.a2 * cinfv.a2 is cinfv.a1 and cinfv.a1 * cinfv.a2 is cinfv.a2
    assert cinfv.a2 * cinfv.e3 is cinfv.e3 * cinfv.a1 is cinfv.e3
    assert print_all(cinfv.e1 * cinfv.e1) == 'a1 a2 e2' and print_all(cinfv.e2 * cinfv.e5) == 'e3 e7'
    assert print_all(dinfh.e1g * dinfh.e1u) == 'a1u a2u e2u' and print_all(dinfh.e1u ** 2) == 'a1g a2g e2g'
    assert dinfh.a2u * dinfh.a2g is dinfh.a1u and dinfh.a1u * dinfh.e2u is dinfh.e2g
    assert dinfh.e1u ** 0 is dinfh.a1g and dinfh.e1u ** 1 is dinfh.e1u
    assert print_all(dinfh.e1u ** 3) == 'e1u e1u e1u e3u'
    assert print_all(dinfh.a2g + (dinfh.e1u + dinfh.a1g * dinfh.e3u)) == 'a2g e1u e3u'
    assert print_all([dinfh.e1g, dinfh.a2u] * dinfh.e1g) == 'a1g a2g e2g e1u'
    with pytest.raises(ValueError, match='none is a subgroup'):
        dinfh.e1u * PointGroup('Td').t2
    with pytest.raises(ValueError, match='negative powers'):
        dinfh.e1u ** -1


@pytest.mark.parametrize('name', ['D∞h', 'C∞v'])
def test_products_agree_with_products_in_a_subgroup(name):
    group = PointGroup(name)
    subgroup = PointGroup('D30h' if name == 'D∞h' else 'C30v')  # k up to 14 stays distinct
    for a, b in itertools.product(group.irreps(KMAX), repeat=2):
        lowered = sorted(flatten(x.lower(subgroup) for x in flatten([a * b])))
        assert lowered == sorted(flatten(x * y for x in a.lower(subgroup) for y in b.lower(subgroup)))
        assert sum(x.dimension for x in flatten([a * b])) == a.dimension * b.dimension


# --- lowering --------------------------------------------------------------------------

def reference_characters(irrep, subgroup, orientation):
    """Characters of a linear irrep at the embedded operations of a subgroup, from their matrices."""
    characters = []
    for c in subgroup.classes:
        op = c.representative
        if orientation is not None:
            rotation = _rotation(_orientation_key(orientation))
            op = rotation * op * rotation.inverse()
        m, det = op.matrix, op.determinant
        assert abs(abs(m[2][2]) - 1) < 1e-9  # maps the axis on itself
        if irrep.k == 0:  # 1, a rotation about z, z or a pseudoscalar
            value = {(1, 1): 1, (-1, 1): det * m[2][2], (1, -1): m[2][2], (-1, -1): det}[irrep.sign, irrep.parity or 1]
            if not irrep.parity and irrep.sign < 0:
                value = det * m[2][2]
        else:
            # (x + iy)^k: a rotation of the xy plane by φ multiplies it by exp(ikφ), a reflection
            # turns it into its complex conjugate. It does not depend on z and is g for even k.
            block = power = ((m[0][0], m[0][1]), (m[1][0], m[1][1]))
            for _ in range(irrep.k - 1):
                power = tuple(tuple(sum(power[i][l] * block[l][j] for l in range(2)) for j in range(2)) for i in range(2))
            is_rotation = block[0][0] * block[1][1] - block[0][1] * block[1][0] > 0
            value = power[0][0] + power[1][1] if is_rotation else 0
            if irrep.parity and irrep.parity != (-1) ** irrep.k:
                value *= det
        characters.append(value)
    return characters


@pytest.mark.parametrize('name', SUBGROUPS)
def test_lowering_of_dinfh_agrees_with_matrices(dinfh, name):
    subgroup = PointGroup(name)
    orientations = dinfh.orientations(subgroup)
    assert orientations and subgroup.is_subgroup_of(dinfh) and orientations[0] == ((0, 0, 1), (1, 0, 0))
    for orientation in [None] + orientations:
        assert subgroup.is_subgroup_of(dinfh, orientation)
        for irrep in dinfh.irreps(KMAX):
            lowered = irrep.lower(subgroup, orientation)
            assert lowered == subgroup.reduce(reference_characters(irrep, subgroup, orientation)), (irrep, orientation)
            assert sum(x.dimension for x in lowered) == irrep.dimension


@pytest.mark.parametrize('name', ['C1', 'Cs', 'C2', 'C3', 'C7', 'C2v', 'C3v', 'C6v', 'C12v'])
def test_lowering_of_cinfv_agrees_with_matrices(cinfv, name):
    subgroup = PointGroup(name)
    orientations = cinfv.orientations(subgroup)
    assert len(orientations) == 1
    for orientation in orientations + ([None] if name != 'Cs' else []):
        for irrep in cinfv.irreps(KMAX):
            assert irrep.lower(subgroup, orientation) == subgroup.reduce(reference_characters(irrep, subgroup, orientation))


def test_correlation_with_d2h_and_c2v(cinfv, dinfh):
    table = {irrep.greek: print_all(lowered) for irrep, lowered in dinfh.correlation(PointGroup('D2h'), kmax=2).items()}
    assert table == {'Σg+': 'ag', 'Σg−': 'b1g', 'Πg': 'b2g b3g', 'Δg': 'ag b1g',
                     'Σu+': 'b1u', 'Σu−': 'au', 'Πu': 'b2u b3u', 'Δu': 'au b1u'}
    table = {irrep.greek: print_all(lowered) for irrep, lowered in cinfv.correlation(PointGroup('C2v')).items()}
    assert table == {'Σ+': 'a1', 'Σ−': 'a2', 'Π': 'b1 b2', 'Δ': 'a1 a2', 'Φ': 'b1 b2'}
    assert list(dinfh.correlation(PointGroup('D2h'), kmax=5)) == dinfh.irreps(5)


def test_correlation_with_d6h(dinfh):
    d6h = PointGroup('D6h')
    lowered = {str(irrep): print_all(irrep.lower(d6h)) for irrep in dinfh.irreps(6)}
    assert lowered['e1u'] == 'e1u' and lowered['e2g'] == 'e2g' and lowered['e3g'] == 'b1g b2g'
    assert lowered['e3u'] == 'b1u b2u' and lowered['e4g'] == 'e2g' and lowered['e5u'] == 'e1u'
    assert lowered['e6g'] == 'a1g a2g' and lowered['a2u'] == 'a1u' and lowered['a1u'] == 'a2u'


def test_bending_a_linear_molecule(dinfh):
    # AB2 with the molecule in the yz plane of C2v: the axis of the linear molecule becomes y
    c2v, bent = PointGroup('C2v'), ((1, 0, 0), (0, 1, 0))
    assert [print_all(dinfh(s).lower(c2v, bent)) for s in ('Σg+', 'Σu+', 'Πu', 'Πg')] == ['a1', 'b2', 'a1 b1', 'a2 b2']
    assert print_all(dinfh.e1u.lower(c2v, ((1, 0, 0), (0, 0, 1)))) == 'a1 b2'  # molecule in the xz plane
    assert print_all(dinfh.e1u.lower(c2v)) == 'b1 b2'  # C2 along the axis


def test_orientations(cinfv, dinfh):
    standard, y_along, x_along = ((0, 0, 1), (1, 0, 0)), ((1, 0, 0), (0, 1, 0)), ((1, 0, 0), (0, 0, 1))
    assert dinfh.orientations(PointGroup('C2v')) == dinfh.orientations(PointGroup('D2h')) == [standard, y_along, x_along]
    assert dinfh.orientations(PointGroup('D2')) == [standard, y_along, x_along]
    assert dinfh.orientations(PointGroup('C2')) == dinfh.orientations(PointGroup('Cs')) == [standard, y_along]
    assert dinfh.orientations(PointGroup('C2h')) == [standard, y_along]
    assert dinfh.orientations(PointGroup('D6h')) == dinfh.orientations(PointGroup('Ci')) == [standard]
    assert dinfh.orientations(PointGroup('C1')) == dinfh.orientations(cinfv) == dinfh.orientations(dinfh) == [standard]
    assert dinfh.orientations(PointGroup('T')) == dinfh.orientations(PointGroup('Oh')) == []
    assert cinfv.orientations(PointGroup('C2v')) == cinfv.orientations(cinfv) == [standard]
    assert cinfv.orientations(PointGroup('Cs')) == [y_along]  # the plane contains the axis
    assert cinfv.orientations(PointGroup('D2')) == cinfv.orientations(PointGroup('C2h')) == cinfv.orientations(dinfh) == []
    with pytest.raises(TypeError):
        dinfh.orientations('C2v')


def test_subgroups(cinfv, dinfh):
    assert cinfv.is_subgroup_of(dinfh) and cinfv.is_subgroup_of(cinfv) and dinfh.is_subgroup_of(dinfh)
    assert not dinfh.is_subgroup_of(cinfv) and not dinfh.is_subgroup_of(PointGroup('D6h'))
    assert cinfv.is_subgroup_of(dinfh, ((0, 0, -1), (1, 0, 0))) and not cinfv.is_subgroup_of(dinfh, ((1, 0, 0), (0, 1, 0)))
    assert PointGroup('C6v').is_subgroup_of(cinfv) and not PointGroup('C6h').is_subgroup_of(cinfv)
    assert not PointGroup('Cs').is_subgroup_of(cinfv) and PointGroup('Cs').is_subgroup_of(cinfv, ((1, 0, 0), (0, 0, 1)))
    assert not PointGroup('Td').is_subgroup_of(dinfh) and not PointGroup('C3').is_subgroup_of(dinfh, ((1, 0, 0), (0, 1, 0)))
    assert not PointGroup('C2v').is_subgroup_of(dinfh, ((1, 1, 1), (1, -1, 0)))
    assert PointGroup('D6h').orientations(dinfh) == []
    with pytest.raises(TypeError):
        dinfh.is_subgroup_of('D∞h')


def test_lowering_to_cinfv(cinfv, dinfh):
    assert [print_all(irrep.lower(cinfv)) for irrep in dinfh.irreps(2)] == ['a1', 'a2', 'e1', 'e2'] * 2
    assert dinfh.e1u.lower(dinfh) == [dinfh.e1u] and cinfv.e1.lower(cinfv) == [cinfv.e1]
    assert print_all(dinfh.e1u * cinfv.a2) == 'e1' and print_all(dinfh.e1u + cinfv.a2) == 'a2 e1'


def test_lowering_errors(cinfv, dinfh):
    with pytest.raises(ValueError, match='D∞h is not a subgroup of C∞v$'):
        cinfv.e1.lower(dinfh)
    with pytest.raises(ValueError, match='Td is not a subgroup of D∞h$'):
        dinfh.e1u.lower(PointGroup('Td'))
    with pytest.raises(ValueError, match=r'C3v is not a subgroup of D∞h in orientation'):
        dinfh.e1u.lower(PointGroup('C3v'), ((1, 0, 0), (0, 1, 0)))
    with pytest.raises(ValueError, match='C2h is not a subgroup of C∞v$'):
        cinfv.e1.lower(PointGroup('C2h'))
    with pytest.raises(ValueError, match='D∞h is not a subgroup of D6h$'):
        PointGroup('D6h').e1u.lower(dinfh)
    with pytest.raises(ValueError, match='not a subgroup'):
        PointGroup('D6h').correlation(cinfv)
    with pytest.raises(TypeError):
        dinfh.e1u.lower('D2h')


def test_products_with_finite_groups(dinfh):
    c2v, d6h = PointGroup('C2v'), PointGroup('D6h')
    assert print_all(dinfh.e1u * c2v.a2) == print_all(c2v.a2 * dinfh.e1u) == 'b1 b2'
    assert print_all(dinfh.e2g * d6h.e1u) == print_all(d6h.e2g * d6h.e1u) == 'b1u b2u e1u'
    assert print_all(dinfh.a2u + d6h.e1g) == 'e1g a1u'
