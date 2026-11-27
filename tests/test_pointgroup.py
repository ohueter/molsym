import copy
import itertools
import pickle

import pytest

import molsym
from molsym import C1, C2v, D2h, D3, D6h, IrreducibleRepresentation, PointGroup

ALL_GROUPS = ['C1', 'C2v', 'D3', 'D2h', 'D6h']


def symbols(irreps):
    return [str(x) for x in irreps]


# --- README examples -----------------------------------------------------------------

def test_named_group_repr():
    assert repr(D2h()) == 'D2h()'


def test_nondegenerate_product():
    d2h = D2h()
    product = d2h.b2g * d2h.b1u
    assert str(product) == 'b3u'
    assert len(product) == 1
    assert d2h.b3u in product
    assert d2h.ag not in product
    assert symbols(product) == ['b3u']


def test_square_is_totally_symmetric():
    assert str(D2h().b2g ** 2) == 'ag'


def test_irrep_repr():
    assert repr(D2h().b1g) == \
        'IrreducibleRepresentation(pg=D2h(), irrep=(1, 1, -1, -1, 1, 1, -1, -1), degenerate=False)'


def test_named_group_returns_irrep():
    assert str(D2h('b2g') * D2h('b1u')) == 'b3u'


def test_generic_group_repr():
    assert repr(PointGroup('D6h')) == 'PointGroup(pg="dnh", n=6)'


def test_degenerate_square():
    d6h = PointGroup('D6h')
    assert symbols(d6h.e1g ** 2) == ['a1g', 'a2g', 'e2g']


def test_mixed_expression():
    d6h = PointGroup('D6h')
    product = d6h.e2u + d6h.e1g * d6h.e2u * d6h.e2u + d6h.a1g
    assert symbols(product) == ['a1g', 'b1g', 'b2g', 'e1g', 'e1g', 'e1g', 'e2u']
    assert len(product) == 7
    assert d6h.a1u not in product
    assert d6h.b1g in product


# --- point group construction ------------------------------------------------------

@pytest.mark.parametrize('name', ALL_GROUPS)
def test_named_class_equals_generic(name):
    assert getattr(molsym, name)() == PointGroup(name)
    assert hash(getattr(molsym, name)()) == hash(PointGroup(name))
    assert str(PointGroup(name)) == name


def test_family_name_with_n():
    assert PointGroup('Dnh', n=6) == D6h()


def test_default_is_c1():
    assert PointGroup() == C1()


@pytest.mark.parametrize('name', ['C3v', 'Td', 'Dnh', 'C∞v', 'D∞h', ''])
def test_unsupported_group_raises(name):
    with pytest.raises(ValueError, match='not implemented'):
        PointGroup(name)


def test_unknown_symbol_raises_attribute_error():
    with pytest.raises(AttributeError, match='does not exist in point group D2h'):
        D2h().e1g
    with pytest.raises(AttributeError):
        D2h('xyz')


def test_symbol_lookup_is_case_insensitive():
    assert D2h().B2G == D2h()('b2g') == D2h('B2g')


def test_elements_are_read_only():
    with pytest.raises(TypeError):
        D2h().elements['ag'] = None


@pytest.mark.parametrize('pg', [PointGroup('D2h'), D2h()], ids=['generic', 'named'])
def test_copy_and_pickle(pg):
    for clone in (copy.copy(pg), copy.deepcopy(pg), pickle.loads(pickle.dumps(pg))):
        assert clone == pg
        assert type(clone) is type(pg)
        assert str(clone.b1g * clone.b2g) == 'b3g'
    irrep = pickle.loads(pickle.dumps(pg.b1u))
    assert irrep == pg.b1u
    assert str(irrep) == 'b1u'


def test_totally_symmetric():
    assert str(D6h().ts) == 'a1g'
    assert str(C2v().ts) == 'a1'


# --- character tables --------------------------------------------------------------

@pytest.mark.parametrize('name', ALL_GROUPS)
def test_class_sizes_sum_to_order(name):
    pg = PointGroup(name)
    assert sum(pg.symop_multiplicity) == pg.order


@pytest.mark.parametrize('name', ALL_GROUPS)
def test_great_orthogonality(name):
    pg = PointGroup(name)
    irreps = list(pg.elements.values())
    assert len(irreps) == len(pg.symop_multiplicity)  # as many irreps as classes
    for a, b in itertools.product(irreps, irreps):
        dot = sum(g * x * y for g, x, y in zip(pg.symop_multiplicity, a.irrep, b.irrep))
        assert dot == (pg.order if a is b else 0), (str(a), str(b))


@pytest.mark.parametrize('name', ALL_GROUPS)
def test_products_preserve_dimension(name):
    pg = PointGroup(name)
    for a, b in itertools.product(pg.elements.values(), repeat=2):
        assert sum(x.irrep[0] for x in a * b) == a.irrep[0] * b.irrep[0]


@pytest.mark.parametrize('name', ALL_GROUPS)
def test_degenerate_flag_matches_dimension(name):
    for irrep in PointGroup(name).elements.values():
        assert irrep.degenerate == (irrep.irrep[0] > 1)


# --- reduction -----------------------------------------------------------------------

def test_reduce_keeps_multiplicities():
    d3 = D3()
    e = d3.e.irrep
    assert symbols(d3.reduce(tuple(2 * x for x in e))) == ['e', 'e']


def test_reduce_reducible_representation():
    d3 = D3()
    chars = tuple(sum(cs) for cs in zip(d3.a1.irrep, d3.a2.irrep, d3.e.irrep, d3.e.irrep))
    assert symbols(d3.reduce(chars)) == ['a1', 'a2', 'e', 'e']


def test_reduce_rejects_non_representation():
    with pytest.raises(ArithmeticError):
        D3().reduce((1, 0, 0))


# --- operators -----------------------------------------------------------------------

def test_power_zero_is_totally_symmetric():
    assert D6h().e1g ** 0 == D6h().a1g
    assert D6h().b2u ** 1 == D6h().b2u


def test_negative_power_raises():
    with pytest.raises(ValueError):
        D2h().ag ** -1


def test_non_integer_power_raises():
    with pytest.raises(TypeError):
        D2h().ag ** 1.5


def test_ordering_is_strict():
    d2h = D2h()
    assert not d2h.b1g < d2h.b1g
    assert d2h.ag < d2h.b1g
    assert not d2h.b1g < d2h.ag
    assert d2h.b3u > d2h.au
    assert sorted([d2h.b3u, d2h.ag, d2h.b1u, d2h.au]) == [d2h.ag, d2h.au, d2h.b1u, d2h.b3u]


def test_comparison_with_other_types():
    a1 = C2v().a1
    assert a1 != 5
    assert not (a1 == 'a1')
    with pytest.raises(TypeError):
        a1 < 5


def test_group_comparison_with_other_types():
    assert C2v() != 'C2v'


def test_scalar_multiplication_raises():
    with pytest.raises(TypeError):
        3 * C2v().a1
    with pytest.raises(TypeError):
        C2v().a1 * 3


def test_add_with_other_types_raises():
    with pytest.raises(TypeError):
        C2v().a1 + 1


@pytest.mark.parametrize('op', [
    lambda a, b: a * b,
    lambda a, b: a + b,
    lambda a, b: a + [b],
])
def test_mixing_point_groups_raises(op):
    with pytest.raises(NotImplementedError):
        op(C2v().a1, D2h().ag)


def test_list_operands():
    d3 = D3()
    assert symbols([d3.a2, d3.e] * d3.e) == ['a1', 'a2', 'e', 'e']
    assert symbols([d3.e] + d3.a2) == ['a2', 'e']


def test_irrep_constructed_by_hand_is_recognized():
    d6h = PointGroup('D6h')
    b2g = IrreducibleRepresentation(d6h, (1, -1, 1, -1, -1, 1, 1, 1, -1, -1, 1, -1))
    assert str(b2g) == 'b2g'
    assert b2g == d6h.b2g


def test_public_api():
    assert set(molsym.__all__) == {'PointGroup', 'IrreducibleRepresentation',
                                   'C1', 'C2v', 'D3', 'D2h', 'D6h'}
    assert not hasattr(molsym, 'flatten')  # helpers stay private
