import copy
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
        'IrreducibleRepresentation(pg=D2h(), irrep=(1, 1, -1, -1, 1, 1, -1, -1))'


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


# linear groups, unknown names, junk
@pytest.mark.parametrize('name', ['Cinfv', 'C∞v', 'D∞h', 'Kh', 'Tdh', ''])
def test_unsupported_group_raises(name):
    with pytest.raises(ValueError, match='not implemented'):
        PointGroup(name)


@pytest.mark.parametrize('name, equivalent', [
    ('C1v', 'Cs'), ('C1h', 'Cs'), ('S1', 'Cs'), ('S2', 'Ci'),
    ('D1', 'C2'), ('D1h', 'C2v'), ('D1d', 'C2h'), ('S3', 'C3h'), ('S5', 'C5h'),
])
def test_low_n_names_point_to_equivalent_group(name, equivalent):
    with pytest.raises(ValueError, match='{} is not a point group of its own, use {}$'.format(name, equivalent)):
        PointGroup(name)


@pytest.mark.parametrize('name, minimum', [
    ('C0', 1), ('C0v', 2), ('C0h', 2), ('D0', 2), ('D0h', 2), ('D0d', 2), ('S0', 4),
])
def test_n_below_minimum_raises(name, minimum):
    with pytest.raises(ValueError, match='n must be at least {}'.format(minimum)):
        PointGroup(name)


@pytest.mark.parametrize('name, order', [
    ('C1001', 1001), ('C501v', 1002), ('C501h', 1002), ('D501', 1002), ('D251h', 1004), ('D251d', 1004), ('S1002', 1002),
])
def test_more_than_1000_operations_raises(name, order):
    message = '{} has {} symmetry operations, point groups with more than 1000 are not supported$'.format(name, order)
    with pytest.raises(ValueError, match=message):
        PointGroup(name)


def test_1000_operations_are_within_the_limit():
    from molsym import pointgroup
    for family, n in [('cn', 1000), ('cnv', 500), ('cnh', 500), ('dn', 500), ('dnh', 250), ('dnd', 250), ('sn', 1000)]:
        group = PointGroup.__new__(PointGroup)
        group.pg, group.n = family, n
        group._check_n()  # does not raise; deriving the group itself would take very long
    assert len(pointgroup._closure(pointgroup._GENERATORS['dnh'](250))[0]) == 1000


@pytest.mark.parametrize('name', ['Cn', 'Cnv', 'Dnh', 'Sn'])
def test_family_name_without_n_raises(name):
    with pytest.raises(TypeError, match='n must be given for the point group family {}$'.format(name)):
        PointGroup(name)


def test_n_is_ignored_for_specific_names():
    assert PointGroup('D6h', n=2) == D6h()


def test_family_name_with_invalid_n():
    with pytest.raises(ValueError, match='D1h is not a point group of its own'):
        PointGroup('Dnh', n=1)
    with pytest.raises(ValueError, match='at least 2'):
        PointGroup('Dnh', n=-3)


@pytest.mark.parametrize('n', ['6', 6.0, True])
def test_non_integer_n_raises(n):
    with pytest.raises(TypeError, match='n must be an integer'):
        PointGroup('Dnh', n=n)


@pytest.mark.parametrize('name', ['Cs', 'Ci', 'C2', 'C3', 'C2h', 'C5h', 'S4', 'S6', 'D2', 'C4v', 'D2d', 'D3h', 'D5h', 'D12h',
                                  'T', 'Td', 'Th', 'O', 'Oh', 'I', 'Ih'])
def test_groups_of_any_family_and_n(name):
    assert str(PointGroup(name)) == name


def test_n_is_ignored_for_groups_without_n():
    assert PointGroup('Cs', n=2) == PointGroup('Cs')
    assert PointGroup('Ci', n=3).n is None


def test_unknown_symbol_raises_attribute_error():
    with pytest.raises(AttributeError, match='does not exist in point group D2h'):
        D2h().e1g
    with pytest.raises(AttributeError):
        D2h('xyz')
    with pytest.raises(AttributeError, match='does not exist in point group D2h'):
        PointGroup('D2h')('xyz')
    with pytest.raises(AttributeError):
        D2h()._private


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


@pytest.mark.parametrize('pg, text, rep', [
    (C1(), 'C1', 'C1()'),
    (D6h(), 'D6h', 'D6h()'),
    (PointGroup('C1'), 'C1', 'PointGroup(pg="cn", n=1)'),
    (PointGroup('c2v'), 'C2v', 'PointGroup(pg="cnv", n=2)'),
    (PointGroup('Cnv', n=2), 'C2v', 'PointGroup(pg="cnv", n=2)'),
    (PointGroup('D3'), 'D3', 'PointGroup(pg="dn", n=3)'),
    (PointGroup('d2H'), 'D2h', 'PointGroup(pg="dnh", n=2)'),
], ids=lambda x: x if isinstance(x, str) else None)
def test_group_str_and_repr(pg, text, rep):
    assert str(pg) == text
    assert repr(pg) == rep


def test_groups_differ():
    groups = [PointGroup(name) for name in ALL_GROUPS]
    for a in groups:
        for b in groups:
            assert (a == b) == (a is b)


def test_groups_and_irreps_are_hashable():
    assert len({D2h(), PointGroup('D2h'), D2h()}) == 1
    d2h = D2h()
    assert {d2h.b1g, D2h('b1g'), d2h.b2g * d2h.b3g} == {d2h.b1g}
    assert {d2h.b1g: 1}[PointGroup('D2h').b1g] == 1


def test_irrep_and_symbol_lookup():
    d6h = D6h()
    for symbol, irrep in d6h.elements.items():
        assert d6h.irrep(symbol) is irrep
        assert d6h.symbol(irrep) == symbol == str(irrep)
        assert getattr(d6h, symbol) is irrep
        assert d6h(symbol) is irrep


def test_irrep_repr_of_degenerate():
    assert repr(PointGroup('D3').e) == \
        'IrreducibleRepresentation(pg=PointGroup(pg="dn", n=3), irrep=(2, -1, 0))'


def test_repr_round_trips():
    for irrep in D6h().elements.values():
        assert eval(repr(irrep), vars(molsym)) == irrep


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
    with pytest.raises(ArithmeticError):  # negative multiplicity
        D3().reduce((0, 0, 2))


@pytest.mark.parametrize('characters', [(8,), (1, 1, 1, 1, 1, 1, 1), (1,) * 9])
def test_reduce_rejects_wrong_length(characters):
    with pytest.raises(ValueError, match='8 classes'):
        D2h().reduce(characters)


def test_reduce_accepts_any_sequence():
    assert D3().reduce([2, -1, 0]) == [D3().e]
    assert D3().reduce(iter((1, 1, 1))) == [D3().a1]


def test_reduce_of_irrep_is_itself():
    for name in ALL_GROUPS:
        for irrep in PointGroup(name).elements.values():
            assert PointGroup(name).reduce(irrep.irrep) == [irrep]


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
    with pytest.raises(TypeError):
        D2h().ag ** True


def test_higher_powers():
    d6h = D6h()
    cube = d6h.e1g ** 3
    assert [str(x) for x in cube] == ['b1g', 'b2g', 'e1g', 'e1g', 'e1g']
    assert cube == d6h.e1g * d6h.e1g * d6h.e1g
    assert d6h.b1u ** 3 == d6h.b1u
    assert d6h.b1u ** 4 == d6h.a1g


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
    with pytest.raises(TypeError):
        1 + C2v().a1


@pytest.mark.parametrize('op', [
    lambda x: x + [x, 5],
    lambda x: [x, 5] + x,
    lambda x: x * [x, 5],
    lambda x: [x, 5] * x,
])
def test_lists_with_other_types_raise(op):
    with pytest.raises(TypeError):
        op(C2v().a1)


@pytest.mark.parametrize('op', [
    lambda a, b: a * b,
    lambda a, b: a + b,
    lambda a, b: a + [b],
    lambda a, b: [b] + a,
    lambda a, b: a * [b],
    lambda a, b: [b] * a,
])
def test_mixing_point_groups_raises(op):
    # neither C2v nor D3 is a subgroup of the other
    with pytest.raises(ValueError, match='none is a subgroup'):
        op(C2v().a1, D3().a1)


def test_mixed_group_comparison_raises():
    with pytest.raises(TypeError):
        C2v().a1 < D2h().ag


def test_list_operands():
    d3 = D3()
    assert symbols([d3.a2, d3.e] * d3.e) == ['a1', 'a2', 'e', 'e']
    assert symbols(d3.e * [d3.a2, d3.e]) == ['a1', 'a2', 'e', 'e']
    assert symbols([d3.e] + d3.a2) == ['a2', 'e']
    assert symbols(d3.e + [d3.a2, d3.a1]) == ['a1', 'a2', 'e']


def test_nested_list_operands_are_flattened():
    d3 = D3()
    assert symbols(d3.e * [d3.e, d3.e]) == ['a1', 'a1', 'a2', 'a2', 'e', 'e']
    assert symbols(d3.a2 * [[d3.e, d3.a1], d3.a2]) == ['a1', 'a2', 'e']


def test_operands_are_not_modified():
    d3 = D3()
    operand = [d3.e, d3.a1]
    d3.a2 * operand
    d3.a2 + operand
    operand + d3.a2
    assert operand == [d3.e, d3.a1]


def test_result_types():
    d6h = D6h()
    assert isinstance(d6h.b1g * d6h.b2u, IrreducibleRepresentation)
    assert isinstance(d6h.e1g * d6h.b2u, IrreducibleRepresentation)
    assert isinstance(d6h.e1g * d6h.e2u, list)
    assert isinstance(d6h.a1g + d6h.a1g, list)
    assert isinstance(d6h.a1g * [d6h.a1g], list)


def test_dimension_and_degeneracy_of_products():
    d6h = D6h()
    assert (d6h.b1g * d6h.b2u).dimension == 1
    assert (d6h.b1g * d6h.b2u).degenerate is False
    assert (d6h.e1g * d6h.b2u).dimension == 2
    assert (d6h.e1g * d6h.b2u).degenerate is True
    assert (d6h.b2u * d6h.e1g).degenerate is True


def test_products_return_canonical_irreps():
    d6h = D6h()
    assert d6h.b1g * d6h.b2u is d6h.a2u
    assert d6h.e1g * d6h.b2u is d6h.e2u


def test_degenerate_cannot_be_passed_or_set():
    with pytest.raises(TypeError):
        IrreducibleRepresentation(D3(), (2, -1, 0), degenerate=True)
    with pytest.raises(AttributeError):
        D3().e.degenerate = False


def test_characters_are_stored_as_tuple():
    irrep = IrreducibleRepresentation(D3(), [2, -1, 0])
    assert irrep.irrep == (2, -1, 0)
    assert irrep == D3().e
    assert hash(irrep) == hash(D3().e)


def test_single_irrep_behaves_like_a_one_element_collection():
    d2h = D2h()
    assert len(d2h.b1g) == 1
    assert list(d2h.b1g) == [d2h.b1g]
    assert d2h.b1g in d2h.b1g
    assert d2h.b2g not in d2h.b1g
    assert 5 not in d2h.b1g


def test_irrep_constructed_by_hand_is_recognized():
    d6h = PointGroup('D6h')
    b2g = IrreducibleRepresentation(d6h, (1, -1, 1, -1, -1, 1, 1, 1, -1, -1, 1, -1))
    assert str(b2g) == 'b2g'
    assert b2g == d6h.b2g


def test_public_api():
    assert set(molsym.__all__) == {'PointGroup', 'IrreducibleRepresentation', 'SymmetryOperation',
                                   'ConjugacyClass'} | set(molsym.named_groups.__all__)
    assert {'C1', 'C2v', 'D3', 'D2h', 'D6h', 'Td', 'Oh'} <= set(molsym.named_groups.__all__)
    assert not hasattr(molsym, 'flatten')  # helpers stay private


@pytest.mark.parametrize('symbol, expected', [
    ("a1'", 'a1p'), ('a1′', 'a1p'), ("A1''", 'a1pp'), ('a1"', 'a1pp'), ('A1″', 'a1pp'),
    ("e''", 'epp'), ('E″', 'epp'), ('A1P', 'a1p'),
])
def test_primes_in_symbols(symbol, expected):
    d3h = PointGroup('D3h')
    assert d3h(symbol) is d3h.irrep(symbol) is getattr(d3h, symbol) is d3h(expected)


def test_primes_in_complex_pairs():
    c3h = PointGroup('C3h')
    assert c3h("e''a") is c3h('e″a') is c3h.eppa
    assert c3h("E'B") is c3h.epb


def test_unknown_symbol_with_primes_raises():
    with pytest.raises(AttributeError, match='does not exist in point group D3h'):
        PointGroup('D3h')("a1'''")
