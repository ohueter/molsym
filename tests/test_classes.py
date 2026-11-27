"""Tests for the generation of point groups from their generators and for their classes."""
from collections import Counter

import pytest

from molsym import ConjugacyClass, PointGroup, SymmetryOperation as Op
from molsym import pointgroup

GROUPS = ['C1', 'C2v', 'D3', 'D2h', 'D6h']
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)

# column headers of Katzer's character tables
HEADERS = {
    'C1': ['E'],
    'C2v': ['E', 'C2', 'σv', 'σd'],
    'D3': ['E', '2C3', '3C2′'],
    'D2h': ['E', 'C2', 'C2′', 'C2″', 'i', 'σh', 'σv', 'σd'],
    'D6h': ['E', '2C6', '2C3', 'C2', '3C2′', '3C2″', 'i', '2S6', '2S3', 'σh', '3σv', '3σd'],
}

REPRESENTATIVES = {
    'C1': ['E'],
    'C2v': ['E', 'C2(z)', 'σ(xz)', 'σ(yz)'],
    'D3': ['E', 'C3(z)', 'C2(x)'],
    'D2h': ['E', 'C2(z)', 'C2(x)', 'C2(y)', 'i', 'σ(xy)', 'σ(xz)', 'σ(yz)'],
    'D6h': ['E', 'C6(z)', 'C3(z)', 'C2(z)', 'C2(x)', 'C2(y)', 'i', 'S6(z)', 'S3(z)', 'σ(xy)', 'σ(xz)', 'σ(yz)'],
}


@pytest.mark.parametrize('name', GROUPS)
def test_class_headers(name):
    assert [str(c) for c in PointGroup(name).classes] == HEADERS[name]


@pytest.mark.parametrize('name', GROUPS)
def test_class_representatives(name):
    assert [str(c.representative) for c in PointGroup(name).classes] == REPRESENTATIVES[name]


@pytest.mark.parametrize('name, order', [('C1', 1), ('C2v', 4), ('D3', 6), ('D2h', 8), ('D6h', 24)])
def test_order(name, order):
    pg = PointGroup(name)
    assert pg.order == order == len(pg.operations) == len(set(pg.operations))


@pytest.mark.parametrize('name', GROUPS)
def test_operations_form_a_group(name):
    ops = set(PointGroup(name).operations)
    assert Op.identity() in ops
    for a in ops:
        assert a.inverse() in ops
        for b in ops:
            assert a * b in ops


@pytest.mark.parametrize('name', GROUPS)
def test_generators_belong_to_the_group(name):
    pg = PointGroup(name)
    assert set(pg.generators) <= set(pg.operations)


@pytest.mark.parametrize('name', GROUPS)
def test_classes_partition_the_group(name):
    pg = PointGroup(name)
    members = [op for c in pg.classes for op in c]
    assert len(members) == len(set(members)) == pg.order
    assert tuple(members) == pg.operations
    assert pg.symop_multiplicity == tuple(len(c) for c in pg.classes)


@pytest.mark.parametrize('name', GROUPS)
def test_classes_are_conjugacy_classes(name):
    pg = PointGroup(name)
    for c in pg.classes:
        x = c.representative
        assert {g * x * g.inverse() for g in pg.operations} == set(c)


@pytest.mark.parametrize('name', GROUPS)
def test_operations_of_a_class_are_of_the_same_kind(name):
    for c in PointGroup(name).classes:
        kinds = {(op.describe().kind, op.order) for op in c}
        assert len(kinds) == 1, str(c)


def test_identity_class_comes_first():
    for name in GROUPS:
        assert PointGroup(name).classes[0].operations == (Op.identity(),)


def test_d6h_class_contents():
    classes = {str(c): {str(op) for op in c} for c in PointGroup('D6h').classes}
    assert classes['2C6'] == {'C6(z)', 'C6^5(z)'}
    assert classes['2C3'] == {'C3(z)', 'C3^2(z)'}
    assert classes['2S6'] == {'S6(z)', 'S6^5(z)'}
    assert classes['2S3'] == {'S3(z)', 'S3^5(z)'}
    assert 'C2(x)' in classes['3C2′'] and 'C2(y)' in classes['3C2″']
    assert 'σ(xz)' in classes['3σv'] and 'σ(yz)' in classes['3σd']


def test_d6h_c2_axes():
    """C2′ axes lie at 0°, 60°, 120° from x; C2″ axes at 30°, 90°, 150°; σv and σd accordingly."""
    from math import cos, radians, sin
    classes = {str(c): set(c) for c in PointGroup('D6h').classes}
    def axis(deg):
        return (cos(radians(deg)), sin(radians(deg)), 0)
    assert classes['3C2′'] == {Op.rotation(axis(d), 2) for d in (0, 60, 120)}
    assert classes['3C2″'] == {Op.rotation(axis(d), 2) for d in (30, 90, 150)}
    assert classes['3σv'] == {Op.reflection(axis(d + 90)) for d in (0, 60, 120)}  # planes contain C2′
    assert classes['3σd'] == {Op.reflection(axis(d + 90)) for d in (30, 90, 150)}  # planes contain C2″


def test_d2h_has_one_operation_per_class():
    pg = PointGroup('D2h')
    assert all(len(c) == 1 for c in pg.classes)  # abelian


@pytest.mark.parametrize('name', GROUPS)
def test_kinds_of_operations(name):
    """Number of operations of each kind, counted without the class structure."""
    expected = {
        'C1': {'E': 1},
        'C2v': {'E': 1, 'C2': 1, 'σ': 2},
        'D3': {'E': 1, 'C3': 2, 'C2': 3},
        'D2h': {'E': 1, 'C2': 3, 'i': 1, 'σ': 3},
        'D6h': {'E': 1, 'C6': 2, 'C3': 2, 'C2': 7, 'i': 1, 'S6': 2, 'S3': 2, 'σ': 7},
    }[name]
    counts = Counter()
    for op in PointGroup(name).operations:
        kind, _, n, _ = op.describe()
        counts[kind + (str(n) if kind in 'CS' else '')] += 1
    assert counts == expected


def test_generation_is_cached():
    assert PointGroup('D6h').classes is PointGroup('D6h').classes
    assert PointGroup('D6h').operations is PointGroup('Dnh', n=6).operations


def test_definitions_and_tables_agree():
    assert pointgroup._DEFINITIONS.keys() == pointgroup._CHARACTER_TABLES.keys()
    for key, table in pointgroup._CHARACTER_TABLES.items():
        n_classes = len(pointgroup._DEFINITIONS[key][1])
        assert all(len(chars) == n_classes for chars in table.values()), key


# --- ConjugacyClass ----------------------------------------------------------------

def test_conjugacy_class_api():
    c3 = PointGroup('D3').classes[1]
    assert isinstance(c3, ConjugacyClass)
    assert c3.label == 'C3'
    assert str(c3) == '2C3'
    assert len(c3) == 2
    assert list(c3) == list(c3.operations)
    assert c3.representative == Op.rotation(Z, 3)
    assert Op.rotation(Z, 3, 2) in c3
    assert Op.rotation(X, 2) not in c3
    assert repr(c3) == '<ConjugacyClass 2C3: C3(z), C3^2(z)>'
    assert str(PointGroup('D3').classes[0]) == 'E'


def test_conjugacy_class_equality():
    a = ConjugacyClass('C3', [Op.rotation(Z, 3), Op.rotation(Z, 3, 2)])
    b = ConjugacyClass('C3', [Op.rotation(Z, 3, 2), Op.rotation(Z, 3)])
    assert a == b and hash(a) == hash(b)
    assert a != ConjugacyClass('C3′', a.operations)
    assert a != a.operations
    assert a in set(PointGroup('D3').classes)


# --- errors in definitions -----------------------------------------------------------

def test_closure_of_infinite_order_generator_raises():
    from math import cos, sin
    rotation = Op(((cos(1), -sin(1), 0), (sin(1), cos(1), 0), (0, 0, 1)))
    with pytest.raises(ValueError, match='finite group'):
        pointgroup._closure([rotation])


def test_closure_without_generators_is_trivial_group():
    assert pointgroup._closure([]) == [Op.identity()]


def _d3_classes():
    return pointgroup._conjugacy_classes(pointgroup._closure([Op.rotation(Z, 3), Op.rotation(X, 2)]))


def test_label_classes_rejects_foreign_representative():
    spec = [('E', Op.identity()), ('C3', Op.rotation(Z, 3)), ('C2′', Op.rotation(Y, 4))]
    with pytest.raises(ValueError, match='C2′ is not in the group'):
        pointgroup._label_classes(_d3_classes(), spec)


def test_label_classes_rejects_two_labels_for_one_class():
    spec = [('E', Op.identity()), ('C3', Op.rotation(Z, 3)), ('C3^2', Op.rotation(Z, 3, 2))]
    with pytest.raises(ValueError, match='C3\\^2 is the same class'):
        pointgroup._label_classes(_d3_classes(), spec)


def test_label_classes_rejects_incomplete_spec():
    spec = [('E', Op.identity()), ('C3', Op.rotation(Z, 3))]
    with pytest.raises(ValueError, match='no label for the classes of C2'):
        pointgroup._label_classes(_d3_classes(), spec)
