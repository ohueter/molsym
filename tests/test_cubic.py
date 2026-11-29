"""
Tests for the cubic and icosahedral point groups T, Td, Th, O, Oh, I and Ih: their classes,
column order, Mulliken symbols, and the characters of physical basis functions.
"""
import itertools

import pytest

from pymolsym import PointGroup, SymmetryOperation as Op
from pymolsym import pointgroup

PHI = (1 + 5 ** 0.5) / 2
GROUPS = ['T', 'Td', 'Th', 'O', 'Oh', 'I', 'Ih']
ORDERS = {'T': 12, 'Td': 24, 'Th': 24, 'O': 24, 'Oh': 48, 'I': 60, 'Ih': 120}

HEADERS = {
    'T': 'E 4C3 4C3² 3C2',
    'Td': 'E 8C3 3C2 6S4 6σd',
    'Th': 'E 4C3 4C3² 3C2 i 4S6 4S6⁵ 3σh',
    'O': 'E 6C4 8C3 3C2 6C2′',
    'Oh': 'E 6C4 8C3 3C2 6C2′ i 8S6 6S4 3σh 6σd',
    'I': 'E 12C5 12C5² 20C3 15C2',
    'Ih': 'E 12C5 12C5² 20C3 15C2 i 12S10 12S10³ 20S6 15σh',
}

SYMBOLS = {
    'T': 'a ea eb t',
    'Td': 'a1 a2 e t1 t2',
    'Th': 'ag ega egb tg au eua eub tu',
    'O': 'a1 a2 e t1 t2',
    'Oh': 'a1g a2g eg t1g t2g a1u a2u eu t1u t2u',
    'I': 'a t1 t2 g h',
    'Ih': 'ag t1g t2g gg hg au t1u t2u gu hu',
}

# irreps of x, y, z; of the rotations Rx, Ry, Rz; and of the five d orbitals
PHYSICS = {
    'T': ('t', 't', 'ea eb t'),
    'Td': ('t2', 't1', 'e t2'),
    'Th': ('tu', 'tg', 'ega egb tg'),
    'O': ('t1', 't1', 'e t2'),
    'Oh': ('t1u', 't1g', 'eg t2g'),
    'I': ('t1', 't1', 'h'),
    'Ih': ('t1u', 't1g', 'hg'),
}


def reduced(pg, characters):
    return ' '.join(map(str, pg.reduce(characters)))


@pytest.mark.parametrize('name', GROUPS)
def test_order(name):
    assert PointGroup(name).order == ORDERS[name]


@pytest.mark.parametrize('name', GROUPS)
def test_headers(name):
    assert ' '.join(map(str, PointGroup(name).classes)) == HEADERS[name]


@pytest.mark.parametrize('name', GROUPS)
def test_symbols(name):
    assert ' '.join(PointGroup(name).elements) == SYMBOLS[name]


@pytest.mark.parametrize('name', GROUPS)
def test_physical_basis_functions(name):
    pg = PointGroup(name)
    representatives = [c.representative for c in pg.classes]
    xyz = [r.trace for r in representatives]
    rotations = [r.determinant * r.trace for r in representatives]
    d_orbitals = [(r.trace ** 2 + (r ** 2).trace) / 2 - 1 for r in representatives]
    assert (reduced(pg, xyz), reduced(pg, rotations), reduced(pg, d_orbitals)) == PHYSICS[name]


@pytest.mark.parametrize('name', GROUPS)
def test_orthogonality_and_products(name):
    pg = PointGroup(name)
    irreps = list(pg.elements.values())
    assert len(irreps) == len(pg.classes)
    assert sum(irrep.dimension ** 2 for irrep in irreps) == pg.order
    for a, b in itertools.product(irreps, repeat=2):
        product = sum(g * x * y.conjugate() for g, x, y in zip(pg.symop_multiplicity, a.irrep, b.irrep))
        assert product == pytest.approx(pg.order if a is b else 0, abs=1e-9)
        assert sum(x.dimension for x in a * b) == a.dimension * b.dimension


def test_cubic_products():
    oh = PointGroup('Oh')
    assert [str(x) for x in oh.t1u * oh.t1u] == ['a1g', 'eg', 't1g', 't2g']
    assert [str(x) for x in oh.eg * oh.eg] == ['a1g', 'a2g', 'eg']
    ih = PointGroup('Ih')
    assert [str(x) for x in ih.t1u * ih.t2u] == ['gg', 'hg']
    assert [str(x) for x in ih.hg * ih.hg] == ['ag', 't1g', 't2g', 'gg', 'gg', 'hg', 'hg']
    t = PointGroup('T')
    assert t.ea * t.ea is t.eb and t.ea * t.eb is t.a


def test_representatives_are_about_the_generator_axes():
    assert [str(c.representative) for c in PointGroup('Oh').classes] == [
        'E', 'C4(z)', 'C3((0.57735, 0.57735, 0.57735))', 'C2(z)', 'C2((0.707107, 0.707107, 0))',
        'i', 'S6((0.57735, 0.57735, 0.57735))', 'S4(z)', 'σ(xy)', 'σ(⊥(0.707107, 0.707107, 0))']
    assert PointGroup('Ih').classes[1].representative == Op.rotation((0, 1, PHI), 5)
    assert PointGroup('T').classes[2].representative == Op.rotation((1, 1, 1), 3, 2)


def test_complex_pair_of_t_follows_c3_about_111():
    t = PointGroup('T')
    assert complex(t.ea.irrep[1]) == pytest.approx(complex(-0.5, 3 ** 0.5 / 2))


@pytest.mark.parametrize('operation, label', [
    (Op.identity(), 'E'), (Op.inversion(), 'i'), (Op.rotation((1, 1, 1), 3, 2), 'C3²'),
    (Op.rotation((0, 0, 1), 2), 'C2'), (Op.rotation((1, 1, 0), 2), 'C2′'), (Op.rotation((0, 1, PHI), 5, 2), 'C5²'),
    (Op.improper_rotation((1, 1, 1), 6, 5), 'S6⁵'), (Op.reflection((1, 0, 0)), 'σh'), (Op.reflection((1, 1, 0)), 'σd'),
])
def test_cubic_class_label(operation, label):
    group = pointgroup._generate(('ih' if operation.order in (5, 10) else 'oh', None))
    element = next(element for members, c in zip(group.elements, group.classes)
                   for element, op in zip(members, c) if op == operation)
    assert pointgroup._cubic_class_label(element.describe()) == label


def test_cubic_groups_have_no_principal_axis():
    from pymolsym.character_table import has_principal_axis
    assert not has_principal_axis(pointgroup._generate(('t', None)).class_of)
    assert has_principal_axis(pointgroup._generate(('dnh', 6)).class_of)
