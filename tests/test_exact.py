"""
Tests for the exact symmetry operations (pymolsym.exact) that the point groups are built
from, and for the exact products and lowering of irreps.
"""
import itertools
from fractions import Fraction
from math import cos, pi, sin, sqrt

import pytest

from pymolsym import IrreducibleRepresentation, PointGroup, SymmetryOperation as Op
from pymolsym import pointgroup
from pymolsym.exact import (DIAGONAL_AXIS, FIVEFOLD_AXIS, PHI, X_AXIS, Z_AXIS, Axial, Polyhedral, Root5,
                          as_polyhedral, axis_rank, is_coordinate_axis, unit_vector)

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
GOLDEN = (1 + sqrt(5)) / 2
GROUPS = ['C1', 'Cs', 'Ci', 'C7', 'C6h', 'S8', 'S10', 'D5', 'D6h', 'D5h', 'D4d', 'D7d', 'T', 'Td', 'Th', 'O', 'Oh', 'I', 'Ih']


def view(element):
    return Op(element.matrix())


def exact_group(name):
    pg = PointGroup(name)
    return pointgroup._generate((pg.pg, pg.n))


# --- axial operations ----------------------------------------------------------------

@pytest.mark.parametrize('n', range(1, 25))
def test_axial_operations_about_z(n):
    for k in range(-n, 2 * n + 1):
        for element, op in [(Axial.rotation(n, k), Op.rotation(Z, n, k)),
                            (Axial.improper_rotation(n, k), Op.improper_rotation(Z, n, k))]:
            assert view(element) == op
            kind, m, power, axis = element.describe()
            assert (kind, m, power) == (op.describe().kind, op.describe().n, op.describe().k)
            assert axis == (None if kind in 'Ei' else 'z')


@pytest.mark.parametrize('numerator', range(24))
def test_axial_operations_perpendicular_to_z(numerator):
    line = Fraction(numerator, 48)  # 0° to 172.5° in steps of 7.5°
    direction = (cos(2 * pi * line), sin(2 * pi * line), 0)
    normal = (-direction[1], direction[0], 0)
    assert view(Axial.c2(line)) == Op.rotation(direction, 2)
    assert view(Axial.reflection(line)) == Op.reflection(normal)  # the plane contains z and the line
    assert Axial.c2(line).describe() == ('C', 2, 1, line)
    assert Axial.reflection(line).describe() == ('σ', 1, 1, line)
    assert Axial.c2(line + Fraction(1, 2)) == Axial.c2(line)  # a line has no direction


def test_axial_constants():
    assert view(Axial.IDENTITY) == Op.identity() and Axial.IDENTITY == Axial.rotation(1)
    assert view(Axial.INVERSION) == Op.inversion() and Axial.INVERSION == Axial.improper_rotation(2)
    assert view(Axial.SIGMA_H) == Op.reflection(Z) and Axial.SIGMA_H == Axial.improper_rotation(1)
    assert view(Axial.c2()) == Op.rotation(X, 2) and view(Axial.reflection()) == Op.reflection(Y)


def test_axial_products_are_exact():
    c7, c2 = Axial.rotation(7), Axial.c2()
    power = Axial.IDENTITY
    for k in range(1, 7 * 1000 + 1):
        power = c7 * power
        assert power == Axial.rotation(7, k)
    assert power == Axial.IDENTITY and hash(power) == hash(Axial.IDENTITY)
    assert c2 * c7 == c7.inverse() * c2  # a C2 perpendicular to the axis inverts the rotation
    with pytest.raises(TypeError):
        c7 * Polyhedral.C2


@pytest.mark.parametrize('name', ['D6h', 'D5d', 'S8', 'C5h'])
def test_axial_products_and_inverses_agree_with_matrices(name):
    elements = [element for members in exact_group(name).elements for element in members]
    for a, b in itertools.product(elements, repeat=2):
        assert view(a * b) == view(a) * view(b)
    for a in elements:
        assert a * a.inverse() == a.inverse() * a == Axial.IDENTITY


# --- polyhedral operations -----------------------------------------------------------

def test_root5_arithmetic():
    one, half = Root5(Fraction(1), Fraction(0)), Root5(Fraction(1, 2), Fraction(0))
    assert PHI * PHI == PHI + one  # φ² = φ + 1
    assert PHI * PHI.inverse() == one and PHI.inverse() == PHI - one
    assert -PHI + PHI == one - one
    assert float(PHI) == pytest.approx(GOLDEN)
    assert [x.sign for x in (PHI, -PHI, one - one, one - PHI, PHI - one - half, half + half - PHI)] == [1, -1, 0, -1, 1, -1]
    assert Root5(Fraction(-2), Fraction(1)).sign == 1 and Root5(Fraction(2), Fraction(-1)).sign == -1  # ∓2 ± √5


@pytest.mark.parametrize('element, op', [
    (Polyhedral.IDENTITY, Op.identity()), (Polyhedral.INVERSION, Op.inversion()),
    (Polyhedral.SIGMA_H, Op.reflection(Z)), (Polyhedral.C2, Op.rotation(Z, 2)), (Polyhedral.C4, Op.rotation(Z, 4)),
    (Polyhedral.S4, Op.improper_rotation(Z, 4)), (Polyhedral.C3, Op.rotation((1, 1, 1), 3)),
    (Polyhedral.C5, Op.rotation((0, 1, GOLDEN), 5)),
], ids=str)
def test_polyhedral_constants(element, op):
    assert view(element) == op
    kind, n, k, _ = element.describe()
    assert (kind, n, k) == (op.describe().kind, op.describe().n, op.describe().k)


def test_fivefold_rotation_is_exact():
    c5 = Polyhedral.C5
    assert c5 * c5 * c5 * c5 * c5 == Polyhedral.IDENTITY
    assert c5.inverse() == c5 * c5 * c5 * c5
    assert c5.describe() == ('C', 5, 1, FIVEFOLD_AXIS)
    assert (c5 * c5).describe() == ('C', 5, 2, FIVEFOLD_AXIS)
    assert c5.inverse().describe() == ('C', 5, 4, FIVEFOLD_AXIS)
    with pytest.raises(TypeError):
        c5 * Axial.rotation(5)


def test_axes():
    assert Polyhedral.C3.describe().axis == DIAGONAL_AXIS and Polyhedral.C4.describe().axis == Z_AXIS
    assert [axis_rank(axis) for axis in (Z_AXIS, X_AXIS, DIAGONAL_AXIS, FIVEFOLD_AXIS, (PHI, PHI, PHI))] == [0, 1, 3, 4, 5]
    assert is_coordinate_axis(X_AXIS) and not is_coordinate_axis(DIAGONAL_AXIS)
    assert unit_vector(DIAGONAL_AXIS) == pytest.approx((3 ** -0.5,) * 3)


def test_axial_operations_as_polyhedral():
    for n, k in [(1, 0), (2, 1), (4, 1), (4, 3)]:
        assert view(as_polyhedral(Axial.rotation(n, k))) == Op.rotation(Z, n, k)
        assert view(as_polyhedral(Axial.improper_rotation(n, k))) == Op.improper_rotation(Z, n, k)
    for line in (0, Fraction(1, 8), Fraction(1, 4), Fraction(3, 8)):
        assert view(as_polyhedral(Axial.c2(line))) == view(Axial.c2(line))
        assert view(as_polyhedral(Axial.reflection(line))) == view(Axial.reflection(line))
    assert as_polyhedral(Polyhedral.C5) is Polyhedral.C5
    # cos or sin of other angles are not in Q(√5)
    assert as_polyhedral(Axial.rotation(3)) is None and as_polyhedral(Axial.rotation(5)) is None
    assert as_polyhedral(Axial.rotation(8)) is None and as_polyhedral(Axial.c2(Fraction(1, 12))) is None


@pytest.mark.parametrize('name', ['Td', 'Oh', 'I'])
def test_polyhedral_products_and_inverses_agree_with_matrices(name):
    elements = [element for members in exact_group(name).elements for element in members]
    for a, b in itertools.product(elements, elements[::7]):
        assert view(a * b) == view(a) * view(b)
    for a in elements:
        assert a * a.inverse() == Polyhedral.IDENTITY


# --- groups ------------------------------------------------------------------------

@pytest.mark.parametrize('name', GROUPS)
def test_exact_description_agrees_with_the_matrix(name):
    group = exact_group(name)
    for members, c in zip(group.elements, group.classes):
        for element, op in zip(members, c):
            assert view(element) == op
            exact, description = element.describe(), op.describe()
            assert (exact.kind, exact.n, exact.k) == (description.kind, description.n, description.k)
            if isinstance(element, Polyhedral) and exact.axis is not None:
                assert unit_vector(exact.axis) == pytest.approx(description.axis)
            elif exact.axis == 'z':
                assert description.axis == Z
            elif exact.axis is not None:  # the line of a C2 axis, or the one that a plane contains
                x, y, _ = description.axis
                line = (-y, x) if exact.kind == 'σ' else (x, y)
                assert abs(line[0] * sin(2 * pi * exact.axis) - line[1] * cos(2 * pi * exact.axis)) < 1e-12


@pytest.mark.parametrize('name', GROUPS)
def test_class_of_maps_every_operation_to_its_class(name):
    group = exact_group(name)
    assert len(group.class_of) == sum(len(members) for members in group.elements) == PointGroup(name).order
    assert all(group.class_of[element] == i for i, members in enumerate(group.elements) for element in members)
    assert [group.class_of[g] for g in group.generating if g * g != g] == [
        next(i for i, c in enumerate(group.classes) if op in c) for op in group.generators]


@pytest.mark.parametrize('family, n, order', [('dnd', 48, 192), ('dnh', 100, 400), ('cn', 250, 250), ('sn', 1000, 1000)])
def test_large_groups_are_generated_exactly(family, n, order):
    # only the group itself: deriving the characters of groups of this size takes long
    elements, images = pointgroup._closure(pointgroup._GENERATORS[family](n))
    assert len(elements) == len(set(elements)) == order
    table = pointgroup._multiplication_table(images)
    assert all(sorted(row) == list(range(order)) for row in table[::17])
    assert sum(len(c) for c in pointgroup._conjugacy_classes(table)) == order


# --- exact products and lowering ---------------------------------------------------

@pytest.mark.parametrize('name', ['C3', 'C7', 'S8', 'C5h', 'D5h', 'D7d', 'T', 'Th', 'I', 'Ih'])
def test_products_agree_with_the_reduction_of_the_characters(name):
    # irrational and complex characters: the product is found in modular arithmetic, reduce() in floats
    pg = PointGroup(name)
    for a, b in itertools.product(pg.elements.values(), repeat=2):
        assert list(a * b) == pg.reduce(a._irrep_product(b))


@pytest.mark.parametrize('group, subgroup, orientation', [
    ('Ih', 'D5d', None), ('Ih', 'I', None), ('Ih', 'C3v', None), ('Oh', 'D3d', None), ('D10h', 'C5v', None),
    ('C10h', 'C5', None), ('D6h', 'C2v', ((0, 0, 1), (0, 1, 0))), ('T', 'C3', None),
])
def test_lowering_agrees_with_the_reduction_of_the_characters(group, subgroup, orientation):
    group, subgroup = PointGroup(group), PointGroup(subgroup)
    if orientation is None:
        orientation = group.orientations(subgroup)[0]
    class_map = pointgroup._class_map((subgroup.pg, subgroup.n), (group.pg, group.n),
                                      pointgroup._orientation_key(orientation))
    for irrep in group.elements.values():
        assert irrep.lower(subgroup, orientation) == subgroup.reduce(irrep.irrep[i] for i in class_map)


def test_standard_orientation_is_decided_exactly():
    d3d, d4h, d5d, oh, ih = (PointGroup(name) for name in ('D3d', 'D4h', 'D5d', 'Oh', 'Ih'))
    assert d4h.is_subgroup_of(oh) and not d3d.is_subgroup_of(oh)    # C3 about z is not in Q(√5)
    assert not d5d.is_subgroup_of(ih) and PointGroup('D2h').is_subgroup_of(ih)
    assert not PointGroup('T').is_subgroup_of(PointGroup('D6h')) and PointGroup('T').is_subgroup_of(ih)
    assert PointGroup('C1').is_subgroup_of(ih) and PointGroup('C1').is_subgroup_of(d3d)
    assert print_all(oh.t2g.lower(d4h)) == 'b2g eg'


def print_all(irreps):
    return ' '.join(map(str, irreps))


def test_representations_that_are_not_in_the_table_are_reduced_in_floats():
    d3, c3 = PointGroup('D3'), PointGroup('C3')
    reducible = IrreducibleRepresentation(d3, (4, 1, 0))  # a1 + a2 + e
    assert print_all(reducible * d3.a2) == print_all(d3.a2 * reducible) == 'a1 a2 e'
    assert print_all(reducible.lower(c3)) == 'a a ea eb'
    assert IrreducibleRepresentation(d3, (2, -1, 0)) * d3.a2 is d3.e  # equal to an irrep of the table
