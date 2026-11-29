import itertools
from collections import Counter
from math import cos, pi, sin, sqrt

import pytest

from pymolsym import SymmetryOperation as Op
from pymolsym.symmetry_operation import Description, OperationMap

from .test_character_tables import CLASSES

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
E = Op.identity()

# hand-written matrices of operations about the coordinate axes
MATRICES = [
    (Op.identity(), ((1, 0, 0), (0, 1, 0), (0, 0, 1))),
    (Op.inversion(), ((-1, 0, 0), (0, -1, 0), (0, 0, -1))),
    (Op.rotation(Z, 4), ((0, -1, 0), (1, 0, 0), (0, 0, 1))),
    (Op.rotation(Z, 4, 3), ((0, 1, 0), (-1, 0, 0), (0, 0, 1))),
    (Op.rotation(Z, 2), ((-1, 0, 0), (0, -1, 0), (0, 0, 1))),
    (Op.rotation(X, 2), ((1, 0, 0), (0, -1, 0), (0, 0, -1))),
    (Op.rotation(Y, 4), ((0, 0, 1), (0, 1, 0), (-1, 0, 0))),
    (Op.rotation((1, 1, 1), 3), ((0, 0, 1), (1, 0, 0), (0, 1, 0))),  # x -> y -> z -> x
    (Op.reflection(Z), ((1, 0, 0), (0, 1, 0), (0, 0, -1))),
    (Op.reflection(Y), ((1, 0, 0), (0, -1, 0), (0, 0, 1))),
    (Op.reflection((1, -1, 0)), ((0, 1, 0), (1, 0, 0), (0, 0, 1))),  # swaps x and y
    (Op.improper_rotation(Z, 4), ((0, -1, 0), (1, 0, 0), (0, 0, -1))),
]


@pytest.mark.parametrize('op, matrix', MATRICES, ids=lambda x: str(x) if isinstance(x, Op) else '')
def test_constructors_give_expected_matrices(op, matrix):
    assert op == Op(matrix)
    assert all(abs(a - b) < 1e-12 for ra, rb in zip(op.matrix, matrix) for a, b in zip(ra, rb))


def test_rotations_follow_the_right_hand_rule():
    assert Op.rotation(Z, 4)(X) == pytest.approx(Y)
    assert Op.rotation(X, 4)(Y) == pytest.approx(Z)
    assert Op.rotation(Y, 4)(Z) == pytest.approx(X)
    c6 = Op.rotation(Z, 6)
    assert c6(X) == pytest.approx((cos(pi / 3), sin(pi / 3), 0))


def test_composition_applies_right_operand_first():
    c4, sigma = Op.rotation(Z, 4), Op.reflection(Y)
    for v in [X, Y, Z, (1, 2, 3)]:
        assert (sigma * c4)(v) == pytest.approx(sigma(c4(v)))
        assert (c4 * sigma)(v) == pytest.approx(c4(sigma(v)))
    assert sigma * c4 != c4 * sigma


@pytest.mark.parametrize('n', range(1, 9))
def test_improper_rotation_is_reflection_times_rotation(n):
    sigma = Op.reflection(Z)
    for k in range(-n, 2 * n + 1):
        assert Op.improper_rotation(Z, n, k) == sigma ** k * Op.rotation(Z, n, k), k
        assert Op.improper_rotation(Z, n, k) == Op.improper_rotation(Z, n) ** k, k


def test_special_improper_rotations():
    assert Op.improper_rotation(Z, 1) == Op.reflection(Z)
    assert Op.improper_rotation(Z, 2) == Op.inversion()
    assert Op.improper_rotation(Z, 4, 2) == Op.rotation(Z, 2)


@pytest.mark.parametrize('axis', [X, Z, (1, 2, 3), (-1, 0.5, 0)])
def test_rotation_powers(axis):
    for n in range(1, 9):
        assert Op.rotation(axis, n, n) == E
        assert Op.rotation(axis, n, n + 1) == Op.rotation(axis, n)
        assert Op.rotation(axis, n, -1) == Op.rotation(axis, n).inverse()
        assert Op.rotation(tuple(-x for x in axis), n) == Op.rotation(axis, n, -1)
        for k in range(n):
            assert Op.rotation(axis, n, k) == Op.rotation(axis, n) ** k


def test_axis_length_does_not_matter():
    assert Op.rotation((0, 0, 5), 3) == Op.rotation(Z, 3)
    assert Op.reflection((2, 0, 0)) == Op.reflection(X)


# --- classification ----------------------------------------------------------------

HALF_SQRT3 = sqrt(3) / 2


@pytest.mark.parametrize('op, kind, axis, n, k, text', [
    (Op.identity(), 'E', None, 1, 1, 'E'),
    (Op.inversion(), 'i', None, 1, 1, 'i'),
    (Op.rotation(Z, 6), 'C', Z, 6, 1, 'C6(z)'),
    (Op.rotation(Z, 6, 5), 'C', Z, 6, 5, 'C6^5(z)'),
    (Op.rotation((0, 0, -1), 6), 'C', Z, 6, 5, 'C6^5(z)'),
    (Op.rotation(Z, 6, 2), 'C', Z, 3, 1, 'C3(z)'),
    (Op.rotation(Z, 6, 3), 'C', Z, 2, 1, 'C2(z)'),
    (Op.rotation((-1, 0, 0), 2), 'C', X, 2, 1, 'C2(x)'),
    (Op.rotation(Y, 4, 3), 'C', Y, 4, 3, 'C4^3(y)'),
    (Op.rotation((HALF_SQRT3, 0.5, 0), 2), 'C', (HALF_SQRT3, 0.5, 0), 2, 1, 'C2((0.866025, 0.5, 0))'),
    (Op.rotation((1, 1, 1), 3, 2), 'C', (1 / sqrt(3),) * 3, 3, 2, 'C3^2((0.57735, 0.57735, 0.57735))'),
    (Op.reflection((0, 0, -1)), 'σ', Z, 1, 1, 'σ(xy)'),
    (Op.reflection(Y), 'σ', Y, 1, 1, 'σ(xz)'),
    (Op.reflection(X), 'σ', X, 1, 1, 'σ(yz)'),
    (Op.reflection((0.5, -HALF_SQRT3, 0)), 'σ', (0.5, -HALF_SQRT3, 0), 1, 1, 'σ(⊥(0.5, -0.866025, 0))'),
    (Op.improper_rotation(Z, 6), 'S', Z, 6, 1, 'S6(z)'),
    (Op.improper_rotation(Z, 6, 5), 'S', Z, 6, 5, 'S6^5(z)'),
    (Op.improper_rotation(Z, 3), 'S', Z, 3, 1, 'S3(z)'),
    (Op.improper_rotation(Z, 3, 5), 'S', Z, 3, 5, 'S3^5(z)'),
    (Op.improper_rotation((0, 0, -1), 4), 'S', Z, 4, 3, 'S4^3(z)'),
    (Op.improper_rotation(Z, 6, 3), 'i', None, 1, 1, 'i'),
], ids=lambda x: x if isinstance(x, str) and len(x) > 1 else None)
def test_describe_and_str(op, kind, axis, n, k, text):
    description = op.describe()
    assert isinstance(description, Description)
    assert (description.kind, description.n, description.k) == (kind, n, k)
    if axis is None:
        assert description.axis is None
    else:
        assert description.axis == pytest.approx(axis)
    assert str(op) == text


@pytest.mark.parametrize('op, order', [
    (Op.identity(), 1), (Op.inversion(), 2), (Op.reflection(Z), 2),
    (Op.rotation(Z, 6), 6), (Op.rotation(Z, 6, 5), 6), (Op.rotation(Z, 6, 2), 3), (Op.rotation(Z, 6, 3), 2),
    (Op.improper_rotation(Z, 6), 6), (Op.improper_rotation(Z, 3), 6), (Op.improper_rotation(Z, 3, 5), 6),
    (Op.improper_rotation(Z, 4), 4), (Op.improper_rotation(Z, 5), 10), (Op.improper_rotation(Z, 8, 3), 8),
])
def test_order(op, order):
    assert op.order == order
    assert op ** order == E
    assert all(op ** m != E for m in range(1, order))


def test_order_by_brute_force():
    for n in range(1, 13):
        for k in range(n):
            for op in (Op.rotation((1, 2, 2), n, k), Op.improper_rotation((1, 2, 2), n, k)):
                m = next(m for m in range(1, 100) if op ** m == E)
                assert op.order == m, str(op)


def test_classification_survives_round_trip():
    """Rebuilding an operation from its own description gives the same operation."""
    build = {'E': lambda a, n, k: Op.identity(), 'i': lambda a, n, k: Op.inversion(),
             'C': Op.rotation, 'S': Op.improper_rotation, 'σ': lambda a, n, k: Op.reflection(a)}
    for n in range(1, 13):
        for k in range(2 * n):
            for op in (Op.rotation((1, -2, 2), n, k), Op.improper_rotation((1, -2, 2), n, k)):
                kind, axis, m, j = op.describe()
                assert build[kind](axis, m, j) == op, str(op)


@pytest.mark.parametrize('op', [op for op, _ in MATRICES] + [
    Op.rotation((HALF_SQRT3, 0.5, 0), 2), Op.reflection((1, 2, 3)), Op.improper_rotation((1, 1, 0), 6, 5),
    Op.rotation(Z, 7, 3),
], ids=str)
def test_repr_round_trips(op):
    assert eval(repr(op), {'SymmetryOperation': Op}) == op


def test_repr_of_coordinate_axes_is_tidy():
    assert repr(Op.rotation(Z, 6, 5)) == 'SymmetryOperation.rotation((0, 0, 1), 6, 5)'
    assert repr(Op.improper_rotation(Z, 3, 5)) == 'SymmetryOperation.improper_rotation((0, 0, 1), 3, 5)'
    assert repr(Op.reflection(Y)) == 'SymmetryOperation.reflection((0, 1, 0))'
    text = repr(Op.rotation((HALF_SQRT3, 0.5, 0), 2))
    assert text.startswith('SymmetryOperation.rotation((0.8660254037')
    assert text.endswith(', 0.5, 0.0), 2)')  # no 0.5000000000000001 or -3.5e-17


def test_rotation_of_infinite_order():
    angle = 1.0  # radians: not a rational fraction of a turn
    op = Op(((cos(angle), -sin(angle), 0), (sin(angle), cos(angle), 0), (0, 0, 1)))
    with pytest.raises(ValueError, match='not of finite order'):
        op.describe()
    with pytest.raises(ValueError):
        op.order
    assert str(op) == repr(op)
    assert repr(op).startswith('SymmetryOperation(((')
    assert eval(repr(op), {'SymmetryOperation': Op}) == op


# --- algebra and identity ------------------------------------------------------------

def test_inverse():
    for op, _ in MATRICES:
        assert op * op.inverse() == E == op.inverse() * op
        assert op ** -1 == op.inverse()
        assert op ** 0 == E
        assert op ** 1 == op


def test_power_with_other_types_raises():
    with pytest.raises(TypeError):
        Op.rotation(Z, 2) ** 1.0
    with pytest.raises(TypeError):
        Op.rotation(Z, 2) ** True


def test_equality_tolerates_rounding_errors():
    c6 = Op.rotation(Z, 6)
    assert c6 ** 6 == E
    assert hash(c6 ** 6) == hash(E)
    assert c6 ** 2 == Op.rotation(Z, 3)
    assert len({c6 ** k for k in range(60)}) == 6
    assert c6 != Op.rotation(Z, 6, 5)


@pytest.mark.parametrize('n', [24, 25, 67, 97, 150])
def test_powers_equal_the_rotation_by_the_multiple_angle(n):
    # rounding every product to 12 decimals made these differ, eg. C67**20 and C67^20
    cn, sn = Op.rotation(Z, n), Op.improper_rotation(Z, n)
    power, improper_power = E, E
    for k in range(1, 2 * n + 1):
        power, improper_power = cn * power, sn * improper_power
        assert power == Op.rotation(Z, n, k), k
        assert improper_power == Op.improper_rotation(Z, n, k), k


def test_long_products_stay_orthogonal():
    s96 = Op.improper_rotation(Z, 96)
    assert (s96 ** 95) ** 95 == s96  # 95 * 95 = 1 (mod 192); raised "matrix is not orthogonal"


def test_only_multiples_of_one_half_are_snapped():
    c12 = Op.rotation(Z, 12)
    assert c12.matrix[0] == (cos(pi / 6), -0.5, 0.0)
    assert (c12 ** 3).matrix == ((0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0))
    assert str(Op.rotation(Z, 4).matrix[0][0]) == '0.0'  # not -0.0 or 6.1e-17


def _rotation_with_cosine(c):
    s = sqrt(1 - c * c)
    return Op(((c, -s, 0), (s, c, 0), (0, 0, 1)))


def test_operation_map_finds_operations_across_a_grid_boundary():
    # 0.300084635 lies on a boundary of the grid of 1e-8: the matrices round to different keys
    below, above = _rotation_with_cosine(0.300084635 - 1e-12), _rotation_with_cosine(0.300084635 + 1e-12)
    assert below != above
    ops = OperationMap([(below, 'below')])
    assert above in ops and ops[above] == 'below'
    ops[above] = 'above'
    assert len(ops) == 1 and ops[below] == 'above' and list(ops)[0] is below
    assert below in OperationMap([(above, None)])


def test_operation_map_does_not_find_other_operations():
    ops = OperationMap((Op.rotation(Z, 7, k), k) for k in range(7))
    assert len(ops) == 7 and [ops[op] for op in ops] == list(range(7))
    assert ops[Op.rotation(Z, 7) ** 3] == 3
    for other in [Op.rotation(Z, 14), Op.reflection(Z), _rotation_with_cosine(0.300084635 - 1e-12),
                  _rotation_with_cosine(0.300084635 + 2e-8)]:
        assert other not in ops
        with pytest.raises(KeyError):
            ops[other]
    assert _rotation_with_cosine(0.300084635 + 2e-8) not in OperationMap([(_rotation_with_cosine(0.300084635), 0)])


def test_matrix_with_nan_raises():
    with pytest.raises(ValueError, match='not orthogonal'):
        Op(((float('nan'), 0, 0), (0, 1, 0), (0, 0, 1)))


def test_comparison_with_other_types():
    assert Op.identity() != ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    assert Op.identity() != 1


def test_multiplication_with_other_types_raises():
    with pytest.raises(TypeError):
        2 * Op.identity()
    with pytest.raises(TypeError):
        Op.identity() * ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def test_properties():
    c3, s3 = Op.rotation(Z, 3), Op.improper_rotation(Z, 3)
    assert (c3.determinant, c3.is_proper) == (1, True)
    assert (s3.determinant, s3.is_proper) == (-1, False)
    assert c3.trace == pytest.approx(0)
    assert s3.trace == pytest.approx(-2)
    assert Op.inversion().trace == -3
    assert isinstance(c3.matrix, tuple) and all(isinstance(row, tuple) for row in c3.matrix)
    assert c3((1, 0, 0)) == pytest.approx((-0.5, HALF_SQRT3, 0))


# --- validation ----------------------------------------------------------------------

@pytest.mark.parametrize('matrix', [
    ((1, 0, 0), (0, 1, 0), (0, 0, 2)),
    ((1, 1, 0), (0, 1, 0), (0, 0, 1)),
    ((1, 0), (0, 1)),
    ((1, 0, 0), (0, 1, 0)),
    ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)),
])
def test_invalid_matrix_raises(matrix):
    with pytest.raises(ValueError):
        Op(matrix)


@pytest.mark.parametrize('make', [
    lambda: Op.rotation((0, 0, 0), 2),
    lambda: Op.reflection((0, 0, 0)),
    lambda: Op.rotation((0, 1), 2),
    lambda: Op.rotation(Z, 0),
    lambda: Op.improper_rotation(Z, -2),
    lambda: Op.identity()((1, 2)),
])
def test_invalid_arguments_raise_value_error(make):
    with pytest.raises(ValueError):
        make()


@pytest.mark.parametrize('make', [
    lambda: Op.rotation(Z, 2.0),
    lambda: Op.rotation(Z, 2, 1.0),
    lambda: Op.improper_rotation(Z, True),
])
def test_non_integer_n_or_k_raises(make):
    with pytest.raises(TypeError):
        make()


# --- groups --------------------------------------------------------------------------

def closure(generators, limit=120):
    """All products of the generators; fails instead of looping if equality is broken."""
    group = {E}
    frontier = set(generators)
    while frontier:
        group |= frontier
        assert len(group) <= limit, 'no finite group: equality or hashing is broken'
        frontier = {a * b for a in group for b in group} - group
    return group


def test_d6h_from_generators():
    """Katzer's generators of D6h: C6, C2' (along x) and i."""
    d6h = closure([Op.rotation(Z, 6), Op.rotation(X, 2), Op.inversion()])
    assert len(d6h) == 24
    kinds = Counter((op.describe().kind, op.describe().n) for op in d6h)
    assert kinds == {('E', 1): 1, ('C', 6): 2, ('C', 3): 2, ('C', 2): 7, ('i', 1): 1,
                     ('S', 6): 2, ('S', 3): 2, ('σ', 1): 7}
    assert {str(op) for op in d6h} >= {'E', 'C6(z)', 'C6^5(z)', 'C2(x)', 'C2(y)', 'σ(xy)', 'σ(xz)', 'σ(yz)',
                                       'S6(z)', 'S6^5(z)', 'S3(z)', 'S3^5(z)', 'i'}


@pytest.mark.parametrize('name, size', [('C1', 1), ('C2v', 4), ('D3', 6), ('D2h', 8), ('D6h', 24)])
def test_class_representatives_generate_the_group(name, size):
    """The representatives used to check the character tables generate groups of the right order."""
    group = closure([Op(m) for _, m in CLASSES[name]])
    assert len(group) == size


# Constructor for each class representative in tests/test_character_tables.py
REPRESENTATIVES = {
    'E': Op.identity(), 'i': Op.inversion(),
    'C2': Op.rotation(Z, 2), 'C2(z)': Op.rotation(Z, 2), "C2'(x)": Op.rotation(X, 2), 'C2"(y)': Op.rotation(Y, 2),
    '2C3': Op.rotation(Z, 3), '2C6': Op.rotation(Z, 6),
    '3C2': Op.rotation(X, 2), "3C2'": Op.rotation(X, 2), "3C2''": Op.rotation((HALF_SQRT3, 0.5, 0), 2),
    '2S6': Op.improper_rotation(Z, 6), '2S3': Op.improper_rotation(Z, 3),
    'σh': Op.reflection(Z), 'σh(xy)': Op.reflection(Z),
    'σv(xz)': Op.reflection(Y), 'σd(yz)': Op.reflection(X),
    '3σv': Op.reflection(Y), '3σd': Op.reflection((-0.5, HALF_SQRT3, 0)),
}


def test_character_table_representatives_match_constructors():
    for name, classes in CLASSES.items():
        for label, matrix in classes:
            assert Op(matrix) == REPRESENTATIVES[label], (name, label)
