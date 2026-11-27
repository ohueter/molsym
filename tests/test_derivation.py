"""
Tests for the derivation of character tables and Mulliken symbols from the classes of a group
(molsym.character_table), also for groups that molsym does not define (yet).
"""
from cmath import exp
from functools import lru_cache
from math import cos, pi, sqrt

import pytest

from molsym import ConjugacyClass, SymmetryOperation as Op
from molsym import character_table, pointgroup
from molsym.character_table import characters, mulliken_table
from molsym.pointgroup import _closure, _conjugacy_classes

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
C, S, SIGMA, I = Op.rotation, Op.improper_rotation, Op.reflection, Op.inversion()
PHI = (1 + sqrt(5)) / 2

GENERATORS = {
    'C1': [],
    'Ci': [I],
    'Cs': [SIGMA(Z)],
    'C3': [C(Z, 3)],
    'S4': [S(Z, 4)],
    'C2h': [C(Z, 2), I],
    'C3h': [C(Z, 3), SIGMA(Z)],
    'D2': [C(Z, 2), C(X, 2)],
    'C4v': [C(Z, 4), SIGMA(Y)],
    'C5v': [C(Z, 5), SIGMA(Y)],
    'C6v': [C(Z, 6), SIGMA(Y)],
    'D2d': [S(Z, 4), C(X, 2)],
    'D3d': [C(Z, 3), C(X, 2), I],
    'D3h': [C(Z, 3), C(X, 2), SIGMA(Z)],
    'D4d': [S(Z, 8), C(X, 2)],
    'D4h': [C(Z, 4), C(X, 2), I],
    'D5h': [C(Z, 5), C(X, 2), SIGMA(Z)],
    'D6d': [S(Z, 12), C(X, 2)],
    'T': [C(Z, 2), C((1, 1, 1), 3)],
    'Td': [S(Z, 4), C((1, 1, 1), 3)],
    'O': [C(Z, 4), C((1, 1, 1), 3)],
    'Ih': [C(Z, 2), C((1, 1, 1), 3), C((0, 1, PHI), 5), I],
}

# Mulliken symbols in textbook order (eg. Cotton, Katzer)
SYMBOLS = {
    'C1': 'a',
    'Ci': 'ag au',
    'Cs': 'ap app',
    'C2h': 'ag bg au bu',
    'D2': 'a b1 b2 b3',
    'C4v': 'a1 a2 b1 b2 e',
    'C5v': 'a1 a2 e1 e2',
    'C6v': 'a1 a2 b1 b2 e1 e2',
    'D2d': 'a1 a2 b1 b2 e',
    'D3d': 'a1g a2g eg a1u a2u eu',
    'D3h': 'a1p a2p ep a1pp a2pp epp',
    'D4d': 'a1 a2 b1 b2 e1 e2 e3',
    'D4h': 'a1g a2g b1g b2g eg a1u a2u b1u b2u eu',
    'D5h': 'a1p a2p e1p e2p a1pp a2pp e1pp e2pp',
    'D6d': 'a1 a2 b1 b2 e1 e2 e3 e4 e5',
}


def classes_of(name):
    return [ConjugacyClass(str(c[0]), c) for c in _conjugacy_classes(_closure(GENERATORS[name]))]


@lru_cache(maxsize=None)
def table_of(name):
    """Classes and derived character table of a group, with columns in a fixed order."""
    classes = classes_of(name)
    return classes, characters(classes)


def column(classes, irrep, op):
    return irrep[next(i for i, c in enumerate(classes) if op in c)]


@pytest.mark.parametrize('name', GENERATORS)
def test_number_of_irreps_and_dimensions(name):
    classes, table = table_of(name)
    order = sum(len(c) for c in classes)
    assert len(table) == len(classes)
    assert sum(irrep[0] ** 2 for irrep in table) == order
    assert all(type(irrep[0]) is int for irrep in table)
    assert table.count((1,) * len(classes)) == 1  # one totally symmetric irrep


@pytest.mark.parametrize('name', GENERATORS)
def test_row_orthogonality(name):
    classes, table = table_of(name)
    order = sum(len(c) for c in classes)
    for a in table:
        for b in table:
            product = sum(len(c) * x * complex(y).conjugate() for c, x, y in zip(classes, a, b))
            assert abs(product - (order if a is b else 0)) < 1e-9


@pytest.mark.parametrize('name', GENERATORS)
def test_column_orthogonality(name):
    classes, table = table_of(name)
    order = sum(len(c) for c in classes)
    for i, ci in enumerate(classes):
        for j in range(len(classes)):
            product = sum(irrep[i] * complex(irrep[j]).conjugate() for irrep in table)
            assert abs(product - (order / len(ci) if i == j else 0)) < 1e-9


def test_complex_characters_of_c3():
    classes, table = table_of('C3')
    c3 = C(Z, 3)
    values = sorted((column(classes, irrep, c3) for irrep in table), key=lambda z: complex(z).imag)
    omega = exp(2j * pi / 3)
    assert values[0] == pytest.approx(omega.conjugate()) and type(values[0]) is complex
    assert values[1] == 1
    assert values[2] == pytest.approx(omega)


def test_irrational_characters_of_c5v():
    classes, table = table_of('C5v')
    values = sorted(column(classes, irrep, C(Z, 5)) for irrep in table if irrep[0] == 2)
    assert values == [round(2 * cos(4 * pi / 5), 12), round(2 * cos(2 * pi / 5), 12)]
    assert all(type(x) is float for x in values)


def test_icosahedral_dimensions():
    _, table = table_of('Ih')
    assert sorted(irrep[0] for irrep in table) == [1, 1, 3, 3, 3, 3, 4, 4, 5, 5]


@pytest.mark.parametrize('name', SYMBOLS)
def test_mulliken_symbols(name):
    classes, table = table_of(name)
    assert ' '.join(s for s, _ in mulliken_table(classes, table)) == SYMBOLS[name]


@pytest.mark.parametrize('name', SYMBOLS)
def test_mulliken_table_keeps_the_characters(name):
    classes, table = table_of(name)
    assert sorted(irrep for _, irrep in mulliken_table(classes, table)) == sorted(table)


def test_e_subscript_follows_principal_rotation():
    # E_k: C6 acts as a rotation by 2πk/6, so χ(C6) = 2cos(2πk/6)
    classes, table = table_of('C6v')
    for symbol, irrep in mulliken_table(classes, table):
        if symbol.startswith('e'):
            assert column(classes, irrep, C(Z, 6)) == round(2 * cos(2 * pi * int(symbol[1]) / 6))


def test_b_symbols_of_d2d_follow_s4():
    # B is antisymmetric under S4, but symmetric under C2 = S4^2
    classes, table = table_of('D2d')
    for symbol, irrep in mulliken_table(classes, table):
        if symbol.startswith('b'):
            assert column(classes, irrep, S(Z, 4)) == -1
            assert column(classes, irrep, C(Z, 2)) == 1


@pytest.mark.parametrize('name', ['C3', 'C3h', 'S4', 'T'])
def test_mulliken_symbols_for_complex_characters_are_not_implemented(name):
    with pytest.raises(NotImplementedError, match='complex'):
        mulliken_table(*table_of(name))


@pytest.mark.parametrize('name', ['Td', 'O', 'Ih'])
def test_mulliken_symbols_for_cubic_groups_are_not_implemented(name):
    with pytest.raises(NotImplementedError, match='principal axis'):
        mulliken_table(*table_of(name))


def test_duplicate_symbols_raise():
    classes, table = table_of('C4v')
    with pytest.raises(ValueError, match='same Mulliken symbol'):
        mulliken_table(classes, table + table[:1])


def test_point_groups_with_non_integer_characters_are_not_supported(monkeypatch):
    spec = [('E', Op.identity()), ('C5', C(Z, 5)), ('C5²', C(Z, 5, 2)), ('σv', SIGMA(Y))]
    monkeypatch.setitem(pointgroup._DEFINITIONS, ('cnv', 5), (GENERATORS['C5v'], spec))
    pointgroup._generate.cache_clear()
    try:
        with pytest.raises(NotImplementedError, match='non-integer'):
            pointgroup.PointGroup('C5v')
    finally:
        pointgroup._generate.cache_clear()


# --- helpers ------------------------------------------------------------------------

@pytest.mark.parametrize('exponent, order, prime', [(1, 1, 3), (2, 4, 5), (6, 24, 13), (12, 48, 37), (30, 120, 31)])
def test_choose_prime(exponent, order, prime):
    assert character_table._choose_prime(exponent, order) == prime


@pytest.mark.parametrize('e, p', [(1, 3), (2, 5), (6, 13), (12, 37), (30, 31)])
def test_root_of_unity_is_primitive(e, p):
    z = character_table._root_of_unity(e, p)
    assert [pow(z, k, p) == 1 for k in range(1, e + 1)] == [False] * (e - 1) + [True]


@pytest.mark.parametrize('value, expected', [
    (complex(2, 1e-12), 2), (complex(-1e-12, 0), 0), (complex(0.5, 0), 0.5),
    (complex(-0.5, 0.8660254037844386), complex(-0.5, 0.866025403784)),
])
def test_number(value, expected):
    result = character_table._number(value)
    assert result == expected and type(result) is type(expected)


def test_nullspace():
    # x + 2y + 3z = 0 (mod 7), y + z = 0 (mod 7)
    basis = character_table._nullspace([[1, 2, 3], [0, 1, 1]], 3, 7)
    assert basis == [[6, 6, 1]]
    assert character_table._nullspace([[0, 0]], 2, 5) == [[1, 0], [0, 1]]
