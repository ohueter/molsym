"""
Tests for the derivation of character tables and Mulliken symbols from the generators of a
group (pymolsym.character_table), also for groups that pymolsym does not define (yet).
"""
from cmath import exp
from functools import lru_cache
from math import cos, pi

import pytest

from pymolsym import character_table
from pymolsym.character_table import character, characters, mulliken_table
from pymolsym.exact import Axial, Polyhedral
from pymolsym.pointgroup import _closure, _conjugacy_classes, _multiplication_table

# operations about z, C2 about x and the reflection in the xz plane
C, S, C2X, SIGMA_XZ = Axial.rotation, Axial.improper_rotation, Axial.c2(), Axial.reflection()
I, SIGMA_H = Axial.INVERSION, Axial.SIGMA_H

GENERATORS = {
    'C1': [],
    'Ci': [I],
    'Cs': [SIGMA_H],
    'C3': [C(3)],
    'S4': [S(4)],
    'C2h': [C(2), I],
    'C3h': [C(3), SIGMA_H],
    'D2': [C(2), C2X],
    'C4v': [C(4), SIGMA_XZ],
    'C5v': [C(5), SIGMA_XZ],
    'C6v': [C(6), SIGMA_XZ],
    'D2d': [S(4), C2X],
    'D3d': [C(3), C2X, I],
    'D3h': [C(3), C2X, SIGMA_H],
    'D4d': [S(8), C2X],
    'D4h': [C(4), C2X, I],
    'D5h': [C(5), C2X, SIGMA_H],
    'D6d': [S(12), C2X],
    'T': [Polyhedral.C2, Polyhedral.C3],
    'Td': [Polyhedral.S4, Polyhedral.C3],
    'O': [Polyhedral.C4, Polyhedral.C3],
    'Ih': [Polyhedral.C2, Polyhedral.C3, Polyhedral.C5, Polyhedral.INVERSION],
}

# Mulliken symbols in textbook order (eg. Cotton, Katzer)
SYMBOLS = {
    'C1': 'a',
    'Ci': 'ag au',
    'Cs': 'ap app',
    'C3': 'a ea eb',
    'S4': 'a b ea eb',
    'C3h': 'ap epa epb app eppa eppb',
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
    'T': 'a ea eb t',
    'Td': 'a1 a2 e t1 t2',
    'O': 'a1 a2 e t1 t2',
    'Ih': 'ag t1g t2g gg hg au t1u t2u gu hu',
}


@lru_cache(maxsize=None)
def derive(name):
    """Classes (of exact operations) and irreps (as spectra) of a group, with columns in a fixed order."""
    elements, images = _closure(GENERATORS[name])
    table = _multiplication_table(images)
    classes = _conjugacy_classes(table)
    return [[elements[i] for i in c] for c in classes], characters(table, classes)


def table_of(name):
    """Classes and character table of a group."""
    classes, irreps = derive(name)
    return classes, [tuple(character(spectrum) for spectrum in irrep) for irrep in irreps]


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
    c3 = C(3)
    values = sorted((column(classes, irrep, c3) for irrep in table), key=lambda z: complex(z).imag)
    omega = exp(2j * pi / 3)
    assert values[0] == pytest.approx(omega.conjugate()) and type(values[0]) is complex
    assert values[1] == 1
    assert values[2] == pytest.approx(omega)


def test_irrational_characters_of_c5v():
    classes, table = table_of('C5v')
    values = sorted(column(classes, irrep, C(5)) for irrep in table if irrep[0] == 2)
    assert values == [round(2 * cos(4 * pi / 5), 12), round(2 * cos(2 * pi / 5), 12)]
    assert all(type(x) is float for x in values)


def test_icosahedral_dimensions():
    _, table = table_of('Ih')
    assert sorted(irrep[0] for irrep in table) == [1, 1, 3, 3, 3, 3, 4, 4, 5, 5]


@pytest.mark.parametrize('name', SYMBOLS)
def test_mulliken_symbols(name):
    classes, irreps = derive(name)
    assert ' '.join(s for s, _ in mulliken_table(classes, irreps)) == SYMBOLS[name]


@pytest.mark.parametrize('name', SYMBOLS)
def test_mulliken_table_keeps_the_irreps(name):
    classes, irreps = derive(name)
    assert sorted(irrep for _, irrep in mulliken_table(classes, irreps)) == sorted(irreps)


@pytest.mark.parametrize('name', GENERATORS)
def test_spectra(name):
    # one multiplicity per eigenvalue exp(2πik/o) of an operation of order o; they add up to the dimension
    classes, irreps = derive(name)
    for irrep in irreps:
        dimension = irrep[0][0]
        for members, spectrum in zip(classes, irrep):
            order = next(m for m in range(1, 200) if _power(members[0], m) == _power(members[0], 0))
            assert len(spectrum) == order and sum(spectrum) == dimension and min(spectrum) >= 0


def _power(element, exponent):
    result = element * element.inverse()
    for _ in range(exponent):
        result = element * result
    return result


def test_e_subscript_follows_principal_rotation():
    # E_k: C6 acts as a rotation by 2πk/6, so χ(C6) = 2cos(2πk/6)
    classes, irreps = derive('C6v')
    for symbol, irrep in mulliken_table(classes, irreps):
        if symbol.startswith('e'):
            assert character(column(classes, irrep, C(6))) == round(2 * cos(2 * pi * int(symbol[1]) / 6))


def test_b_symbols_of_d2d_follow_s4():
    # B is antisymmetric under S4, but symmetric under C2 = S4^2
    classes, irreps = derive('D2d')
    for symbol, irrep in mulliken_table(classes, irreps):
        if symbol.startswith('b'):
            assert character(column(classes, irrep, S(4))) == -1
            assert character(column(classes, irrep, C(2))) == 1


def test_duplicate_symbols_raise():
    classes, irreps = derive('C4v')
    with pytest.raises(ValueError, match='same Mulliken symbol'):
        mulliken_table(classes, irreps + irreps[:1])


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
