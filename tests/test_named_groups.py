"""Tests for the named point group classes (pymolsym.named_groups)."""
import copy
import pickle

import pytest

import pymolsym
from pymolsym import IrreducibleRepresentation, PointGroup, named_groups

NAMES = (
    'C1 Cs Ci C2 C3 C4 C5 C6 C2v C3v C4v C5v C6v C2h C3h C4h C5h C6h D2 D3 D4 D5 D6 '
    'D2h D3h D4h D5h D6h D2d D3d D4d D5d D6d S4 S6 S8 T Td Th O Oh I Ih').split()
LINEAR = ['Cinfv', 'Dinfh']
NOT_IN_STAR_IMPORT = ['T', 'O', 'I']


def test_named_classes():
    assert [cls.__name__ for cls in named_groups.PointGroupABC.__subclasses__()] == NAMES + LINEAR


@pytest.mark.parametrize('name', NAMES)
def test_named_class_is_its_point_group(name):
    cls = getattr(pymolsym, name)
    pg = cls()
    assert isinstance(pg, PointGroup) and pg == PointGroup(name) and hash(pg) == hash(PointGroup(name))
    assert str(pg) == name and repr(pg) == name + '()'
    assert pg.elements.keys() == PointGroup(name).elements.keys()


@pytest.mark.parametrize('name', NAMES)
def test_named_class_with_symbol_gives_the_irrep(name):
    cls = getattr(pymolsym, name)
    symbol = list(cls().elements)[-1]
    irrep = cls(symbol)
    assert isinstance(irrep, IrreducibleRepresentation) and irrep == PointGroup(name).irrep(symbol)
    assert cls(symbol.upper()) == irrep and str(irrep) == symbol
    assert repr(irrep).startswith('IrreducibleRepresentation(pg={}(), irrep='.format(name))
    with pytest.raises(AttributeError, match='does not exist in point group {}$'.format(name)):
        cls('xyz')


@pytest.mark.parametrize('name', ['Cs', 'D3h', 'S4', 'Td', 'I'])
def test_named_groups_can_be_copied_and_pickled(name):
    pg = getattr(pymolsym, name)()
    for clone in (copy.copy(pg), copy.deepcopy(pg), pickle.loads(pickle.dumps(pg))):
        assert type(clone) is type(pg) and clone == pg and repr(clone) == repr(pg)


def test_star_import():
    assert named_groups.__all__ == [name for name in NAMES + LINEAR if name not in NOT_IN_STAR_IMPORT]
    namespace = {}
    exec('from pymolsym import *', namespace)
    assert all(namespace[name] is getattr(named_groups, name) for name in named_groups.__all__)
    assert not any(name in namespace for name in NOT_IN_STAR_IMPORT)
    assert set(namespace) - {'__builtins__'} == set(pymolsym.__all__)
    assert set(pymolsym.__all__) == set(named_groups.__all__) | {
        'PointGroup', 'IrreducibleRepresentation', 'ConjugacyClass', 'SymmetryOperation'}


@pytest.mark.parametrize('name, text', [('Cinfv', 'C∞v'), ('Dinfh', 'D∞h')])
def test_named_linear_groups(name, text):
    cls = getattr(pymolsym, name)
    pg = cls()
    assert pg == PointGroup(text) == PointGroup(name) and str(pg) == text and repr(pg) == name + '()'
    assert cls(str(pg.ts)) is not None and cls(str(pg.ts)) == PointGroup(text).ts
    assert repr(pg.ts) == "{}()('{}')".format(name, pg.ts)
    for clone in (copy.copy(pg), copy.deepcopy(pg), pickle.loads(pickle.dumps(pg))):
        assert type(clone) is type(pg) and clone == pg


def test_single_letter_groups_are_imported_by_name():
    from pymolsym import I, O, T
    assert (T(), O(), I()) == (PointGroup('T'), PointGroup('O'), PointGroup('I'))
    assert str(O('t1')) == 't1'


def test_products_across_named_and_unnamed_groups():
    assert pymolsym.D6h().e1g * PointGroup('D6h').e1g == pymolsym.D6h().e1g ** 2
    assert str(pymolsym.Oh('t2g').lower(pymolsym.D4h())[0]) == 'b2g'
