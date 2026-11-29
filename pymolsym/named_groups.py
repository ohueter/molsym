"""
Named classes for the most common point groups, as shorthands for `PointGroup`.

``D6h()`` is ``PointGroup('D6h')``, and ``D6h('e1g')`` is its irrep e1g. There is a class for
C1, Cs, Ci, for n = 2 to 6 of Cn, Cnv, Cnh, Dn, Dnh and Dnd, for S4, S6, S8, for the cubic
and icosahedral groups, and `Cinfv` and `Dinfh` for the linear groups C∞v and D∞h. All other
point groups are made with `PointGroup`.

``from pymolsym import *`` gives all of them except `T`, `O` and `I`, whose names are too
short to be imported unasked: import them by name.

Examples
--------
    >>> d2h = D2h()
    >>> print(repr(d2h))
    D2h()

    >>> print(d2h.b2g * d2h.b1u)
    b3u

    >>> print(repr(d2h.b1g))
    IrreducibleRepresentation(pg=D2h(), irrep=(1, 1, -1, -1, 1, 1, -1, -1))

    >>> print(D2h('b2g') * D2h('b1u'))
    b3u

    >>> print(*Td().elements)
    a1 a2 e t1 t2
"""

from pymolsym.linear import LinearPointGroup
from pymolsym.pointgroup import PointGroup


class PointGroupABC(PointGroup):
    """
    Abstract base class for the named point group classes.

    The named point group classes inherit from this class and provide an abbreviation
    to the PointGroup() class, eg. C2v() as a shorthand for PointGroup('C2v'). The desired
    point group is determined by the __name__ attribute of the inheriting class.

    This class also implements in its constructor the functionality of the named point
    group classes to directly return an irreducible representation when called with
    a Mulliken symbol that represents an element of the point group.

    Parameters
    ----------
        mulliken_symbol : str, optional
            Mulliken symbol of the IrreducibleRepresentation that is to be returned.

    Returns
    -------
        PointGroup
            If mulliken_symbol is None.
        IrreducibleRepresentation
            If a Mulliken symbol of the specified point group is passed.

    Examples
    --------
        >>> D2h() == PointGroup('D2h')
        True
        >>> print(D2h('b3g'))
        b3g
        >>> print(repr(D2h('b3g')))
        IrreducibleRepresentation(pg=D2h(), irrep=(1, -1, 1, -1, 1, -1, -1, 1))
    """
    def __new__(cls, mulliken_symbol=None):
        pgobj = super().__new__(cls)
        super().__init__(pgobj, pg=cls.__name__)
        if mulliken_symbol:
            # get the IrreducibleRepresentation of ´mulliken_symbol´
            return getattr(pgobj, mulliken_symbol)
        else:
            return pgobj

    def __init__(self):
        # initializiation is already done in __new__(), but called by interpreter anyway
        pass

    def __repr__(self):
        return '{}()'.format(self.__class__.__name__)

    def __reduce__(self):
        return (self.__class__, ())


# The name of each class is the name of its point group.

class C1(PointGroupABC): pass
class Cs(PointGroupABC): pass
class Ci(PointGroupABC): pass

class C2(PointGroupABC): pass
class C3(PointGroupABC): pass
class C4(PointGroupABC): pass
class C5(PointGroupABC): pass
class C6(PointGroupABC): pass

class C2v(PointGroupABC): pass
class C3v(PointGroupABC): pass
class C4v(PointGroupABC): pass
class C5v(PointGroupABC): pass
class C6v(PointGroupABC): pass

class C2h(PointGroupABC): pass
class C3h(PointGroupABC): pass
class C4h(PointGroupABC): pass
class C5h(PointGroupABC): pass
class C6h(PointGroupABC): pass

class D2(PointGroupABC): pass
class D3(PointGroupABC): pass
class D4(PointGroupABC): pass
class D5(PointGroupABC): pass
class D6(PointGroupABC): pass

class D2h(PointGroupABC): pass
class D3h(PointGroupABC): pass
class D4h(PointGroupABC): pass
class D5h(PointGroupABC): pass
class D6h(PointGroupABC): pass

class D2d(PointGroupABC): pass
class D3d(PointGroupABC): pass
class D4d(PointGroupABC): pass
class D5d(PointGroupABC): pass
class D6d(PointGroupABC): pass

class S4(PointGroupABC): pass
class S6(PointGroupABC): pass
class S8(PointGroupABC): pass

class T(PointGroupABC): pass
class Td(PointGroupABC): pass
class Th(PointGroupABC): pass
class O(PointGroupABC): pass
class Oh(PointGroupABC): pass
class I(PointGroupABC): pass
class Ih(PointGroupABC): pass

# the linear point groups C∞v and D∞h
class Cinfv(PointGroupABC, LinearPointGroup): pass
class Dinfh(PointGroupABC, LinearPointGroup): pass


# all named classes but T, O and I
__all__ = [cls.__name__ for cls in PointGroupABC.__subclasses__() if len(cls.__name__) > 1]
