"""
Molecular symmetry point group and irreducible representation objects.

Examples
--------
    >>> d2h = D2h()
    >>> print(repr(d2h))
    D2h()

    >>> print(d2h.b2g * d2h.b1u)
    b3u

    >>> print(d2h.b2g**2)
    ag

    >>> print(repr(d2h.b1g))
    IrreducibleRepresentation(pg=D2h(), irrep=(1, 1, -1, -1, 1, 1, -1, -1))

    >>> print(D2h('b2g') * D2h('b1u'))
    b3u

    >>> d6h = PointGroup('D6h')
    >>> print(repr(d6h))
    PointGroup(pg="dnh", n=6)

    >>> product = d6h.e1g**2
    >>> print(*(str(x) for x in product))
    a1g a2g e2g

    >>> product = d6h.e2u + d6h.e1g * d6h.e2u * d6h.e2u + d6h.a1g
    >>> print(*(str(x) for x in product))
    a1g b1g b2g e1g e1g e1g e2u
"""

from collections.abc import Iterable
from functools import reduce, total_ordering
from operator import mul
from types import MappingProxyType
import re

__all__ = [
    'PointGroup', 'IrreducibleRepresentation',
    'C1', 'C2v', 'D3', 'D2h', 'D6h',
]


def flatten(items):
    """
    Yield items from any nested iterable.
    Modified from Beazley, D. and B. Jones. Recipe 4.14, Python Cookbook 3rd Ed., O'Reilly Media Inc., Sebastopol, CA (2013)
    by StackOverflow user pylang (cf. https://stackoverflow.com/a/40857703)

    Parameters
    ----------
        items : Iterable
            any (nested) iterable

    Yields
    ------
        all items from the iterable consecutively
    """
    for x in items:
        if isinstance(x, Iterable) and not isinstance(x, (str, bytes, IrreducibleRepresentation)):
            yield from flatten(x)
        else:
            yield x


# Smallest n for which a point group family gives a group of its own, and the names of
# the groups that the family produces below that bound (or for odd n, in case of Sn).
_FAMILY_MIN_N = {'cn': 1, 'cnv': 2, 'cnh': 2, 'dn': 2, 'dnh': 2, 'dnd': 2, 'sn': 4}
_LOW_N_EQUIVALENTS = {
    ('cnv', 1): 'Cs', ('cnh', 1): 'Cs', ('sn', 1): 'Cs', ('sn', 2): 'Ci',
    ('dn', 1): 'C2', ('dnh', 1): 'C2v', ('dnd', 1): 'C2h',
}


class PointGroup(object):
    """
    Representation of a molecular symmetry point group.

    Parameters
    ----------
        pg : string
            Name of the point group, case-insensitive.
            If a complete name is given, eg. ´D2h´, then the second parameter n is ignored.
            If the name is given as ´Dnh´, the point group order n has to be specified.
        n : int, optional
            Order of the highest-order symmetry operation. Required for family names
            such as ´Dnh´, ignored otherwise.

    Raises
    ------
        ValueError
            If the point group is unknown or not (yet) implemented, or if n is out of range
            for the point group family (eg. C1v, which is Cs, or S3, which is C3h).
        TypeError
            If n is missing or not an integer for a family name such as ´Dnh´.

    Examples
    --------
        >>> d2h = PointGroup('D2h')
        >>> print(d2h.b2g)
        b2g
        >>> print(d2h('b2g'))
        b2g
    """
    def __init__(self, pg='C1', n=None):
        pg = pg.lower()
        if pg.isalpha():
            self.pg = pg
            self.n = n
        else:
            # if pg contains numbers, ignore n and parse pg as specific point group
            regexp_digit = r'\d+'
            match = re.search(regexp_digit, pg)
            if match is None:
                # eg. linear groups C∞v, D∞h, or an empty name
                raise ValueError('point group {!r} is not implemented'.format(pg))
            self.n = int(match.group())
            self.pg = re.sub(regexp_digit, 'n', pg)
        self._check_n()
        self._set_irreps()
        if 'elements' not in self.__dict__:
            raise ValueError('point group {} is not implemented'.format(self))
        # read-only view: the irreps define the group and must not change after construction
        self.elements = MappingProxyType(self.elements)
        self._symbols = {irrep: symbol for symbol, irrep in self.elements.items()}
        # canonical position of each irrep in the character table, used for sorting
        self._rank = {irrep: i for i, irrep in enumerate(self.elements.values())}

    def __str__(self):
        """Name of the point group."""
        pg_str = self.pg.title()
        return pg_str if self.n is None else pg_str.replace('n', str(self.n))

    def __repr__(self):
        """Complete string representation of the point group."""
        return '{}(pg="{}", n={})'.format(self.__class__.__name__, self.pg, self.n)

    def __hash__(self):
        return hash((self.pg, self.n))

    def __reduce__(self):
        # copy/pickle by rebuilding the group from its name; its state holds
        # self-referencing irreps that cannot be restored attribute by attribute
        return (self.__class__, (self.pg, self.n))

    def __eq__(self, other):
        if not isinstance(other, PointGroup):
            return NotImplemented
        return self.pg == other.pg and self.n == other.n

    def __getattr__(self, symbol):
        """
        Make the irreducible representations of the point group directly
        accessible by their Mulliken symbol as attributes of the PointGroup object.

        Parameters
        ----------
            symbol : str
                The Mulliken symbol of the irreducible representation to be returned.

        Returns
        -------
            IrreducibleRepresentation

        Raises
        ------
            AttributeError
                If the Mulliken symbol does not exist in the point group.

        Example
        -------
            >>> d2h = PointGroup('D2h')
            >>> print(d2h.b1g)
            b1g
        """
        # __getattr__ is only called for attributes that do not exist. Read `elements`
        # via __dict__ so that a missing table (half-constructed object, copy, pickle)
        # raises AttributeError instead of recursing into __getattr__ forever.
        elements = self.__dict__.get('elements')
        if elements is None or symbol.startswith('_'):
            raise AttributeError('{!r} object has no attribute {!r}'.format(type(self).__name__, symbol))
        try:
            return elements[symbol.lower()]
        except KeyError:
            raise AttributeError('character "{}" does not exist in point group {}'.format(symbol, self)) from None

    def __call__(self, symbol):
        """
        Make the PointGroup object callable, return the irreducible representation
        corresponding to the Mulliken symbol string given as parameter.

        Parameters
        ----------
            symbol : str
                The Mulliken symbol of the irreducible representation to be returned.

        Returns
        -------
            IrreducibleRepresentation

        Raises
        ------
            AttributeError
                If the Mulliken symbol does not exist in the point group.

        Example
        -------
            >>> d2h = PointGroup('D2h')
            >>> print(d2h('b1g'))
            b1g
        """
        try:
            return self.irrep(symbol.lower())
        except KeyError:
            raise AttributeError('character "{}" does not exist in point group {}'.format(symbol, self)) from None

    # def __iter__(self):
    #     yield from self.elements.values()

    def symbol(self, irrep):
        """
        Return the Mulliken symbol of an irreducible representation.

        Parameters
        ----------
            irrep : IrreducibleRepresentation
                The irreducible representation of which the Mulliken symbol is wanted.

        Returns
        -------
            str
                The Mulliken symbol of ´irrep´.
        """
        return self._symbols[irrep]

    def irrep(self, symbol):
        """
        Return the irreducible representation of a Mulliken symbol.

        Parameters
        ----------
            symbol : str
                The Mulliken symbol of the irreducible representation to be returned.

        Returns
        -------
            IrreducibleRepresentation
        """
        return self.elements[symbol]

    @property
    def ts(self):
        """Returns the totally symmetric irreducible representation of the point group."""
        return next(iter(self.elements.values()))

    def reduce(self, characters):
        """
        Decompose a (reducible) representation into irreducible representations.

        Uses the reduction formula a_i = 1/h * sum_k g_k * chi_i(k) * chi(k), where h is the
        group order and g_k the number of symmetry operations in class k. Only valid for
        point groups with real characters.

        Parameters
        ----------
            characters : tuple of int
                Characters of the representation, one per class, in character table order.

        Returns
        -------
            list of IrreducibleRepresentation
                Each irrep repeated according to its multiplicity, in character table order.

        Raises
        ------
            ValueError
                If the number of characters does not match the number of classes.
            ArithmeticError
                If a multiplicity is not a non-negative integer, i.e. the characters do not
                describe a representation of this point group.

        Example
        -------
            >>> d3 = PointGroup('D3')
            >>> print(*d3.reduce((4, -2, 0)))
            e e
        """
        characters = tuple(characters)
        if len(characters) != len(self.symop_multiplicity):
            raise ValueError('point group {} has {} classes, got {} characters'.format(
                self, len(self.symop_multiplicity), len(characters)))
        result = []
        for irrep in self.elements.values():
            total = sum(g * x * y for g, x, y in zip(self.symop_multiplicity, irrep.irrep, characters))
            multiplicity, remainder = divmod(total, self.order)
            if remainder or multiplicity < 0:
                raise ArithmeticError('characters {} are not a representation of point group {}'.format(characters, self))
            result.extend([irrep] * multiplicity)
        return result

    def _check_n(self):
        """Reject values of n that do not give a valid point group of the family."""
        minimum = _FAMILY_MIN_N.get(self.pg)
        if minimum is None:
            return  # not a family with variable n; unknown names are reported later
        if self.n is None:
            raise TypeError('n must be given for the point group family {}'.format(self))
        if not isinstance(self.n, int) or isinstance(self.n, bool):
            raise TypeError('n must be an integer, got {!r}'.format(self.n))
        equivalent = _LOW_N_EQUIVALENTS.get((self.pg, self.n))
        if self.pg == 'sn' and self.n >= 3 and self.n % 2:
            equivalent = 'C{}h'.format(self.n)
        if equivalent:
            raise ValueError('{} is not a point group of its own, use {}'.format(self, equivalent))
        if self.n < minimum:
            raise ValueError('{} is not a valid point group, n must be at least {}'.format(self, minimum))

    def _set_irreps(self):
        """Sets the irreducible representations of the point group."""
        # the totally symmetric irrep must always be the first element of elements
        if self.pg == 'cn':
            if self.n == 1:
                # C1
                a = IrreducibleRepresentation(self, (1,))
                self.elements = {'a': a}
                # besser: dimensions?
                self.symop_multiplicity = (1,)
                self.order = 1

        if self.pg == 'cnv':
            if self.n == 2:
                # C2v
                a1 = IrreducibleRepresentation(self, (1, 1, 1, 1))
                a2 = IrreducibleRepresentation(self, (1, 1,-1,-1))
                b1 = IrreducibleRepresentation(self, (1,-1, 1,-1))
                b2 = IrreducibleRepresentation(self, (1,-1,-1, 1))
                self.elements = {'a1': a1, 'a2': a2, 'b1': b1, 'b2': b2}
                self.symop_multiplicity = (1, 1, 1, 1)
                self.order = 4

        if self.pg == 'dn':
            if self.n == 3:
                # D3
                a1 = IrreducibleRepresentation(self, (1, 1, 1))
                a2 = IrreducibleRepresentation(self, (1, 1,-1))
                e =  IrreducibleRepresentation(self, (2,-1, 0))
                self.elements = {'a1': a1, 'a2': a2, 'e': e}
                self.symop_multiplicity = (1, 2, 3)
                self.order = 6

        if self.pg == 'dnh':
            if self.n == 2:
                # D2h
                ag =  IrreducibleRepresentation(self, (1, 1, 1, 1, 1, 1, 1, 1))
                b1g = IrreducibleRepresentation(self, (1, 1,-1,-1, 1, 1,-1,-1))
                b2g = IrreducibleRepresentation(self, (1,-1,-1, 1, 1,-1, 1,-1))
                b3g = IrreducibleRepresentation(self, (1,-1, 1,-1, 1,-1,-1, 1))
                au =  IrreducibleRepresentation(self, (1, 1, 1, 1,-1,-1,-1,-1))
                b1u = IrreducibleRepresentation(self, (1, 1,-1,-1,-1,-1, 1, 1))
                b2u = IrreducibleRepresentation(self, (1,-1,-1, 1,-1, 1,-1, 1))
                b3u = IrreducibleRepresentation(self, (1,-1, 1,-1,-1, 1, 1,-1))
                self.elements = {'ag': ag, 'b1g': b1g, 'b2g': b2g, 'b3g': b3g,
                                 'au': au, 'b1u': b1u, 'b2u': b2u, 'b3u': b3u}
                self.symop_multiplicity = (1, 1, 1, 1, 1, 1, 1, 1)
                self.order = 8

            if self.n == 6:
                # D6h
                a1g = IrreducibleRepresentation(self, (1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1))
                a2g = IrreducibleRepresentation(self, (1, 1, 1, 1,-1,-1, 1, 1, 1, 1,-1,-1))
                b1g = IrreducibleRepresentation(self, (1,-1, 1,-1, 1,-1, 1, 1,-1,-1,-1, 1))
                b2g = IrreducibleRepresentation(self, (1,-1, 1,-1,-1, 1, 1, 1,-1,-1, 1,-1))
                e1g = IrreducibleRepresentation(self, (2, 1,-1,-2, 0, 0, 2,-1, 1,-2, 0, 0))
                e2g = IrreducibleRepresentation(self, (2,-1,-1, 2, 0, 0, 2,-1,-1, 2, 0, 0))
                a1u = IrreducibleRepresentation(self, (1, 1, 1, 1, 1, 1,-1,-1,-1,-1,-1,-1))
                a2u = IrreducibleRepresentation(self, (1, 1, 1, 1,-1,-1,-1,-1,-1,-1, 1, 1))
                b1u = IrreducibleRepresentation(self, (1,-1, 1,-1, 1,-1,-1,-1, 1, 1, 1,-1))
                b2u = IrreducibleRepresentation(self, (1,-1, 1,-1,-1, 1,-1,-1, 1, 1,-1, 1))
                e1u = IrreducibleRepresentation(self, (2, 1,-1,-2, 0, 0,-2, 1,-1, 2, 0, 0))
                e2u = IrreducibleRepresentation(self, (2,-1,-1, 2, 0, 0,-2, 1, 1,-2, 0, 0))
                self.elements = {'a1g': a1g, 'a2g': a2g, 'b1g': b1g, 'b2g': b2g, 'e1g': e1g, 'e2g': e2g,
                                 'a1u': a1u, 'a2u': a2u, 'b1u': b1u, 'b2u': b2u, 'e1u': e1u, 'e2u': e2u}
                self.symop_multiplicity = (1, 2, 2, 1, 3, 3, 1, 2, 2, 1, 3, 3)
                self.order = 24


@total_ordering
class IrreducibleRepresentation(object):
    """
    Representation of an irreducible representation in a molecular symmetry point group.

    The dimension of an irrep is its character under the identity E. If two degenerate
    irreducible representations are multiplied, a list of irrep's is returned.
    This class implements all dunder functions of an Iterable, so that the result of any multiplication
    can be treated as an Iterable without further checking for the number of yielded irrep's.

    Parameters
    ----------
        pg : PointGroup
            Point group this irreducible representation is an element of.
        irrep : tuple of int
            Characters of the irreducible representation, one per class of the point group.

    Examples
    --------
        >>> d6h = PointGroup('D6h')
        >>> b2g = IrreducibleRepresentation(d6h, (1,-1, 1,-1,-1, 1, 1, 1,-1,-1, 1,-1))
        >>> e1g = IrreducibleRepresentation(d6h, (2, 1,-1,-2, 0, 0, 2,-1, 1,-2, 0, 0))
        >>> e1g.dimension, e1g.degenerate
        (2, True)
    """
    def __init__(self, pg, irrep):
        self.pg = pg
        self.irrep = tuple(irrep)

    @property
    def dimension(self):
        """Dimension of the irreducible representation, i.e. its character under E."""
        return self.irrep[0]

    @property
    def degenerate(self):
        """True if the irreducible representation is more than one-dimensional."""
        return self.dimension > 1

    def _irrep_product(self, other):
        """Product of two irreducible representations from the same point group."""
        return tuple(a*b for a, b in zip(self.irrep, other.irrep))

    def __mul__(self, other):
        """
        Multiplication of an irreducible representation with another irreducible
        representation or a list of irreducible representation from the same point group.

        Parameters
        ----------
            other : (list of) IrreducibleRepresentation
                All multiplied irreducible representations have to be elements of the same point group.

        Returns
        -------
            IrreducibleRepresentation
                If the product is only one irreducible representation.
            list of IrreducibleRepresentation
                If the product yields multiple irreducible representations,
                eg. after multiplication of degenerate irreducible representations
                or multiplication with a list of irreducible representations.

        Raises
        ------
            NotImplementedError
                If the irreducible representations are elements of different point groups.
            TypeError
                If a parameter with type other than (list of) IrreducibleRepresentation is passed.

        Example
        -------
            >>> d3 = PointGroup('D3')
            >>> print(d3.a2 * d3.e)
            e
            >>> print(*(d3.e * d3.e))
            a1 a2 e
        """
        if isinstance(other, IrreducibleRepresentation):
            self._check_same_group(other)
            # The product is in general reducible (always, if both factors are degenerate)
            irreps = self.pg.reduce(self._irrep_product(other))
            return irreps[0] if len(irreps) == 1 else irreps
        elif isinstance(other, list):
            # besser: self * list_product(other) = self * reduce(mul, other)
            # was der konvention entspricht, dass in a x (b x c) die klammer zuerst ausgerechnet wird
            all_products = list(flatten([self*irrep for irrep in other]))
            all_products.sort()
            return all_products
        else:
            return NotImplemented

    def __rmul__(self, other):
        if isinstance(other, list):
            return self * other
        return NotImplemented

    def __add__(self, other):
        """Addition of two irreducible representations gives a list of IrreducibleRepresentation."""
        if isinstance(other, list):
            irrep_list = [self] + other
        elif isinstance(other, IrreducibleRepresentation):
            irrep_list = [self, other]
        else:
            return NotImplemented
        for irrep in irrep_list:
            self._check_same_group(irrep)
        irrep_list.sort()
        return irrep_list

    def __radd__(self, other):
        if isinstance(other, list):
            return self + other
        return NotImplemented

    def __pow__(self, exponent):
        """
        Repeated direct product. The zeroth power is the totally symmetric irrep.

        Example
        -------
            >>> d2h = PointGroup('D2h')
            >>> print(d2h.b2g**0, d2h.b2g**1, d2h.b2g**2)
            ag b2g ag
        """
        if not isinstance(exponent, int) or isinstance(exponent, bool):
            return NotImplemented
        if exponent < 0:
            raise ValueError('negative powers of an IrreducibleRepresentation are not defined')
        if exponent == 0:
            return self.pg.ts
        return reduce(mul, [self] * exponent)

    def _check_same_group(self, other):
        if not isinstance(other, IrreducibleRepresentation):
            raise TypeError('expected IrreducibleRepresentation, got {}'.format(type(other).__name__))
        if self.pg != other.pg:
            raise NotImplementedError('no automatic lowering of symmetry: cannot combine irreps of non-identical point groups {} and {}.'.format(self.pg, other.pg))

    def __str__(self):
        return self.pg.symbol(self)

    def __repr__(self):
        return '{}(pg={!r}, irrep={})'.format(self.__class__.__name__, self.pg, self.irrep)

    def __hash__(self):
        return hash((self.pg, self.irrep))

    def __eq__(self, other):
        if not isinstance(other, IrreducibleRepresentation):
            return NotImplemented
        return self.pg == other.pg and self.irrep == other.irrep

    def __lt__(self, other):
        """The order of the elements of a point group is only dictated by the canonical convention.
        It is therefore looked up from the irreps' position in the point group's character table."""
        if not isinstance(other, IrreducibleRepresentation) or self.pg != other.pg:
            return NotImplemented
        return self.pg._rank[self] < self.pg._rank[other]

    def __len__(self):
        return 1

    def __contains__(self, item):
        return self == item

    def __iter__(self):
        yield self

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


# Shorthands to the PointGroup object via named point group classes
class C1(PointGroupABC): pass
class C2v(PointGroupABC): pass
class D3(PointGroupABC): pass
class D2h(PointGroupABC): pass
class D6h(PointGroupABC): pass
