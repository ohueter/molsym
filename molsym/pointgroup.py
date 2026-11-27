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
from fractions import Fraction
from functools import lru_cache, reduce, total_ordering
from math import atan2, pi
from operator import mul
from types import MappingProxyType
import re

from molsym.character_table import axis_rank, characters, has_principal_axis, is_coordinate_axis, mulliken_table
from molsym.symmetry_operation import OperationMap, SymmetryOperation

__all__ = [
    'PointGroup', 'IrreducibleRepresentation', 'ConjugacyClass',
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
# Number of symmetry operations of a family per n, and the largest supported group order.
_FAMILY_ORDER = {'cn': 1, 'cnv': 2, 'cnh': 2, 'dn': 2, 'dnh': 4, 'dnd': 4, 'sn': 1}
_MAX_ORDER = 1000


# --- point group definitions -----------------------------------------------------------
#
# Each point group is defined by its generators. Its classes, their labels and order (the
# columns of the character table), its irreps and their Mulliken symbols are derived from
# them. The axes follow G. Katzer's character tables: z is the principal axis, C2' axes and
# σv planes contain the x axis. Cubic groups have C2, C4 or S4 axes along x, y and z and a
# C3 axis along (1, 1, 1); icosahedral groups also have C2 axes along x, y and z, and a C5
# axis along (0, 1, φ), φ being the golden ratio.

_E = SymmetryOperation.identity()
_I = SymmetryOperation.inversion()
_X, _Y, _Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
_C = SymmetryOperation.rotation
_S = SymmetryOperation.improper_rotation
_SIGMA = SymmetryOperation.reflection
_DIAGONAL, _FIVEFOLD = (1, 1, 1), (0, 1, (1 + 5 ** 0.5) / 2)

_GENERATORS = {
    'cn': lambda n: [_C(_Z, n)],
    'cnv': lambda n: [_C(_Z, n), _SIGMA(_Y)],
    'cnh': lambda n: [_C(_Z, n), _SIGMA(_Z)],
    'dn': lambda n: [_C(_Z, n), _C(_X, 2)],
    'dnh': lambda n: [_C(_Z, n), _C(_X, 2), _SIGMA(_Z)],
    'dnd': lambda n: [_S(_Z, 2 * n), _C(_X, 2)],
    'sn': lambda n: [_S(_Z, n)],
    'cs': lambda n: [_SIGMA(_Z)],
    'ci': lambda n: [_I],
    't': lambda n: [_C(_Z, 2), _C(_DIAGONAL, 3)],
    'td': lambda n: [_S(_Z, 4), _C(_DIAGONAL, 3)],
    'th': lambda n: [_C(_Z, 2), _C(_DIAGONAL, 3), _I],
    'o': lambda n: [_C(_Z, 4), _C(_DIAGONAL, 3)],
    'oh': lambda n: [_C(_Z, 4), _C(_DIAGONAL, 3), _I],
    'i': lambda n: [_C(_Z, 2), _C(_DIAGONAL, 3), _C(_FIVEFOLD, 5)],
    'ih': lambda n: [_C(_Z, 2), _C(_DIAGONAL, 3), _C(_FIVEFOLD, 5), _I],
}


class ConjugacyClass(object):
    """
    A class of conjugate symmetry operations of a point group, i.e. one column of its
    character table.

    Iterating over a class yields its operations, starting with its representative.

    Example
    -------
        >>> c3 = PointGroup('D3').classes[1]
        >>> print(c3, len(c3), c3.representative)
        2C3 2 C3(z)
        >>> print(*c3)
        C3(z) C3^2(z)
    """
    __slots__ = ('label', 'operations')

    def __init__(self, label, operations):
        self.label = label
        self.operations = tuple(operations)

    @property
    def representative(self):
        return self.operations[0]

    def __len__(self):
        return len(self.operations)

    def __iter__(self):
        return iter(self.operations)

    def __contains__(self, operation):
        return operation in self.operations

    def __eq__(self, other):
        if not isinstance(other, ConjugacyClass):
            return NotImplemented
        return self.label == other.label and set(self.operations) == set(other.operations)

    def __hash__(self):
        return hash((self.label, frozenset(self.operations)))

    def __str__(self):
        """Label with the number of operations, as in character table headers, eg. ´3C2′´."""
        return '{}{}'.format(len(self) if len(self) > 1 else '', self.label)

    def __repr__(self):
        return '<{} {}: {}>'.format(type(self).__name__, self, ', '.join(map(str, self.operations)))


def _closure(generators, limit=_MAX_ORDER):
    """All products of the generators, in the order they are first reached."""
    operations = [SymmetryOperation.identity()]
    seen = OperationMap((operation, None) for operation in operations)
    for operation in operations:  # grows while iterating: breadth-first search
        for generator in generators:
            product = generator * operation
            if product not in seen:
                if len(seen) == limit:
                    raise ValueError('generators do not generate a finite group of order <= {}'.format(limit))
                seen[product] = None
                operations.append(product)
    return operations


def _conjugacy_classes(operations):
    """Partition a group into classes of conjugate operations g x g^-1."""
    position = OperationMap((operation, i) for i, operation in enumerate(operations))
    classes, assigned = [], set()
    for x in operations:
        if position[x] not in assigned:
            conjugates = []
            for g in operations:
                i = position[g * x * g.inverse()]
                if i not in assigned:
                    assigned.add(i)
                    conjugates.append(operations[i])
            classes.append(conjugates)
    return classes


_SUPERSCRIPTS = str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹')


def _horizontal_line(description):
    """
    Direction of the line in the xy plane that a C2 axis perpendicular to z, or a plane
    containing z, consists of or contains; as its angle to x in [0, π).
    """
    x, y, _ = description.axis
    if description.kind == 'σ':
        x, y = -y, x  # the line in the plane is perpendicular to its normal
    return round(atan2(y, x) % pi, 9) % round(pi, 9)


def _sort_key(operation):
    """
    Position of an operation in the column order: proper before improper operations;
    within each, E (or i) first, then the operations about z by their rotation angle
    (S3⁵ = σh C3² is a rotation by 2/3 of a turn, σh = S1 by a full turn), then those
    perpendicular to z: along x or y first, then by the angle of their line to x.
    """
    description = operation.describe()
    if description.kind in 'Ei':
        return (not operation.is_proper, 0, ())
    if description.axis == _Z:
        return (not operation.is_proper, 1, (Fraction(description.k, description.n) % 1 or Fraction(1),))
    angle = _horizontal_line(description)
    return (not operation.is_proper, 2, (angle not in (0, round(pi / 2, 9)), angle))


def _representative_key(operation):
    """
    Representative of a class: the operation of lowest power, eg. C5² rather than C5³ and
    S5³ rather than S5⁷ = σh C5²; among C2 axes or planes the first in column order.
    """
    return (operation.describe().k, _sort_key(operation))


def _class_label(operation):
    """
    Label of the class of an operation: E, i, C_n^k and S_n^k about z, σh, and C2′ or C2″
    for C2 perpendicular to z, σv or σd for planes containing z: C2′ and σv contain x.
    """
    description = operation.describe()
    if description.kind in 'Ei':
        return description.kind
    if description.axis == _Z:
        if description.kind == 'σ':
            return 'σh'
        power = str(description.k).translate(_SUPERSCRIPTS) if description.k > 1 else ''
        return '{}{}{}'.format(description.kind, description.n, power)
    contains_x = _horizontal_line(description) == 0
    if description.kind == 'C':
        return 'C2′' if contains_x else 'C2″'
    return 'σv' if contains_x else 'σd'


def _cubic_representative_key(operation):
    """
    Representatives of the classes of cubic groups: about z, x, y, (1, 1, 1) first, then
    lowest power, then axes with larger components first, eg. (0, 1, φ) before (0, 1, -φ).
    """
    _, axis, _, k = operation.describe()
    return (axis_rank(axis), k, tuple(-x for x in axis or ()))


def _cubic_sort_key(operation):
    """
    Column order of cubic and icosahedral groups: proper before improper operations;
    within each, E (or i) first, then by decreasing n and increasing power k of C_n^k or
    S_n^k (σ = S1), then operations about the coordinate axes first.
    """
    kind, axis, n, k = operation.describe()
    return (not operation.is_proper, kind not in 'Ei', -n, k, axis_rank(axis))


def _cubic_class_label(operation):
    """
    Label of a class of a cubic group: E, i, C_n^k, S_n^k; C2 and σh for axes and plane
    normals along x, y, z, C2′ and σd for the others.
    """
    kind, axis, n, k = operation.describe()
    if kind in 'Ei':
        return kind
    if kind == 'σ':
        return 'σh' if is_coordinate_axis(axis) else 'σd'
    if kind == 'C' and n == 2 and not is_coordinate_axis(axis):
        return 'C2′'
    power = str(k).translate(_SUPERSCRIPTS) if k > 1 else ''
    return '{}{}{}'.format(kind, n, power)


def _label_classes(classes):
    """
    Label the classes and put them in column order. The representative of each class is
    its operation of lowest power, eg. C5² rather than C5³, and decides its position.
    Cubic and icosahedral groups, which have no principal axis, follow their own rule.
    """
    if has_principal_axis(op for c in classes for op in c):
        representative_key, sort_key, label = _representative_key, _sort_key, _class_label
    else:
        representative_key, sort_key, label = _cubic_representative_key, _cubic_sort_key, _cubic_class_label
    labelled = []
    for operations in classes:
        operations = sorted(operations, key=representative_key)
        labelled.append(ConjugacyClass(label(operations[0]), operations))
    labelled.sort(key=lambda c: sort_key(c.representative))
    labels = [c.label for c in labelled]
    if len(set(labels)) != len(labels):
        raise ValueError('classes with the same label: {}'.format(', '.join(labels)))
    return tuple(labelled)


@lru_cache(maxsize=None)
def _generate(key):
    """
    Generators, operations, classes and character table of the point group `key` = (family, n).
    The character table is a tuple of (Mulliken symbol, characters), in canonical order.
    """
    family, n = key
    generators = tuple(g for g in _GENERATORS[family](n) if g != _E)
    classes = _label_classes(_conjugacy_classes(_closure(generators)))
    operations = tuple(op for c in classes for op in c)
    return generators, operations, classes, mulliken_table(classes, characters(classes))


# --- subgroups --------------------------------------------------------------------------

def _orientation_key(orientation):
    """
    Normalized (z_to, x_to) of an orientation, or None for the standard orientation.
    z_to and x_to are the directions in the group's frame of the subgroup's z and x axes.
    """
    if orientation is None:
        return None
    vectors = [[float(c) for c in v] for v in orientation]
    if len(vectors) != 2 or any(len(v) != 3 for v in vectors):
        raise ValueError('orientation must be two 3-vectors (z_to, x_to), got {}'.format(orientation))
    if any(sum(c * c for c in v) ** 0.5 < 1e-9 for v in vectors):
        raise ValueError('z_to and x_to must not be zero vectors, got {}'.format(orientation))
    z, x = ([c / sum(d * d for d in v) ** 0.5 for c in v] for v in vectors)
    if abs(sum(a * b for a, b in zip(z, x))) > 1e-9:
        raise ValueError('x_to must be perpendicular to z_to, got {}'.format(orientation))
    return tuple(round(c, 12) + 0.0 for c in z), tuple(round(c, 12) + 0.0 for c in x)


def _rotation(orientation):
    """The rotation R mapping x, y, z on x_to, z_to × x_to, z_to."""
    z, x = orientation
    y = (z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0])
    return SymmetryOperation(tuple(zip(x, y, z)))


@lru_cache(maxsize=None)
def _class_map(subgroup, group, orientation):
    """
    For each class of the subgroup, the index of the class of the group that contains it,
    or None if the subgroup, embedded as R h R^-1, is not a subgroup of the group.
    """
    index = OperationMap((op, i) for i, c in enumerate(_generate(group)[2]) for op in c)
    if orientation is None:
        embed = lambda op: op  # noqa: E731
    else:
        rotation = _rotation(orientation)
        embed = lambda op: rotation * op * rotation.inverse()  # noqa: E731
    if any(embed(op) not in index for op in _generate(subgroup)[0]):
        return None
    return tuple(index[embed(c.representative)] for c in _generate(subgroup)[2])


def _cross(a, b):
    return a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]


def _readable(vector):
    """The direction of `vector`, scaled to integers if possible, eg. (1, 1, 1), else to a smallest component of 1."""
    scale = min(abs(c) for c in vector if abs(c) > 1e-9)
    vector = [c / scale for c in vector]
    return tuple(int(round(c)) if abs(c - round(c)) < 1e-9 else round(c, 12) for c in vector)


def _readability(orientation):
    """Sort key that puts small integer vectors first, z_to close to z and x_to close to x."""
    z, x = orientation
    return tuple((any(type(c) is float for c in v), sum(map(abs, v))) + tuple(-v[i] for i in order)
                 for v, order in ((z, (2, 0, 1)), (x, (0, 1, 2))))


def _candidate_orientations(group):
    """
    Orientations (z_to, x_to) that include every embedding of every subgroup, standard one first:
    z goes to an axis of an operation of the group, and x either to an axis perpendicular to it,
    or into the plane of a reflection that contains z_to, or, if there is none, anywhere.
    """
    axes = dict.fromkeys(op.describe().axis for op in _generate(group)[1])
    axes.pop(None, None)
    directions = [tuple(s * c for c in axis) for axis in axes for s in (1, -1)]
    candidates = []
    for z in directions:
        perpendicular = [a for a in directions if abs(sum(c * d for c, d in zip(z, a))) < 1e-9]
        if not perpendicular:  # x is free; any perpendicular will do
            perpendicular = [_cross(z, (0, 0, 1)) if abs(z[2]) < 1 - 1e-9 else (1, 0, 0)]
        candidates.extend((_readable(z), _readable(x)) for a in perpendicular for x in (a, _cross(z, a)))
    candidates.sort(key=_readability)
    return dict.fromkeys([((0, 0, 1), (1, 0, 0))] + candidates)


def _common_subgroup(groups):
    """The group of those given that is a subgroup of all others in standard orientation."""
    for group in groups:
        if all(group.is_subgroup_of(other) for other in groups):
            return group
    raise ValueError(
        'cannot combine irreps of the point groups {}: none is a subgroup of the others in standard '
        'orientation; use IrreducibleRepresentation.lower() with an orientation'.format(
            ', '.join(map(str, groups))))


def _lowered(irreps):
    """The irreps, lowered to the group that is a subgroup of all their groups."""
    groups = list(dict.fromkeys(irrep.pg for irrep in irreps))
    if len(groups) <= 1:
        return list(irreps)  # nothing to lower
    group = _common_subgroup(groups)
    return list(flatten(irrep.lower(group) for irrep in irreps))


_PRIMES = (('″', 'pp'), ('"', 'pp'), ('′', 'p'), ("'", 'p'))  # '' becomes pp, too


def _normalize(symbol):
    """Lowercase Mulliken symbol with primes spelled p and pp, eg. "A1''" -> 'a1pp'."""
    symbol = symbol.lower()
    for prime, spelling in _PRIMES:
        symbol = symbol.replace(prime, spelling)
    return symbol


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
            for the point group family (eg. C1v, which is Cs, or S3, which is C3h), or if
            the point group has more than 1000 symmetry operations (eg. D251h).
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
            self.n = n if pg in _FAMILY_MIN_N else None  # eg. Cs has no n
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
        key = (self.pg, self.n)
        if self.pg not in _GENERATORS:
            raise ValueError('point group {} is not implemented'.format(self))
        table = _generate(key)[3]
        # read-only view: the irreps define the group and must not change after construction
        self.elements = MappingProxyType({symbol: IrreducibleRepresentation(self, irrep)
                                          for symbol, irrep in table})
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
            return elements[_normalize(symbol)]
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
            return self.irrep(symbol)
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
                The Mulliken symbol of the irreducible representation to be returned,
                case-insensitive. Primes may be given as p and pp, as ′ and ″, or as ' and
                '' (or "), eg. 'a1pp', 'A1″' or "a1''".

        Returns
        -------
            IrreducibleRepresentation

        Raises
        ------
            KeyError
                If the Mulliken symbol does not exist in the point group.

        Example
        -------
            >>> d3h = PointGroup('D3h')
            >>> d3h.irrep("A1''") is d3h('a1″') is d3h.a1pp
            True
        """
        return self.elements[_normalize(symbol)]

    @property
    def generators(self):
        """Symmetry operations that generate the point group."""
        return _generate((self.pg, self.n))[0]

    @property
    def operations(self):
        """All symmetry operations of the point group, ordered by class."""
        return _generate((self.pg, self.n))[1]

    @property
    def classes(self):
        """
        Classes of the point group in the column order of its character table.

        Example
        -------
            >>> print(*PointGroup('D6h').classes)
            E 2C6 2C3 C2 3C2′ 3C2″ i 2S6 2S3 σh 3σv 3σd
        """
        return _generate((self.pg, self.n))[2]

    @property
    def order(self):
        """Number of symmetry operations of the point group."""
        return len(self.operations)

    @property
    def symop_multiplicity(self):
        """Number of symmetry operations in each class, in character table order."""
        return tuple(len(c) for c in self.classes)

    @property
    def ts(self):
        """Returns the totally symmetric irreducible representation of the point group."""
        return next(iter(self.elements.values()))

    def is_subgroup_of(self, group, orientation=None):
        """
        True if this point group is a subgroup of `group`.

        Parameters
        ----------
            group : PointGroup
            orientation : (z_to, x_to), optional
                Directions in the frame of `group` that the z and x axes of this point
                group are rotated to. By default, both groups are in their standard
                orientation (see the README), eg. C2v with its σv in the xz plane.

        Example
        -------
            >>> PointGroup('C2v').is_subgroup_of(PointGroup('D6h'))
            True
            >>> PointGroup('D3d').is_subgroup_of(PointGroup('Oh'))
            False
            >>> PointGroup('D3d').is_subgroup_of(PointGroup('Oh'), orientation=((1, 1, 1), (1, -1, 0)))
            True
        """
        if not isinstance(group, PointGroup):
            raise TypeError('expected PointGroup, got {}'.format(type(group).__name__))
        return _class_map((self.pg, self.n), (group.pg, group.n), _orientation_key(orientation)) is not None

    def correlation(self, subgroup, orientation=None):
        """
        Correlation table: each irrep of this point group lowered to the subgroup.

        Parameters
        ----------
            subgroup : PointGroup
            orientation : (z_to, x_to), optional
                As in `is_subgroup_of`.

        Returns
        -------
            dict
                For each irrep of this point group, in canonical order, the sorted list of
                irreps of the subgroup that it correlates with.

        Example
        -------
            >>> d6h = PointGroup('D6h')
            >>> for irrep, lowered in d6h.correlation(PointGroup('D3h')).items():
            ...     print(irrep, *lowered, end='; ')
            a1g a1p; a2g a2p; b1g a1pp; b2g a2pp; e1g epp; e2g ep; a1u a1pp; a2u a2pp; b1u a1p; b2u a2p; e1u ep; e2u epp; 
        """
        return {irrep: irrep.lower(subgroup, orientation) for irrep in self.elements.values()}

    def orientations(self, subgroup):
        """
        Orientations of a subgroup in this point group, one for each different correlation table.

        A subgroup can often be placed in several ways, eg. C2v in D6h with its C2 along the
        principal axis or along a C2′ or C2″ axis, and its σ(xz) in either of two planes. Each
        orientation that gives a correlation table of its own is listed, with the standard
        orientation first if the subgroup fits in it. Orientations that give the same table are
        listed once, even if they are not equivalent by a symmetry operation of this group.

        Parameters
        ----------
            subgroup : PointGroup

        Returns
        -------
            list of (z_to, x_to)
                Orientations as in `is_subgroup_of`, to pass to `lower` or `correlation`.
                Empty if the subgroup fits in no orientation.

        Example
        -------
            >>> PointGroup('Oh').orientations(PointGroup('D3d'))
            [((1, 1, 1), (1, 0, -1))]
            >>> for orientation in PointGroup('Oh').orientations(PointGroup('C2v')):
            ...     print(*orientation)
            (0, 0, 1) (1, 0, 0)
            (0, 0, 1) (1, 1, 0)
            (1, 0, 1) (0, 1, 0)
            (1, 0, 1) (1, 0, -1)

        C2v has its C2 along a C4 axis and its σ(xz) in a σh or a σd plane of Oh, or its C2
        along a C2′ axis and its σ(xz) in the σh or in the σd plane that contains it.
        """
        if not isinstance(subgroup, PointGroup):
            raise TypeError('expected PointGroup, got {}'.format(type(subgroup).__name__))
        key, group = (subgroup.pg, subgroup.n), (self.pg, self.n)
        found = {}
        for orientation in _candidate_orientations(group):
            # different class maps give different tables, as the characters tell the classes apart
            class_map = _class_map(key, group, _orientation_key(orientation))
            if class_map is not None:
                found.setdefault(class_map, orientation)
        return list(found.values())

    def reduce(self, characters):
        """
        Decompose a (reducible) representation into irreducible representations.

        Uses the reduction formula a_i = 1/h * sum_k g_k * chi_i(k)* * chi(k), where h is the
        group order, g_k the number of symmetry operations in class k and * the complex
        conjugate. Integer characters are reduced exactly, others (eg. 2cos72° in D5h, or
        complex ones in C3) up to a rounding error of 1e-6.

        Parameters
        ----------
            characters : tuple of int, float or complex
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
            total = sum(g * x.conjugate() * y for g, x, y in zip(self.symop_multiplicity, irrep.irrep, characters))
            multiplicity = round((total / self.order).real)
            if abs(total - multiplicity * self.order) > 1e-6 * self.order or multiplicity < 0:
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
        order = _FAMILY_ORDER[self.pg] * self.n
        if order > _MAX_ORDER:
            raise ValueError('{} has {} symmetry operations, point groups with more than {} are not supported'.format(
                self, order, _MAX_ORDER))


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

    def lower(self, subgroup, orientation=None):
        """
        Lowering of symmetry: the irreps of a subgroup that this irrep correlates with.

        Parameters
        ----------
            subgroup : PointGroup
                A subgroup of the point group of this irrep.
            orientation : (z_to, x_to), optional
                Directions in the frame of this irrep's point group that the z and x axes
                of the subgroup are rotated to; by default both groups are in standard
                orientation. Eg. ((1, 1, 1), (1, -1, 0)) puts the C3 axis of D3d on a C3
                axis of Oh, and ((0, 0, 1), (0, 1, 0)) the σv planes of C2v on the σd
                planes of D6h.

        Returns
        -------
            list of IrreducibleRepresentation
                Sorted, with multiplicities.

        Raises
        ------
            ValueError
                If `subgroup` (in this orientation) is not a subgroup, or the orientation
                is not two perpendicular 3-vectors.

        Example
        -------
            >>> oh = PointGroup('Oh')
            >>> print(*oh.t2g.lower(PointGroup('D4h')))
            b2g eg
            >>> print(*oh.t2g.lower(PointGroup('D3d'), orientation=((1, 1, 1), (1, -1, 0))))
            a1g eg
        """
        if not isinstance(subgroup, PointGroup):
            raise TypeError('expected PointGroup, got {}'.format(type(subgroup).__name__))
        class_map = _class_map((subgroup.pg, subgroup.n), (self.pg.pg, self.pg.n), _orientation_key(orientation))
        if class_map is None:
            raise ValueError('{} is not a subgroup of {}{}'.format(
                subgroup, self.pg, '' if orientation is None else ' in orientation {}'.format(orientation)))
        return subgroup.reduce(self.irrep[i] for i in class_map)

    def __mul__(self, other):
        """
        Multiplication of an irreducible representation with another irreducible
        representation or a list of irreducible representation.

        Irreps of different point groups are first lowered to the one point group that is a
        subgroup of the others in standard orientation (see `lower`), eg. D6h and C2v to C2v.

        Parameters
        ----------
            other : (list of) IrreducibleRepresentation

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
            ValueError
                If the irreducible representations are elements of different point groups,
                none of which is a subgroup of the others in standard orientation.
            TypeError
                If a parameter with type other than (list of) IrreducibleRepresentation is passed.

        Example
        -------
            >>> d3 = PointGroup('D3')
            >>> print(d3.a2 * d3.e)
            e
            >>> print(*(d3.e * d3.e))
            a1 a2 e
            >>> print(*(PointGroup('D6h').e1u * PointGroup('C2v').a2))
            b1 b2
        """
        if isinstance(other, IrreducibleRepresentation):
            if other.pg != self.pg:
                group = _common_subgroup([self.pg, other.pg])
                products = sorted(flatten(a * b for a in self.lower(group) for b in other.lower(group)))
                return products[0] if len(products) == 1 else products
            # The product is in general reducible (always, if both factors are degenerate)
            irreps = self.pg.reduce(self._irrep_product(other))
            return irreps[0] if len(irreps) == 1 else irreps
        elif isinstance(other, list):
            # besser: self * list_product(other) = self * reduce(mul, other)
            # was der konvention entspricht, dass in a x (b x c) die klammer zuerst ausgerechnet wird
            all_products = _lowered(list(flatten([self*irrep for irrep in other])))
            all_products.sort()
            return all_products
        else:
            return NotImplemented

    def __rmul__(self, other):
        if isinstance(other, list):
            return self * other
        return NotImplemented

    def __add__(self, other):
        """
        Addition of two irreducible representations gives a list of IrreducibleRepresentation.
        Irreps of different point groups are lowered as in multiplication.
        """
        if isinstance(other, list):
            irrep_list = [self] + other
        elif isinstance(other, IrreducibleRepresentation):
            irrep_list = [self, other]
        else:
            return NotImplemented
        for irrep in irrep_list:
            if not isinstance(irrep, IrreducibleRepresentation):
                raise TypeError('expected IrreducibleRepresentation, got {}'.format(type(irrep).__name__))
        irrep_list = _lowered(irrep_list)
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
