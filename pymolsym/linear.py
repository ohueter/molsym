"""
The linear point groups C∞v and D∞h.

They have infinitely many symmetry operations, classes and irreps, so they cannot be
generated from a multiplication table like the finite point groups. Their operations are
the `pymolsym.exact.Axial` operations, however: C∞v consists of all of them that leave z
unchanged, D∞h of all of them. Their irreps and characters are known in closed form:

* Σ+ and Σ− are one-dimensional, symmetric and antisymmetric under the reflections σv.
* For every k = 1, 2, 3, ... there is a two-dimensional irrep E_k (Π, Δ, Φ, Γ, ...), in
  which a rotation by φ about z has the eigenvalues exp(±ikφ) and the character 2cos(kφ),
  and σv the character 0.
* In D∞h = C∞v × Ci every irrep is g or u, symmetric or antisymmetric under i.

The irreps are named like those of the finite groups: `a1` for Σ+, `a2` for Σ−, `e1` for Π,
`e2` for Δ and so on, followed by `g` or `u` in D∞h. The Greek symbols are understood, too.

Examples
--------
    >>> dinfh = PointGroup('D∞h')
    >>> print(*(dinfh.e1g * dinfh.e1u))
    a1u a2u e2u
    >>> dinfh('Πu') is dinfh.pi_u is dinfh.e1u, dinfh.e1u.greek
    (True, 'Πu')
    >>> print(*dinfh.e1u.lower(PointGroup('D2h')))
    b2u b3u
"""

from fractions import Fraction
from math import atan2, inf, pi
from types import MappingProxyType
import re

from pymolsym.exact import Axial
from pymolsym.pointgroup import (IrreducibleRepresentation, PointGroup, _generate, _multiplicities,
                               _orientation_key, _rotation)
from pymolsym.symmetry_operation import _fraction_of_turn

__all__ = []

_NAMES = {'cinfv': 'C∞v', 'dinfh': 'D∞h'}
_HALF = Fraction(1, 2)
_GREEK = 'ΣΠΔΦΓ'
_GREEK_K = {'σ': 0, 'ς': 0, 'sigma': 0, 'π': 1, 'pi': 1, 'δ': 2, 'delta': 2, 'φ': 3, 'phi': 3, 'γ': 4, 'gamma': 4}
_SIGNS = {'+': 1, 'plus': 1, '-': -1, 'minus': -1, None: 0}
_PARITIES = {'g': 1, 'u': -1, None: 0}
_MULLIKEN_SYMBOL = re.compile(r'^(a1|a2|e([1-9]\d*))(g|u)?$')
_GREEK_SYMBOL = re.compile(r'^({})(?:(g|u)({sign})?|({sign})(g|u)?)?$'.format(
    '|'.join(_GREEK_K), sign=r'\+|-|plus|minus'))

# the directions of the z and x axes of a subgroup that give all its orientations
_ORIENTATIONS = (((0, 0, 1), (1, 0, 0)), ((1, 0, 0), (0, 1, 0)), ((1, 0, 0), (0, 0, 1)))


def is_linear(name):
    """True for the names of the linear point groups: C∞v, Cinfv, D∞h, Dinfh, in any case."""
    return isinstance(name, str) and name.lower().replace('∞', 'inf') in _NAMES


def _cosine(k, negative=False):
    return '{}2cos({}φ)'.format('-' if negative else '', '' if k == 1 else k)


def _axial(matrix):
    """
    The `Axial` operation with the given float matrix, or None if the matrix does not map the
    z axis on itself, or turns about it by an angle that is not a rational fraction of a turn.
    The direction of a C2 axis perpendicular to z, or of a plane containing z, is not kept.
    """
    m = matrix
    if any(abs(x) > 1e-9 for x in (m[0][2], m[1][2], m[2][0], m[2][1])):
        return None
    sign = 1 if m[2][2] > 0 else -1
    if m[0][0] * m[1][1] - m[0][1] * m[1][0] < 0:
        return Axial(Fraction(0), True, sign)
    try:
        return Axial(_fraction_of_turn(atan2(m[1][0], m[0][0]) % (2 * pi)), False, sign)
    except ValueError:
        return None


class LinearPointGroup(PointGroup):
    """
    A linear point group, C∞v or D∞h. ``PointGroup('C∞v')`` and ``PointGroup('Dinfh')``
    make one, too.

    It behaves like a finite `PointGroup` where that is possible:

    * Irreps are looked up by attribute or call, by their Mulliken symbol (`a1g`, `e2u`) or
      their Greek one (``'Σg+'``, ``'Πu'``, `sigma_g_plus`, `pi_u`), for any k.
    * `elements` holds the irreps up to Φ (k = 3), `irreps(kmax)` those up to any k.
    * Irreps are multiplied, added and lowered to finite subgroups, exactly.
    * `classes` are labels only, `order` is infinite, and `operations`, `generators` and
      `reduce` are not available.

    Parameters
    ----------
        pg : str
            'C∞v' or 'D∞h'; ∞ may be spelled inf, and the name is case-insensitive.

    Examples
    --------
        >>> cinfv = LinearPointGroup('Cinfv')
        >>> print(cinfv, *cinfv.classes)
        C∞v E 2C(φ) ∞σv
        >>> print(*cinfv.elements)
        a1 a2 e1 e2 e3
        >>> cinfv.e2.irrep
        (2, '2cos(2φ)', 0)
        >>> print(*(cinfv.e1 * cinfv.e2), *(cinfv.e2 ** 2))
        e1 e3 a1 a2 e4
    """
    _linear = True

    def __init__(self, pg='C∞v', n=None):
        if not is_linear(pg):
            raise ValueError('{!r} is not a linear point group, use C∞v (Cinfv) or D∞h (Dinfh)'.format(pg))
        self.pg, self.n = pg.lower().replace('∞', 'inf'), None
        self.elements = MappingProxyType({str(irrep): irrep for irrep in self.irreps(3)})

    def __str__(self):
        return _NAMES[self.pg]

    def __getattr__(self, symbol):
        if symbol.startswith('_') or 'pg' not in self.__dict__:
            raise AttributeError('{!r} object has no attribute {!r}'.format(type(self).__name__, symbol))
        try:
            return self.irrep(symbol)
        except KeyError:
            raise AttributeError('character "{}" does not exist in point group {}'.format(symbol, self)) from None

    @property
    def _has_inversion(self):
        return self.pg == 'dinfh'

    def _irrep(self, k, sign, parity):
        """The irrep E_k (k > 0) or Σ+, Σ− (k = 0, sign = ±1), g or u (parity = ±1, 0 in C∞v)."""
        cache = self.__dict__.setdefault('_irreps', {})
        if (k, sign, parity) not in cache:
            cache[k, sign, parity] = LinearIrrep(self, k, sign, parity)
        return cache[k, sign, parity]

    def irreps(self, kmax=3):
        """
        The irreps up to E_kmax in canonical order: g before u, then Σ+, Σ−, Π, Δ, ...

        Example
        -------
            >>> print(*PointGroup('D∞h').irreps(1))
            a1g a2g e1g a1u a2u e1u
        """
        return [self._irrep(k, sign, parity) for parity in ((1, -1) if self._has_inversion else (0,))
                for k, sign in [(0, 1), (0, -1)] + [(k, 0) for k in range(1, kmax + 1)]]

    def symbol(self, irrep):
        """The Mulliken symbol of an irrep: a1, a2, e1, e2, ..., with g or u in D∞h."""
        name = 'e{}'.format(irrep.k) if irrep.k else ('a1' if irrep.sign > 0 else 'a2')
        return name + {1: 'g', -1: 'u', 0: ''}[irrep.parity]

    def irrep(self, symbol):
        """
        The irrep of a symbol, case-insensitive: a Mulliken symbol (`a1`, `a2`, `e1`, `e2`, ...
        for Σ+, Σ−, Π, Δ, ...) or a Greek one, with the letter Σ, Π, Δ, Φ or Γ or its name, eg.
        'Σg+', 'Σ+g', 'sigma_g_plus', 'Πu' or 'pi_u'. In D∞h it ends in g or u.

        Raises
        ------
            KeyError
                If the symbol is not one of an irrep of the point group.
        """
        text = symbol.strip().lower().replace('−', '-').replace('_', '').replace(' ', '')
        match = _MULLIKEN_SYMBOL.match(text)
        if match:
            name, k, parity = match.groups()
            k, sign = (int(k), 0) if k else (0, 1 if name == 'a1' else -1)
        else:
            match = _GREEK_SYMBOL.match(text)
            if not match:
                raise KeyError(symbol)
            letter, parity, sign, sign_first, parity_last = match.groups()
            k, sign, parity = _GREEK_K[letter], _SIGNS[sign or sign_first], parity or parity_last
            if (k == 0) != (sign != 0):  # Σ needs + or -, the others have none
                raise KeyError(symbol)
        if (parity is not None) != self._has_inversion:
            raise KeyError(symbol)
        return self._irrep(k, sign, _PARITIES[parity])

    @property
    def ts(self):
        """The totally symmetric irrep, Σ+ or Σg+."""
        return self._irrep(0, 1, 1 if self._has_inversion else 0)

    @property
    def classes(self):
        """
        The labels of the classes, with the number of their operations, in column order:
        the rotations by ±φ about z, the C2 axes perpendicular to z and the planes containing z
        stand for infinitely many classes or operations.
        """
        if self._has_inversion:
            return ('E', '2C(φ)', '∞C2′', 'i', '2S(φ)', '∞σv')
        return ('E', '2C(φ)', '∞σv')

    @property
    def symop_multiplicity(self):
        return (1, 2, inf, 1, 2, inf) if self._has_inversion else (1, 2, inf)

    @property
    def order(self):
        return inf

    @property
    def operations(self):
        raise ValueError('{} has infinitely many symmetry operations'.format(self))

    generators = operations

    def reduce(self, characters):
        raise NotImplementedError(
            'reducing a representation of {} is not implemented: its characters depend on the angle φ '
            'of the rotations and cannot be given as a tuple of numbers, see the Outlook in the README'.format(self))

    def _product(self, a, b):
        """The irreps in the direct product of two irreps: E_j × E_k = E_|j-k| + E_(j+k), with Σ+ + Σ− for E_0."""
        parity = a.parity * b.parity
        if a.k == 0 and b.k == 0:
            terms = [(0, a.sign * b.sign)]
        elif a.k == 0 or b.k == 0:
            terms = [(a.k + b.k, 0)]
        elif a.k == b.k:
            terms = [(0, 1), (0, -1), (2 * a.k, 0)]
        else:
            terms = [(abs(a.k - b.k), 0), (a.k + b.k, 0)]
        return [self._irrep(k, sign, parity) for k, sign in terms]

    def _contains(self, element):
        """Whether an exact operation is an operation of this point group."""
        return isinstance(element, Axial) and (self._has_inversion or element.sign > 0)

    def _embed(self, subgroup, orientation):
        """
        The operations of this point group that a representative of each class of a finite
        subgroup is embedded as, or None if it is not a subgroup. `orientation` is None for
        the standard orientation, in which this is decided exactly, or normalized (z_to, x_to).
        """
        group = _generate((subgroup.pg, subgroup.n))
        if orientation is None:
            generators, representatives = group.generating, [members[0] for members in group.elements]
        else:
            rotation = _rotation(orientation)
            inverse = rotation.inverse()
            generators = [_axial((rotation * op * inverse).matrix) for op in group.generators]
            representatives = [_axial((rotation * c.representative * inverse).matrix) for c in group.classes]
        if not all(self._contains(element) for element in generators):
            return None
        return representatives

    def is_subgroup_of(self, group, orientation=None):
        """
        True if this point group is a subgroup of `group`: C∞v is one of D∞h, if their axes
        coincide. No linear point group is a subgroup of a finite one.
        """
        if not isinstance(group, PointGroup):
            raise TypeError('expected PointGroup, got {}'.format(type(group).__name__))
        orientation = _orientation_key(orientation)
        along_z = orientation is None or abs(abs(orientation[0][2]) - 1) < 1e-9
        return group._linear and along_z and (group._has_inversion or not self._has_inversion)

    def orientations(self, subgroup):
        """
        Orientations of a subgroup in this point group, one for each different correlation
        table: its z axis along the axis of this group, or perpendicular to it with its x or
        y axis along the axis.

        Example
        -------
            >>> for orientation in PointGroup('D∞h').orientations(PointGroup('C2v')):
            ...     print(*orientation)
            (0, 0, 1) (1, 0, 0)
            (1, 0, 0) (0, 1, 0)
            (1, 0, 0) (0, 0, 1)
        """
        if not isinstance(subgroup, PointGroup):
            raise TypeError('expected PointGroup, got {}'.format(type(subgroup).__name__))
        if subgroup._linear:
            return [_ORIENTATIONS[0]] if subgroup.is_subgroup_of(self) else []
        found = {}
        for orientation in _ORIENTATIONS:
            elements = self._embed(subgroup, _orientation_key(orientation))
            if elements is not None:
                # the characters do not depend on the direction of a C2 axis or of a plane
                key = tuple((e.flip, e.sign, None if e.flip else e.turn) for e in elements)
                found.setdefault(key, orientation)
        return list(found.values())

    def correlation(self, subgroup, orientation=None, kmax=3):
        """
        Correlation table: each irrep up to E_kmax lowered to the subgroup.

        Example
        -------
            >>> for irrep, lowered in PointGroup('C∞v').correlation(PointGroup('C2v'), kmax=2).items():
            ...     print(irrep, irrep.greek, '->', *lowered)
            a1 Σ+ -> a1
            a2 Σ− -> a2
            e1 Π -> b1 b2
            e2 Δ -> a1 a2
        """
        return {irrep: irrep.lower(subgroup, orientation) for irrep in self.irreps(kmax)}


class LinearIrrep(IrreducibleRepresentation):
    """
    An irrep of a linear point group: E_k for k > 0 (Π, Δ, Φ, ...), or Σ+ or Σ− (k = 0,
    sign = 1 or -1), in D∞h g or u (parity = 1 or -1).

    Its characters (`irrep`) are those of the `classes` of its point group; the characters of
    the rotations and improper rotations by φ are given as text.

    Example
    -------
        >>> pi_g = PointGroup('D∞h').e1g
        >>> print(pi_g, pi_g.greek, pi_g.dimension, pi_g.k)
        e1g Πg 2 1
        >>> pi_g.irrep
        (2, '2cos(φ)', 0, 2, '-2cos(φ)', 0)
    """
    def __init__(self, pg, k, sign, parity):
        self.k, self.sign, self.parity = k, sign, parity
        if k:
            characters = [2, _cosine(k), 0]
            if parity:  # S(φ) = i C(φ + π)
                characters += [2 * parity, _cosine(k, negative=parity * (-1) ** k < 0), 0]
        else:
            characters = [1, 1, sign]
            if parity:  # a C2 perpendicular to z is i σv; listed before the improper operations
                characters = [1, 1, parity * sign, parity, parity, sign]
        super().__init__(pg, characters)

    @property
    def greek(self):
        """The symbol with a Greek letter, eg. 'Σg+', 'Πu', 'Δ'; 'E5', 'E6', ... beyond Γ."""
        letter = _GREEK[self.k] if self.k < len(_GREEK) else 'E{}'.format(self.k)
        return letter + {1: 'g', -1: 'u', 0: ''}[self.parity] + {1: '+', -1: '−', 0: ''}[self.sign]

    def _key(self):
        return (self.parity < 0, self.k, self.sign < 0)

    def __lt__(self, other):
        if not isinstance(other, LinearIrrep) or self.pg != other.pg:
            return NotImplemented
        return self._key() < other._key()

    def __repr__(self):
        return '{!r}({!r})'.format(self.pg, str(self))

    def _residue(self, element, exponent, p, root):
        """The character of an `Axial` operation modulo p, with exp(2πi/exponent) mapped to root."""
        turn, flip, sign = element
        parity = 1
        if sign < 0:  # the operation is i times the one that turns by half a turn less
            turn, parity = (turn - _HALF) % 1, self.parity
        if self.k == 0:
            value = self.sign if flip else 1
        elif flip:
            value = 0
        else:
            power = int(exponent * self.k * turn) % exponent  # the order of the operation divides the exponent
            value = pow(root, power, p) + pow(root, -power % exponent, p)
        return parity * value % p

    def lower(self, subgroup, orientation=None):
        """
        Lowering of symmetry: the irreps of a subgroup that this irrep correlates with.

        Parameters
        ----------
            subgroup : PointGroup
                A finite point group, or C∞v for an irrep of D∞h.
            orientation : (z_to, x_to), optional
                Directions in the frame of this irrep's point group that the z and x axes of
                the subgroup are rotated to; by default both are in standard orientation,
                with z along the axis.

        Example
        -------
            >>> dinfh, c2v = PointGroup('D∞h'), PointGroup('C2v')
            >>> print(*dinfh.e1u.lower(c2v))
            b1 b2
            >>> print(*dinfh.e1u.lower(c2v, orientation=((1, 0, 0), (0, 1, 0))))   # C2 perpendicular to the axis
            a1 b1
        """
        if not isinstance(subgroup, PointGroup):
            raise TypeError('expected PointGroup, got {}'.format(type(subgroup).__name__))
        elements = None
        if subgroup._linear:
            if subgroup.is_subgroup_of(self.pg, orientation):
                return [subgroup._irrep(self.k, self.sign, self.parity if subgroup._has_inversion else 0)]
        else:
            elements = self.pg._embed(subgroup, _orientation_key(orientation))
        if elements is None:
            raise ValueError('{} is not a subgroup of {}{}'.format(
                subgroup, self.pg, '' if orientation is None else ' in orientation {}'.format(orientation)))
        key = (subgroup.pg, subgroup.n)
        modulus = _generate(key).modulus
        return subgroup._expand(_multiplicities(key, [self._residue(e, *modulus) for e in elements], modulus))
