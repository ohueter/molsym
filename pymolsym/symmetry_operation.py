"""
Symmetry operations of molecular point groups.

A symmetry operation is stored as an orthogonal 3x3 matrix acting on Cartesian
coordinates. Proper rotations follow the right-hand rule (counterclockwise when looking
down the axis towards the origin), improper rotations are S_n^k = σ C_n^k with σ the
reflection in the plane perpendicular to the axis, and products compose like matrices:
``(a * b)(v) == a(b(v))``, i.e. ``b`` is applied first.

Matrix entries are floats. Two operations are equal if their entries round to the same
points of a grid of 1e-8, which absorbs rounding errors of products (``C6**6 == E``) and
makes operations usable as set members and dictionary keys. An entry that lies on a
boundary of the grid can end up on either side of it, so that two matrices of one operation
differ. This is rare (about one in 10^7 entries), and the point groups do not depend on it:
they are built from the exact operations of `pymolsym.exact`, of which a SymmetryOperation is
the matrix. `OperationMap` is a mapping that finds operations given as matrices in spite of it.

Examples
--------
    >>> c4 = SymmetryOperation.rotation((0, 0, 1), 4)
    >>> c4((1, 0, 0))
    (0.0, 1.0, 0.0)
    >>> print(c4, c4**2, c4**3)
    C4(z) C2(z) C4^3(z)
    >>> print(SymmetryOperation.reflection((0, 0, 1)) * c4)
    S4(z)
    >>> c4**4 == SymmetryOperation.identity()
    True
"""

from collections import namedtuple
from fractions import Fraction
from itertools import islice, product
from math import atan2, cos, gcd, isfinite, pi, sin, sqrt

__all__ = ['SymmetryOperation']

_GRID = 10**8            # resolution of equality and hashing
_MARGIN = 0.01           # OperationMap looks on both sides of a grid boundary this close, in grid units
_SNAP = 1e-12            # entries this close to a multiple of 1/2 are stored as that multiple
_TOLERANCE = 1e-9        # orthogonality check and float comparisons
_MAX_DENOMINATOR = 1000  # largest n recognised when classifying rotation angles

_IDENTITY = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))

Description = namedtuple('Description', 'kind axis n k')
Description.__doc__ = """
Geometric description of a symmetry operation.

kind : str
    'E' (identity), 'i' (inversion), 'C' (proper rotation), 'σ' (reflection)
    or 'S' (improper rotation).
axis : tuple of float or None
    Rotation axis or normal of the reflection plane as a unit vector whose first
    non-zero component is positive; None for E and i.
n, k : int
    The operation is C_n^k or S_n^k (rotation by 2πk/n). n = k = 1 for E, i and σ.
"""


def _matmul(a, b):
    return tuple(tuple(sum(a[i][m] * b[m][j] for m in range(3)) for j in range(3)) for i in range(3))


def _transpose(a):
    return tuple(zip(*a))


def _snap(x):
    """
    x, or the multiple of 1/2 that it equals up to a rounding error, so that cos(π/2) is
    stored as 0.0, not as 6.1e-17, and cos(π/3) as 0.5. All other values are kept as they
    are: rounding them as well would add an error to every product, and these errors add
    up in long products until equal operations differ.
    """
    if not isfinite(x):
        return x
    nearest = round(2 * x) / 2
    return nearest + 0.0 if abs(x - nearest) < _SNAP else x  # + 0.0 turns -0.0 into 0.0


def _unit_vector(v):
    v = tuple(float(x) for x in v)
    if len(v) != 3:
        raise ValueError('expected a 3-dimensional vector, got {!r}'.format(v))
    norm = sqrt(sum(x * x for x in v))
    if norm < _TOLERANCE:
        raise ValueError('axis must not be the zero vector')
    return tuple(x / norm for x in v)


def _is_canonical(axis):
    """True if the first non-zero component of the unit vector is positive."""
    return next(x for x in axis if abs(x) > 1e-6) > 0


def _rotation_matrix(axis, angle):
    """Rodrigues' formula for a right-handed rotation by `angle` about the unit vector `axis`."""
    x, y, z = axis
    c, s = cos(angle), sin(angle)
    t = 1 - c
    return ((c + x * x * t, x * y * t - z * s, x * z * t + y * s),
            (y * x * t + z * s, c + y * y * t, y * z * t - x * s),
            (z * x * t - y * s, z * y * t + x * s, c + z * z * t))


def _check_order(n, k):
    for name, value in (('n', n), ('k', k)):
        if not isinstance(value, int) or isinstance(value, bool):
            raise TypeError('{} must be an integer, got {!r}'.format(name, value))
    if n < 1:
        raise ValueError('n must be at least 1, got {}'.format(n))


def _proper_axis_angle(m):
    """Axis (canonical direction) and angle in [0, 2π) of a proper rotation matrix."""
    # m - m^T = 2 sin(angle) [u]x gives sin(angle) and the axis u; atan2 keeps the angle
    # accurate over the whole range, unlike acos near 0 and π
    antisymmetric = (m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1])
    sin_angle = sqrt(sum(x * x for x in antisymmetric)) / 2
    angle = atan2(sin_angle, (m[0][0] + m[1][1] + m[2][2] - 1) / 2)
    if angle < 1e-9:
        return None, 0.0
    if pi - angle > 1e-6:
        axis = _unit_vector(antisymmetric)
    else:
        # angle = π: m = 2 u u^T - 1, take the column of the largest diagonal element
        j = max(range(3), key=lambda i: m[i][i])
        axis = _unit_vector(tuple(m[i][j] + (1 if i == j else 0) for i in range(3)))
    if not _is_canonical(axis):
        axis = tuple(-x for x in axis)
        angle = 2 * pi - angle
    # drop rounding noise such as 0.5000000000000001 or -3.5e-17 (+ 0.0 turns -0.0 into 0.0)
    axis = tuple(round(x, 12) + 0.0 for x in axis)
    return axis, angle % (2 * pi)


def _fraction_of_turn(angle):
    turn = angle / (2 * pi)
    fraction = Fraction(turn).limit_denominator(_MAX_DENOMINATOR)
    if abs(float(fraction) - turn) > 1e-9:
        raise ValueError('rotation by {} rad is not of finite order'.format(angle))
    return fraction % 1


_AXIS_NAMES = {(1.0, 0.0, 0.0): 'x', (0.0, 1.0, 0.0): 'y', (0.0, 0.0, 1.0): 'z'}
_PLANE_NAMES = {'x': 'yz', 'y': 'xz', 'z': 'xy'}


def _format_number(x):
    x = round(x, 6) + 0.0  # + 0.0 turns -0.0 into 0.0
    return str(int(x)) if x == int(x) else repr(x)


def _format_axis(axis):
    rounded = tuple(round(x, 9) + 0.0 for x in axis)
    if rounded in _AXIS_NAMES:
        return _AXIS_NAMES[rounded]
    return '({})'.format(', '.join(_format_number(x) for x in axis))


class SymmetryOperation(object):
    """
    A symmetry operation, represented by an orthogonal 3x3 matrix.

    Parameters
    ----------
        matrix : 3x3 nested sequence of numbers
            Orthogonal matrix of the operation, acting on column vectors.

    Raises
    ------
        ValueError
            If the matrix is not a 3x3 orthogonal matrix.
    """
    __slots__ = ('_matrix', '_key')

    def __init__(self, matrix):
        rows = tuple(tuple(_snap(float(x)) for x in row) for row in matrix)
        if len(rows) != 3 or any(len(row) != 3 for row in rows):
            raise ValueError('expected a 3x3 matrix')
        gram = _matmul(rows, _transpose(rows))
        if not all(abs(gram[i][j] - _IDENTITY[i][j]) <= _TOLERANCE for i in range(3) for j in range(3)):
            raise ValueError('matrix is not orthogonal')
        self._matrix = rows
        self._key = tuple(round(x * _GRID) for row in rows for x in row)

    # --- constructors ----------------------------------------------------------------

    @classmethod
    def identity(cls):
        """The identity E."""
        return cls(_IDENTITY)

    @classmethod
    def inversion(cls):
        """The inversion i through the origin."""
        return cls(tuple(tuple(-x for x in row) for row in _IDENTITY))

    @classmethod
    def rotation(cls, axis, n, k=1):
        """
        The proper rotation C_n^k: k-fold application of a rotation by 2π/n about `axis`.

        Example
        -------
            >>> print(SymmetryOperation.rotation((0, 0, -1), 6))
            C6^5(z)
        """
        _check_order(n, k)
        return cls(_rotation_matrix(_unit_vector(axis), 2 * pi * k / n))

    @classmethod
    def improper_rotation(cls, axis, n, k=1):
        """
        The improper rotation S_n^k = σ C_n^k, where σ is the reflection in the plane
        perpendicular to `axis`. S_1 is a reflection and S_2 the inversion.

        Example
        -------
            >>> print(SymmetryOperation.improper_rotation((0, 0, 1), 3, 2))
            C3^2(z)
        """
        _check_order(n, k)
        rotation = _rotation_matrix(_unit_vector(axis), 2 * pi * k / n)
        if k % 2:
            rotation = _matmul(cls._reflection_matrix(_unit_vector(axis)), rotation)
        return cls(rotation)

    @classmethod
    def reflection(cls, normal):
        """The reflection σ in the plane through the origin perpendicular to `normal`."""
        return cls(cls._reflection_matrix(_unit_vector(normal)))

    @staticmethod
    def _reflection_matrix(u):
        return tuple(tuple((1.0 if i == j else 0.0) - 2 * u[i] * u[j] for j in range(3)) for i in range(3))

    # --- properties --------------------------------------------------------------------

    @property
    def matrix(self):
        """The orthogonal 3x3 matrix as a tuple of rows."""
        return self._matrix

    @property
    def determinant(self):
        """+1 for proper, -1 for improper operations."""
        m = self._matrix
        det = (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
               - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
               + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
        return 1 if det > 0 else -1

    @property
    def is_proper(self):
        """True for rotations (including E), False for reflections, inversion and S_n."""
        return self.determinant == 1

    @property
    def trace(self):
        """Trace of the matrix, i.e. the character of (x, y, z)."""
        return sum(self._matrix[i][i] for i in range(3))

    def describe(self):
        """
        Classify the operation geometrically.

        Returns
        -------
            Description
                Named tuple (kind, axis, n, k), see `Description`.

        Raises
        ------
            ValueError
                If the operation is a rotation by an angle that is not a rational
                fraction of a full turn (with denominator up to 1000).

        Example
        -------
            >>> SymmetryOperation.improper_rotation((0, 0, 1), 6).describe()
            Description(kind='S', axis=(0.0, 0.0, 1.0), n=6, k=1)
        """
        if self.is_proper:
            axis, angle = _proper_axis_angle(self._matrix)
            if axis is None:
                return Description('E', None, 1, 1)
            turn = _fraction_of_turn(angle)
            return Description('C', axis, turn.denominator, turn.numerator)
        # improper: -m is the proper rotation by φ + π about the same axis
        axis, angle = _proper_axis_angle(tuple(tuple(-x for x in row) for row in self._matrix))
        if axis is None:
            return Description('i', None, 1, 1)
        turn = _fraction_of_turn(angle - pi)
        if turn == 0:
            return Description('σ', axis, 1, 1)
        # S_n^k = σ C(2πk/n) requires an odd k: S3^5 rather than "S3^2", which is C3^2
        p, q = turn.numerator, turn.denominator
        return Description('S', axis, q, p if p % 2 else p + q)

    @property
    def order(self):
        """The smallest m > 0 with op**m == E."""
        kind, _, n, k = self.describe()
        if kind == 'E':
            return 1
        if kind in 'iσ':
            return 2
        cycle = n // gcd(n, k)
        return cycle if kind == 'C' else cycle * 2 // gcd(cycle, 2)

    # --- algebra -----------------------------------------------------------------------

    def __call__(self, vector):
        """Apply the operation to a 3-dimensional vector."""
        v = tuple(float(x) for x in vector)
        if len(v) != 3:
            raise ValueError('expected a 3-dimensional vector, got {!r}'.format(vector))
        return tuple(sum(self._matrix[i][j] * v[j] for j in range(3)) + 0.0 for i in range(3))

    def __mul__(self, other):
        """Composition: (a * b)(v) == a(b(v))."""
        if not isinstance(other, SymmetryOperation):
            return NotImplemented
        return SymmetryOperation(_matmul(self._matrix, other._matrix))

    def inverse(self):
        return SymmetryOperation(_transpose(self._matrix))

    def __pow__(self, exponent):
        if not isinstance(exponent, int) or isinstance(exponent, bool):
            return NotImplemented
        base = self if exponent >= 0 else self.inverse()
        result = SymmetryOperation.identity()
        for _ in range(abs(exponent)):
            result = base * result
        return result

    def __eq__(self, other):
        if not isinstance(other, SymmetryOperation):
            return NotImplemented
        return self._key == other._key

    def __hash__(self):
        return hash(self._key)

    # --- representation ----------------------------------------------------------------

    def __str__(self):
        """Schoenflies symbol with axis, eg. ´C6^5(z)´, ´S4(z)´, ´σ(xz)´, ´i´."""
        try:
            kind, axis, n, k = self.describe()
        except ValueError:
            return repr(self)
        if kind in 'Ei':
            return kind
        if kind == 'σ':
            name = _format_axis(axis)
            return 'σ({})'.format(_PLANE_NAMES.get(name, '⊥' + name))
        power = '' if k == 1 else '^{}'.format(k)
        return '{}{}{}({})'.format(kind, n, power, _format_axis(axis))

    def __repr__(self):
        """An expression that recreates the operation."""
        try:
            kind, axis, n, k = self.describe()
        except ValueError:
            return 'SymmetryOperation({!r})'.format(self._matrix)
        name = type(self).__name__
        if kind == 'E':
            return '{}.identity()'.format(name)
        if kind == 'i':
            return '{}.inversion()'.format(name)
        rounded = tuple(round(x, 9) + 0.0 for x in axis)
        axis_text = '({}, {}, {})'.format(*(int(x) for x in rounded)) if rounded in _AXIS_NAMES else repr(axis)
        if kind == 'σ':
            return '{}.reflection({})'.format(name, axis_text)
        constructor = 'rotation' if kind == 'C' else 'improper_rotation'
        return '{}.{}({}, {}{})'.format(name, constructor, axis_text, n, '' if k == 1 else ', {}'.format(k))


class OperationMap(object):
    """
    A mapping from symmetry operations to values that finds an operation even if its
    matrix differs from the stored one by rounding errors.

    Equality and hashing of `SymmetryOperation` round the matrix entries to a grid. Two
    matrices of one operation therefore differ if an entry is so close to a boundary of
    the grid that their rounding errors put them on different sides of it. If an operation
    is not found and has such entries, the grid points on both sides of them are looked
    up, which finds every stored operation whose entries differ by less than 1e-10.

    Iterating yields the stored operations in the order they were added.

    Example
    -------
        >>> ops = OperationMap([(SymmetryOperation.rotation((0, 0, 1), 67, 20), 'C67^20')])
        >>> c67 = SymmetryOperation.rotation((0, 0, 1), 67)
        >>> ops[c67 ** 20], len(ops)
        ('C67^20', 1)
        >>> c67 in ops
        False
    """
    __slots__ = ('_items',)

    def __init__(self, items=()):
        self._items = {}  # grid key -> (operation, value)
        for operation, value in items:
            self[operation] = value

    def _find(self, operation):
        """The key under which the operation is stored, or None."""
        if operation._key in self._items:
            return operation._key
        choices = []
        for x, nearest in zip((x * _GRID for row in operation._matrix for x in row), operation._key):
            if abs(x - nearest) > 0.5 - _MARGIN:  # close to the boundary: try its other side, too
                choices.append((nearest, nearest + (1 if x > nearest else -1)))
            else:
                choices.append((nearest,))
        # the first key is operation._key again, which is not stored
        return next((key for key in islice(product(*choices), 1, None) if key in self._items), None)

    def __contains__(self, operation):
        return self._find(operation) is not None

    def __getitem__(self, operation):
        key = self._find(operation)
        if key is None:
            raise KeyError(operation)
        return self._items[key][1]

    def __setitem__(self, operation, value):
        key = self._find(operation)
        if key is None:
            self._items[operation._key] = (operation, value)
        else:
            self._items[key] = (self._items[key][0], value)

    def __iter__(self):
        return (operation for operation, _ in self._items.values())

    def __len__(self):
        return len(self._items)
