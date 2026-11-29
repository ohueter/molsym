"""
Symmetry operations in exact arithmetic.

Whether two floating point matrices are the same operation can only be decided up to a
tolerance, and no tolerance is safe for long products. The point groups are therefore built
from operations that multiply, compare and hash exactly. There are two kinds:

* `Axial`: the operations of the groups with a principal axis z, which are subgroups of
  D∞h. An operation is a rotation about z by a rational fraction of a turn, optionally
  preceded by the reflection y -> -y, and optionally followed by the reflection z -> -z.
  Its angle is stored, not the cosine and sine of the angle.
* `Polyhedral`: the operations of the cubic and icosahedral groups, 3x3 matrices with
  entries a + b√5, a and b rational (`Root5`). The cubic groups only need 0, 1 and -1.

Both multiply with ``*`` (``(a * b)`` applies ``b`` first), have an `inverse()`, classify
themselves (`describe()`) and give their matrix as floats (`matrix()`), from which
`pymolsym.SymmetryOperation` is made for display and for acting on coordinates.

Examples
--------
    >>> c6, c2x = Axial.rotation(6), Axial.c2()
    >>> c6 * c6 * c6 * c6 * c6 * c6 == Axial.IDENTITY
    True
    >>> (c2x * c6).describe()   # the C2 axis at -30°, i.e. at 150° to x
    ExactDescription(kind='C', n=2, k=1, axis=Fraction(5, 12))
    >>> c5 = Polyhedral.C5
    >>> c5 * c5 * c5 * c5 * c5 == Polyhedral.IDENTITY
    True
    >>> c5.describe().axis == FIVEFOLD_AXIS
    True
"""

from collections import namedtuple
from fractions import Fraction
from math import cos, pi, sin, sqrt

__all__ = []

_HALF = Fraction(1, 2)

ExactDescription = namedtuple('ExactDescription', 'kind n k axis')
ExactDescription.__doc__ = """
Classification of an exact symmetry operation.

kind, n, k : as in `pymolsym.symmetry_operation.Description`: 'E', 'i', 'C', 'σ' or 'S', and
    the operation is C_n^k or S_n^k; improper rotations have odd k.
axis : None for E and i. For `Axial` operations 'z' if the axis (or the normal of the
    plane) is z, else the direction in the xy plane of the C2 axis, or of the line that the
    plane contains, as a fraction of a turn from x in [0, 1/2): 0 is x, 1/4 is y. For
    `Polyhedral` operations the axis (or normal) as a vector of `Root5` whose first non-zero
    component is 1.
"""


def _classify(proper, turn):
    """
    kind, n, k of the operation that is the rotation by `turn` (a fraction of a turn in
    [0, 1)) about its axis if it is proper, or minus that rotation if it is improper.
    """
    if proper:
        return ('E', 1, 1) if turn == 0 else ('C', turn.denominator, turn.numerator)
    if turn == 0:
        return ('i', 1, 1)
    # -C(φ + π) = σ C(φ), with σ the reflection in the plane perpendicular to the axis
    turn = (turn - _HALF) % 1
    if turn == 0:
        return ('σ', 1, 1)
    # S_n^k = σ^k C_n^k requires an odd k: S3^5 rather than "S3^2", which is C3^2
    p, q = turn.numerator, turn.denominator
    return ('S', q, p if p % 2 else p + q)


class Axial(namedtuple('Axial', 'turn flip sign')):
    """
    An operation of a point group with principal axis z:

        (x, y) -> R(2π turn) (x, -y if flip else y),    z -> sign z

    with R the counterclockwise rotation in the xy plane.

    turn : Fraction in [0, 1)
    flip : bool
    sign : 1 or -1

    Without flip this is C_n^k about z (sign 1) or σh C_n^k (sign -1); with flip it is the
    C2 about the axis in the xy plane at the angle π turn to x (sign -1), or the reflection
    in the plane that contains z and that line (sign 1).
    """
    __slots__ = ()

    @classmethod
    def rotation(cls, n, k=1):
        """C_n^k about z."""
        return cls(Fraction(k, n) % 1, False, 1)

    @classmethod
    def improper_rotation(cls, n, k=1):
        """S_n^k = σh^k C_n^k about z."""
        return cls(Fraction(k, n) % 1, False, -1 if k % 2 else 1)

    @classmethod
    def c2(cls, line=0):
        """C2 about the axis in the xy plane at `line` turns from x: 0 is x, 1/4 is y."""
        return cls(2 * Fraction(line) % 1, True, -1)

    @classmethod
    def reflection(cls, line=0):
        """Reflection in the plane that contains z and the line at `line` turns from x: 0 is σ(xz)."""
        return cls(2 * Fraction(line) % 1, True, 1)

    def __mul__(self, other):
        if not isinstance(other, Axial):
            return NotImplemented
        # the reflection y -> -y turns a rotation by φ into the rotation by -φ
        turn = self.turn - other.turn if self.flip else self.turn + other.turn
        return Axial(turn % 1, self.flip != other.flip, self.sign * other.sign)

    def inverse(self):
        return self if self.flip else Axial(-self.turn % 1, False, self.sign)

    def matrix(self):
        """The 3x3 matrix as a tuple of rows of floats."""
        c, s, z = cos(2 * pi * self.turn), sin(2 * pi * self.turn), float(self.sign)
        if self.flip:
            return ((c, s, 0.0), (s, -c, 0.0), (0.0, 0.0, z))
        return ((c, -s, 0.0), (s, c, 0.0), (0.0, 0.0, z))

    def describe(self):
        """The `ExactDescription` of the operation."""
        if self.flip:
            kind, n, k = ('C', 2, 1) if self.sign < 0 else ('σ', 1, 1)
            return ExactDescription(kind, n, k, self.turn / 2)
        proper = self.sign > 0
        kind, n, k = _classify(proper, self.turn if proper else (self.turn + _HALF) % 1)
        return ExactDescription(kind, n, k, None if kind in 'Ei' else 'z')


Axial.IDENTITY = Axial(Fraction(0), False, 1)
Axial.INVERSION = Axial(_HALF, False, -1)
Axial.SIGMA_H = Axial(Fraction(0), False, -1)


class Root5(namedtuple('Root5', 'a b')):
    """The number a + b√5 with rational a and b."""
    __slots__ = ()

    def __add__(self, other):
        return Root5(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Root5(self.a - other.a, self.b - other.b)

    def __neg__(self):
        return Root5(-self.a, -self.b)

    def __mul__(self, other):
        return Root5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    def inverse(self):
        norm = self.a * self.a - 5 * self.b * self.b  # not zero, as √5 is irrational
        return Root5(self.a / norm, -self.b / norm)

    def __float__(self):
        return float(self.a) + float(self.b) * sqrt(5)

    @property
    def sign(self):
        """1, 0 or -1, decided in rational arithmetic."""
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        # opposite signs: the larger of |a| and |b|√5 decides
        larger_a = a * a > 5 * b * b
        return (1 if a > 0 else -1) if larger_a else (1 if b > 0 else -1)


def _number(x):
    return x if isinstance(x, Root5) else Root5(Fraction(x), Fraction(0))


_ZERO, _ONE = _number(0), _number(1)
PHI = Root5(_HALF, _HALF)  # the golden ratio (1 + √5)/2

# rotation by less than half a turn: its trace 1 + 2cos(2π turn) gives the turn
_TURN_OF_TRACE = {_number(2): Fraction(1, 6), _number(1): Fraction(1, 4), _number(0): Fraction(1, 3),
                  PHI: Fraction(1, 5), _ONE - PHI: Fraction(2, 5)}


def _determinant(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


class Polyhedral(namedtuple('Polyhedral', 'rows')):
    """
    An operation of a cubic or icosahedral point group: an orthogonal 3x3 matrix with
    entries in Q(√5), as a tuple of rows of `Root5`.
    """
    __slots__ = ()

    @classmethod
    def of(cls, rows):
        """The operation with the given matrix of integers, Fractions or `Root5`."""
        return cls(tuple(tuple(_number(x) for x in row) for row in rows))

    def __mul__(self, other):
        if not isinstance(other, Polyhedral):
            return NotImplemented
        columns = tuple(zip(*other.rows))
        return Polyhedral(tuple(
            tuple(sum((x * y for x, y in zip(row, column) if x != _ZERO and y != _ZERO), _ZERO) for column in columns)
            for row in self.rows))

    def inverse(self):
        return Polyhedral(tuple(zip(*self.rows)))

    def matrix(self):
        """The 3x3 matrix as a tuple of rows of floats."""
        return tuple(tuple(float(x) for x in row) for row in self.rows)

    def describe(self):
        """The `ExactDescription` of the operation."""
        proper = _determinant(self.rows) == _ONE
        r = self.rows if proper else tuple(tuple(-x for x in row) for row in self.rows)
        trace = r[0][0] + r[1][1] + r[2][2]
        # r - r^T = 2 sin(angle) [u]x: the rotation by an angle in (0, π) about this vector
        axis = (r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1])
        if any(x != _ZERO for x in axis):
            turn = _TURN_OF_TRACE[trace]
        elif trace == _number(3):
            turn, axis = Fraction(0), None
        else:
            # half a turn: r + 1 = 2 u u^T, take a column that is not zero
            j = next(j for j in range(3) if r[j][j] != -_ONE)
            turn, axis = _HALF, tuple(r[i][j] + (_ONE if i == j else _ZERO) for i in range(3))
        if axis is not None:
            first = next(x for x in axis if x != _ZERO)
            if first.sign < 0:  # the same rotation about the opposite axis
                turn = -turn % 1
            scale = first.inverse()
            axis = tuple(x * scale for x in axis)
        kind, n, k = _classify(proper, turn)
        return ExactDescription(kind, n, k, None if kind in 'Ei' else axis)


def _fivefold():
    """
    C5 about v = (0, 1, φ) by Rodrigues' formula, cos72° + (1 - cos72°) v v^T / |v|^2 +
    sin72° [v]x / |v|, which is exact in Q(√5): cos72° = (√5 - 1)/4, |v|^2 = φ + 2 and
    sin72° / |v| = 1/2.
    """
    c = Root5(Fraction(-1, 4), Fraction(1, 4))
    v = (_ZERO, _ONE, PHI)
    scale = (_ONE - c) * (PHI + _number(2)).inverse()
    cross = ((_ZERO, -v[2], v[1]), (v[2], _ZERO, -v[0]), (-v[1], v[0], _ZERO))
    half = _number(_HALF)
    return Polyhedral(tuple(tuple((c if i == j else _ZERO) + scale * v[i] * v[j] + half * cross[i][j]
                                  for j in range(3)) for i in range(3)))


Polyhedral.IDENTITY = Polyhedral.of(((1, 0, 0), (0, 1, 0), (0, 0, 1)))
Polyhedral.INVERSION = Polyhedral.of(((-1, 0, 0), (0, -1, 0), (0, 0, -1)))
Polyhedral.SIGMA_H = Polyhedral.of(((1, 0, 0), (0, 1, 0), (0, 0, -1)))   # reflection in the xy plane
Polyhedral.C2 = Polyhedral.of(((-1, 0, 0), (0, -1, 0), (0, 0, 1)))        # about z
Polyhedral.C4 = Polyhedral.of(((0, -1, 0), (1, 0, 0), (0, 0, 1)))         # about z
Polyhedral.S4 = Polyhedral.of(((0, -1, 0), (1, 0, 0), (0, 0, -1)))        # about z
Polyhedral.C3 = Polyhedral.of(((0, 0, 1), (1, 0, 0), (0, 1, 0)))          # about (1, 1, 1): x -> y -> z -> x
Polyhedral.C5 = _fivefold()                                               # about (0, 1, φ)

Z_AXIS, X_AXIS, Y_AXIS = (_ZERO, _ZERO, _ONE), (_ONE, _ZERO, _ZERO), (_ZERO, _ONE, _ZERO)
DIAGONAL_AXIS, FIVEFOLD_AXIS = (_ONE, _ONE, _ONE), (_ZERO, _ONE, PHI)

# axes in the order in which they are preferred for the representatives of cubic groups
_PREFERRED_AXES = (Z_AXIS, X_AXIS, Y_AXIS, DIAGONAL_AXIS, FIVEFOLD_AXIS)
_COORDINATE_AXES = _PREFERRED_AXES[:3]


def axis_rank(axis):
    """Position of an axis in the order z, x, y, (1, 1, 1), (0, 1, φ), then all others."""
    return _PREFERRED_AXES.index(axis) if axis in _PREFERRED_AXES else len(_PREFERRED_AXES)


def is_coordinate_axis(axis):
    return axis in _COORDINATE_AXES


def unit_vector(axis):
    """The axis of a `Polyhedral` operation as a unit vector of floats, to order axes by."""
    vector = tuple(float(x) for x in axis)
    norm = sqrt(sum(x * x for x in vector))
    return tuple(x / norm for x in vector)


def as_polyhedral(element):
    """
    The `Polyhedral` operation with the same matrix as the `Axial` or `Polyhedral`
    operation, or None if its matrix has entries outside Q(√5): it has not, if the
    operation turns by a multiple of a quarter turn.
    """
    if isinstance(element, Polyhedral):
        return element
    quarters = element.turn * 4
    if quarters.denominator != 1:
        return None
    c, s = ((1, 0), (0, 1), (-1, 0), (0, -1))[int(quarters)]
    block = ((c, s), (s, -c)) if element.flip else ((c, -s), (s, c))
    return Polyhedral.of((block[0] + (0,), block[1] + (0,), (0, 0, element.sign)))
