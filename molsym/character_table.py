"""
Character tables of point groups, derived from their classes of symmetry operations.

The characters are computed with Dixon's method (J. D. Dixon, Numer. Math. 10, 446 (1967)),
Burnside's algorithm carried out exactly in modular arithmetic:

1. The class constants a_ijk (the number of ways an operation of class k is a product of an
   operation of class i and one of class j) define commuting matrices M_j with
   (M_j)_ik = a_ijk. For every irrep, the vector w_k = |C_k| χ(C_k) / χ(E) is a common
   eigenvector of all M_j.
2. The common eigenvectors are found by splitting the space into eigenspaces of one M_j
   after the other, modulo a prime p with p = 1 (mod e), e being the exponent of the group
   (the lcm of the orders of its operations), so that all eigenvalues lie in GF(p).
3. Normalizing w with the orthogonality relation gives the characters modulo p. From the
   characters of the powers of an operation g of order o, the multiplicities m_k of the
   eigenvalues exp(2πik/o) of g in the irrep follow, and with them the exact character
   χ(g) = Σ m_k exp(2πik/o).

The Mulliken symbols follow R. S. Mulliken, J. Chem. Phys. 23, 1997 (1955), and the
axis convention of molsym: z is the principal axis, C2′ axes and σv planes contain x.
"""

from cmath import exp, phase, pi
from math import acos, isqrt, lcm

from molsym.symmetry_operation import OperationMap, SymmetryOperation

__all__ = []


# --- modular arithmetic -----------------------------------------------------------------

def _is_prime(n):
    return n > 1 and all(n % q for q in range(2, isqrt(n) + 1))


def _prime_factors(n):
    return [q for q in range(2, n + 1) if n % q == 0 and _is_prime(q)]


def _choose_prime(exponent, order):
    """Smallest prime p = 1 (mod exponent) with p > 2 sqrt(order)."""
    p = exponent + 1
    while not (_is_prime(p) and p * p > 4 * order):
        p += exponent
    return p


def _root_of_unity(e, p):
    """A primitive e-th root of unity modulo the prime p, where e divides p - 1."""
    factors = _prime_factors(p - 1)
    generator = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in factors))
    return pow(generator, (p - 1) // e, p)


def _nullspace(rows, ncols, p):
    """Basis of all x with row · x = 0 (mod p) for every row."""
    rows = [list(row) for row in rows]
    pivots = []
    for c in range(ncols):
        r = len(pivots)
        pivot = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inverse = pow(rows[r][c], -1, p)
        rows[r] = [x * inverse % p for x in rows[r]]
        for i, row in enumerate(rows):
            if i != r and row[c]:
                rows[i] = [(x - row[c] * y) % p for x, y in zip(row, rows[r])]
        pivots.append(c)
    basis = []
    for free in (c for c in range(ncols) if c not in pivots):
        x = [0] * ncols
        x[free] = 1
        for i, c in enumerate(pivots):
            x[c] = -rows[i][free] % p
        basis.append(x)
    return basis


def _eigenspaces(space, matrix, p):
    """Split the invariant subspace `space` (a list of basis vectors) into eigenspaces of matrix."""
    images = [[sum(m * x for m, x in zip(row, v)) % p for row in matrix] for v in space]
    parts = []
    for eigenvalue in range(p):
        rows = [[(u[i] - eigenvalue * v[i]) % p for u, v in zip(images, space)]
                for i in range(len(matrix))]
        part = [[sum(c * v[i] for c, v in zip(coefficients, space)) % p for i in range(len(matrix))]
                for coefficients in _nullspace(rows, len(space), p)]
        if part:
            parts.append(part)
    return parts


# --- characters -------------------------------------------------------------------------

def _number(z):
    """A character value as int if it is integral, as float if real, else as complex."""
    if abs(z.imag) > 1e-9:
        return complex(round(z.real, 12) + 0.0, round(z.imag, 12) + 0.0)
    if abs(z.real - round(z.real)) < 1e-9:
        return int(round(z.real))
    return round(z.real, 12)


def characters(classes):
    """
    Character table of the group made up of the given classes.

    Parameters
    ----------
        classes : sequence of ConjugacyClass
            All classes of a finite group of symmetry operations.

    Returns
    -------
        list of tuple
            The characters of each irrep, one per class, in no particular order. Integral
            characters are ints, other real ones floats, the others complex numbers.
    """
    index = OperationMap((op, i) for i, c in enumerate(classes) for op in c)
    sizes = [len(c) for c in classes]
    k, order = len(classes), sum(sizes)
    exponent = lcm(*(c.representative.order for c in classes))
    p = _choose_prime(exponent, order)

    def class_matrix(j):
        """(M_j)_il = a_ijl: products x*y with x in class i, y in class j that are in class l."""
        matrix = []
        for c in classes:
            counts = [0] * k
            for x in c:
                for y in classes[j]:
                    counts[index[x * y]] += 1
            matrix.append([n // size for n, size in zip(counts, sizes)])
        return matrix

    spaces = [[[int(i == l) for l in range(k)] for i in range(k)]]
    for j in range(k):
        if all(len(space) == 1 for space in spaces):
            break
        matrix = class_matrix(j)
        spaces = [part for space in spaces
                  for part in (_eigenspaces(space, matrix, p) if len(space) > 1 else [space])]

    identity = index[SymmetryOperation.identity()]
    inverse = [index[c.representative.inverse()] for c in classes]
    size_inverses = [pow(size, -1, p) for size in sizes]
    modular = []
    for (w,) in spaces:
        scale = pow(w[identity], -1, p)
        w = [x * scale % p for x in w]
        norm = sum(w[i] * w[inverse[i]] * size_inverses[i] for i in range(k)) % p
        square = order * pow(norm, -1, p) % p
        dimension = next(d for d in range(1, isqrt(order) + 1) if d * d % p == square)
        modular.append([dimension * x * s % p for x, s in zip(w, size_inverses)])

    root = _root_of_unity(exponent, p)
    table = [[] for _ in modular]
    for c in classes:
        g = c.representative
        n = g.order
        powers, power = [], SymmetryOperation.identity()
        for _ in range(n):  # the classes of g^0, g^1, ..., g^(n-1)
            powers.append(index[power])
            power = g * power
        zeta, n_inverse = pow(root, exponent // n, p), pow(n, -1, p)
        for theta, row in zip(modular, table):
            multiplicities = [n_inverse * sum(theta[powers[l]] * pow(zeta, -m * l % n, p)
                                              for l in range(n)) % p for m in range(n)]
            row.append(_number(sum(mult * exp(2j * pi * m / n) for m, mult in enumerate(multiplicities))))
    return [tuple(row) for row in table]


# --- Mulliken symbols -------------------------------------------------------------------

_X, _Y, _Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
_C = SymmetryOperation.rotation
_S = SymmetryOperation.improper_rotation

# axes in the order in which they are preferred for the representatives of cubic groups,
# as SymmetryOperation.describe() gives them: the coordinate axes, the C3 axis (1, 1, 1)
# and the C5 axis (0, 1, φ) of the generators
_PREFERRED_AXES = [_C(axis, 3).describe().axis for axis in (_Z, _X, _Y, (1, 1, 1), (0, 1, (1 + 5 ** 0.5) / 2))]
_COORDINATE_AXES = _PREFERRED_AXES[:3]


def has_principal_axis(operations):
    """False for cubic and icosahedral groups: they have rotations of order > 2 not about z."""
    for op in operations:
        kind, axis, n, _ = op.describe()
        if kind == 'C' and n > 2 and axis != _Z:
            return False
    return True


def axis_rank(axis):
    """Position of an axis in the order z, x, y, (1, 1, 1), (0, 1, φ), then all others."""
    return _PREFERRED_AXES.index(axis) if axis in _PREFERRED_AXES else len(_PREFERRED_AXES)


def is_coordinate_axis(axis):
    return axis in _COORDINATE_AXES


_LETTERS = {1: 'a', 2: 'e', 3: 't', 4: 'g', 5: 'h'}
_LETTER_ORDER = 'abetgh'


def mulliken_table(classes, irreps):
    """
    Name the irreps of a point group by their Mulliken symbols and sort them.

    Axial point groups (with principal axis z):

    * The letter is A or B for one-dimensional irreps, symmetric or antisymmetric under
      the principal operation P, and E for two-dimensional ones and for the pairs of complex
      conjugate one-dimensional irreps (separably degenerate E). P is the rotation C_n
      about z of highest order, or S_2n about z if the group contains it but not i
      (eg. S4 in D2d; in D3d, S6 = i C3^2 gives the g/u labels instead).
    * D2, D2h: A is symmetric under all C2, B1, B2, B3 are symmetric under C2(z), C2(y), C2(x).
    * Subscript 1 or 2 for A and B: symmetric or antisymmetric under C2(x), or if there
      is none, under the reflection in the xz plane. Subscript k for E if there are several
      E with the same g/u or ′/″: P acts on E_k as a rotation by 2πk/m, m being its order.
    * The two irreps of a separably degenerate E end in a and b: P acts on the a irrep as
      multiplication by exp(+2πik/m), on the b irrep by exp(-2πik/m) (eg. e1a, e1b; ega, egb).
    * g/u: symmetric or antisymmetric under i; else ′/″: under σh, the reflection in xy.
      Primes are spelled p and pp (a1p for A1′, a1pp for A1″), so that symbols are valid
      Python names.

    Cubic and icosahedral point groups:

    * The letter is A, E, T, G or H for dimension 1 to 5, and E also for the pair of complex
      conjugate irreps in T and Th, which ends in a and b like in axial groups.
    * The principal operation P is the proper rotation of highest order, or the improper
      one if it has higher order and the group does not contain i: C3 about (1, 1, 1) in T
      and Th, C4 about z in O and Oh, S4 about z in Td, C5 in I and Ih.
    * Subscripts 1, 2 if there are two irreps of the same letter and g/u: 1 for the larger
      character under P (eg. T1 and T2 in O, χ(C4) = 1 and -1).
    * g/u: symmetric or antisymmetric under i.

    The irreps are sorted by g/u (or ′/″), then by letter in the order A, B, E, T, G, H,
    then by subscript, then a before b, which puts the totally symmetric irrep first.

    Parameters
    ----------
        classes : sequence of ConjugacyClass
        irreps : iterable of tuple
            Characters of the irreps, one per class.

    Returns
    -------
        tuple of (str, tuple)
            Lowercase Mulliken symbol and characters of each irrep, sorted.

    Raises
    ------
        ValueError
            If two irreps get the same symbol.
    """
    index = OperationMap((op, i) for i, c in enumerate(classes) for op in c)
    irreps = [tuple(irrep) for irrep in irreps]
    if has_principal_axis(index):
        entries = _axial_entries(index, irreps)
    else:
        entries = _cubic_entries(index, irreps)
    entries.sort(key=lambda e: (e[0], _LETTER_ORDER.index(e[1])) + tuple(e[2:4]))
    table = tuple((letter + (str(subscript) if subscript else '') + mark + component, irrep)
                  for parity, letter, subscript, component, mark, irrep in entries)
    symbols = [symbol for symbol, _ in table]
    if len(set(symbols)) != len(symbols):
        raise ValueError('irreps with the same Mulliken symbol: {}'.format(', '.join(symbols)))
    return table


def _parity(index, irrep):
    """Index (0 or 1) and mark of an irrep under i, else under σh, else ('', 0)."""
    for op, marks in ((SymmetryOperation.inversion(), ('g', 'u')), (SymmetryOperation.reflection(_Z), ('p', 'pp'))):
        if op in index:
            parity = 0 if irrep[index[op]] > 0 else 1
            return parity, marks[parity]
    return 0, ''


def _cubic_entries(index, irreps):
    """[parity, letter, subscript, component, mark, irrep] of the irreps of a cubic group."""
    inversion = SymmetryOperation.inversion() in index

    def key(op):
        kind, axis, n, k = op.describe()
        return (-op.order, axis_rank(axis), k, axis)
    principal = min((op for op in index if op.describe().kind in 'CS' and (op.is_proper or not inversion)), key=key)
    entries = []
    for irrep in irreps:
        value = irrep[index[principal]]
        parity, mark = _parity(index, irrep)
        if isinstance(value, complex):
            entries.append([parity, 'e', 0, 'a' if value.imag > 0 else 'b', mark, irrep])
        else:
            entries.append([parity, _LETTERS[irrep[0]], 0, '', mark, irrep])
    for parity, letter in {(e[0], e[1]) for e in entries if not e[3]}:
        same = [e for e in entries if (e[0], e[1]) == (parity, letter)]
        if len(same) > 1:
            for subscript, entry in enumerate(sorted(same, key=lambda e: -e[5][index[principal]]), 1):
                entry[2] = subscript
    return entries


def _axial_entries(index, irreps):
    """[parity, letter, subscript, component, mark, irrep] of the irreps of an axial group."""
    def character(irrep, op):
        return irrep[index[op]]

    inversion = SymmetryOperation.inversion()
    n = max(m for m in range(1, len(index) + 1) if _C(_Z, m) in index)
    principal = _C(_Z, n) if n > 1 else None
    if inversion not in index and _S(_Z, 2 * n) in index:  # σh and S_2n would give C_2n
        principal = _S(_Z, 2 * n)
    d2_axes = [_C(_Z, 2), _C(_Y, 2), _C(_X, 2)]
    is_d2 = n == 2 and principal.is_proper and all(op in index for op in d2_axes)
    secondary = next((op for op in (_C(_X, 2), SymmetryOperation.reflection(_Y)) if op in index), None)

    entries = []
    for irrep in irreps:
        dimension = irrep[0]
        parity, mark = _parity(index, irrep)
        component = ''
        if any(isinstance(x, complex) for x in irrep):
            letter, value = 'e', character(irrep, principal)
            subscript = round(abs(phase(value)) * principal.order / (2 * pi))
            component = 'a' if value.imag > 0 else 'b'
        elif dimension == 2:
            letter = 'e'
            angle = acos(character(irrep, principal) / 2)
            subscript = round(angle * principal.order / (2 * pi))
        elif is_d2:
            symmetric = [character(irrep, op) > 0 for op in d2_axes]
            letter = 'a' if all(symmetric) else 'b'
            subscript = 0 if all(symmetric) else symmetric.index(True) + 1
        else:
            letter = 'a' if principal is None or character(irrep, principal) > 0 else 'b'
            subscript = 0 if secondary is None else (1 if character(irrep, secondary) > 0 else 2)
        entries.append([parity, letter, subscript, component, mark, irrep])

    # a single E (or E pair) with its g/u or ′/″ gets no subscript
    single = [parity for parity in (0, 1) if len({e[2] for e in entries if e[:2] == [parity, 'e']}) == 1]
    for entry in entries:
        if entry[1] == 'e' and entry[0] in single:
            entry[2] = 0
    return entries
