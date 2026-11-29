"""
Character tables of finite groups, derived from their multiplication table.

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
   eigenvalues exp(2πik/o) of g in the irrep follow.

These multiplicities, the spectrum of g, are the exact form of a character:
χ(g) = Σ m_k exp(2πik/o). An irrep is a tuple of spectra, one per class. `character` turns
a spectrum into a number, `residue` into the character modulo p, with which multiplicities
of irreps in products and in representations of subgroups are computed exactly.

The Mulliken symbols follow R. S. Mulliken, J. Chem. Phys. 23, 1997 (1955), and the
axis convention of pymolsym: z is the principal axis, C2′ axes and σv planes contain x.
They are read from the spectra of the operations that decide them.
"""

from cmath import exp, pi
from fractions import Fraction
from math import gcd, isqrt, lcm

from pymolsym.exact import Axial, Polyhedral, axis_rank, unit_vector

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
    parts, found = [], 0
    for eigenvalue in range(p):
        rows = [[(u[i] - eigenvalue * v[i]) % p for u, v in zip(images, space)]
                for i in range(len(matrix))]
        part = [[sum(c * v[i] for c, v in zip(coefficients, space)) % p for i in range(len(matrix))]
                for coefficients in _nullspace(rows, len(space), p)]
        if part:
            parts.append(part)
            found += len(part)
            if found == len(space):  # the space is the sum of its eigenspaces: there are no more
                break
    return parts


# --- characters -------------------------------------------------------------------------

def _number(z):
    """A character value as int if it is integral, as float if real, else as complex."""
    if abs(z.imag) > 1e-9:
        return complex(round(z.real, 12) + 0.0, round(z.imag, 12) + 0.0)
    if abs(z.real - round(z.real)) < 1e-9:
        return int(round(z.real))
    return round(z.real, 12)


def character(spectrum):
    """
    The character χ = Σ m_k exp(2πik/o) of a spectrum (m_0, ..., m_(o-1)): an int if it is
    integral, a float rounded to 12 digits if it is real, else a complex number.
    """
    o = len(spectrum)
    return _number(sum(m * exp(2j * pi * k / o) for k, m in enumerate(spectrum) if m))


def modulus(irreps, order):
    """
    Exponent e of a group, the prime p and the primitive e-th root of unity modulo p that
    its characters are computed with, from its irreps (tuples of spectra) and its order.
    """
    exponent = lcm(*(len(spectrum) for spectrum in irreps[0]))
    p = _choose_prime(exponent, order)
    return exponent, p, _root_of_unity(exponent, p)


def residue(spectrum, exponent, p, root):
    """
    The character of a spectrum modulo p, with exp(2πi/e) mapped to `root`. The order of
    the operation, len(spectrum), must divide the exponent e.
    """
    zeta = pow(root, exponent // len(spectrum), p)
    return sum(m * pow(zeta, k, p) for k, m in enumerate(spectrum) if m) % p


def characters(table, classes):
    """
    Character table of a finite group.

    Parameters
    ----------
        table : sequence of sequences of int
            Multiplication table: table[i][j] is the index of the product of the elements
            i and j.
        classes : sequence of sequences of int
            The conjugacy classes of the group, as indices of their elements.

    Returns
    -------
        list of tuple
            The irreps in no particular order. Each is a tuple with one spectrum per class:
            the multiplicities (m_0, ..., m_(o-1)) of the eigenvalues exp(2πik/o) of the
            operations of the class, o being their order.
    """
    order, k = len(table), len(classes)
    sizes = [len(c) for c in classes]
    class_of = [0] * order
    for i, c in enumerate(classes):
        for x in c:
            class_of[x] = i
    identity = next(i for i in range(order) if table[i][i] == i)

    def powers(g):
        """The elements g^0, g^1, ..., g^(o-1)."""
        chain, x = [identity], g
        while x != identity:
            chain.append(x)
            x = table[g][x]
        return chain

    chains = [powers(c[0]) for c in classes]
    exponent = lcm(*(len(chain) for chain in chains))
    p = _choose_prime(exponent, order)

    def class_matrix(j):
        """(M_j)_il = a_ijl: products x*y with x in class i, y in class j that are in class l."""
        matrix = []
        for c in classes:
            counts = [0] * k
            for x in c:
                row = table[x]
                for y in classes[j]:
                    counts[class_of[row[y]]] += 1
            matrix.append([n // size for n, size in zip(counts, sizes)])
        return matrix

    spaces = [[[int(i == l) for l in range(k)] for i in range(k)]]
    for j in range(k):
        if all(len(space) == 1 for space in spaces):
            break
        if j == class_of[identity]:
            continue  # its matrix is the unit matrix
        matrix = class_matrix(j)
        spaces = [part for space in spaces
                  for part in (_eigenspaces(space, matrix, p) if len(space) > 1 else [space])]

    inverse = [class_of[chain[-1]] for chain in chains]
    size_inverses = [pow(size, -1, p) for size in sizes]
    modular = []
    for (w,) in spaces:
        scale = pow(w[class_of[identity]], -1, p)
        w = [x * scale % p for x in w]
        norm = sum(w[i] * w[inverse[i]] * size_inverses[i] for i in range(k)) % p
        square = order * pow(norm, -1, p) % p
        dimension = next(d for d in range(1, isqrt(order) + 1) if d * d % p == square)
        modular.append([dimension * x * s % p for x, s in zip(w, size_inverses)])

    root = _root_of_unity(exponent, p)
    spectra = [[None] * k for _ in modular]
    for i in sorted(range(k), key=lambda i: -len(chains[i])):  # operations of highest order first
        if spectra[0][i] is not None:
            continue
        chain = chains[i]
        n = len(chain)
        indices = [class_of[x] for x in chain]
        zeta, n_inverse = pow(root, exponent // n, p), pow(n, -1, p)
        zeta_powers = [pow(zeta, l, p) for l in range(n)]
        for theta, row in zip(modular, spectra):
            values = [theta[c] for c in indices]
            spectrum = [n_inverse * sum(values[l] * zeta_powers[-m * l % n] for l in range(n)) % p
                        for m in range(n)]
            # g^l has the eigenvalues of g to the power l: this gives the spectra of all powers of g
            for l in range(n):
                if row[indices[l]] is None:
                    divisor = gcd(n, l)
                    power = [0] * (n // divisor)
                    for m, multiplicity in enumerate(spectrum):
                        power[m * (l // divisor) % len(power)] += multiplicity
                    row[indices[l]] = tuple(power)
    return [tuple(row) for row in spectra]


# --- Mulliken symbols -------------------------------------------------------------------

_LETTERS = {1: 'a', 2: 'e', 3: 't', 4: 'g', 5: 'h'}
_LETTER_ORDER = 'abetgh'
_QUARTER = Fraction(1, 4)


def has_principal_axis(elements):
    """False for cubic and icosahedral groups, whose operations are `Polyhedral`."""
    return all(isinstance(element, Axial) for element in elements)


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
        classes : sequence of sequences of `Axial` or of `Polyhedral`
            The operations of each class.
        irreps : iterable of tuple
            The spectra of the irreps, one per class, as `characters` gives them.

    Returns
    -------
        tuple of (str, tuple)
            Lowercase Mulliken symbol and spectra of each irrep, sorted.

    Raises
    ------
        ValueError
            If two irreps get the same symbol.
    """
    index = {element: i for i, c in enumerate(classes) for element in c}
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


def _phase(spectrum):
    """The eigenvalue exp(2πi phase) of an operation in a one-dimensional irrep, as a fraction of a turn."""
    return Fraction(spectrum.index(1), len(spectrum))


def _parity(index, irrep, kind):
    """Index (0 or 1) and mark of an irrep under i, else under σh, else ('', 0)."""
    for operation, marks in ((kind.INVERSION, ('g', 'u')), (kind.SIGMA_H, ('p', 'pp'))):
        if operation in index:
            # i and σh commute with all operations: they act as 1 or as -1
            parity = 0 if irrep[index[operation]][1] == 0 else 1
            return parity, marks[parity]
    return 0, ''


def _cubic_entries(index, irreps):
    """[parity, letter, subscript, component, mark, irrep] of the irreps of a cubic group."""
    inversion = Polyhedral.INVERSION in index
    identity = index[Polyhedral.IDENTITY]

    def key(item):
        element, description = item
        order = len(irreps[0][index[element]])
        return (-order, axis_rank(description.axis), description.k, unit_vector(description.axis))
    described = [(element, element.describe()) for element in index]
    principal = index[min(((element, description) for element, description in described
                           if description.kind == 'C' or (description.kind == 'S' and not inversion)), key=key)[0]]
    entries = []
    for irrep in irreps:
        dimension = sum(irrep[identity])
        parity, mark = _parity(index, irrep, Polyhedral)
        if dimension == 1 and _phase(irrep[principal]) not in (0, Fraction(1, 2)):
            entries.append([parity, 'e', 0, 'a' if _phase(irrep[principal]) < Fraction(1, 2) else 'b', mark, irrep])
        else:
            entries.append([parity, _LETTERS[dimension], 0, '', mark, irrep])
    for parity, letter in {(e[0], e[1]) for e in entries if not e[3]}:
        same = [e for e in entries if (e[0], e[1]) == (parity, letter)]
        if len(same) > 1:
            for subscript, entry in enumerate(sorted(same, key=lambda e: -character(e[5][principal])), 1):
                entry[2] = subscript
    return entries


def _axial_entries(index, irreps):
    """[parity, letter, subscript, component, mark, irrep] of the irreps of an axial group."""
    identity = index[Axial.IDENTITY]
    n = max(m for m in range(1, len(index) + 1) if Axial.rotation(m) in index)
    principal = Axial.rotation(n) if n > 1 else None
    if Axial.INVERSION not in index and Axial.improper_rotation(2 * n) in index:  # σh and S_2n would give C_2n
        principal = Axial.improper_rotation(2 * n)
    d2_axes = [Axial.rotation(2), Axial.c2(_QUARTER), Axial.c2()]  # C2(z), C2(y), C2(x)
    is_d2 = principal == Axial.rotation(2) and all(element in index for element in d2_axes)
    secondary = next((element for element in (Axial.c2(), Axial.reflection()) if element in index), None)

    def symmetric(irrep, element):
        return _phase(irrep[index[element]]) == 0

    entries = []
    for irrep in irreps:
        dimension = sum(irrep[identity])
        parity, mark = _parity(index, irrep, Axial)
        component = ''
        if dimension == 2:
            # P has the eigenvalues exp(±2πik/m)
            letter, spectrum = 'e', irrep[index[principal]]
            subscript = next(k for k in range(1, len(spectrum)) if spectrum[k])
        elif principal is not None and _phase(irrep[index[principal]]) not in (0, Fraction(1, 2)):
            # one of a pair of complex conjugate irreps
            letter, phase = 'e', _phase(irrep[index[principal]])
            subscript = int(min(phase, 1 - phase) * len(irrep[index[principal]]))
            component = 'a' if phase < Fraction(1, 2) else 'b'
        elif is_d2:
            symmetries = [symmetric(irrep, element) for element in d2_axes]
            letter = 'a' if all(symmetries) else 'b'
            subscript = 0 if all(symmetries) else symmetries.index(True) + 1
        else:
            letter = 'a' if principal is None or symmetric(irrep, principal) else 'b'
            subscript = 0 if secondary is None else (1 if symmetric(irrep, secondary) else 2)
        entries.append([parity, letter, subscript, component, mark, irrep])

    # a single E (or E pair) with its g/u or ′/″ gets no subscript
    single = [parity for parity in (0, 1) if len({e[2] for e in entries if e[:2] == [parity, 'e']}) == 1]
    for entry in entries:
        if entry[1] == 'e' and entry[0] in single:
            entry[2] = 0
    return entries
