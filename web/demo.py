"""
Python side of the pymolsym home page (web/index.html).

The page runs this module in the browser with Pyodide. Every function returns JSON text, so
that the page does not handle Python objects.
"""

import code
import contextlib
import io
import json
import sys

import pymolsym
from pymolsym import PointGroup

# the point groups offered in the menus of the page
GROUPS = [
    ('Without axis', ['C1', 'Cs', 'Ci']),
    ('Cn', ['C2', 'C3', 'C4', 'C5', 'C6']),
    ('Cnv', ['C2v', 'C3v', 'C4v', 'C5v', 'C6v']),
    ('Cnh', ['C2h', 'C3h', 'C4h', 'C5h', 'C6h']),
    ('Dn', ['D2', 'D3', 'D4', 'D5', 'D6']),
    ('Dnh', ['D2h', 'D3h', 'D4h', 'D5h', 'D6h']),
    ('Dnd', ['D2d', 'D3d', 'D4d', 'D5d', 'D6d']),
    ('Sn', ['S4', 'S6', 'S8']),
    ('Cubic and icosahedral', ['T', 'Td', 'Th', 'O', 'Oh', 'I', 'Ih']),
    ('Linear', ['C∞v', 'D∞h']),
]
_CUBIC = ('t', 'td', 'th', 'o', 'oh', 'i', 'ih')
_LINEAR_FUNCTIONS = {
    'cinfv': [('z', ['a1']), ('x, y', ['e1']), ('Rz', ['a2']), ('Rx, Ry', ['e1'])],
    'dinfh': [('z', ['a1u']), ('x, y', ['e1u']), ('Rz', ['a2g']), ('Rx, Ry', ['e1g'])],
}
MAX_PRODUCT_TABLE = 20  # irreps


def _number(x):
    """A character as text: integers as they are, other numbers with three decimals."""
    if isinstance(x, str):  # eg. '-2cos(φ)' in the linear groups
        return x.replace('-', '−')
    if isinstance(x, complex):
        return '{}{}{}i'.format(_number(x.real), '+' if x.imag >= 0 else '−', _number(abs(x.imag)))
    if x == int(x):
        return str(int(x)).replace('-', '−')
    return '{:.3f}'.format(x).replace('-', '−')


def _irrep(irrep):
    """Symbol of an irrep and, for the linear groups, its Greek symbol."""
    return {'symbol': str(irrep), 'greek': getattr(irrep, 'greek', None)}


def _functions(pg):
    """The irreps of the Cartesian coordinates and of the rotations about them."""
    if pg.pg in _LINEAR_FUNCTIONS:
        return [{'label': label, 'irreps': [_irrep(pg(symbol)) for symbol in irreps]}
                for label, irreps in _LINEAR_FUNCTIONS[pg.pg]]
    matrices = [(c.representative.matrix, c.representative.determinant) for c in pg.classes]
    if pg.pg in _CUBIC:
        sets = [('x, y, z', (0, 1, 2), False), ('Rx, Ry, Rz', (0, 1, 2), True)]
    elif all(abs(m[0][1]) < 1e-9 and abs(m[1][0]) < 1e-9 for m, _ in matrices):
        # x and y are not mixed by any operation
        order = ((2, 'z'), (0, 'x'), (1, 'y'))
        sets = [(name, (i,), False) for i, name in order] + [('R' + name, (i,), True) for i, name in order]
    else:
        sets = [('z', (2,), False), ('x, y', (0, 1), False), ('Rz', (2,), True), ('Rx, Ry', (0, 1), True)]
    functions = []
    for label, axes, rotation in sets:
        # a rotation about an axis transforms like the coordinate along it, times the determinant
        characters = [sum(m[i][i] for i in axes) * (det if rotation else 1) for m, det in matrices]
        functions.append({'label': label, 'irreps': [_irrep(irrep) for irrep in pg.reduce(characters)]})
    return functions


def _snippet(pg, linear):
    """Python code that prints the character table of a point group as plain text."""
    return '\n'.join([
        'from pymolsym import PointGroup',
        '',
        "pg = PointGroup('{}')".format(pg),
        'irreps = pg.irreps(4)' if linear else 'irreps = pg.elements.values()',
        "rows = [['', *map(str, pg.classes)]]",
        'rows += [[str(irrep), *map(str, irrep.irrep)] for irrep in irreps]',
        'widths = [max(map(len, column)) for column in zip(*rows)]',
        'for symbol, *characters in rows:',
        '    cells = [x.rjust(w) for x, w in zip(characters, widths[1:])]',
        "    print(symbol.ljust(widths[0]), *cells, sep='  ')",
    ])


def groups():
    """The point groups of the menus, by family."""
    return json.dumps(GROUPS)


def character_table(name):
    """Classes, irreps and characters of a point group, and the irreps of x, y, z and the rotations."""
    try:
        pg = PointGroup(name.strip())
        linear = pg.order == float('inf')
        irreps = pg.irreps(4) if linear else list(pg.elements.values())
        return json.dumps({
            'name': str(pg),
            'linear': linear,
            'order': '∞' if linear else pg.order,
            'classes': [str(c) for c in pg.classes],
            'generators': [] if linear else [str(op) for op in pg.generators],
            'irreps': [dict(_irrep(irrep), dimension=irrep.dimension, characters=[_number(x) for x in irrep.irrep])
                       for irrep in irreps],
            'functions': _functions(pg),
            'snippet': _snippet(pg, linear),
        })
    except Exception as error:  # shown on the page
        return json.dumps({'error': '{}: {}'.format(type(error).__name__, error)})


def product_table(name):
    """The direct products of all pairs of irreps of a point group."""
    try:
        pg = PointGroup(name.strip())
        irreps = pg.irreps(3) if pg.order == float('inf') else list(pg.elements.values())
        if len(irreps) > MAX_PRODUCT_TABLE:
            return json.dumps({'error': '{} has {} irreps, the table is shown for up to {}'.format(
                pg, len(irreps), MAX_PRODUCT_TABLE)})
        return json.dumps({
            'irreps': [_irrep(irrep) for irrep in irreps],
            'products': [[[_irrep(x) for x in a * b] for b in irreps] for a in irreps],
        })
    except Exception as error:
        return json.dumps({'error': '{}: {}'.format(type(error).__name__, error)})


def lowering(group, subgroup):
    """The orientations of a subgroup in a point group and the correlation table of each."""
    try:
        group, subgroup = PointGroup(group.strip()), PointGroup(subgroup.strip())
        orientations = []
        for orientation in group.orientations(subgroup):
            table = group.correlation(subgroup, orientation)
            orientations.append({
                'z_to': list(orientation[0]), 'x_to': list(orientation[1]),
                'standard': subgroup.is_subgroup_of(group) and orientation == ((0, 0, 1), (1, 0, 0)),
                'rows': [dict(_irrep(irrep), lowered=[_irrep(x) for x in lowered]) for irrep, lowered in table.items()],
            })
        return json.dumps({'group': str(group), 'subgroup': str(subgroup), 'orientations': orientations})
    except Exception as error:
        return json.dumps({'error': '{}: {}'.format(type(error).__name__, error)})


class _Console(code.InteractiveConsole):
    """An interactive interpreter that collects what it prints."""

    def __init__(self):
        super().__init__({'__name__': '__console__', 'pymolsym': pymolsym})
        self.output = io.StringIO()
        exec('from pymolsym import *', self.locals)

    def write(self, data):
        self.output.write(data)

    def run(self, line):
        self.output = io.StringIO()
        with contextlib.redirect_stdout(self.output), contextlib.redirect_stderr(self.output):
            try:
                more = self.push(line)
            except SystemExit:
                more = False
                self.resetbuffer()
                print('The console cannot be left: reload the page to start again.')
        return more, self.output.getvalue()


_console = _Console()


def console_push(line):
    """
    Run one line in the console of the page. Returns whether the statement is incomplete and
    needs more lines, and the text that was printed.
    """
    more, output = _console.run(line)
    return json.dumps({'more': more, 'output': output})


def console_banner():
    return 'Python {} with pymolsym, in your browser.\n>>> from pymolsym import *'.format(sys.version.split()[0])
