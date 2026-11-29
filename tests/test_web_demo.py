"""
Tests for the Python side of the web demo (web/demo.py), which the page web/index.html runs
in the browser.
"""
import importlib.util
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

# the page is not part of the source distribution
pytestmark = pytest.mark.skipif(not (ROOT / 'web' / 'demo.py').exists(), reason='web/ is not present')


@pytest.fixture(scope='module')
def demo():
    spec = importlib.util.spec_from_file_location('pymolsym_demo', ROOT / 'web' / 'demo.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_page_loads_all_modules_of_the_package():
    page = (ROOT / 'web' / 'index.html').read_text(encoding='utf-8')
    sources = re.search(r'const SOURCES = \[(.*?)\];', page, re.S).group(1)
    assert sorted(re.findall(r'"([^"]+)"', sources)) == sorted(p.name for p in (ROOT / 'pymolsym').glob('*.py'))


def test_groups_of_the_menus_exist(demo):
    groups = json.loads(demo.groups())
    names = [name for _, family in groups for name in family]
    assert len(names) == len(set(names)) == 45
    for name in names:
        table = json.loads(demo.character_table(name))
        assert table['name'] == name and len(table['classes']) == len(table['irreps'][0]['characters'])


def test_character_table(demo):
    table = json.loads(demo.character_table(' D5h '))
    assert (table['name'], table['order'], table['linear']) == ('D5h', 20, False)
    assert table['classes'] == ['E', '2C5', '2C5²', '5C2′', '2S5', '2S5³', 'σh', '5σv']
    assert table['generators'] == ['C5(z)', 'C2(x)', 'σ(xy)']
    assert table['irreps'][2] == {'symbol': 'e1p', 'greek': None, 'dimension': 2,
                                  'characters': ['2', '0.618', '−1.618', '0', '0.618', '−1.618', '2', '0']}
    assert json.loads(demo.character_table('C3'))['irreps'][1]['characters'] == ['1', '−0.500+0.866i', '−0.500−0.866i']


@pytest.mark.parametrize('name, expected', [
    ('D6h', {'z': 'a2u', 'x, y': 'e1u', 'Rz': 'a2g', 'Rx, Ry': 'e1g'}),
    ('C2v', {'z': 'a1', 'x': 'b1', 'y': 'b2', 'Rz': 'a2', 'Rx': 'b2', 'Ry': 'b1'}),
    ('D2h', {'z': 'b1u', 'x': 'b3u', 'y': 'b2u', 'Rz': 'b1g', 'Rx': 'b3g', 'Ry': 'b2g'}),
    ('C3', {'z': 'a', 'x, y': 'ea eb', 'Rz': 'a', 'Rx, Ry': 'ea eb'}),
    ('Td', {'x, y, z': 't2', 'Rx, Ry, Rz': 't1'}),
    ('Ih', {'x, y, z': 't1u', 'Rx, Ry, Rz': 't1g'}),
    ('C∞v', {'z': 'a1', 'x, y': 'e1', 'Rz': 'a2', 'Rx, Ry': 'e1'}),
    ('D∞h', {'z': 'a1u', 'x, y': 'e1u', 'Rz': 'a2g', 'Rx, Ry': 'e1g'}),
])
def test_coordinates_and_rotations(demo, name, expected):
    functions = json.loads(demo.character_table(name))['functions']
    assert {f['label']: ' '.join(irrep['symbol'] for irrep in f['irreps']) for f in functions} == expected


@pytest.mark.parametrize('name, first, last', [
    ('C2v', '    E  C2  σv  σd', 'b2  1  -1  -1   1'),
    ('C3', '    E                      C3                     C3²',
     'eb  1  (-0.5-0.866025403784j)  (-0.5+0.866025403784j)'),
    ('D∞h', "     E     2C(φ)  ∞C2′   i      2S(φ)  ∞σv", "e4u  2  2cos(4φ)     0  -2  -2cos(4φ)    0"),
])
def test_snippet_prints_the_table(demo, name, first, last, capsys):
    snippet = json.loads(demo.character_table(name))['snippet']
    assert "PointGroup('{}')".format(name) in snippet
    exec(snippet, {})
    lines = capsys.readouterr().out.splitlines()
    assert (lines[0], lines[-1]) == (first, last)
    assert len({len(line) for line in lines}) == 1  # the columns are aligned


def test_linear_character_table(demo):
    table = json.loads(demo.character_table('D∞h'))
    assert (table['order'], table['linear'], table['generators']) == ('∞', True, [])
    assert table['irreps'][2] == {'symbol': 'e1g', 'greek': 'Πg', 'dimension': 2,
                                  'characters': ['2', '2cos(φ)', '0', '2', '−2cos(φ)', '0']}
    assert table['functions'][0] == {'label': 'z', 'irreps': [{'symbol': 'a1u', 'greek': 'Σu+'}]}


def test_product_table(demo):
    products = json.loads(demo.product_table('D3h'))
    symbols = [irrep['symbol'] for irrep in products['irreps']]
    assert symbols == ['a1p', 'a2p', 'ep', 'a1pp', 'a2pp', 'epp']
    assert [[x['symbol'] for x in cell] for cell in products['products'][2]] == [
        ['ep'], ['ep'], ['a1p', 'a2p', 'ep'], ['epp'], ['epp'], ['a1pp', 'a2pp', 'epp']]
    assert [x['greek'] for x in json.loads(demo.product_table('D∞h'))['products'][2][7]] == ['Σu+', 'Σu−', 'Δu']
    assert 'has 30 irreps' in json.loads(demo.product_table('D24h'))['error']


def test_lowering(demo):
    result = json.loads(demo.lowering('Oh', 'C2v'))
    assert (result['group'], result['subgroup'], len(result['orientations'])) == ('Oh', 'C2v', 4)
    assert [o['standard'] for o in result['orientations']] == [True, False, False, False]
    assert result['orientations'][2]['z_to'] == [1, 0, 1]
    row = result['orientations'][0]['rows'][2]
    assert row['symbol'] == 'eg' and [x['symbol'] for x in row['lowered']] == ['a1', 'a1']
    assert not json.loads(demo.lowering('Oh', 'D3d'))['orientations'][0]['standard']
    assert json.loads(demo.lowering('Td', 'D6h'))['orientations'] == []
    assert len(json.loads(demo.lowering('D∞h', 'C2v'))['orientations']) == 3


@pytest.mark.parametrize('call', [
    lambda demo: demo.character_table('xyz'), lambda demo: demo.product_table('D1'),
    lambda demo: demo.lowering('Oh', 'nope'),
])
def test_errors_are_reported_as_text(demo, call):
    assert re.match(r'(Value|Type)Error: ', json.loads(call(demo))['error'])


def test_console(demo):
    def push(line):
        result = json.loads(demo.console_push(line))
        return result['more'], result['output']
    assert push("d6h = PointGroup('D6h')") == (False, '')
    assert push('print(*(d6h.e1g ** 2))') == (False, 'a1g a2g e2g\n')
    assert push('d6h.e1g.dimension') == (False, '2\n')
    assert push('for c in d6h.classes[:2]:') == (True, '') and push('    print(c)') == (True, '')
    assert push('') == (False, 'E\n2C6\n')
    more, output = push('1/0')
    assert not more and output.startswith('Traceback') and output.endswith('ZeroDivisionError: division by zero\n')
    more, output = push('def f(:')
    assert not more and 'SyntaxError' in output
    assert push('import sys; sys.exit()') == (False, 'The console cannot be left: reload the page to start again.\n')
    assert push('pymolsym.__name__') == (False, "'pymolsym'\n")
    assert demo.console_banner().startswith('Python 3.')
