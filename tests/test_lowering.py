"""
Tests for the lowering of symmetry: restriction of irreps to subgroups, correlation tables,
orientations, and products of irreps of a group and a subgroup.
"""
import pytest

from molsym import PointGroup

PHI = (1 + 5 ** 0.5) / 2

# (group, subgroup, orientation of the subgroup in the group or None for the standard one)
PAIRS = [
    ('D6h', 'D3h', None), ('D6h', 'D2h', None), ('D6h', 'C2v', None), ('D6h', 'D3d', None),
    ('D6h', 'C6v', None), ('D6h', 'C2h', None), ('D6h', 'C2v', ((0, 0, 1), (0, 1, 0))),
    ('D6h', 'D3h', ((0, 0, 1), (0, 1, 0))),
    ('Oh', 'D4h', None), ('Oh', 'Td', None), ('Oh', 'D2d', None), ('Oh', 'O', None), ('Oh', 'Th', None),
    ('Oh', 'D3d', ((1, 1, 1), (1, -1, 0))), ('Oh', 'C3v', ((1, 1, 1), (1, 1, -2))),
    ('Td', 'C3v', ((1, 1, 1), (1, 1, -2))), ('Td', 'C2v', ((0, 0, 1), (1, 1, 0))), ('Td', 'D2d', None),
    ('Ih', 'Th', None), ('Ih', 'D5d', ((0, 1, PHI), (1, 0, 0))), ('I', 'T', None),
    ('C6h', 'C3', None), ('C6h', 'S6', None), ('D4h', 'C4h', None), ('D2d', 'S4', None),
    ('D3h', 'C3h', None), ('D2h', 'C2v', None), ('C2v', 'Cs', ((0, 1, 0), (1, 0, 0))), ('D3', 'C1', None),
]


def ident(pair):
    return '{} > {}{}'.format(pair[0], pair[1], '' if pair[2] is None else ' {}'.format(pair[2]))


def functions(group):
    """Characters of x, y, z; of the rotations; and of the d orbitals."""
    representatives = [c.representative for c in group.classes]
    return {
        'xyz': [r.trace for r in representatives],
        'rotations': [r.determinant * r.trace for r in representatives],
        'd': [(r.trace ** 2 + (r ** 2).trace) / 2 - 1 for r in representatives],
    }


@pytest.mark.parametrize('pair', PAIRS, ids=ident)
def test_is_subgroup(pair):
    group, subgroup, orientation = PointGroup(pair[0]), PointGroup(pair[1]), pair[2]
    assert subgroup.is_subgroup_of(group, orientation)


@pytest.mark.parametrize('pair', PAIRS, ids=ident)
def test_lowering_preserves_dimension(pair):
    group, subgroup, orientation = PointGroup(pair[0]), PointGroup(pair[1]), pair[2]
    correlation = group.correlation(subgroup, orientation)
    assert list(correlation) == list(group.elements.values())
    for irrep, lowered in correlation.items():
        assert sum(x.dimension for x in lowered) == irrep.dimension
        assert all(x.pg == subgroup for x in lowered)
        assert lowered == sorted(lowered)
    assert correlation[group.ts] == [subgroup.ts]


@pytest.mark.parametrize('pair', PAIRS, ids=ident)
def test_lowering_of_physical_basis_functions(pair):
    """Lowering the irreps of x, y, z, rotations and d orbitals gives their irreps in the subgroup."""
    group, subgroup, orientation = PointGroup(pair[0]), PointGroup(pair[1]), pair[2]
    in_group, in_subgroup = functions(group), functions(subgroup)
    for name, characters in in_group.items():
        lowered = sorted(x for irrep in group.reduce(characters) for x in irrep.lower(subgroup, orientation))
        assert lowered == subgroup.reduce(in_subgroup[name]), name


def test_orientation_decides_between_sigma_v_and_sigma_d():
    d6h, c2v = PointGroup('D6h'), PointGroup('C2v')
    sigma_v = d6h.correlation(c2v)
    sigma_d = d6h.correlation(c2v, orientation=((0, 0, 1), (0, 1, 0)))
    assert [str(x) for x in sigma_v[d6h.b1u]] == ['b1'] and [str(x) for x in sigma_d[d6h.b1u]] == ['b2']
    assert [str(x) for x in sigma_v[d6h.b2u]] == ['b2'] and [str(x) for x in sigma_d[d6h.b2u]] == ['b1']
    assert sigma_v[d6h.e1u] == sigma_d[d6h.e1u] == [c2v.b1, c2v.b2]


def test_known_correlations():
    oh = PointGroup('Oh')
    assert [str(x) for x in oh.t1u.lower(PointGroup('D4h'))] == ['a2u', 'eu']
    assert [str(x) for x in oh.eg.lower(PointGroup('D4h'))] == ['a1g', 'b1g']
    assert [str(x) for x in oh.t1u.lower(PointGroup('Td'))] == ['t2']
    assert [str(x) for x in oh.t2g.lower(PointGroup('D3d'), ((1, 1, 1), (1, -1, 0)))] == ['a1g', 'eg']
    ih = PointGroup('Ih')
    assert [str(x) for x in ih.hg.lower(PointGroup('Th'))] == ['ega', 'egb', 'tg']
    assert [str(x) for x in ih.hg.lower(PointGroup('D5d'), ((0, 1, PHI), (1, 0, 0)))] == ['a1g', 'e1g', 'e2g']
    c6h = PointGroup('C6h')
    assert [str(x) for x in c6h.e1ga.lower(PointGroup('C3'))] == ['ea']  # C3 = C6²: exp(2πi/6)² = exp(2πi/3)
    assert [str(x) for x in c6h.bu.lower(PointGroup('C3'))] == ['a']


@pytest.mark.parametrize('pair', [pair for pair in PAIRS if pair[2] is None], ids=ident)
def test_standard_orientation_given_explicitly(pair):
    group, subgroup = PointGroup(pair[0]), PointGroup(pair[1])
    assert group.correlation(subgroup, ((0, 0, 1), (1, 0, 0))) == group.correlation(subgroup)


def test_lowering_to_the_same_group():
    d3 = PointGroup('D3')
    assert d3.e.lower(d3) == [d3.e]
    assert d3.correlation(PointGroup('D3')) == {x: [x] for x in d3.elements.values()}


def test_orientation_can_be_any_pair_of_perpendicular_vectors():
    oh, d3d = PointGroup('Oh'), PointGroup('D3d')
    assert oh.t2g.lower(d3d, ((2, 2, 2), (3, -3, 0))) == oh.t2g.lower(d3d, ((1, 1, 1), (1, -1, 0)))
    assert oh.t2g.lower(d3d, [[1, 1, 1], (-1, 1, 0)]) == [d3d.a1g, d3d.eg]


# --- errors -------------------------------------------------------------------------

def test_lowering_to_a_group_that_is_no_subgroup_raises():
    with pytest.raises(ValueError, match='D3d is not a subgroup of Oh$'):
        PointGroup('Oh').a1g.lower(PointGroup('D3d'))
    with pytest.raises(ValueError, match=r'C3v is not a subgroup of D6h in orientation \(\(1, 0, 0\), \(0, 1, 0\)\)'):
        PointGroup('D6h').a1g.lower(PointGroup('C3v'), ((1, 0, 0), (0, 1, 0)))
    with pytest.raises(ValueError, match='not a subgroup'):
        PointGroup('C2v').correlation(PointGroup('D2h'))
    assert not PointGroup('D3d').is_subgroup_of(PointGroup('Oh'))
    assert not PointGroup('C4v').is_subgroup_of(PointGroup('D6h'))
    assert PointGroup('C3v').is_subgroup_of(PointGroup('D6h'))


@pytest.mark.parametrize('orientation, message', [
    (((0, 0, 1), (1, 0, 1)), 'perpendicular'), (((0, 0, 1), (1, 0, 1e-6)), 'perpendicular'), (((0, 0, 1),), 'two 3-vectors'),
    (((0, 0, 1), (1, 0)), 'two 3-vectors'), (((0, 0, 1, 0), (1, 0, 0)), 'two 3-vectors'),
])
def test_invalid_orientation_raises(orientation, message):
    with pytest.raises(ValueError, match=message):
        PointGroup('D6h').a1g.lower(PointGroup('C2v'), orientation)


def test_lowering_needs_a_point_group():
    with pytest.raises(TypeError, match='expected PointGroup, got str'):
        PointGroup('D6h').a1g.lower('C2v')
    with pytest.raises(TypeError, match='expected PointGroup, got str'):
        PointGroup('C2v').is_subgroup_of('D6h')


# --- products and sums of irreps of different groups --------------------------------

def test_products_lower_to_the_subgroup():
    d6h, c2v = PointGroup('D6h'), PointGroup('C2v')
    assert d6h.a2u * c2v.b1 is c2v.b1  # z times x
    assert c2v.b2 * d6h.b1u is c2v.a2
    assert d6h.e1u * c2v.a2 == [c2v.b1, c2v.b2]
    assert d6h.e1u * d6h.e1u * c2v.a1 == [c2v.a1, c2v.a1, c2v.a2, c2v.a2]


def test_sums_lower_to_the_subgroup():
    d6h, c2v = PointGroup('D6h'), PointGroup('C2v')
    assert d6h.e1u + c2v.a1 == [c2v.a1, c2v.b1, c2v.b2]
    assert c2v.a1 + [d6h.a2u, c2v.a2] == [c2v.a1, c2v.a1, c2v.a2]


def test_lists_of_several_groups_lower_to_the_smallest():
    d6h, d2h, c2v = PointGroup('D6h'), PointGroup('D2h'), PointGroup('C2v')
    assert d6h.a1g * [d2h.b1u, c2v.a2] == [c2v.a1, c2v.a2]
    assert [d6h.e1u, d2h.b3u] + c2v.a1 == [c2v.a1, c2v.b1, c2v.b1, c2v.b2]


def test_products_with_empty_lists():
    d3 = PointGroup('D3')
    assert d3.e * [] == [] and [] * d3.e == []
