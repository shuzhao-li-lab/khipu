'''
Small, hand-built examples pinning behaviors that downstream code relies on.
'''
import pandas as pd
import pytest

import khipu
from khipu.extended import peaklist_to_khipu_list, export_empCpd_khipu_list
from khipu.model import Weavor, Khipu
from khipu.utils import (PROTON, adduct_search_patterns, adduct_search_patterns_neg,
                         compute_multichaged_patterns, extended_adducts,
                         get_isotope_pattern_name, isotope_search_patterns,
                         isotope_search_patterns_pos, make_edge_tag,
                         make_expected_adduct_index, make_peak_dict, peaks_to_networks,
                         realign_isotopes)

GLUCOSE = 180.06339         # neutral monoisotopic mass
C13 = 1.003355
NA_H = 21.9820


def _peak(fid, mz, rtime=100.0, intensity=1e6):
    return {'id': fid, 'mz': mz, 'rtime': rtime,
            'intensities': {'s1': intensity}, 'representative_intensity': intensity}


def toy_peaks():
    '''Glucose-like compound, pos mode: M+H, its 13C, M+Na, its 13C; plus an unrelated peak.'''
    mh = GLUCOSE + PROTON
    return [
        _peak('F1', mh),
        _peak('F2', mh + C13, intensity=7e4),
        _peak('F3', mh + NA_H, intensity=5e5),
        _peak('F4', mh + NA_H + C13, intensity=3e4),
        _peak('F9', 523.2001, rtime=300.0),
    ]


def _run(peaks, **kw):
    params = dict(isotope_search_patterns=isotope_search_patterns,
                  adduct_search_patterns=adduct_search_patterns,
                  extended_adducts=extended_adducts, mz_tolerance_ppm=5,
                  rt_tolerance=2, mode='pos', charges=[1, 2, 3])
    params.update(kw)
    return peaklist_to_khipu_list(peaks, **params)


def test_package_exposes_submodules():
    # `import khipu` loads these eagerly today; lazy loading must keep attribute access working
    assert khipu.analysis.detect_labelling
    assert khipu.extended.peaklist_to_khipu_list


def test_toy_khipu_grid_and_neutral_mass():
    khipu_list, assigned = _run(toy_peaks())
    assert len(khipu_list) == 1
    KP = khipu_list[0]
    assert KP.neutral_mass == pytest.approx(GLUCOSE, abs=1e-3)
    assert KP.id == 'kp1_' + str(round(KP.neutral_mass, 4))
    assert KP.feature_map == {
        'F1': ('M0', 'M+H+'),
        'F2': ('13C/12C', 'M+H+'),
        'F3': ('M0', 'Na/H'),
        'F4': ('13C/12C', 'Na/H'),
    }
    assert set(assigned) == {'F1', 'F2', 'F3', 'F4'}
    assert KP.khipu_grid.loc['13C/12C', 'Na/H'] == 'F4'


def test_empcpd_format():
    khipu_list, _ = _run(toy_peaks())
    [E] = export_empCpd_khipu_list(khipu_list)
    assert set(E) == {'interim_id', 'neutral_formula_mass', 'neutral_formula',
                      'Database_referred', 'identity', 'MS1_pseudo_Spectra', 'MS2_Spectra'}
    assert E['interim_id'] == khipu_list[0].id
    relations = {p['id']: p['ion_relation'] for p in E['MS1_pseudo_Spectra']}
    assert relations == {'F1': 'M0,M+H+', 'F2': '13C/12C,M+H+',
                         'F3': 'M0,Na/H', 'F4': '13C/12C,Na/H'}


def test_format_to_epds_annotates_input_peak_dicts():
    '''Current behavior: exported features are the caller's own peak dicts, annotated in place.'''
    peaks = toy_peaks()
    khipu_list, _ = _run(peaks)
    E = export_empCpd_khipu_list(khipu_list)[0]
    by_id = {p['id']: p for p in peaks}
    for p in E['MS1_pseudo_Spectra']:
        assert p is by_id[p['id']]
    assert by_id['F4']['isotope'] == '13C/12C' and by_id['F4']['modification'] == 'Na/H'
    assert 'isotope' not in by_id['F9']


def test_extended_search_allows_shared_peaks():
    '''By design, one unassigned peak can be added to several khipus in extended search.'''
    from khipu.utils import build_centurion_tree
    shared = _peak('S1', 300.0, rtime=100.0)
    # two "khipus" whose features both sit an extended-adduct distance (H2O) from S1
    pa, pb = _peak('A1', 300.0 - 18.0106 - 0.0001), _peak('B1', 300.0 - 18.0106 + 0.0001)
    mztree = build_centurion_tree([shared])
    added = []
    for p in (pa, pb):
        KP = Khipu(None)
        KP.feature_dict = {p['id']: p}
        KP.feature_map = {p['id']: ('M0', 'M+H+')}
        KP.khipu_grid = pd.DataFrame({'M+H+': [p['id']]}, index=['M0'], dtype=str)
        added.append(KP.extended_search(mztree, [(18.0106, 'H2O')]))
    assert added == [['S1'], ['S1']]


@pytest.mark.parametrize('ratio,check,grouped', [
    (0.1, True, True),      # within (0, 0.5) for 13C/12C
    (2.0, True, False),     # out of range, rejected
    (2.0, False, True),     # not checked
])
def test_isotope_ratio_check_asari_style(ratio, check, grouped):
    '''Mirrors asari/test/test_check_isotope_ratio.py: features carry height and parent_masstrack_id.'''
    feats = [
        {'id': 'F1', 'mz': 181.0707, 'rtime': 100.0, 'parent_masstrack_id': 1,
         'height': 1e6, 'representative_intensity': 1e6},
        {'id': 'F2', 'mz': 182.0741, 'rtime': 100.0, 'parent_masstrack_id': 2,
         'height': 1e6 * ratio, 'representative_intensity': 1e6 * ratio},
    ]
    khipus, _ = _run(feats, isotope_search_patterns=isotope_search_patterns_pos,
                     check_isotope_ratio=check, charges=[1], has_parent_masstrack=True)
    assert any({'F1', 'F2'} <= set(k.nodes_to_use) for k in khipus) is grouped


def test_peaks_to_networks_edges():
    subnetworks, peak_dict, edge_dict = peaks_to_networks(
        toy_peaks(), isotope_search_patterns, adduct_search_patterns)
    assert len(subnetworks) == 1
    assert set(peak_dict) == {'F1', 'F2', 'F3', 'F4', 'F9'}
    assert edge_dict['F1_F2'] == {'source': 'F1', 'target': 'F2',
                                  'type': 'isotope', 'tag': '13C/12C'}
    assert edge_dict['F1_F3']['type'] == 'modification'
    assert edge_dict['F1_F3']['tag'] == 'Na/H'


def test_ordered_subgraph_keeps_parent_order():
    import networkx as nx
    from khipu.utils import connected_subgraphs, ordered_subgraph
    G = nx.Graph()
    G.add_edges_from([('F%d' % i, 'F%d' % (i + 1), {'tag': i}) for i in range(30)])
    G.add_edge('X2', 'X1', tag='x')
    H = ordered_subgraph(G, {'F9', 'F3', 'F4', 'F5'})
    assert list(H.nodes()) == ['F3', 'F4', 'F5', 'F9']
    assert list(H.edges(data=True)) == [('F3', 'F4', {'tag': 3}), ('F4', 'F5', {'tag': 4})]
    assert [list(g.nodes()) for g in connected_subgraphs(G)][1] == ['X2', 'X1']


def test_nodes_to_use_is_ordered_list():
    khipu_list, _ = _run(toy_peaks())
    assert khipu_list[0].nodes_to_use == ['F1', 'F2', 'F3', 'F4']


def test_make_peak_dict_accepts_id_number():
    d = make_peak_dict([{'id_number': 'X1', 'mz': 1.0}])
    assert d['X1']['id'] == 'X1'
    with pytest.raises(KeyError):
        make_peak_dict([{'mz': 1.0}])


def test_small_utils():
    assert make_edge_tag(('F2', 'F1')) == make_edge_tag(('F1', 'F2')) == 'F1_F2'
    assert compute_multichaged_patterns([(2.0, 'X')], 2) == [[1.0, 'X, 2x charged']]
    assert compute_multichaged_patterns([(2.0, 'X')], 1) == [[2.0, 'X']]
    pos = make_expected_adduct_index('pos', [(NA_H, 'Na/H')])
    assert pos[0] == [PROTON, 'M+H+'] and pos[1] == (NA_H + PROTON, 'Na/H')
    neg = make_expected_adduct_index('neg', [(NA_H, 'Na/H')])
    assert neg[0] == [-PROTON, 'M-H-']
    assert get_isotope_pattern_name(2.0068, isotope_search_patterns) == '13C/12C*2'
    assert get_isotope_pattern_name(0.5, isotope_search_patterns) == 'Unknown'
    assert realign_isotopes([(100.0, 'a'), (101.003355, 'b'), (103.01, 'c')],
                            isotope_search_patterns) == {'M0': 'a', '13C/12C': 'b',
                                                         '13C/12C*3': 'c'}


def test_weavor_grid_neg_mode():
    WV = Weavor({}, isotope_search_patterns, adduct_search_patterns_neg, mode='neg')
    assert WV.mzgrid.index[0] == 'M0'
    assert WV.adduct_index[0] == 'M-H-'
    assert WV.mzgrid.loc['M0', 'M-H-'] == pytest.approx(-PROTON)
    assert WV._size == len(WV.isotope_index) * len(WV.adduct_index)
