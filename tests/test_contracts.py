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
                      'Database_referred', 'identity', 'MS1_pseudo_Spectra', 'MS2_Spectra',
                      'khipugram'}
    assert E['khipugram']['isotopes'][0] == 'M0' and E['khipugram']['adducts'][0] == 'M+H+'
    assert E['khipugram']['charge'] == 1
    assert E['interim_id'] == khipu_list[0].id
    relations = {p['id']: p['ion_relation'] for p in E['MS1_pseudo_Spectra']}
    assert relations == {'F1': 'M0,M+H+', 'F2': '13C/12C,M+H+',
                         'F3': 'M0,Na/H', 'F4': '13C/12C,Na/H'}


def test_format_to_epds_annotates_input_peak_dicts():
    '''Input peak dicts are annotated in place (isotope, modification, ion_relation) and keep
    their full values; exported features are trimmed copies (khipu >= 3).'''
    peaks = toy_peaks()
    peaks[0]['representative_intensity'] = 1234567.89
    khipu_list, _ = _run(peaks)
    E = export_empCpd_khipu_list(khipu_list)[0]
    by_id = {p['id']: p for p in peaks}
    assert by_id['F4']['isotope'] == '13C/12C' and by_id['F4']['modification'] == 'Na/H'
    assert 'isotope' not in by_id['F9']
    assert by_id['F1']['representative_intensity'] == 1234567.89          # input unchanged
    for p in E['MS1_pseudo_Spectra']:
        assert p is not by_id[p['id']]
        assert {k: v for k, v in p.items() if k != 'representative_intensity'} == \
            {k: v for k, v in by_id[p['id']].items() if k != 'representative_intensity'}
        assert isinstance(p['representative_intensity'], int)
    assert E['MS1_pseudo_Spectra'][0]['representative_intensity'] == 1234568


def test_export_trims_mass_and_intensity():
    import json
    from khipu.model import trim_intensity, trim_mass
    khipu_list, _ = _run(toy_peaks())
    E = json.loads(json.dumps(export_empCpd_khipu_list(khipu_list)))[0]
    mass = E['neutral_formula_mass']
    assert mass == round(khipu_list[0].neutral_mass, 6)
    assert len(repr(mass).split('.')[1]) <= 6
    assert trim_mass(180.0633881042982) == 180.063388
    assert trim_intensity(1994749.333) == 1994749 and trim_intensity(2.5) == 2
    assert trim_intensity(float('nan')) != trim_intensity(float('nan'))   # NaN kept
    assert trim_intensity(None) is None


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


def test_extended_search_features_are_exported():
    '''khipu >= 3: features added by the extended search are in MS1_pseudo_Spectra, as copies
    with the annotation of each khipu (one feature can be in several khipus).'''
    from khipu.utils import build_centurion_tree
    shared = _peak('S1', 300.0, rtime=100.0)
    exported = []
    for fid, mz in [('A1', 300.0 - 18.0106 - 0.0001), ('B1', 300.0 - 18.0106 + 0.0001)]:
        p = _peak(fid, mz)
        KP = Khipu(None)
        KP.feature_dict, KP.nodes_to_use = {fid: p}, [fid]
        KP.feature_map = {fid: ('M0', 'M+H+')}
        KP.khipu_grid = pd.DataFrame({'M+H+': [fid]}, index=['M0'], dtype=str)
        KP.neutral_mass, KP.charge = mz - PROTON, 1
        KP.extended_search(build_centurion_tree([shared]), [(18.0106, 'H2O')])
        exported.append(KP.format_to_epds(id='kp_' + fid))
    for E, core in zip(exported, ['A1', 'B1']):
        assert [p['id'] for p in E['MS1_pseudo_Spectra']] == [core, 'S1']
        s1 = E['MS1_pseudo_Spectra'][1]
        assert (s1['isotope'], s1['modification'], s1['ion_relation']) == ('M0', 'M+H+,H2O', 'M0,M+H+,H2O')
        assert E['khipugram']['adducts'] == ['M+H+', 'M+H+,H2O']
    assert exported[0]['MS1_pseudo_Spectra'][1] is not exported[1]['MS1_pseudo_Spectra'][1]
    assert 'isotope' not in shared          # the input peak is not annotated in place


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


# ---- Khipu.clean(): one feature per m/z, smallest rtime variation -----------------

def _brute_force_selection(groups, rtimes):
    '''Reference: enumerate every graph (one feature per group), keep smallest rtime variance.'''
    import itertools
    from khipu.utils import _rtime_variance
    return list(min(((_rtime_variance([rtimes[n] for n in sel]), sel)
                     for sel in itertools.product(*groups)))[1])


def test_rtime_variation_selection_matches_enumeration():
    import random
    from khipu.utils import select_features_by_rtime_variation
    rng = random.Random(7)
    for trial in range(2000):
        groups, rtimes, k = [], {}, 0
        for _ in range(rng.randint(1, 6)):
            g = []
            for _ in range(rng.randint(1, 4)):
                fid = 'F%03d' % k
                k += 1
                # coarse values to create ties in rtime and in variance
                rtimes[fid] = rng.choice([rng.randint(95, 105), round(rng.uniform(90, 110), 2)])
                g.append(fid)
            rng.shuffle(g)
            groups.append(g)
        assert select_features_by_rtime_variation(groups, rtimes) == \
            _brute_force_selection(groups, rtimes), (groups, rtimes)


def test_rtime_variation_selection_simple():
    from khipu.utils import select_features_by_rtime_variation
    rt = {'a': 100.0, 'b1': 100.5, 'b2': 130.0, 'c1': 131.0, 'c2': 101.0}
    assert select_features_by_rtime_variation([['a'], ['b1', 'b2'], ['c1', 'c2']], rt) == \
        ['a', 'b1', 'c2']
    assert select_features_by_rtime_variation([['a'], ['b2']], rt) == ['a', 'b2']


def test_clean_keeps_coeluting_graph():
    '''One feature per m/z, chosen as the graph of smallest rtime variation.
    Median of all five rtimes is 102 s, so the old rule (closest to median, per m/z)
    picked F2b (|103-102| < |100.5-102|): graph F1, F2b, F3a has rtime variance 1.56.
    The new rule keeps F1, F2a, F3a (variance 0.72) and releases F2b, F3b.'''
    mh = GLUCOSE + PROTON
    peaks = [
        _peak('F1', mh, rtime=100.0),
        _peak('F2a', mh + C13, rtime=100.5, intensity=7e4),
        _peak('F2b', mh + C13, rtime=103.0, intensity=6e4),
        _peak('F3a', mh + NA_H, rtime=102.0, intensity=5e5),
        _peak('F3b', mh + NA_H, rtime=104.0, intensity=4e5),
    ]
    for p in peaks:
        p['parent_masstrack_id'] = str(round(p['mz'], 3))
    subnetworks, peak_dict, _ = peaks_to_networks(
        peaks, isotope_search_patterns, adduct_search_patterns, rt_tolerance=5)
    WV = Weavor(peak_dict, isotope_search_patterns, adduct_search_patterns, parent_masstrack=True)
    KP = Khipu(subnetworks[0])
    KP.build_khipu(WV)
    assert sorted(KP.nodes_to_use) == ['F1', 'F2a', 'F3a']
    assert sorted(KP.redundant_nodes) == ['F2b', 'F3b']


def _hand_built(rt, edges):
    '''Khipu input from a hand-built network. rt: {id: (mz, rtime)}; edges: (u, v, type, tag).'''
    import networkx as nx
    peak_dict = {}
    for fid, (mz, r) in rt.items():
        p = _peak(fid, mz, rtime=r)
        p['parent_masstrack_id'] = str(round(mz, 3))
        peak_dict[fid] = p
    G = nx.Graph()
    G.add_edges_from((u, v, {'type': t, 'tag': tag}) for u, v, t, tag in edges)
    WV = Weavor(peak_dict, isotope_search_patterns, adduct_search_patterns, parent_masstrack=True)
    return G, WV


def test_clean_keeps_largest_connected_piece():
    '''F2a and F2b share an m/z. The lowest-variance choice is F2a, which leaves F9
    (linked only to F2b) disconnected: F9 is released with F2b and they form a new khipu.'''
    from khipu.extended import graphs_to_khipu_list
    mh = GLUCOSE + PROTON
    rt = {'F1': (mh, 100.0), 'F3': (mh + NA_H, 100.0), 'F4': (mh + 41.026549, 100.0),
          'F2a': (mh + C13, 100.1), 'F2b': (mh + C13, 102.5), 'F9': (mh + C13 + NA_H, 103.8)}
    G, WV = _hand_built(rt, [
        ('F1', 'F2a', 'isotope', '13C/12C'), ('F1', 'F2b', 'isotope', '13C/12C'),
        ('F1', 'F3', 'modification', 'Na/H'), ('F1', 'F4', 'modification', 'ACN'),
        ('F2b', 'F9', 'modification', 'Na/H')])
    KP = Khipu(G)
    KP.build_khipu(WV)
    assert KP.valid
    assert KP.nodes_to_use == ['F1', 'F2a', 'F3', 'F4']
    assert sorted(KP.redundant_nodes) == ['F2b', 'F9']
    assert KP.median_rtime == 100.0

    khipus = graphs_to_khipu_list([G], WV, mz_tolerance_ppm=5)
    assert [sorted(k.nodes_to_use) for k in khipus] == [['F1', 'F2a', 'F3', 'F4'], ['F2b', 'F9']]


def test_clean_dismisses_single_feature_khipu():
    '''The lowest-variance choice (X1, Y1) has no edge between them: one feature would be
    left, so the khipu is dismissed; released features can still form a new khipu.'''
    from khipu.extended import graphs_to_khipu_list
    mh = GLUCOSE + PROTON
    rt = {'X1': (mh, 100.0), 'X2': (mh, 120.0), 'Y1': (mh + NA_H, 100.2), 'Y2': (mh + NA_H, 119.0)}
    G, WV = _hand_built(rt, [('X1', 'Y2', 'modification', 'Na/H'),
                             ('X2', 'Y1', 'modification', 'Na/H')])
    KP = Khipu(G)
    KP.build_khipu(WV)
    assert not KP.valid
    assert len(KP.nodes_to_use) == 1
    assert KP.pruned_network is not None and KP.pruned_network.number_of_edges() == 1

    khipus = graphs_to_khipu_list([G], WV, mz_tolerance_ppm=5)
    assert all(len(k.nodes_to_use) >= 2 for k in khipus)
    assert [sorted(k.nodes_to_use) for k in khipus] == [['X2', 'Y1']]


def test_graphs_to_khipu_list_follows_every_pruned_piece(monkeypatch):
    '''Released features from *every* piece of a split pruned_network are rebuilt
    (before v3 only the last piece was followed).'''
    import networkx as nx
    import khipu.extended as ext
    from khipu.utils import ordered_subgraph

    class FakeKhipu:
        '''Keeps the first edge of its network, releases all other nodes.'''
        def __init__(self, g):
            self.input_network, self.valid, self.id = g, True, ''
        def build_khipu(self, WV, ppm):
            u, v = next(iter(self.input_network.edges()))
            self.nodes_to_use = [u, v]
            self.neutral_mass = 100.0
            self.redundant_nodes = [n for n in self.input_network if n not in (u, v)]
            self.pruned_network = (ordered_subgraph(self.input_network, self.redundant_nodes)
                                   if self.redundant_nodes else None)
            if len(self.input_network) < 2:
                self.valid = False

    monkeypatch.setattr(ext, 'Khipu', FakeKhipu)
    # first khipu keeps (a, b); released: path c-d-e-f and pair g-h (two pieces).
    # piece c-d-e-f keeps (c, d) and releases e-f, which only the new loop follows.
    G = nx.Graph([('a', 'b'), ('b', 'c'), ('c', 'd'), ('d', 'e'), ('e', 'f'),
                  ('b', 'g'), ('g', 'h')])
    G.remove_edge('b', 'c'); G.remove_edge('b', 'g')
    G.add_edge('a', 'c'); G.add_edge('a', 'g')      # still one connected network
    G = ordered_subgraph(G, ['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'])
    khipus = ext.graphs_to_khipu_list([G], None, mz_tolerance_ppm=5)
    assert [sorted(k.nodes_to_use) for k in khipus] == [['a', 'b'], ['c', 'd'], ['g', 'h'], ['e', 'f']]
    assert [k.id for k in khipus] == ['kp1_100.0', 'kp2_100.0', 'kp3_100.0', 'kp4_100.0']
