'''
Utility functions and m/z patterns.
Adduct rules can be still better learned in the future.
'''
import json
import logging

import networkx as nx
import numpy as np
import pandas as pd
from mass2chem.formula import parse_chemformula_dict_comprehensive
from mass2chem.search import build_centurion_tree, find_all_matches_centurion_indexed_list

# Backward compatibility: khipu <= 2 exposed all ion patterns from this module,
# e.g. `from khipu.utils import adduct_search_patterns`. Keep re-exporting them.
from .ion_patterns import *  # noqa: F401,F403
from .ion_patterns import PROTON, adduct_search_patterns, adduct_search_patterns_neg

logger = logging.getLogger(__name__)


ADDUCT_TO_FORMULA_DELTAS = {}
for search_pattern in [*adduct_search_patterns, *adduct_search_patterns_neg]:
                       # , *extended_adducts]:
    _, formula_offset = search_pattern
    formula_offset = formula_offset.replace("ACN", "(C2H3N)")
    formula_offset = formula_offset.replace("Me", "(CH3)")
    if "/" in formula_offset:
        gain, loss = formula_offset.split("/")
    else:
        gain, loss = formula_offset, None
    if gain.startswith("-"):
        if loss is None:
            gain, loss = None, gain[1:]
    if gain:
        g_fdict = parse_chemformula_dict_comprehensive(gain)
    else:
        g_fdict = {}
    if loss:
        l_fdict = parse_chemformula_dict_comprehensive(loss)
    else:
        l_fdict = {}
    net_fdict = {}
    for key in dict.fromkeys([*g_fdict, *l_fdict]):     # ordered union of keys
        net_fdict[key] = g_fdict.get(key, 0) - l_fdict.get(key, 0)
    ADDUCT_TO_FORMULA_DELTAS[search_pattern[1]] = (g_fdict, l_fdict, net_fdict)
ADDUCT_TO_FORMULA_DELTAS["M+H+"] = ({"H": 1}, {}, {"H": 1})
ADDUCT_TO_FORMULA_DELTAS["M-H-"] = ({}, {"H": 1}, {"H": -1})


relabel_dict = {
    'M+H+,Na/H': 'M+Na+',
    'M+H+,HCl': 'M+HCl+H+',
    'M+H+,K/H': 'M+K+',
    'M+H+,ACN': 'M+ACN+H+',
    'M+H+,NH3': 'M+NH4+',
    'M+H+,M+H+,Na2/H2': 'M-H+Na+Na+',
}

def compute_multichaged_patterns(pattern=[(21.9820, 'Na/H'), (41.026549, 'ACN')], charge=2):
    '''
    Compute and return mass difference patterns for multiple charged ions.
    '''
    new = [list(x) for x in pattern]
    note = ''
    if charge > 1:
        note = f", {charge}x charged"
    for x in new:
        x[0] = x[0] / charge
        x[1] = x[1] + note
    return new

# correctly spelled alias; the original name is kept for compatibility
compute_multicharged_patterns = compute_multichaged_patterns

def make_expected_adduct_index(mode='pos', 
                               pattern=[(21.9820, 'Na/H'), (41.026549, 'ACN')],
                               charge=1,
                               ):
    '''Construct the adduct list for a core list of adduct m/z diff patterns. 
    Use neutral mass as 0 offset, so that later regression will compute neutral mass.
    Not modify adduct tag, so that the edges can be later mapped correctly.
    '''
    if mode == 'pos':
        # pos base ion as M+H+
        A0 = compute_multichaged_patterns([(PROTON, 'M+H+')], charge)
        return A0 + [(x[0] + PROTON, x[1]) for x in pattern] 
    else:
        # neg base ion as M-H[-]
        A0 = compute_multichaged_patterns([(-PROTON, 'M-H-')], charge)
        return A0 + [(x[0] - PROTON, x[1]) for x in pattern]

def khipu_list_to_ftable(khipu_list, field="MS1_pseudo_Spectra"):
    ftable = []
    for khipu in khipu_list:
        if field == "MS1_pseudo_Spectra":
            for peak in khipu["MS1_pseudo_Spectra"]:
                ftable.append(peak)
        if field == "isocor_results":
            for formula in khipu["isocor_results"]:
                for peak in khipu["isocor_results"][formula]:
                    new_peak = {
                        "formula_for_correction": formula,
                        "adduct_for_correction": peak['modification']
                    }
                    for k, v in peak.items():
                        new_peak[k] = v
                    ftable.append(new_peak)  
    return pd.DataFrame(ftable)               

def read_features_from_text(text_table, 
                        id_col=0, mz_col=1, rtime_col=2, 
                        intensity_cols=(3, 6), delimiter="\t", verbose=True):
    '''
    Read a text feature table into a list of features.
    
    Input
    -----
    text_table:
        Tab delimited feature table read as text. First line as header.
        Recommended col 0 for ID, col 1 for m/z, col 2 for rtime.
    id_col: 
        column for id. If feature ID is not given, row_number is used as ID.
    mz_col: 
        column for m/z.
    rtime_col: 
        column for retention time.
    intensity_cols: 
        range of columns for intensity values. E.g. (3,5) includes only col 3 and 4.
    delimiter:
        column delimiter, default tab.
    verbose:
        print the table header and number of features read.
    
    Return
    ------
    List of features: 
        [{'id': '', 'mz': 0, 'rtime': 0, 
        intensities: [], 'representative_intensity': 0, ...}, 
        ...], 
        where representative_intensity is mean value.
    '''
    # featureLines = open(feature_table).read().splitlines()
    featureLines = text_table.splitlines()
    header = featureLines[0].split(delimiter)
    num_features = len(featureLines)-1
    # sanity check
    if verbose:
        print("table header looks like: \n  ", header[:intensity_cols[1]])
        print("Read %d feature lines" %num_features)
    L = []
    for ii in range(1, num_features+1):
        if featureLines[ii].strip():
            a = featureLines[ii].split(delimiter)
            if isinstance(id_col, int):         # feature id specified
                iid = a[id_col]
            else:
                iid = 'row'+str(ii)
            xstart, xend = intensity_cols
            intensities = {x[0]:float(x[1]) for x in zip(header[xstart: xend], a[xstart: xend])}
            L.append({
                'id': iid, 'mz': float(a[mz_col]), 'rtime': float(a[rtime_col]),
                'intensities': intensities,
                'representative_intensity': np.mean([float(value) for value in intensities.values()])
            })
    return L

def make_peak_tag(peak):
    '''
    peak format: {'id': 'F1', 'mz': 60.0808, 'rtime': 117.7, ...,
    'intensities': [250346.0], 'representative_intensity': 250346.0}
    '''
    return str(round(peak['mz'], 4)) + '@' + str(round(peak['rtime'], 1))

def make_edge_tag(edge):
    '''
    Concatenate sorted str edges by underscore
    '''
    if edge[0] > edge[1]:
        return edge[1] + '_' + edge[0]
    else:
        return edge[0] + '_' + edge[1]

def make_peak_dict(peak_list):
    '''
    Same as search.build_peak_id_dict but uses either 'id' or 'id_number'.
    '''
    if 'id' in peak_list[0]:
        k = 'id'
    elif 'id_number' in peak_list[0]:
        k = 'id_number'
    else:
        raise KeyError("Peaks need 'id' or 'id_number' as key.")
        
    peak_dict = {}
    for p in peak_list:
        p['id'] = p[k]
        peak_dict[p[k]] = p
    return peak_dict

def ordered_subgraph(G, nodes, node_position=None):
    '''Return a new graph induced by `nodes`, with nodes and edges in the order of G.

    networkx `G.subgraph(nodes)` iterates a small node subset in Python set order,
    which depends on the string hash seed (PYTHONHASHSEED) and made khipu results
    vary between runs. This keeps the order of G, as networkx does for large subsets.

    Parameters
    ----------
    G : networkx graph.
    nodes : iterable of nodes in G.
    node_position : optional dict {node: index in G}, to avoid rescanning G
        when called repeatedly (e.g. for every connected component).
    '''
    keep = set(nodes)
    if node_position is None:
        ordered = [n for n in G if n in keep]
    else:
        ordered = sorted(keep, key=node_position.__getitem__)
    H = G.__class__()
    H.graph.update(G.graph)
    H.add_nodes_from((n, G.nodes[n]) for n in ordered)
    seen = set()
    for u in ordered:
        for v, d in G.adj[u].items():
            if v in keep and v not in seen:
                H.add_edge(u, v, **d)
        seen.add(u)
    return H

def connected_subgraphs(G):
    '''Connected components of G as separate graphs, in deterministic order.'''
    node_position = {n: i for i, n in enumerate(G)}
    return [ordered_subgraph(G, c, node_position) for c in nx.connected_components(G)]

def rt_matched_by_tolerance(P1, P2, rt_tolerance):
    return abs(P2['rtime']-P1['rtime']) < rt_tolerance

def rt_compared_by_values(P1, P2, rt_tolerance=None):
    return P2['rtime'] > P1['rtime']

def assign_masstrack_ids_in_khipu(feature_dict, mz_tolerance_ppm=5):
    '''Assign mass track ids if they are not included in peak dict.
    They should be if features were processed by asari.

    Parameters
    ----------
    feature_dict : 
        feature dictionary indexed by feature ids, based on input network to khipu, 
        thus very limited size.
    mz_tolerance_ppm : 
        ppm tolerance in examining m/z groups.

    Returns
    -------
    Updated feature_dict with 'parent_masstrack_id'.

    
    Note:
        Sort by m/z; separate by mz_tolerance_ppm.
        m/z has to be check by ppm because 1) minor variation may exist btw peaks; and 
        2) float numbers are bad for dictionary keys.
        This method can be occasionally problematic in data that were not processed well,
        by accidently merging m/z regions, therefore causing problems in downstream determination of ion relations.
        (Why mass track is good in asari.)
    '''
    features = sorted([(feature_dict[n]['mz'], n) for n in feature_dict])
    _N = len(features)
    current_mz = features[0][0]
    str_mz = str(current_mz)
    feature_dict[features[0][1]]['parent_masstrack_id'] = str_mz
    for x in features[1:]:
        if x[0]-current_mz > current_mz * mz_tolerance_ppm * 0.000001:
            current_mz = x[0]
            str_mz = str(current_mz)
        feature_dict[x[1]]['parent_masstrack_id'] = str_mz

    return feature_dict


def _abundance(peak):
    '''Intensity used for isotope ratio checks: 'height' (asari), else 'representative_intensity'
    (as set by read_features_from_text).'''
    if 'height' in peak:
        return peak['height']
    return peak['representative_intensity']

def _rtime_variance(values):
    '''Population variance, computed in a fixed order so equal inputs give identical floats.'''
    n = len(values)
    mean = sum(values) / n
    return sum((x - mean) ** 2 for x in values) / n

def select_features_by_rtime_variation(groups, rtimes):
    '''Choose one feature per group (e.g. per mass track) so that the selected features
    have the smallest variance in retention time.

    This gives the same result as enumerating every combination (one feature per group)
    and keeping the one of smallest rtime variance, without the exponential cost:
    for a reference time mu, the best pick in each group is the feature closest to mu,
    and that pick only changes where mu crosses a midpoint between two rtimes of the
    same group. The combination of minimal variance is therefore the closest-to-mu
    selection for some mu between consecutive midpoints, so checking one mu per
    interval is exact.

    Ties are broken deterministically: within a group, among features of equal rtime,
    the smallest ID; among selections of equal variance, the smallest tuple of IDs
    (in group order).

    Parameters
    ----------
    groups : list of lists of feature IDs; one feature is chosen from each list.
    rtimes : dict {feature ID: retention time}.

    Returns
    -------
    selected : list of chosen feature IDs, one per group, in group order.
    '''
    if all(len(g) == 1 for g in groups):
        return [g[0] for g in groups]

    # candidates per group by rtime, ID; drop later features of an identical rtime
    candidates = []
    for g in groups:
        seen, unique = set(), []
        for rt, n in sorted((rtimes[n], n) for n in g):
            if rt not in seen:
                seen.add(rt)
                unique.append((rt, n))
        candidates.append(unique)

    breakpoints = sorted({(a[0] + b[0]) / 2
                          for c in candidates for a, b in zip(c, c[1:])})
    if breakpoints:
        mus = ([breakpoints[0] - 1.0]
               + [(a + b) / 2 for a, b in zip(breakpoints, breakpoints[1:])]
               + [breakpoints[-1] + 1.0])
    else:
        mus = [0.0]

    best = None
    for mu in mus:
        selection = tuple(min(c, key=lambda x: (abs(x[0] - mu), x[1]))[1] for c in candidates)
        key = (_rtime_variance([rtimes[n] for n in selection]), selection)
        if best is None or key < best:
            best = key
    return list(best[1])

def get_isotopic_edge_pairs(list_peaks,
                    mztree, 
                    search_patterns = [(1.003355, '13C/12C', (0, 0.8))],
                    mz_tolerance_ppm=5, 
                    isotope_rt_tolerance=2, 
                    check_isotope_ratio = False,
                    ):
    '''
    To find all isotope pairs. 
    Similar to search.get_seed_empCpd_signatures, but return unidirectional pairs only.
    If input peaks have overlaps/duplicates, result will contain the redundant overlap peaks.

    Input
    =====
    list_peaks: 
        [{'parent_masstrace_id': 1670, 'mz': 133.09702315984987, 'rtime': 654, 'height': 14388.0, 'id': 555}, ...]
    mztree: 
        indexed list_peaks
    mz_tolerance_ppm: 
        ppm tolerance in examining m/z patterns.
    search_patterns: 
        a list in the format of [(mz difference, notion, (ratio low limit, ratio high limit)), ..]
        This can be obtained through search.isotopic_patterns. The ratios are optional, because 
        1) naturally occuring constrains are based on chemical formula;
        2) rules are different when isotope tracers are introduced to the experiments.
        But it's important to have a comprehensive list here for isotope tracing experiments.
    rt_tolerance: 
        tolerance threshold for deviation in retetion time, arbitrary unit depending on input data.
        Default intended as 2 seconds.

    Return
    ======
        list of lists of peak pairs that match search_patterns patterns, 
        e.g.[ (195, 206, '13C/12C'), ...]. 
    '''
    signatures = []
    for P1 in list_peaks:
        matched = [  ] 
        for _pair in search_patterns:
            (mass_difference, relation) = _pair[:2]
            tmp = find_all_matches_centurion_indexed_list(P1['mz'] + mass_difference, mztree, mz_tolerance_ppm)
            for P2 in tmp:
                if abs(P1['rtime']-P2['rtime']) <= isotope_rt_tolerance:
                    ratio_range = _pair[2] if len(_pair) > 2 else None
                    if check_isotope_ratio and ratio_range is not None:  # checking abundance ratio
                        (abundance_ratio_min, abundance_ratio_max) = ratio_range
                        h1, h2 = _abundance(P1), _abundance(P2)
                        if abundance_ratio_min*h1 < h2 < abundance_ratio_max*h1:
                            matched.append( (P1['id'], P2['id'], relation) )
                    else:
                        matched.append( (P1['id'], P2['id'], relation) )
        signatures += matched
    return signatures

def get_adduct_edge_pairs(list_peaks, 
                    mztree, 
                    search_patterns = [(1.0078, 'H'), (21.9820, 'Na/H'), (41.026549, 'ACN')],
                    mz_tolerance_ppm=5, rt_tolerance=2,
                    ):
    '''
    To find all pairs of adducts (fragments and neutral loss can be accommodated using negative mz difference). 

    Input
    =====
    list_peaks: 
        [{'parent_masstrace_id': 1670, 'mz': 133.09702315984987, 'rtime': 654, 'height': 14388.0, 'id': 555}, ...]
    mztree: 
        indexed list_peaks
    mz_tolerance_ppm: 
        ppm tolerance in examining m/z patterns.
    search_patterns: 
        a list in the format of [(mz difference, notion), ...] 
    rt_tolerance: 
        tolerance threshold for deviation in retetion time, arbitrary unit depending on input data.
        Default intended as 2 seconds.

    Return
    ======
        list of lists of peak pairs that match search_patterns patterns, e.g.
        [ (195, 206, 'H/Na'), ...]. 
    '''
    signatures = []
    for P1 in list_peaks:
        matched = [  ] 
        for _pair in search_patterns:
            (mass_difference, relation) = _pair[:2]
            tmp = find_all_matches_centurion_indexed_list(P1['mz'] + mass_difference, mztree, mz_tolerance_ppm)
            for P2 in tmp:
                if abs(P1['rtime']-P2['rtime']) <= rt_tolerance:
                    matched.append( (P1['id'], P2['id'], relation) )
        signatures += matched
    return signatures


def peaks_to_networks(peak_list, 
                    isotope_search_patterns = [ (1.003355, '13C/12C', (0, 0.8)),
                                        (2.00671, '13C/12C*2', (0, 0.8)),
                                        (3.010065, '13C/12C*3', (0, 0.8)),
                                        (4.01342, '13C/12C*4', (0, 0.8)),
                                        (5.016775, '13C/12C*5', (0, 0.8)),
                                        (6.02013, '13C/12C*6', (0, 0.8)),], 
                    adduct_search_patterns = [ (21.9820, 'Na/H'), 
                                        (41.026549, 'ACN')
                                        ],
                    mz_tolerance_ppm=5, 
                    rt_tolerance=2, 
                    check_isotope_ratio=False
                    ):
    '''Search peak_list for patterns of isotopes and adducts, form a network and get connected subnetworks.
    
    Parameters
    ----------
    list_peaks : 
        [{'mz': 133.09702315984987, 'rtime': 654, 'id': 555}, ...]

    isotope_search_patterns : 
        exact list used to retrieve the subnetworks. E.g. 
        [ (1.003355, '13C/12C', (0, 0.8)),
        (2.00671, '13C/12C*2', (0, 0.8)),
        (3.010065, '13C/12C*3', (0, 0.8)),
        (4.01342, '13C/12C*4', (0, 0.8)),
        (5.016775, '13C/12C*5', (0, 0.8)),
        (6.02013, '13C/12C*6', (0, 0.8)),]

    adduct_search_patterns : 
        exact list used to retrieve the subnetworks. 
        It's not recommended to have a long list here, as it's better to search additional 
        in-source modifications after empCpds are seeded. Example adduct_search_patterns list: 
        [ (1.0078, 'H'), 
        (21.9820, 'Na/H'), 
        (41.026549, 'Acetonitrile')]

    mz_tolerance_ppm : 
        ppm tolerance in examining m/z patterns.
    rt_tolerance: 
        tolerance threshold for deviation in retetion time, arbitrary unit depending on input data.
        Default intended as 2 seconds.

    Returns
    -------
    subnetwork : 
        undirected graph. Example edges:
        [('F1606', 'F20', {'type': 'modification', 'tag': 'H'}), 
        ('F3533', 'F20', {'type': 'modification', 'tag': 'Na/H'}), 
        ('F195', 'F20', {'type': 'modification', 'tag': 'Acetonitrile'}), 
        ('F20', 'F807', {'type': 'modification', 'tag': 'Acetonitrile'}), 
        ('F20', 'F53', {'type': 'isotope', 'tag': '13C/12C'}), 
        ('F874', 'F808', {'type': 'isotope', 'tag': '13C/12C'})]
    peak_dict : 
        JSON peaks indexed by ID
    edge_dict :     
        edge_tag is str sorted, but the dict values preserve the direction, which is missed in nx.subnetwork.

        
    Note:
        Features of low abundance may not have detectable isotopes, but can have multiple adducts.
        Do not include too many adducts in the intial search. 
        Do not include neutral loss and fragments in initial search.
        They are better done after a list of khipus are constructed. 
        In isotope labeling data, e.g. 13C, the labeled features can be more abundant than unlabeled.
    '''
    mztree = build_centurion_tree(peak_list)
    peak_dict = make_peak_dict(peak_list)
    iso_edges = get_isotopic_edge_pairs(peak_list, mztree, 
                                        search_patterns=isotope_search_patterns,
                                        mz_tolerance_ppm=mz_tolerance_ppm,
                                        isotope_rt_tolerance=rt_tolerance,
                                        check_isotope_ratio=check_isotope_ratio,
                                        )
    adduct_edges = get_adduct_edge_pairs(peak_list, mztree,
                                        search_patterns=adduct_search_patterns,
                                        mz_tolerance_ppm=mz_tolerance_ppm,
                                        rt_tolerance=rt_tolerance,
                                        )
    edge_dict = {}
    for e in iso_edges:
        edge_dict[make_edge_tag(e)] = {"source": e[0], "target": e[1], "type": "isotope", "tag": e[2]}
    for e in adduct_edges:
        edge_dict[make_edge_tag(e)] = {"source": e[0], "target": e[1], "type": "modification", "tag": e[2]}

    edges = []
    for e in iso_edges:
       edges.append( (e[0], e[1], {"type": "isotope", "tag": e[2]}) )
    for e in adduct_edges:
        edges.append( (e[0], e[1], {"type": "modification", "tag": e[2]}) )

    G = nx.Graph()
    G.add_edges_from( edges )
    subnetworks = connected_subgraphs(G)

    return subnetworks, peak_dict, edge_dict


def realign_isotopes(sorted_mz_peak_ids, isotope_search_patterns, mz_tolerance=0.01):
    '''To snap isotopic branch. Assume lowest m/z as M0, and re-align other features against M0.
        Because edges in input_network can be relationship between any pairs. 
        Re-alignment will get them consistent on grid.
        No redundant features are allowed here, whihc are handled in khipu.clean().

    Parameters
    ----------
    sorted_mz_peak_ids : 
        [(mz, peak_id), ...]; must be unique per m/z. khipu.khipu.clean() takes care of that.
    isotope_search_patterns : 
        [ (1.003355, '13C/12C', (0, 0.8)), (3.010065, '13C/12C*3', (0, 0.8)),..]

    Returns
    -------
    A dictionary of {'M0': F1, '13C/12C*2': F11, ...}
    '''
    M0 = sorted_mz_peak_ids[0]
    _d = {'M0': M0[1]}
    for p in sorted_mz_peak_ids[1:]:
        match = get_isotope_pattern_name(p[0] - M0[0], isotope_search_patterns, mz_tolerance)
        if match == 'Unknown':
            # _d["? " + p[1]] = p[1]
            logger.info("Unknown isotope match ~ " + str(p))
        else:
            _d[match] = p[1]

    return _d

def realign_isotopes_reverse(sorted_mz_peak_ids, isotope_search_patterns, mz_tolerance=0.01):
    '''To snap isotopic branch. Assume lowest m/z as M0, and re-align other features against M0.
        Because edges in g can be relationship between any pairs. 
        Re-alignment will get them consistent on grid.
        No redundant features are allowed here, whihc are handled in khipu.clean().

    Parameters
    ----------
    sorted_mz_peak_ids : 
        [(mz, peak_id), ...]; unique per m/z not required, different from realign_isotopes.
    isotope_search_patterns : 
        [ (1.003355, '13C/12C', (0, 0.8)), (3.010065, '13C/12C*3', (0, 0.8)),..]

    Returns
    -------
    A dictionary of {F0: 'M0', F1, '13C/12C*2', ...}
    '''
    M0 = sorted_mz_peak_ids[0]
    _d = {'M0': M0[1]}
    for p in sorted_mz_peak_ids[1:]:
        _d[p[1]] = get_isotope_pattern_name(p[0] - M0[0], isotope_search_patterns, mz_tolerance)
    return _d

def get_isotope_pattern_name(mz, isotope_search_patterns, mz_tolerance=0.01):
    '''Get the isotope with closest m/z match. 
    If error > mz_tolerance, return Unknown, 
    which can happen if the isotope_search_patterns does not cover all possible labled atoms.
    The mz_tolerance needs not to be too precise, as input value was from isotopic_edges.
    Used by realign_isotopes.
   
    Returns
    -------
    A name in isotope_search_patterns or 'Unknown'.
    '''
    L = sorted([(abs(mz-x[0]), x[1]) for x in isotope_search_patterns])
    if L[0][0] > mz_tolerance:
        logger.info("Warning no match in isotope_pattern: " + str(mz))
        return 'Unknown'
    else:
        return L[0][1]


def add_data_to_tag(trees, len_limit=20):
    '''
    Append relation note in data to tree.tag, for more informtive showing
    '''
    for tree in trees:
        for node in tree.nodes:
            N = tree.get_node(node)
            N.tag += ' ' + str(N.data)[:len_limit]

    return trees

def export_json_trees(trees, outfile="export_annoTree.tsv"):
    L = [tree.to_json() for tree in trees]
    with open(outfile, 'w', encoding='utf-8') as f:
        json.dump(L, f, ensure_ascii=False, indent=2)

def export_tsv_trees(trees, outfile="export_annoTree.tsv"):
    s = 'Feature_ID\tFeature_tag\troot\troot_tag\trelation\n'
    for tree in trees:
        for node in tree.nodes:
            ND, ROOT = tree.get_node(node), tree.get_node(tree.root)
            s += '\t'.join([ND.identifier, ND.tag, ROOT.identifier, ROOT.tag, ND.data or '']) + '\n'
    with open(outfile, 'w') as O:
        O.write(s)

def is_datatag_in_tree(tree, datatag="13C/12C*6"):
    _in_ = False
    for node in tree.nodes:
        if datatag in tree.get_node(node).tag or datatag in tree.get_node(node).data:
            _in_ = True
            
    return _in_

def find_trees_by_datatag(trees, datatag="13C/12C*6"):
    found = []
    for tree in trees:
        if is_datatag_in_tree(tree, datatag):
            found.append(tree)
            
    return found

def find_trees_by_datatag_list(trees, datatag_list=["13C/12C", 
                                "13C/12C*2", "13C/12C*3", "13C/12C*4", "13C/12C*5", "13C/12C*6",]):
    '''
    Return a list of [tree roots] corresponding to the datatag_list.
    Note 13C/12C is not limited to *1 but all inclusive.
    '''
    return [find_trees_by_datatag(trees, datatag) for datatag in datatag_list]

def __join_pos_anno(a):
    if '/H' in a:
        return 'M+H+' + a.replace('/H', '')
    else:
        return 'M+H+' + a

def __get_mz_neg(x):
    if x[1][-1] == '-':     # charged
        return x[0]
    else:
        return x[0]-PROTON

def __mass_pair_mapping(list1, list2):
    '''Placeholder. Find best matched value_index in list2 for each value in list1.
    
    Parameters
    ----------
    list1, list2 :  
        each a list of m/z values
    
    Returns
    -------
    list1_matched : 
        list of index position of best match in list2 for each value in list1
    
    Note:
        ref: asari.mass_functions.complete_mass_paired_mapping
        Given the small size of matrices in khipu, np.argmin() is a better solution.
    '''
    pass
