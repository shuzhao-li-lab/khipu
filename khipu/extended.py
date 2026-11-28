'''
Wrapper functions for khipu workflows (feature list -> khipus -> empCpds),
and diagnostic extensions to the Khipu class.
'''
import json
import logging
from collections import deque

import networkx as nx
import numpy as np
import pandas as pd
import treelib

# Backward compatibility: khipu <= 2 exposed everything in khipu.model (and thus
# khipu.utils and khipu.ion_patterns) from this module, and notebooks rely on
# `from khipu.extended import *`. Keep re-exporting.
from .model import *  # noqa: F401,F403
from .ion_patterns import (PROTON, adduct_search_patterns, extended_adducts,
                           isotope_search_patterns)
from . import ion_patterns
from .model import Khipu, Weavor
from .parameters import KhipuParameters, RATIO_TRACING_NOTE, WORKFLOWS, normalize_workflow
from .utils import (build_centurion_tree, compute_multichaged_patterns, connected_subgraphs,
                    make_peak_dict, make_peak_tag, peaks_to_networks, read_features_from_text)

logger = logging.getLogger(__name__)

class khipu_diagnosis(Khipu):
    '''Added diagnostic and exploratory functions to khipu class.
    They should be run after khipu.build_khipu().
    '''
    def show_trimming(self):
        '''Show what nodes are removed from input_network. After running self.build_khipu.
        '''
        print("nodes_to_use: ", self.nodes_to_use)
        print("redundant_nodes: ", self.redundant_nodes)

    def build_diagnostic_tree(self, input_network, depth_limit = 10):
        '''Build diagnostic tree using input nodes.
        
        Updates
        -------
        self.diagnostic_tree as an instance of treelib.Tree.

        Examples 
        --------
        (tree here is diagnostic_tree)

        >>> KP = model.khipu()
        >>> KP.build_tree(big[0], peak_dict, edge_dict)
        >>> 
        >>> KP.tree.show()
        116.0707@138.3
        └── 117.0741@138.5
            ├── 120.084@136.8
            └── 121.0874@136.8

        >>> KP = model.khipu()
        >>> 
        >>> KP.build_tree(big[10], peak_dict, edge_dict)
        []
        >>> 
        >>> KP.tree.show()
        85.0744@110.6
        └── 126.1009@110.6
            └── 127.1043@110.6
                ├── 121.0842@109.9
                ├── 121.0842@110.6
                ├── 122.0876@109.7
                │   ├── 120.0808@109.9
                │   └── 120.0808@110.6
                ├── 122.0876@110.4
                ├── 124.0943@110.8
                └── 125.0976@110.6

        Note:
            A minimum_spanning_tree will have all necessary patterns to cover full khipu, but not unique pattern.
        '''
        T = nx.minimum_spanning_tree(input_network)
        peak_dict = self.feature_dict
        tree = treelib.Tree()
        root_node = self.root
        tree.create_node(make_peak_tag(peak_dict[root_node]), root_node, data=peak_dict[root_node])

        for node in T[root_node]:
            tree.create_node(make_peak_tag(peak_dict[node]), node, parent=root_node, data=peak_dict[node])

        remaining = [E for E in T.edges() if root_node not in E]
        while remaining and depth_limit > 0:
            tmp = []
            for edge in remaining:
                if edge[0] in tree:
                    node = edge[1]
                    tree.create_node(make_peak_tag(peak_dict[node]), node, parent=edge[0], data=peak_dict[node])
                elif edge[1] in tree:
                    node = edge[0]
                    tree.create_node(make_peak_tag(peak_dict[node]), node, parent=edge[1], data=peak_dict[node])
                else:
                    tmp.append(edge)

            remaining = tmp
            depth_limit -= 1

        if remaining:
            print(remaining)

        return tree

    def build_diagnostic_tree_full(self):
        self.diagnostic_tree = self.build_diagnostic_tree(self.input_network)
        print("Diagnostic tree with all input nodes: ")
        self.diagnostic_tree.show()

    def build_diagnostic_tree_clean(self):
        self.clean_tree = self.build_diagnostic_tree(self.clean_network)
        print("Minimal khipu tree: ")
        self.clean_tree.show()

    def build_khipu_tree(self):
        peak_dict = self.feature_dict
        tree = treelib.Tree()
        root_node = str(round(self.neutral_mass, 4))
        tree.create_node(str(root_node), root_node)
        # tree depth = 2, defined by khipu
        for n in self.khipu_grid.columns:
            pdata = peak_dict.get(n, {})
            plabel = n
            if pdata:
                plabel = make_peak_tag(pdata)
            tree.create_node(plabel, n, parent=root_node, data=pdata)
            for m in self.khipu_grid.index:
                b = self.khipu_grid.loc[m, n]
                if b:
                    tree.create_node(make_peak_tag(peak_dict[b]), b, parent=n, data=peak_dict[b])

        self.khipu_tree = tree
        print("Aligned khipu tree: ")
        self.khipu_tree.show()

    def snap_features_to_grid_by_best_mz(self, expected_grid_mz_values):
        '''Alternative method to create khipu_grid, by best matching each feature to the expected_grid_mz_values.
        This has major problems when there's confusion btw close values, 
        as expected_grid_mz_values can also be shifted by measurement error in root m/z.
        '''
        expected = np.array(expected_grid_mz_values).T
        khipu_grid = pd.DataFrame( np.empty(expected.shape, dtype=str),
                            index=self.isotope_index,
                            columns=self.adduct_index,
                            dtype=str)
        for x in self.sorted_mz_peak_ids:
            ii = np.argmin(abs(expected - x[0]))
            khipu_grid.iloc[np.unravel_index(ii, expected.shape)] = x[1]
        return khipu_grid


# -----------------------------------------------------------------------------

def local_read_file(infile, start_col=3, end_col=6, verbose=True):
    '''The input feature table must be a tab delimited file, with the first four columns as:
    ID, m/z, retention_time, intensity.
    Example data at '../testdata/full_Feature_table.tsv'.
    Returns peaklist
    '''
    if verbose:
        print("Working on file ", infile)
    with open(infile) as f:
        peaklist = read_features_from_text(f.read(),
                    id_col=0, mz_col=1, rtime_col=2, intensity_cols=(start_col, end_col), delimiter="\t",
                    verbose=verbose,
        )
    return peaklist

def khipu_annotate(args):
    '''Automated pre-annotation using Khipu on a feature table.
    args as from parser.parse_args().

    One can follow the steps here to construct a custom workflow,
    using scripting or notebooks.

    See also:
        epdsConstructor.epdsConstructor for similar but embedded workflow.
    '''
    workflow = getattr(args, 'workflow', None)
    if workflow is None:            # args from khipu <= 2: -r/--regular or else tracing patterns
        workflow = 'regular' if getattr(args, 'regular', False) else 'tracing'
    params = KhipuParameters(
        mode=args.mode,
        mz_tolerance_ppm=args.ppm,
        rt_tolerance=args.rtol,
        check_isotope_ratio=args.ratio,
        workflow=workflow,
    )
    print("Workflow: %s; isotope search up to %s" %(params.workflow,
                                                   params.isotope_search_patterns[-1][1]))
    if params.mode == 'neg':
        singleton_ion, delta_mz = 'M-H-', -PROTON
    else:
        singleton_ion, delta_mz = 'M+H+', PROTON

    peaklist = local_read_file(infile=args.input, start_col=args.start, end_col=args.end)
    peak_dict = make_peak_dict(peaklist)
    khipu_list, all_assigned_peaks = peaklist_to_khipu_list(peaklist, **params.to_kwargs())

    print("\n ~~~~~~ Got %d khipus, with %d features ~~~~~~~ \n\n" 
                %(len(khipu_list), len(all_assigned_peaks)))
    empCpds = export_empCpd_khipu_list(khipu_list)

    outfile = 'khipu_test_empricalCompounds.json'
    if args.output:
        outfile = args.output + '.json'
    with open(outfile, 'w', encoding='utf-8') as f:
        json.dump(empCpds, f, ensure_ascii=False, indent=2)

    export_khipu_table(outfile.replace(".json", ".tsv"), peak_dict, empCpds, singleton_ion, delta_mz)
    print(f"Result exported to {outfile} json/tsv.")

def _check_mode_and_adducts(mode, adduct_search_patterns):
    '''Warn about a mismatch that otherwise passes silently: mode='neg' with the default
    (positive mode) adduct patterns, or the reverse; or an unknown mode, run as negative.'''
    if mode not in ('pos', 'neg'):
        logger.warning("mode %r is neither 'pos' nor 'neg'; it is treated as negative mode.", mode)
    if mode != 'pos' and adduct_search_patterns is ion_patterns.adduct_search_patterns:
        logger.warning("mode=%r with the positive-mode adduct_search_patterns (the default); "
                       "pass adduct_search_patterns=adduct_search_patterns_neg, or use "
                       "KhipuParameters(mode='neg').", mode)
    if mode == 'pos' and adduct_search_patterns is ion_patterns.adduct_search_patterns_neg:
        logger.warning("mode='pos' with adduct_search_patterns_neg.")

def _check_workflow(workflow):
    '''None, or the normalized workflow name; ValueError if unknown.'''
    if workflow is None:
        return None
    name = normalize_workflow(workflow)
    if name is None:
        raise ValueError(f"workflow must be one of {tuple(WORKFLOWS)} or None, got {workflow!r}")
    return name

def peaklist_to_khipu_list(peaklist, 
                    isotope_search_patterns=isotope_search_patterns, 
                    adduct_search_patterns=adduct_search_patterns,
                    extended_adducts=extended_adducts,
                    mz_tolerance_ppm=5,
                    rt_tolerance=2, 
                    check_isotope_ratio=False,
                    mode='pos',
                    charges=[1, 2, 3],
                    has_parent_masstrack=False,
                    verbose=True,
                    workflow=None,
                    ):
    '''A wrapper function easier for local data analysis.
    peaklist : list of input peaks/features in JSON notion as defined in Khipu or MetDataModel.
    charges : multiple-charged ions considered.
    verbose : print the search grid and progress for each charge.
    workflow : 'regular' (natural isotopes only) or 'tracing' (isotope tracing), for
    workflow-specific rules; None (default here) applies none, as in khipu <= 2.
    Rules for 'regular': isotopologue intensities must decrease M0 > M1 > M2 ...
    (Khipu.enforce_13C_order). check_isotope_ratio is ignored for 'tracing';
    with None it applies as in khipu <= 2.
    The search patterns are not changed by workflow here; KhipuParameters selects
    default isotope patterns by workflow.
    return khipu_list, all_assigned_peaks

    See parameters.KhipuParameters to set these in one place, e.g.::

        peaklist_to_khipu_list(peaklist, **KhipuParameters(mode='neg').to_kwargs())
    '''
    _check_mode_and_adducts(mode, adduct_search_patterns)
    workflow = _check_workflow(workflow)
    if check_isotope_ratio and workflow == 'tracing':
        logger.warning(RATIO_TRACING_NOTE)
        check_isotope_ratio = False
    if verbose:
        print("\n")
        print("Multiple charges considered: " + str(charges))
        print("\n")
    khipu_list, assigned_peaks = [], set()

    for ch in charges:
        iso_patterns = compute_multichaged_patterns(isotope_search_patterns, ch)
        adduct_patterns = compute_multichaged_patterns(adduct_search_patterns, ch)
        peaklist = [p for p in peaklist if p['id'] not in assigned_peaks]
        subnetworks, peak_dict, edge_dict = peaks_to_networks(peaklist,
                        iso_patterns,
                        adduct_patterns,
                        mz_tolerance_ppm,
                        rt_tolerance, 
                        check_isotope_ratio
        )
        WV = Weavor(peak_dict, isotope_search_patterns=iso_patterns, 
                    adduct_search_patterns=adduct_patterns, 
                    mz_tolerance_ppm=mz_tolerance_ppm, 
                    mode=mode,
                    charge=ch,
                    parent_masstrack = has_parent_masstrack,
                    workflow=workflow,
                    )
        if verbose:
            print("Khipu search grid: ")
            print(WV.mzgrid)
        kps = graphs_to_khipu_list(
            subnetworks, WV, mz_tolerance_ppm=mz_tolerance_ppm, id_start=len(khipu_list),
            )
        if verbose:
            print(f"Constructed {len(kps)} khipus in this round.")
            print("\n")
        for KP in kps:
            assigned_peaks.update(KP.nodes_to_use)
        khipu_list += kps
    
    dict_extended_adducts = {}
    for ch in charges:
        dict_extended_adducts[ch] = compute_multichaged_patterns(extended_adducts, ch)

    khipu_list, all_assigned_peaks = extend_khipu_list(
                    khipu_list, 
                    peaklist, 
                    dict_extended_adducts, 
                    mz_tolerance_ppm=mz_tolerance_ppm,
                    rt_tolerance=rt_tolerance
                    )
    
    return khipu_list, all_assigned_peaks

def graphs_to_khipu_list(subnetworks, WeavorInstance, mz_tolerance_ppm, id_start=0):
    '''Generate full khipu_list from subnetworks, 
    including iterative khipus based on features pruned out of initial subnetwork.
    '''
    khipu_list, khipu_list_valid = [], []
    for g in subnetworks:
        if g.number_of_edges() == 0:
            continue
        # Features released by a khipu (pruned_network) are rebuilt as new khipus, and so on.
        # Before v3 only the last piece of a split pruned_network was followed further,
        # so features released from the other pieces stayed unassigned.
        queue = deque([g])
        while queue:
            G = queue.popleft()
            KP = Khipu(G)
            KP.build_khipu(WeavorInstance, mz_tolerance_ppm)
            khipu_list.append(KP)
            pruned = KP.pruned_network
            if KP.redundant_nodes and pruned is not None and pruned.number_of_edges() > 0:
                if pruned.number_of_nodes() >= G.number_of_nodes():    # guard; should not happen
                    logger.warning("pruned_network not smaller than its input; skipped: %s",
                                   list(pruned.nodes()))
                    continue
                queue.extend(connected_subgraphs(pruned))

    # assign IDs
    ii = id_start
    for KP in khipu_list:
        if KP.valid:
            base_mz = str(round(KP.neutral_mass, 4))
            ii += 1
            KP.id = 'kp' + str(ii) + "_" + str(base_mz)
            khipu_list_valid.append(KP)

    return khipu_list_valid

def extend_khipu_list(khipu_list, 
                      peaklist, 
                      dict_extended_adducts,
                      mz_tolerance_ppm=5, 
                      rt_tolerance=2
                      ):
    '''Update khipus by extended adduct search.
    Returns updated khipu_list and list_assigned_peaks.
    New in version 0.7: multiple charges are accommodated via dict_extended_adducts.
    '''
    list_assigned_peaks = set()
    for KP in khipu_list:
        list_assigned_peaks.update(KP.nodes_to_use)
    # unassigned_peaks = [v for x,v in peak_dict.items() if x not in list_assigned_peaks]
    unassigned_peaks = [p for p in peaklist if p['id'] not in list_assigned_peaks]
    mztree = build_centurion_tree(unassigned_peaks)
    for KP in khipu_list:
        added_peaks = KP.extended_search(
                            mztree, 
                            dict_extended_adducts[KP.charge],  
                            mz_tolerance_ppm, 
                            rt_tolerance
                            )
        list_assigned_peaks.update(added_peaks)

    return khipu_list, list_assigned_peaks

def export_json_khipu_list(khipu_list):
    J = []
    for KP in khipu_list:
        J.append(KP.export_json())
    return J

def export_empCpd_khipu_list(khipu_list):
    '''Export all khipus in khipu_list to a list of empirical compounds, which is JSON compatible.
    Wrapper of khipu.format_to_epds().
    A small number of features are "undetermined", as they came due to initial edges but violate DAG rules. 
    They are sent off for a new khipu.
    Features found by the extended search are included (khipu >= 3); one such feature can be
    in several empirical compounds.
    '''
    J = []
    for KP in khipu_list:
        J.append(KP.format_to_epds(id=KP.id))
    return J

def export_khipu_table(outfile, peak_dict, json_khipu_list, singleton_ion='M+H+', delta_mz=1.0073):
    '''Write tab delimited file of khipu_list.
    delta_mz is +proton if pos mode, -protone if neg mode, for singletons.
    '''
    header = ['id', 'mz', 'rtime', 'interim_id', 'neutral_formula_mass', 'isotope', 'modification', 'ion_relation']
    s = '\t'.join(header).replace('interim_id', 'empCpd') + '\n'
    in_khipu_list = set()
    for J in json_khipu_list:
        for F in J["MS1_pseudo_Spectra"]:
            in_khipu_list.add(F['id'])
            s += '\t'.join([
                F['id'], str(F['mz']), str(F['rtime']), J['interim_id'], str(J['neutral_formula_mass']), 
                F.get('isotope', ''), F.get('modification', ''), F['ion_relation']
            ]) + '\n'
    # singleton peaks
    for k,F in peak_dict.items(): 
        if k not in in_khipu_list:
            s += '\t'.join([
                F['id'], str(F['mz']), str(F['rtime']), 'singleton', str(round(F['mz']-delta_mz,4)), 
                'M0', singleton_ion, ''
            ]) + '\n'

    with open(outfile, 'w') as f:
        f.write(s)
