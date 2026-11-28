'''
Regression cases that freeze khipu's current outputs (Phase 0 safety net).

Each case runs the public entry points used by downstream packages
(asari, JMS, the khipu web server, the CLI) on the bundled test data,
and returns a JSON-serializable record of the results.

Each case runs in a fresh interpreter with an explicit PYTHONHASHSEED.
khipu output must not depend on the hash seed (before version 3 it did,
via networkx subgraphs iterating node subsets in set order); the tests
check this by running the cases under several seeds.

Usage:
    PYTHONHASHSEED=0 python tests/regression_cases.py <case_name> <out.json>
    python tests/regression_cases.py --update      # regenerate all snapshots
'''
import contextlib
import gzip
import io
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
TESTDATA = os.path.join(REPO, 'testdata')
SNAPSHOT_DIR = os.path.join(HERE, 'snapshots')
HASHSEED = '0'


def _read(fname, intensity_cols):
    from khipu.utils import read_features_from_text
    with open(os.path.join(TESTDATA, fname)) as f:
        return read_features_from_text(f.read(), id_col=0, mz_col=1, rtime_col=2,
                                       intensity_cols=intensity_cols)


def _grid(df):
    return {'index': list(df.index), 'columns': list(df.columns),
            'data': [[str(x) for x in row] for row in df.values.tolist()]}


def _khipu_state(KP):
    '''Attributes of Khipu instances that notebooks and tools may read.'''
    return {
        'id': KP.id,
        'charge': KP.charge,
        'neutral_mass': float(KP.neutral_mass),
        'nodes_to_use': sorted(KP.nodes_to_use),
        'redundant_nodes': sorted(KP.redundant_nodes),
        'feature_map': {k: list(v) for k, v in sorted(KP.feature_map.items())},
        'khipu_grid': _grid(KP.khipu_grid),
    }


def _pipeline(fname, intensity_cols, mode, isotope_patterns, adduct_patterns,
              check_isotope_ratio=False, asari_like=False):
    '''khipu.extended.peaklist_to_khipu_list, as called by asari.deconvolute.'''
    from khipu.extended import peaklist_to_khipu_list, export_empCpd_khipu_list
    from khipu.utils import extended_adducts
    peaklist = _read(fname, intensity_cols)
    if asari_like:
        # mimic asari.deconvolute.khipu_feature_adaptor + asari mass tracks
        for p in peaklist:
            p['height'] = p['representative_intensity']
            p['parent_masstrack_id'] = str(round(p['mz'], 3))
    khipu_list, all_assigned = peaklist_to_khipu_list(
        peaklist,
        isotope_search_patterns=isotope_patterns,
        adduct_search_patterns=adduct_patterns,
        extended_adducts=extended_adducts,
        mz_tolerance_ppm=5,
        rt_tolerance=2,
        check_isotope_ratio=check_isotope_ratio,
        mode=mode,
        charges=[1, 2, 3],
        has_parent_masstrack=asari_like,
    )
    return {
        'num_khipus': len(khipu_list),
        'all_assigned_peaks': sorted(all_assigned),
        'khipus': [_khipu_state(KP) for KP in khipu_list],
        'empCpds': export_empCpd_khipu_list(khipu_list),
    }


def _cli(args):
    '''khipu command line (khipu.main / khipu_annotate / export_khipu_table).'''
    with tempfile.TemporaryDirectory() as tmp:
        prefix = os.path.join(tmp, 'out')
        subprocess.run([sys.executable, '-m', 'khipu.main', *args, '-o', prefix],
                       check=True, cwd=tmp, capture_output=True, env=_env())
        with open(prefix + '.json') as f:
            js = json.load(f)
        with open(prefix + '.tsv') as f:
            tsv = [line.split('\t') for line in f.read().splitlines()]
    return {'json': js, 'tsv': tsv}


def case_ecoli_pos_labeled():
    from khipu.utils import isotope_search_patterns, adduct_search_patterns
    return _pipeline('ecoli_pos.tsv', (3, 9), 'pos',
                     isotope_search_patterns, adduct_search_patterns)


def case_yeast_pos_full():
    from khipu.utils import isotope_search_patterns, adduct_search_patterns
    return _pipeline('yeast_pos_full.tsv', (6, 12), 'pos',
                     isotope_search_patterns, adduct_search_patterns)


def case_yeast_neg():
    from khipu.utils import isotope_search_patterns_neg, adduct_search_patterns_neg
    return _pipeline('yeast_neg.tsv', (3, 6), 'neg',
                     isotope_search_patterns_neg, adduct_search_patterns_neg)


def case_yeast_neg_regular_workflow():
    '''Unlabeled yeast data, regular workflow (rules: M0 > M1 > M2 ...).'''
    from khipu.extended import peaklist_to_khipu_list, export_empCpd_khipu_list
    from khipu.parameters import KhipuParameters
    peaklist = _read('yeast_neg.tsv', (3, 6))
    khipu_list, all_assigned = peaklist_to_khipu_list(
        peaklist, **KhipuParameters(mode='neg', workflow='regular').to_kwargs())
    return {
        'num_khipus': len(khipu_list),
        'all_assigned_peaks': sorted(all_assigned),
        'khipus': [dict(_khipu_state(KP),
                        dismissed_isotopologues=sorted(getattr(KP, 'dismissed_isotopologues', [])))
                   for KP in khipu_list],
        'empCpds': export_empCpd_khipu_list(khipu_list),
    }


def case_ecoli_asari_ratio_check():
    '''asari-style input: height, parent_masstrack_id, isotope ratio check on.'''
    from khipu.utils import isotope_search_patterns_pos, adduct_search_patterns
    return _pipeline('ecoli_pos.tsv', (3, 9), 'pos',
                     isotope_search_patterns_pos, adduct_search_patterns,
                     check_isotope_ratio=True, asari_like=True)


def case_epds_constructor_neg():
    '''khipu.epdsConstructor, as called by JMS.'''
    from khipu.epdsConstructor import epdsConstructor
    from khipu.utils import (isotope_search_patterns, adduct_search_patterns_neg,
                             extended_adducts)
    peaklist = _read('yeast_neg.tsv', (3, 6))
    ECCON = epdsConstructor(peaklist, mode='neg')
    return ECCON.peaks_to_epdDict(isotope_search_patterns, adduct_search_patterns_neg,
                                  extended_adducts, 5, rt_tolerance=2,
                                  charges=[1, 2, 3], has_parent_masstrack=False)


def case_cli_ecoli_pos():
    '''13C labeled E. coli data: tracing workflow (the CLI default before v3).'''
    return _cli(['-i', os.path.join(TESTDATA, 'ecoli_pos.tsv'), '-s', '3', '-e', '9',
                 '--workflow', 'tracing'])


def case_cli_yeast_neg_regular():
    return _cli(['-i', os.path.join(TESTDATA, 'yeast_neg.tsv'), '-m', 'neg',
                 '-s', '3', '-e', '6', '-r', '--ppm', '5', '--rtol', '2'])


def case_weavor_grids():
    '''Weavor.mzgrid for default patterns, pos/neg, charges 1-3.'''
    from khipu.model import Weavor
    from khipu.utils import (compute_multichaged_patterns, isotope_search_patterns,
                             adduct_search_patterns, adduct_search_patterns_neg)
    out = {}
    for mode, adducts in [('pos', adduct_search_patterns), ('neg', adduct_search_patterns_neg)]:
        for ch in [1, 2, 3]:
            WV = Weavor({}, compute_multichaged_patterns(isotope_search_patterns, ch),
                        compute_multichaged_patterns(adducts, ch), mode=mode, charge=ch)
            df = WV.mzgrid
            out[f'{mode}_{ch}'] = {'index': list(df.index), 'columns': list(df.columns),
                                   'data': df.values.tolist()}
    return out


CASES = {name[len('case_'):]: fn for name, fn in sorted(globals().items())
         if name.startswith('case_')}


def snapshot_path(name):
    return os.path.join(SNAPSHOT_DIR, name + '.json.gz')


def _env(seed=None):
    '''Explicit hash seed (default: inherit, else HASHSEED); import khipu from this source tree.'''
    seed = seed or os.environ.get('PYTHONHASHSEED') or HASHSEED
    path = os.pathsep.join(x for x in [REPO, os.environ.get('PYTHONPATH')] if x)
    return {**os.environ, 'PYTHONHASHSEED': str(seed), 'PYTHONPATH': path}


def run_case_subprocess(name, out_path, seed=HASHSEED):
    '''Run one case in a fresh interpreter, in a temp dir (khipu writes khipu.log to cwd).'''
    with tempfile.TemporaryDirectory() as cwd:
        subprocess.run([sys.executable, os.path.abspath(__file__), name, out_path],
                       check=True, capture_output=True, cwd=cwd, env=_env(seed))
    with open(out_path) as f:
        return json.load(f)


def _main(argv):
    if argv[:1] == ['--update']:
        os.makedirs(SNAPSHOT_DIR, exist_ok=True)
        names = argv[1:] or list(CASES)
        with tempfile.TemporaryDirectory() as tmp:
            for name in names:
                result = run_case_subprocess(name, os.path.join(tmp, name + '.json'))
                data = json.dumps(result, sort_keys=True, separators=(',', ':')).encode()
                with open(snapshot_path(name), 'wb') as raw, \
                        gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as f:   # reproducible bytes
                    f.write(data)
                print('updated', snapshot_path(name))
        return
    if not os.environ.get('PYTHONHASHSEED'):
        sys.exit('Run with an explicit PYTHONHASHSEED, e.g. PYTHONHASHSEED=%s' % HASHSEED)
    name, out_path = argv
    with contextlib.redirect_stdout(io.StringIO()):
        result = CASES[name]()
    with open(out_path, 'w') as f:
        json.dump(result, f)


if __name__ == '__main__':
    _main(sys.argv[1:])
