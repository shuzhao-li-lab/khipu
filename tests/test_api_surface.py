'''
Freeze khipu's public API, as used by asari, JMS, the khipu web server and notebooks.

1. Names imported by known downstream code must exist.
2. Every public (non-module) name a khipu module exposes today must keep existing,
   including names that are only re-exported via `from .x import *`
   (e.g. khipu.extended.Weavor, khipu.utils.adduct_search_patterns).
   New names are fine.
3. Parameter names/order of functions called by downstream code must not change.
   New parameters may only be appended at the end, with default values.

To record an intentional API change:
    python tests/test_api_surface.py --update
'''
import importlib
import inspect
import json
import os
import sys
import types

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
API_SNAPSHOT = os.path.join(HERE, 'snapshots', 'api_surface.json')

# formula_filter is excluded: kept for future development, not a stable API.
# khipu.test is a demo script, covered by test_demo_script.py.
MODULES = ['khipu', 'khipu.analysis', 'khipu.command_line', 'khipu.epdsConstructor',
           'khipu.extended', 'khipu.ion_patterns', 'khipu.isotopes', 'khipu.main',
           'khipu.model', 'khipu.parameters', 'khipu.plot', 'khipu.utils']

DOWNSTREAM_IMPORTS = {
    # asari (asari/deconvolute.py, asari/test/test_check_isotope_ratio.py)
    'khipu.extended': ['peaklist_to_khipu_list', 'export_empCpd_khipu_list',
                       'export_khipu_table'],
    'khipu.utils': ['make_peak_dict',
                    # JMS (jms/ions.py, dbStructures.py, empiricalCpds.py)
                    'adduct_search_patterns', 'adduct_search_patterns_neg',
                    'isotope_search_patterns', 'extended_adducts',
                    # khipu web server (app/utils/khipu/analysis_utils.py)
                    'khipu_list_to_ftable'],
    # JMS
    'khipu.epdsConstructor': ['epdsConstructor'],
    # khipu web server
    'khipu.analysis': ['detect_labelling', 'measure_overlap_with_GEM',
                       'correct_natural_abundance_khipu'],
    # notebooks, README
    'khipu.model': ['Weavor', 'Khipu'],
    'khipu.main': ['main'],
    'khipu.command_line': ['main'],
}

# callables whose parameter lists are frozen (positional use is common)
SIGNATURES = [
    'khipu.extended.peaklist_to_khipu_list',
    'khipu.extended.export_empCpd_khipu_list',
    'khipu.extended.export_khipu_table',
    'khipu.extended.graphs_to_khipu_list',
    'khipu.extended.extend_khipu_list',
    'khipu.extended.khipu_annotate',
    'khipu.extended.local_read_file',
    'khipu.utils.make_peak_dict',
    'khipu.utils.read_features_from_text',
    'khipu.utils.peaks_to_networks',
    'khipu.utils.get_isotopic_edge_pairs',
    'khipu.utils.get_adduct_edge_pairs',
    'khipu.utils.compute_multichaged_patterns',
    'khipu.utils.make_expected_adduct_index',
    'khipu.utils.khipu_list_to_ftable',
    'khipu.epdsConstructor.epdsConstructor',
    'khipu.epdsConstructor.epdsConstructor.peaks_to_epdDict',
    'khipu.model.Weavor',
    'khipu.model.Khipu',
    'khipu.model.Khipu.build_khipu',
    'khipu.model.Khipu.extended_search',
    'khipu.model.Khipu.format_to_epds',
    'khipu.analysis.detect_labelling',
    'khipu.analysis.detect_labelling_khipu',
    'khipu.analysis.correct_natural_abundance',
    'khipu.analysis.correct_natural_abundance_khipu',
    'khipu.analysis.measure_overlap_with_GEM',
    'khipu.plot.plot_khipugram',
    'khipu.plot.plot_json_khipu',
    'khipu.parameters.KhipuParameters',
    'khipu.parameters.KhipuParameters.to_kwargs',
    'khipu.ion_patterns.IsotopePattern',
    'khipu.ion_patterns.AdductPattern',
]


def public_names(modname):
    mod = importlib.import_module(modname)
    return sorted(n for n, v in vars(mod).items()
                  if not n.startswith('_') and not isinstance(v, types.ModuleType))


def resolve(dotted):
    parts = dotted.split('.')
    for i in range(len(parts), 0, -1):
        try:
            obj = importlib.import_module('.'.join(parts[:i]))
        except ImportError:
            continue
        for attr in parts[i:]:
            obj = getattr(obj, attr)
        return obj
    raise ImportError(dotted)


def param_list(obj):
    return [p.name for p in inspect.signature(obj).parameters.values()]


def params_without_default(obj):
    return [p.name for p in inspect.signature(obj).parameters.values()
            if p.default is inspect.Parameter.empty
            and p.kind not in (p.VAR_POSITIONAL, p.VAR_KEYWORD)]


def current_surface():
    return {
        'names': {m: public_names(m) for m in MODULES},
        'signatures': {s: param_list(resolve(s)) for s in SIGNATURES},
    }


def _snapshot():
    with open(API_SNAPSHOT) as f:
        return json.load(f)


@pytest.mark.parametrize('modname,names', sorted(DOWNSTREAM_IMPORTS.items()))
def test_downstream_imports(modname, names):
    mod = importlib.import_module(modname)
    missing = [n for n in names if not hasattr(mod, n)]
    assert not missing, f'{modname} lost names used downstream: {missing}'


@pytest.mark.parametrize('modname', MODULES)
def test_public_names_not_removed(modname):
    expected = set(_snapshot()['names'][modname])
    missing = sorted(expected - set(public_names(modname)))
    assert not missing, f'{modname} no longer exposes: {missing}'


@pytest.mark.parametrize('dotted', SIGNATURES)
def test_signatures_compatible(dotted):
    expected = _snapshot()['signatures'][dotted]
    obj = resolve(dotted)
    current = param_list(obj)
    assert current[:len(expected)] == expected, f'{dotted}: parameters changed'
    added = current[len(expected):]
    assert not set(added) & set(params_without_default(obj)), \
        f'{dotted}: new parameters need defaults: {added}'


def test_version_string():
    import khipu
    assert isinstance(khipu.__version__, str) and khipu.__version__[0].isdigit()


if __name__ == '__main__':
    if sys.argv[1:] == ['--update']:
        sys.path.insert(0, os.path.dirname(HERE))
        with open(API_SNAPSHOT, 'w') as f:
            json.dump(current_surface(), f, indent=1, sort_keys=True)
            f.write('\n')
        print('updated', API_SNAPSHOT)
    else:
        sys.exit(__doc__)
