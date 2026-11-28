'''
khipu.analysis functions used by the khipu web server (isotope tracing).
isocor is optional (extra "tracing"); tests that need it are skipped without it.
'''
import importlib.util
import json
import os
import subprocess
import sys

import pytest

from conftest import REPO

HAS_ISOCOR = importlib.util.find_spec('isocor') is not None
requires_isocor = pytest.mark.skipif(not HAS_ISOCOR, reason='isocor not installed (extra "tracing")')

from khipu.analysis import (correct_natural_abundance, correct_natural_abundance_khipu,
                            detect_labelling, measure_overlap_with_GEM)
from khipu.isotopes import ISOTOPE_RAW_DATA, get_isotope_data
from khipu.utils import khipu_list_to_ftable


def labeled_khipu():
    '''Glucose-like empCpd, M+H+, M0..M3, with one unlabeled (u1) and one labeled (l1) sample.'''
    unlabeled = [1e6, 7e4, 5e3, 100]
    labeled = [5e5, 3e5, 2e5, 1e5]
    peaks = []
    for i, iso in enumerate(['M0', '13C/12C', '13C/12C*2', '13C/12C*3']):
        peaks.append({'id': f'F{i}', 'mz': 181.0707 + i * 1.003355, 'rtime': 100.0,
                      'isotope': iso, 'modification': 'M+H+', 'ion_relation': iso + ',M+H+',
                      'u1': unlabeled[i], 'l1': labeled[i]})
    return {'interim_id': 'kp1_180.0634', 'neutral_formula_mass': 180.0634,
            'list_matches': [('C6H12O6_180.063388', 1)], 'MS1_pseudo_Spectra': peaks}


@pytest.fixture
def isotope_csv(tmp_path):
    p = tmp_path / 'isotopes.csv'
    p.write_text(ISOTOPE_RAW_DATA)
    return str(p)


def test_detect_labelling():
    [k] = detect_labelling([labeled_khipu()], ['u1'], ['l1'], 'test', labeling_threshold=10)
    # M1: 3e5 vs 7e4*10 -> bad; M2: 2e5 > 5e4 -> good; M3: 1e5 > 1e3 -> good
    assert k['labeling_scores']['test'] == {'good_labelling': 2, 'bad_labelling': 1}


def test_measure_overlap_with_GEM(tmp_path):
    gem = tmp_path / 'gem.json'
    gem.write_text(json.dumps({'list_of_compounds': [
        {'id': 'glc', 'name': 'glucose', 'neutral_mono_mass': 180.06339},
        {'id': 'x', 'name': 'other', 'neutral_mono_mass': 300.0},
        {'id': 'y', 'name': 'no mass', 'neutral_mono_mass': None},
    ]}))
    k1, k2 = labeled_khipu(), dict(labeled_khipu(), neutral_formula_mass=250.0)
    measure_overlap_with_GEM([k1, k2], str(gem), mz_tol=5)
    assert k1['in_GEM'] is True and k1['GEM_annotations'] == ['glucose']
    assert k2['in_GEM'] is False and 'GEM_annotations' not in k2


def test_get_isotope_data_from_file(isotope_csv):
    d = get_isotope_data(isotope_csv)
    assert d['C']['abundance'] == [0.9893, 0.0107]
    assert [float(m) for m in d['C']['mass']] == [12.0, 13.00335483507]


def test_get_isotope_data_default(isotope_csv):
    '''Built-in table (fixed in v3: it used to parse ISOTOPE_RAW_DATA[0], a single character).'''
    d = get_isotope_data()
    assert d['C']['abundance'] == [0.9893, 0.0107]
    assert d == get_isotope_data(isotope_csv)


@requires_isocor
def test_correct_natural_abundance_default_isotope_data(isotope_csv):
    k1 = correct_natural_abundance_khipu(labeled_khipu(), ['u1'], ['l1'], '13C', 0.99,
                                         140000, 200, 'orbitrap', None, True)
    k2 = correct_natural_abundance_khipu(labeled_khipu(), ['u1'], ['l1'], '13C', 0.99,
                                         140000, 200, 'orbitrap', isotope_csv, True)
    assert k1['isocor_results'] == k2['isocor_results']


@requires_isocor
def test_correct_natural_abundance_khipu(isotope_csv):
    k = correct_natural_abundance_khipu(labeled_khipu(), ['u1'], ['l1'], '13C', 0.99,
                                        140000, 200, 'orbitrap', isotope_csv, True)
    results = k['isocor_results']['C6H12O6_M+H+']
    assert [r['isotope'] for r in results] == ['M0', '13C/12C', '13C/12C*2', '13C/12C*3']
    corrected = [r['nac_intensities']['l1'] for r in results]
    assert corrected == pytest.approx(
        [539154.5792657331, 284644.93148076907, 196283.3037941183, 98606.80277512051], rel=1e-6)
    assert all(r['l1'] == r['nac_intensities']['l1'] for r in results)

    table = khipu_list_to_ftable([k], 'isocor_results')
    assert table.shape[0] == 4
    assert set(table['formula_for_correction']) == {'C6H12O6_M+H+'}
    assert khipu_list_to_ftable([k]).shape[0] == 4


def test_correct_natural_abundance_skips_ambiguous_formula(isotope_csv):
    k = labeled_khipu()
    k['list_matches'].append(('C7H16O5_180.099775', 1))
    [out] = correct_natural_abundance([k], ['u1'], ['l1'], '13C', 0.99, 140000, 200,
                                      'orbitrap', isotope_data_path=isotope_csv, unique_only=True)
    assert out['isocor_results'] == {}


def test_analysis_module_does_not_load_isocor():
    code = 'import sys, khipu.analysis; print("isocor" in sys.modules)'
    r = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True,
                       env={**os.environ, 'PYTHONPATH': REPO})
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == 'False'


def test_correction_without_isocor_explains_install(isotope_csv, monkeypatch):
    monkeypatch.setitem(sys.modules, 'isocor', None)     # makes `import isocor` fail
    with pytest.raises(ImportError, match=r'khipu-metabolomics\[tracing\]'):
        correct_natural_abundance_khipu(labeled_khipu(), ['u1'], ['l1'], '13C', 0.99,
                                        140000, 200, 'orbitrap', isotope_csv, True)


def test_functions_without_isocor(tmp_path, monkeypatch):
    """detect_labelling and measure_overlap_with_GEM do not need isocor."""
    monkeypatch.setitem(sys.modules, 'isocor', None)
    [k] = detect_labelling([labeled_khipu()], ['u1'], ['l1'], 'test')
    assert 'labeling_scores' in k
    gem = tmp_path / 'gem.json'
    gem.write_text(json.dumps({'list_of_compounds': [
        {'id': 'glc', 'name': 'glucose', 'neutral_mono_mass': 180.06339}]}))
    assert measure_overlap_with_GEM([labeled_khipu()], str(gem))[0]['in_GEM'] is True



# ---- khipu 3.0.1 fixes in natural abundance correction ---------------------------------

def _corrected(k):
    return {r['isotope']: r['nac_intensities']['l1'] for r in k['isocor_results']['C6H12O6_M+H+']}


@requires_isocor
def test_correction_skips_extended_search_features(isotope_csv):
    '''Extended-search features (e.g. 'M+H+,H2O', exported since khipu 3) used to raise KeyError.'''
    k = labeled_khipu()
    k['MS1_pseudo_Spectra'].append({'id': 'X1', 'mz': 163.06, 'rtime': 100.0, 'isotope': 'M0',
                                    'modification': 'M+H+,H2O', 'ion_relation': 'M0,M+H+,H2O',
                                    'u1': 1e5, 'l1': 1e5})
    out = correct_natural_abundance_khipu(k, ['u1'], ['l1'], '13C', 0.99, 140000, 200,
                                          'orbitrap', isotope_csv, True)
    base = correct_natural_abundance_khipu(labeled_khipu(), ['u1'], ['l1'], '13C', 0.99, 140000,
                                           200, 'orbitrap', isotope_csv, True)
    assert set(out['isocor_results']) == {'C6H12O6_M+H+'}
    assert _corrected(out) == pytest.approx(_corrected(base))


@requires_isocor
def test_correction_ignores_other_isotopes(isotope_csv):
    '''A 37Cl/35Cl isotopologue was counted as 13C M1 and replaced it.'''
    k = labeled_khipu()
    k['MS1_pseudo_Spectra'].append({'id': 'Cl1', 'mz': 183.07, 'rtime': 100.0, 'isotope': '37Cl/35Cl',
                                    'modification': 'M+H+', 'ion_relation': '37Cl/35Cl,M+H+',
                                    'u1': 9e9, 'l1': 9e9})
    out = correct_natural_abundance_khipu(k, ['u1'], ['l1'], '13C', 0.99, 140000, 200,
                                          'orbitrap', isotope_csv, True)
    base = correct_natural_abundance_khipu(labeled_khipu(), ['u1'], ['l1'], '13C', 0.99, 140000,
                                           200, 'orbitrap', isotope_csv, True)
    assert _corrected(out) == pytest.approx(_corrected(base))


@pytest.mark.parametrize('khipugram,suffix,expected', [
    (None, '', 1),
    (None, ', 2x charged', 2),
    ({'charge': 3}, ', 3x charged', 3),
])
def test_correction_uses_khipu_charge(monkeypatch, khipugram, suffix, expected):
    '''khipu < 3.0.1 always used charge 1 (it tested '2x' as a key of the feature dict).'''
    import khipu.analysis as A
    seen = []

    class FakeCorrector:
        def correct(self, values):
            return list(values), None, None, None

    def fake_build(formula, tracer, purity, resolution, mz_res, code, charge, **kw):
        seen.append(charge)
        return FakeCorrector()

    monkeypatch.setattr(A, '__build_isocor_corrector', fake_build)
    k = labeled_khipu()
    for p in k['MS1_pseudo_Spectra']:
        p['modification'] += suffix
        p['isotope'] += suffix
    if khipugram:
        k['khipugram'] = khipugram
    out = A.correct_natural_abundance_khipu(k, ['u1'], ['l1'], '13C', 0.99, 140000, 200,
                                            'orbitrap', None, True)
    assert seen and set(seen) == {expected}
    isotopes = [r['isotope'] for r in out['isocor_results']['C6H12O6_M+H+']]
    assert isotopes[0] == 'M0' + (f', {expected}x charged' if expected > 1 else '')
