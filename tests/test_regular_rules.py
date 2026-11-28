'''
Rules applied only in the regular workflow (naturally occurring isotopes only).

Rule 1 (Khipu.enforce_13C_order): within each adduct, isotopologue intensities must
decrease M0 > M1 > M2 > M3 ...; an isotopologue breaking this, or whose lower
isotopologue is missing or dismissed, is dismissed.
'''
import pytest

from khipu.extended import peaklist_to_khipu_list
from khipu.model import count_13C
from khipu.utils import PROTON, adduct_search_patterns, extended_adducts, isotope_search_patterns

GLUCOSE = 180.06339
C13 = 1.003355
NA_H = 21.9820
MH = GLUCOSE + PROTON


def _peak(fid, mz, intensity, rtime=100.0, height=None):
    p = {'id': fid, 'mz': mz, 'rtime': rtime, 'intensities': {'s1': intensity},
         'representative_intensity': intensity}
    if height is not None:
        p['height'] = height
    return p


def _run(peaks, workflow='regular'):
    khipus, assigned = peaklist_to_khipu_list(
        peaks, isotope_search_patterns=isotope_search_patterns[:3],
        adduct_search_patterns=adduct_search_patterns, extended_adducts=extended_adducts,
        charges=[1], verbose=False, workflow=workflow)
    return khipus, assigned


def _series(intensities, adduct_offset=0.0, prefix='F'):
    '''M0..Mn of one adduct; intensity None leaves that isotopologue out.'''
    return [_peak(f'{prefix}{n}', MH + adduct_offset + n * C13, x)
            for n, x in enumerate(intensities) if x is not None]


@pytest.mark.parametrize('name,n', [
    ('M0', 0), ('13C/12C', 1), ('13C/12C*2', 2), ('13C/12C*12', 12),
    ('13C/12C, 2x charged', 1), ('13C/12C*3, 3x charged', 3),
    ('37Cl/35Cl', None), ('32S/34S', None), ('15N/14N', None),
])
def test_count_13C(name, n):
    assert count_13C(name) == n


def test_decreasing_series_is_kept():
    [KP], _ = _run(_series([1e6, 2e5, 3e4, 4e3]))
    assert KP.dismissed_isotopologues == []
    assert sorted(KP.feature_map) == ['F0', 'F1', 'F2', 'F3']


def test_m2_above_m1_dismisses_m2_and_higher():
    khipus, _ = _run(_series([1e6, 2e5, 3e5, 4e3]))            # M2 > M1
    KP = khipus[0]
    assert sorted(KP.dismissed_isotopologues) == ['F2', 'F3']
    assert sorted(KP.feature_map) == ['F0', 'F1']
    assert KP.khipu_grid.loc['13C/12C*2', 'M+H+'] == ''
    assert KP.neutral_mass == pytest.approx(GLUCOSE, abs=1e-3)  # refit on F0, F1
    # dismissed features are released like other redundant features, and here
    # form a khipu of their own (F2 as M0, F3 as M1)
    assert {'F2', 'F3'} <= set(KP.redundant_nodes)
    assert [sorted(k.feature_map) for k in khipus[1:]] == [['F2', 'F3']]


def test_equal_intensity_is_not_lower():
    khipus, assigned = _run(_series([1e6, 1e6]))
    assert khipus == [] and not assigned                       # only M0 left: khipu dismissed


def test_missing_m1_dismisses_m2():
    khipus, assigned = _run(_series([1e6, None, 3e4]))          # M0 and M2 only
    assert khipus == [] and 'F2' not in assigned


def test_missing_m0_dismisses_isotopologues():
    # M+H+ column has M0..M2; the Na/H column has M1, M2 but no M0
    peaks = _series([1e6, 2e5, 3e4]) + _series([None, 1e5, 2e4], NA_H, prefix='N')
    KP = _run(peaks)[0][0]
    assert sorted(KP.dismissed_isotopologues) == ['N1', 'N2']
    assert sorted(KP.feature_map) == ['F0', 'F1', 'F2']


def test_each_adduct_is_checked_separately():
    peaks = _series([1e6, 2e5, 3e4]) + _series([5e5, 6e5, 1e4], NA_H, prefix='N')
    KP = _run(peaks)[0][0]
    assert sorted(KP.dismissed_isotopologues) == ['N1', 'N2']
    assert {'F0', 'F1', 'F2', 'N0'} == set(KP.feature_map)


def test_height_is_used_when_present():
    peaks = _series([1e6, 2e5])
    peaks[0]['height'], peaks[1]['height'] = 1e5, 2e5          # by height, M1 > M0
    khipus, _ = _run(peaks)
    assert khipus == []


@pytest.mark.parametrize('workflow', [None, 'tracing'])
def test_not_applied_outside_regular(workflow):
    [KP], _ = _run(_series([1e6, 2e5, 3e5, 4e3]), workflow=workflow)
    assert sorted(KP.feature_map) == ['F0', 'F1', 'F2', 'F3']
    assert not hasattr(KP, 'dismissed_isotopologues')


def test_regular_khipus_on_testdata_follow_the_rule():
    import os
    from conftest import TESTDATA
    from khipu.parameters import KhipuParameters
    from khipu.utils import _abundance, read_features_from_text
    with open(os.path.join(TESTDATA, 'yeast_neg.tsv')) as f:
        peaks = read_features_from_text(f.read(), intensity_cols=(3, 6), verbose=False)
    khipus, _ = peaklist_to_khipu_list(
        peaks, **KhipuParameters(mode='neg', workflow='regular', verbose=False).to_kwargs())
    checked = 0
    for KP in khipus:
        series = {}
        for f, (iso, adduct) in KP.feature_map.items():
            n = count_13C(iso)
            if n is not None and ',' not in adduct:         # skip extended-search columns
                series.setdefault(adduct, {})[n] = _abundance(KP.feature_dict[f])
        for by_n in series.values():
            for n in by_n:
                if n > 0:
                    assert n - 1 in by_n and by_n[n] < by_n[n - 1], (KP.id, by_n)
                    checked += 1
    assert checked > 500


# ---- isotope ratio check: regular workflow only ----------------------------------------

def _yeast_neg_peaks():
    import os
    from conftest import TESTDATA
    from khipu.utils import read_features_from_text
    with open(os.path.join(TESTDATA, 'yeast_neg.tsv')) as f:
        return read_features_from_text(f.read(), intensity_cols=(3, 6), verbose=False)


def _empcpds(**kw):
    from khipu.extended import export_empCpd_khipu_list
    from khipu.utils import adduct_search_patterns_neg
    kw = dict(dict(adduct_search_patterns=adduct_search_patterns_neg, mode='neg', verbose=False), **kw)
    return export_empCpd_khipu_list(peaklist_to_khipu_list(_yeast_neg_peaks(), **kw)[0])


def test_ratio_check_ignored_for_tracing(caplog):
    import logging
    with caplog.at_level(logging.WARNING, logger='khipu'):
        with_check = _empcpds(workflow='tracing', check_isotope_ratio=True)
    assert with_check == _empcpds(workflow='tracing', check_isotope_ratio=False)
    assert any('only to the regular workflow' in r.getMessage() for r in caplog.records)


def test_ratio_check_applies_without_workflow():
    '''workflow=None (asari, JMS): check_isotope_ratio works as in khipu <= 2.'''
    assert _empcpds(check_isotope_ratio=True) != _empcpds(check_isotope_ratio=False)


def test_ratio_check_and_order_rule_together():
    from khipu.parameters import KhipuParameters
    from khipu.utils import _abundance
    khipus, _ = peaklist_to_khipu_list(_yeast_neg_peaks(), **KhipuParameters(
        mode='neg', workflow='regular', check_isotope_ratio=True, verbose=False).to_kwargs())
    worst, pairs = 0, 0
    for KP in khipus:
        series = {}
        for f, (iso, adduct) in KP.feature_map.items():
            n = count_13C(iso)
            if n is not None and ',' not in adduct:
                series.setdefault(adduct, {})[n] = _abundance(KP.feature_dict[f])
        for by_n in series.values():
            for n in by_n:
                if n > 0:
                    assert n - 1 in by_n                     # order rule: no gaps
                    worst = max(worst, by_n[n] / by_n[n - 1])
                    pairs += 1
    assert pairs > 500 and worst < 0.8                       # ratio range (0, 0.8), rule < 1


def test_parameters_drop_ratio_check_for_tracing(caplog):
    import logging
    from khipu.parameters import KhipuParameters
    with caplog.at_level(logging.WARNING, logger='khipu'):
        p = KhipuParameters(workflow='tracing', check_isotope_ratio=True)
    assert p.check_isotope_ratio is False and caplog.records
    assert KhipuParameters(workflow='regular', check_isotope_ratio=True).check_isotope_ratio is True


def test_cli_ratio_ignored_for_tracing(tmp_path):
    import json, os, subprocess, sys
    from conftest import REPO, TESTDATA
    env = {**os.environ, 'PYTHONPATH': REPO, 'PYTHONHASHSEED': '0'}
    base = [sys.executable, '-m', 'khipu.main', '-i', os.path.join(TESTDATA, 'yeast_neg.tsv'),
            '-m', 'neg', '-e', '6', '--workflow', 'tracing']
    r = subprocess.run([*base, '--ratio', '-o', 'with'], cwd=tmp_path, env=env, capture_output=True, text=True)
    r2 = subprocess.run([*base, '-o', 'without'], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode == 0 and r2.returncode == 0, (r.stderr, r2.stderr)
    assert 'Warning: --ratio is only used in the regular workflow; ignored for tracing' in r.stdout
    read = lambda n: json.loads((tmp_path / (n + '.json')).read_text())
    assert read('with') == read('without')
