'''
Typed ion patterns and KhipuParameters (khipu 3).
'''
import inspect
import json
import logging
import os
import subprocess
import sys

import pytest

from conftest import REPO, TESTDATA
from khipu import ion_patterns
from khipu.epdsConstructor import epdsConstructor
from khipu.extended import export_empCpd_khipu_list, peaklist_to_khipu_list
from khipu.ion_patterns import AdductPattern, IsotopePattern
from khipu.parameters import KhipuParameters
from khipu.utils import read_features_from_text

YEAST_NEG = os.path.join(TESTDATA, 'yeast_neg.tsv')


def _yeast_neg():
    with open(YEAST_NEG) as f:
        return read_features_from_text(f.read(), intensity_cols=(3, 6), verbose=False)


# ---- typed patterns -----------------------------------------------------------------

def test_builtin_patterns_are_typed_tuples():
    p = ion_patterns.isotope_search_patterns[0]
    assert isinstance(p, IsotopePattern) and isinstance(p, tuple)
    assert p == (1.003355, '13C/12C', (0, 0.8))
    assert (p.mz_diff, p.name, p.ratio_range) == (1.003355, '13C/12C', (0, 0.8))
    assert p[:2] == (1.003355, '13C/12C')
    a = ion_patterns.adduct_search_patterns[0]
    assert isinstance(a, AdductPattern) and a == (21.9820, 'Na/H')
    assert json.dumps(a) == '[21.982, "Na/H"]'
    assert all(isinstance(x, AdductPattern) for x in ion_patterns.extended_adducts)
    assert ion_patterns.adduct_search_patterns is ion_patterns.adduct_search_patterns_pos


def test_isotope_pattern_without_ratio_with_ratio_check():
    '''IsotopePattern(mz, name) has ratio_range=None: the ratio check is skipped for it.'''
    pats = [IsotopePattern(1.003355, '13C/12C')]
    feats = [{'id': 'F1', 'mz': 181.0707, 'rtime': 100.0, 'representative_intensity': 1e6},
             {'id': 'F2', 'mz': 182.0741, 'rtime': 100.0, 'representative_intensity': 5e6}]
    kl, _ = peaklist_to_khipu_list(feats, isotope_search_patterns=pats,
                                   check_isotope_ratio=True, charges=[1], verbose=False)
    assert [sorted(k.nodes_to_use) for k in kl] == [['F1', 'F2']]


# ---- KhipuParameters ----------------------------------------------------------------

def test_defaults_match_peaklist_to_khipu_list():
    defaults = {k: v.default for k, v in
                inspect.signature(peaklist_to_khipu_list).parameters.items() if k != 'peaklist'}
    assert KhipuParameters().to_kwargs() == defaults


def test_mode_selects_adducts():
    assert KhipuParameters(mode='neg').adduct_search_patterns == ion_patterns.adduct_search_patterns_neg
    assert KhipuParameters(mode='pos').adduct_search_patterns == ion_patterns.adduct_search_patterns
    custom = [(21.9820, 'Na/H')]
    assert KhipuParameters(mode='neg', adduct_search_patterns=custom).adduct_search_patterns == custom


def test_defaults_are_copies():
    p = KhipuParameters()
    p.isotope_search_patterns.append((9.9, 'X'))
    p.charges.append(4)
    assert (9.9, 'X') not in ion_patterns.isotope_search_patterns
    assert KhipuParameters().charges == [1, 2, 3]


@pytest.mark.parametrize('kw', [
    {'mode': 'negative'}, {'mz_tolerance_ppm': 0}, {'rt_tolerance': -1},
    {'charges': []}, {'charges': [0]}, {'charges': [1.5]},
    {'adduct_search_patterns': [(1.0,)]}, {'isotope_search_patterns': [(1.0, 2.0)]},
])
def test_invalid_parameters(kw):
    with pytest.raises(ValueError):
        KhipuParameters(**kw)


def test_to_dict_is_json_serializable():
    d = KhipuParameters(mode='neg').to_dict()
    assert json.loads(json.dumps(d))['mode'] == 'neg'


def test_same_results_as_explicit_arguments():
    explicit = peaklist_to_khipu_list(
        _yeast_neg(), adduct_search_patterns=ion_patterns.adduct_search_patterns_neg,
        mode='neg', verbose=False)[0]
    via_params = peaklist_to_khipu_list(
        _yeast_neg(), **KhipuParameters(mode='neg', verbose=False).to_kwargs())[0]
    assert export_empCpd_khipu_list(explicit) == export_empCpd_khipu_list(via_params)


def test_epds_constructor_with_parameters():
    params = KhipuParameters(mode='neg', verbose=False)
    d = epdsConstructor(_yeast_neg(), mode=params.mode).peaks_to_epdDict(
        **params.to_kwargs(include_mode=False))
    assert len(d) > 900


# ---- mode / adduct mismatch -------------------------------------------------------------

def test_warns_on_neg_mode_with_default_adducts(caplog):
    feats = _yeast_neg()[:50]
    with caplog.at_level(logging.WARNING, logger='khipu'):
        peaklist_to_khipu_list(feats, mode='neg', verbose=False)
    assert any('positive-mode adduct_search_patterns' in r.getMessage() for r in caplog.records)
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger='khipu'):
        peaklist_to_khipu_list(feats, **KhipuParameters(mode='neg', verbose=False).to_kwargs())
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_cli_rejects_unknown_mode(tmp_path):
    env = {**os.environ, 'PYTHONPATH': REPO}
    r = subprocess.run([sys.executable, '-m', 'khipu.main', '-i', YEAST_NEG, '-m', 'negative'],
                       cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode != 0 and "invalid choice: 'negative'" in r.stderr
