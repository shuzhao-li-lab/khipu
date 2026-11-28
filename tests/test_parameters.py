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
    '''The library function keeps khipu 2 defaults: tracing isotope patterns, no workflow rules.
    KhipuParameters(workflow='tracing') reproduces them.'''
    defaults = {k: v.default for k, v in
                inspect.signature(peaklist_to_khipu_list).parameters.items() if k != 'peaklist'}
    assert defaults.pop('workflow') is None
    kw = KhipuParameters(workflow='tracing').to_kwargs()
    assert kw.pop('workflow') == 'tracing'
    assert kw == defaults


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
        _yeast_neg(), **KhipuParameters(mode='neg', verbose=False, workflow='tracing').to_kwargs())[0]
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


# ---- workflows (regular / tracing) ----------------------------------------------------

from khipu.parameters import (DEFAULT_WORKFLOW, WORKFLOWS, default_isotope_patterns,
                              normalize_workflow)


@pytest.mark.parametrize('name,expected', [
    ('regular', 'regular'), ('Regular', 'regular'), (' REGULAR ', 'regular'), ('natural', 'regular'),
    ('tracing', 'tracing'), ('Tracing', 'tracing'), ('labeled', 'tracing'), ('labelled', 'tracing'),
    ('isotope-labeling', None), ('bogus', None), ('', None),
])
def test_normalize_workflow(name, expected):
    assert normalize_workflow(name) == expected


def test_workflow_defaults():
    assert DEFAULT_WORKFLOW == 'regular' and set(WORKFLOWS) == {'regular', 'tracing'}
    assert KhipuParameters().workflow == 'regular'
    assert KhipuParameters().isotope_search_patterns == ion_patterns.isotope_search_patterns[:3]
    assert KhipuParameters(workflow='tracing').isotope_search_patterns == \
        ion_patterns.isotope_search_patterns
    assert KhipuParameters(workflow='Labeled').workflow == 'tracing'
    assert default_isotope_patterns('regular') == ion_patterns.isotope_search_patterns[:3]


def test_explicit_isotope_patterns_win_over_workflow():
    pats = ion_patterns.isotope_search_patterns_pos
    assert KhipuParameters(workflow='regular', isotope_search_patterns=pats).isotope_search_patterns == pats


def test_invalid_workflow():
    with pytest.raises(ValueError):
        KhipuParameters(workflow='bogus')
    with pytest.raises(ValueError):
        peaklist_to_khipu_list(_yeast_neg()[:20], workflow='bogus', verbose=False)


@pytest.mark.parametrize('workflow', [None, 'regular', 'tracing', 'Regular'])
def test_library_accepts_workflow(workflow):
    peaks = _yeast_neg()[:300]
    kw = dict(adduct_search_patterns=ion_patterns.adduct_search_patterns_neg, mode='neg', verbose=False)
    base = export_empCpd_khipu_list(peaklist_to_khipu_list(peaks, **kw)[0])
    with_wf = export_empCpd_khipu_list(peaklist_to_khipu_list(_yeast_neg()[:300], workflow=workflow, **kw)[0])
    if normalize_workflow(str(workflow)) != 'regular':
        assert with_wf == base      # no rules for None or tracing
    d = epdsConstructor(_yeast_neg()[:300], mode='neg').peaks_to_epdDict(
        ion_patterns.isotope_search_patterns, ion_patterns.adduct_search_patterns_neg,
        ion_patterns.extended_adducts, 5, has_parent_masstrack=False, verbose=False,
        workflow=workflow)
    assert len(d) == len(with_wf)


def _cli_json(args, tmp_path, name):
    env = {**os.environ, 'PYTHONPATH': REPO, 'PYTHONHASHSEED': '0'}
    r = subprocess.run([sys.executable, '-m', 'khipu.main', '-i', YEAST_NEG, '-m', 'neg', '-e', '6',
                        '-o', name, *args], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads((tmp_path / (name + '.json')).read_text()), r.stdout


def test_cli_default_is_regular(tmp_path):
    default, out = _cli_json([], tmp_path, 'default')
    regular, _ = _cli_json(['--workflow', 'regular'], tmp_path, 'regular')
    alias, _ = _cli_json(['-r'], tmp_path, 'alias')
    tracing, out_t = _cli_json(['--workflow', 'tracing'], tmp_path, 'tracing')
    assert default == regular == alias
    assert 'Workflow: regular' in out and 'Workflow: tracing' in out_t
    assert default != tracing


def test_khipu_annotate_with_khipu2_args(tmp_path, monkeypatch):
    """khipu_annotate(args) from code built for khipu <= 2 (no args.workflow) keeps its old
    meaning: -r/--regular for regular, else tracing patterns."""
    import argparse
    from khipu.extended import khipu_annotate
    monkeypatch.chdir(tmp_path)
    base = dict(mode='neg', ppm=5, rtol=2, input=YEAST_NEG, start=3, end=6, ratio=False)
    khipu_annotate(argparse.Namespace(**base, regular=False, output='old_default'))
    khipu_annotate(argparse.Namespace(**base, workflow='tracing', output='tracing'))
    khipu_annotate(argparse.Namespace(**base, regular=True, output='old_regular'))
    khipu_annotate(argparse.Namespace(**base, workflow='regular', output='regular'))
    read = lambda n: json.loads((tmp_path / (n + '.json')).read_text())
    assert read('old_default') == read('tracing')
    assert read('old_regular') == read('regular')


def test_cli_list_workflows():
    r = subprocess.run([sys.executable, '-m', 'khipu.main', '--list_workflows'],
                       env={**os.environ, 'PYTHONPATH': REPO}, capture_output=True, text=True)
    assert r.returncode == 0
    assert 'regular' in r.stdout and 'tracing' in r.stdout and 'Default workflow: regular' in r.stdout


@pytest.mark.parametrize('args,message', [
    (['--workflow', 'bogus'], "unknown workflow 'bogus'"),
    (['-r', '--workflow', 'tracing'], '-r/--regular conflicts with --workflow tracing'),
])
def test_cli_workflow_errors(args, message, tmp_path):
    r = subprocess.run([sys.executable, '-m', 'khipu.main', '-i', YEAST_NEG, *args], cwd=tmp_path,
                       env={**os.environ, 'PYTHONPATH': REPO}, capture_output=True, text=True)
    assert r.returncode == 2 and message in r.stderr

