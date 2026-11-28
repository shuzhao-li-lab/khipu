'''
Command line, logging and console output (khipu 3 changes), plus star-import namespaces.
'''
import argparse
import json
import logging
import os
import subprocess
import sys

import pytest

from conftest import REPO, TESTDATA
from khipu.epdsConstructor import epdsConstructor
from khipu.extended import peaklist_to_khipu_list
from khipu.main import _str2bool
from khipu.utils import (compute_multicharged_patterns, compute_multichaged_patterns,
                         extended_adducts, get_isotope_pattern_name, isotope_search_patterns,
                         adduct_search_patterns, read_features_from_text)

ECOLI = os.path.join(TESTDATA, 'ecoli_pos.tsv')


def _ecoli(verbose=True):
    with open(ECOLI) as f:
        return read_features_from_text(f.read(), intensity_cols=(3, 9), verbose=verbose)


def _cli(args, cwd):
    env = {**os.environ, 'PYTHONPATH': REPO, 'PYTHONHASHSEED': '0'}
    return subprocess.run([sys.executable, '-m', 'khipu.main', *args], cwd=cwd, env=env,
                          capture_output=True, text=True)


def test_library_does_not_write_log_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    peaklist_to_khipu_list(_ecoli(verbose=False), verbose=False)
    assert not (tmp_path / 'khipu.log').exists()


def test_verbose_false_is_silent(capsys):
    peaks = _ecoli(verbose=False)
    peaklist_to_khipu_list(peaks, verbose=False)
    epdsConstructor(_ecoli(verbose=False)).peaks_to_epdDict(
        isotope_search_patterns, adduct_search_patterns, extended_adducts, 5,
        has_parent_masstrack=False, verbose=False)
    assert capsys.readouterr().out == ''


def test_verbose_default_prints_progress(capsys):
    '''asari relies on the default console output staying the same.'''
    peaklist_to_khipu_list(_ecoli())
    out = capsys.readouterr().out
    assert 'Read 3602 feature lines' in out
    assert 'Multiple charges considered: [1, 2, 3]' in out
    assert 'Khipu search grid: ' in out


def test_diagnostics_go_to_logger(caplog):
    with caplog.at_level(logging.INFO, logger='khipu'):
        assert get_isotope_pattern_name(0.5, isotope_search_patterns) == 'Unknown'
    assert any(r.name == 'khipu.utils' and 'no match in isotope_pattern' in r.getMessage()
               for r in caplog.records)


def test_multicharged_alias():
    assert compute_multicharged_patterns is compute_multichaged_patterns


@pytest.mark.parametrize('value,expected', [
    ('true', True), ('True', True), ('1', True), ('yes', True),
    ('false', False), ('False', False), ('0', False), ('no', False),
])
def test_ratio_flag_values(value, expected):
    assert _str2bool(value) is expected


def test_ratio_flag_rejects_garbage():
    with pytest.raises(argparse.ArgumentTypeError):
        _str2bool('maybe')


def test_cli_ratio_check_without_height_column(tmp_path):
    '''`--ratio` used to raise KeyError: 'height' on plain feature tables. Regular workflow.'''
    from khipu.model import count_13C
    yeast_neg = os.path.join(TESTDATA, 'yeast_neg.tsv')
    common = ['-i', yeast_neg, '-m', 'neg', '-e', '6', '--workflow', 'regular']
    r = _cli([*common, '--ratio', '-o', 'with_ratio'], tmp_path)
    assert r.returncode == 0, r.stderr
    r2 = _cli([*common, '--ratio', 'false', '-o', 'no_ratio'], tmp_path)
    assert r2.returncode == 0, r2.stderr

    def max_adjacent_ratio(empCpds):
        worst = 0
        for E in empCpds:
            series = {}
            for p in E['MS1_pseudo_Spectra']:
                n = count_13C(p.get('isotope', ''))
                if n is not None and ',' not in p.get('modification', ','):
                    series.setdefault(p['modification'], {})[n] = p['representative_intensity']
            for s in series.values():
                worst = max([worst] + [s[n] / s[n - 1] for n in s if n > 0])
        return worst
    with_ratio = json.loads((tmp_path / 'with_ratio.json').read_text())
    no_ratio = json.loads((tmp_path / 'no_ratio.json').read_text())
    assert with_ratio != no_ratio
    assert max_adjacent_ratio(with_ratio) < 0.8 <= max_adjacent_ratio(no_ratio) < 1


def test_cli_writes_log_file(tmp_path):
    r = _cli(['-i', ECOLI, '-s', '3', '-e', '9', '-o', 'out'], tmp_path)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / 'khipu.log').exists()
    r = _cli(['-i', ECOLI, '-s', '3', '-e', '9', '-o', 'out2', '--log', 'custom.log'], tmp_path)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / 'custom.log').exists()


@pytest.mark.parametrize('modname,expected', [
    ('khipu.utils', {'np', 'pd', 'nx', 'json', 'PROTON', 'adduct_search_patterns',
                     'build_centurion_tree', 'peaks_to_networks'}),
    ('khipu.model', {'np', 'pd', 'nx', 'treelib', 'curve_fit', 'Weavor', 'Khipu',
                     'make_peak_dict', 'isotope_search_patterns'}),
    ('khipu.extended', {'np', 'pd', 'nx', 'json', 'treelib', 'logging', 'Weavor', 'Khipu',
                        'khipu_diagnosis', 'peaklist_to_khipu_list', 'PROTON',
                        'build_centurion_tree', 'curve_fit', 'plot_khipugram'}),
    ('khipu.epdsConstructor', {'np', 'pd', 'epdsConstructor', 'peaklist_to_khipu_list'}),
])
def test_star_import_namespaces(modname, expected):
    '''Notebooks use `from khipu.extended import *` and then np, pd, Weavor, ...'''
    ns = {}
    exec(f'from {modname} import *', ns)
    assert expected <= set(ns), sorted(expected - set(ns))
