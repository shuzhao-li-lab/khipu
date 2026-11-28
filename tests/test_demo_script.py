'''
Smoke tests: the `python -m khipu.test` demo (offline), diagnostics, and plotting.
'''
import os

import pytest

matplotlib = pytest.importorskip('matplotlib')     # optional: extra "plot"
matplotlib.use('Agg')

import khipu.test as demo
from khipu.extended import khipu_diagnosis, peaklist_to_khipu_list, export_empCpd_khipu_list
from khipu.plot import plot_json_khipu
from khipu.utils import read_features_from_text

from conftest import TESTDATA

ECOLI = os.path.join(TESTDATA, 'ecoli_pos.tsv')


def _local_peaklist(url=None):
    with open(ECOLI) as f:
        return read_features_from_text(f.read(), intensity_cols=(3, 9))


@pytest.fixture
def offline_demo(monkeypatch, tmp_path):
    monkeypatch.setattr(demo, 'get_peaklist_from_url', _local_peaklist)
    monkeypatch.chdir(tmp_path)     # demo writes JSON files and khipu.log to cwd
    return tmp_path


def test_demo_test1(offline_demo):
    demo.test1()
    assert (offline_demo / 'khipu_test_empricalCompounds.json').exists()


def test_demo_test2(offline_demo):
    demo.test2()
    assert (offline_demo / 'khipu_test2.json').exists()


def test_plots(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    khipu_list, _ = peaklist_to_khipu_list(_local_peaklist())
    KP = max(khipu_list, key=lambda k: len(k.feature_map))
    KP.plot_khipu_diagram(savepdf=str(tmp_path / 'kp.pdf'))
    KP.plot_khipu_diagram(savepdf=str(tmp_path / 'kp_full.pdf'), only_occupied=False)
    E = export_empCpd_khipu_list([KP])[0]
    plot_json_khipu(E, savepdf=str(tmp_path / 'kp_json.pdf'))
    plot_json_khipu(E, savepdf=str(tmp_path / 'kp_json_full.pdf'), only_occupied=False)
    for name in ['kp.pdf', 'kp_full.pdf', 'kp_json.pdf', 'kp_json_full.pdf']:
        assert (tmp_path / name).stat().st_size > 0


def test_snap_features_to_grid_by_best_mz():
    '''Fixed in v3: used np.str, removed in NumPy 1.24.'''
    KP = khipu_diagnosis(None)
    KP.isotope_index, KP.adduct_index = ['M0', '13C/12C'], ['M+H+', 'Na/H']
    KP.sorted_mz_peak_ids = [(100.0, 'F1'), (101.0034, 'F2'), (122.0, 'F3')]
    grid = KP.snap_features_to_grid_by_best_mz([[100.0, 101.003355], [122.0, 123.003355]])
    assert grid.loc['M0', 'M+H+'] == 'F1'
    assert grid.loc['13C/12C', 'M+H+'] == 'F2'
    assert grid.loc['M0', 'Na/H'] == 'F3'
    assert grid.loc['13C/12C', 'Na/H'] == ''
