'''
Khipugram layout and search (khipu.khipugram, no optional dependencies), and the
dashboard (khipu.dashboard, extra "viz") and matplotlib plots (extra "plot") when installed.
'''
import json
import os
import sys

import pytest

from conftest import TESTDATA
from khipu.extended import export_empCpd_khipu_list, peaklist_to_khipu_list
from khipu.khipugram import (annotated_formulas, khipugram_layout, read_khipu_json,
                             search_khipus)
from khipu.parameters import KhipuParameters
from khipu.utils import read_features_from_text


@pytest.fixture(scope='module')
def ecoli_empcpds():
    with open(os.path.join(TESTDATA, 'ecoli_pos.tsv')) as f:
        peaks = read_features_from_text(f.read(), intensity_cols=(3, 9), verbose=False)
    khipus, _ = peaklist_to_khipu_list(peaks, **KhipuParameters(workflow='tracing', verbose=False).to_kwargs())
    return json.loads(json.dumps(export_empCpd_khipu_list(khipus)))       # as read from a file


def _feature(fid, mz, iso, mod, intensity):
    return {'id': fid, 'mz': mz, 'rtime': 100.0, 'isotope': iso, 'modification': mod,
            'ion_relation': f'{iso},{mod}', 'representative_intensity': intensity}


def _old_style_empcpd():
    '''khipu <= 2 JSON: no 'khipugram' axes.'''
    return {'interim_id': 'kp1_180.0634', 'neutral_formula_mass': 180.06339, 'neutral_formula': None,
            'identity': [], 'MS1_pseudo_Spectra': [
                _feature('A', 203.05, 'M0', 'Na/H', 5e5),
                _feature('B', 191.10, '13C/12C*10', 'M+H+', 1e3),
                _feature('C', 183.08, '13C/12C*2', 'M+H+', 1e4),
                _feature('D', 181.07, 'M0', 'M+H+', 1e6),
                _feature('E', 163.06, 'M0', 'M+H+,H2O', 2e5),
                {'id': 'U', 'mz': 300.0, 'rtime': 100.0, 'ion_relation': 'undetermined'}]}


# ---- layout ---------------------------------------------------------------------------

def test_layout_uses_exported_axes(ecoli_empcpds):
    for E in ecoli_empcpds:
        axes = E['khipugram']
        full, layout = khipugram_layout(E, only_occupied=False), khipugram_layout(E)
        assert full['isotopes'] == axes['isotopes']
        for lay in (full, layout):
            assert [x for x in axes['isotopes'] if x in lay['isotopes']] == lay['isotopes']
            assert [a for a in axes['adducts'] if a in lay['adducts']] == lay['adducts']
            for pt in lay['points']:
                assert lay['isotopes'][pt['y']] == pt['isotope']
                assert lay['adducts'][pt['x']] == pt['modification']
            assert len(lay['points']) + len(lay['undetermined']) == len(E['MS1_pseudo_Spectra'])
        # default: every row and column has a feature
        assert {pt['y'] for pt in layout['points']} == set(range(len(layout['isotopes'])))
        assert {pt['x'] for pt in layout['points']} == set(range(len(layout['adducts'])))


def test_compact_layout_is_smaller(ecoli_empcpds):
    cells = lambda lay: len(lay['isotopes']) * len(lay['adducts'])
    full = sum(cells(khipugram_layout(E, only_occupied=False)) for E in ecoli_empcpds)
    compact = sum(cells(khipugram_layout(E)) for E in ecoli_empcpds)
    assert compact < full / 2


def test_layout_shows_extended_search_features(ecoli_empcpds):
    from khipu.khipugram import _is_extended
    extended = [pt for E in ecoli_empcpds for pt in khipugram_layout(E)['points']
                if _is_extended(pt['modification'])]
    assert len(extended) > 100                      # exported since khipu 3, shown on the grid
    assert all(pt['x'] > 0 for pt in extended)      # never the base column


def test_layout_infers_order_for_old_json():
    layout = khipugram_layout(_old_style_empcpd())
    assert layout['isotopes'] == ['M0', '13C/12C*2', '13C/12C*10']      # numeric, not by name
    assert layout['adducts'] == ['M+H+', 'Na/H', 'M+H+,H2O']            # base first, extended last
    assert layout['labels'] == ['M+H+', 'M+Na+', 'M+H+,H2O']
    assert [p['id'] for p in layout['undetermined']] == ['U']


def test_layout_shows_only_occupied_rows_and_columns():
    E = _old_style_empcpd()
    E['khipugram'] = {'isotopes': ['M0', '13C/12C', '13C/12C*2', '13C/12C*10'],
                      'adducts': ['M+H+', 'Na/H', 'K/H', 'M+H+,H2O', 'M+H+,CO2'], 'charge': 1}
    layout = khipugram_layout(E)
    assert layout['adducts'] == ['M+H+', 'Na/H', 'M+H+,H2O']
    assert layout['isotopes'] == ['M0', '13C/12C*2', '13C/12C*10']
    full = khipugram_layout(E, only_occupied=False)
    assert full['adducts'] == ['M+H+', 'Na/H', 'K/H', 'M+H+,H2O']      # empty extended CO2 hidden
    assert full['isotopes'] == ['M0', '13C/12C', '13C/12C*2', '13C/12C*10']


def test_labels_relative_to_base_when_base_column_hidden():
    E = {'interim_id': 'kp1', 'neutral_formula_mass': 180.06, 'MS1_pseudo_Spectra': [
            _feature('A', 203.05, 'M0', 'Na/H', 5e5), _feature('B', 204.05, '13C/12C', 'Na/H', 5e4)],
         'khipugram': {'isotopes': ['M0', '13C/12C'], 'adducts': ['M+H+', 'Na/H'], 'charge': 1}}
    layout = khipugram_layout(E)
    assert layout['adducts'] == ['Na/H'] and layout['labels'] == ['M+Na+']


def test_read_khipu_json(tmp_path, ecoli_empcpds):
    as_list, as_dict, bad = tmp_path / 'l.json', tmp_path / 'd.json', tmp_path / 'b.json'
    as_list.write_text(json.dumps(ecoli_empcpds[:3]))
    as_dict.write_text(json.dumps({E['interim_id']: E for E in ecoli_empcpds[:3]}))
    bad.write_text(json.dumps({'a': 1}))
    assert read_khipu_json(as_list) == ecoli_empcpds[:3] == read_khipu_json(as_dict)
    with pytest.raises(ValueError):
        read_khipu_json(bad)


# ---- search ---------------------------------------------------------------------------

def test_search_by_neutral_mass(ecoli_empcpds):
    E = ecoli_empcpds[10]
    hits = search_khipus(ecoli_empcpds, f"{E['neutral_formula_mass']:.4f}", 'neutral_mass', ppm=5)
    assert hits[0]['index'] == 10 and abs(hits[0]['ppm']) < 1
    assert all(abs(h['ppm']) <= 5 for h in hits)


def test_search_by_feature_mz(ecoli_empcpds):
    E = ecoli_empcpds[20]
    mz = E['MS1_pseudo_Spectra'][-1]['mz']
    hits = search_khipus(ecoli_empcpds, str(mz), 'mz', ppm=2)
    assert 20 in [h['index'] for h in hits]
    assert search_khipus(ecoli_empcpds, '9999.9', 'mz') == []


def test_search_by_formula():
    E1, E2 = _old_style_empcpd(), _old_style_empcpd()
    E2.update(interim_id='kp2_x', neutral_formula_mass=200.0, identity=['C6H12O6_180.063388'])
    E3 = dict(_old_style_empcpd(), interim_id='kp3_y', neutral_formula_mass=300.0)
    hits = search_khipus([E1, E2, E3], 'C6H12O6', 'formula', ppm=5)
    assert [h['interim_id'] for h in hits] == ['kp2_x', 'kp1_180.0634']  # annotated first, then by mass
    assert annotated_formulas(E2) == ['C6H12O6']


@pytest.mark.parametrize('query,by', [('abc', 'neutral_mass'), ('', 'mz'), ('Xx99', 'formula')])
def test_search_rejects_bad_queries(query, by):
    with pytest.raises(ValueError):
        search_khipus([_old_style_empcpd()], query, by)


# ---- optional: matplotlib -------------------------------------------------------------

def test_plot_without_matplotlib_explains_install(monkeypatch):
    from khipu.plot import plot_json_khipu
    monkeypatch.setitem(sys.modules, 'matplotlib.pyplot', None)
    with pytest.raises(ImportError, match=r'khipu-metabolomics\[plot\]'):
        plot_json_khipu(_old_style_empcpd())


# ---- optional: dashboard --------------------------------------------------------------

def test_cli_viz_without_libraries_explains_install(monkeypatch, tmp_path):
    from khipu.main import run_dashboard
    monkeypatch.setitem(sys.modules, 'khipu.dashboard', None)
    with pytest.raises(SystemExit, match=r'khipu-metabolomics\[viz\]'):
        run_dashboard(str(tmp_path / 'x.json'))


def test_khipugram_figure(ecoli_empcpds):
    pytest.importorskip('panel')
    from bokeh.models import HoverTool
    from khipu.dashboard import khipugram_figure
    E = max(ecoli_empcpds, key=lambda e: len(e['MS1_pseudo_Spectra']))
    layout = khipugram_layout(E)
    fig = khipugram_figure(E)
    sources = [r.data_source for r in fig.renderers if 'id' in r.data_source.data]
    assert len(sources) == 1 and sorted(sources[0].data['id']) == sorted(p['id'] for p in layout['points'])
    assert any(isinstance(t, HoverTool) for t in fig.tools)
    assert fig.xaxis[0].major_label_overrides == dict(enumerate(layout['labels']))
    assert fig.yaxis[0].major_label_overrides == dict(enumerate(layout['isotopes']))


def test_khipugram_figure_m0_cord(ecoli_empcpds):
    pytest.importorskip('panel')
    from khipu.dashboard import khipugram_figure
    no_m0 = {'interim_id': 'kp1', 'neutral_formula_mass': 180.06, 'MS1_pseudo_Spectra': [
                _feature('A', 182.07, '13C/12C', 'M+H+', 5e5), _feature('B', 183.08, '13C/12C*2', 'M+H+', 5e4)]}
    lines = lambda fig: [r for r in fig.renderers if type(r.glyph).__name__ == 'Line']
    assert lines(khipugram_figure(no_m0)) == []
    with_m0 = next(E for E in ecoli_empcpds if 'M0' in khipugram_layout(E)['isotopes'])
    assert len(lines(khipugram_figure(with_m0))) == 1


def test_build_dashboard(ecoli_empcpds):
    pn = pytest.importorskip('panel')
    from khipu.dashboard import build_dashboard
    app = build_dashboard(ecoli_empcpds, title='test')
    assert isinstance(app, pn.template.FastListTemplate)
    assert isinstance(build_dashboard([], title='empty'), pn.template.FastListTemplate)


def test_cli_viz_bad_file(tmp_path):
    pytest.importorskip('panel')
    from khipu.main import run_dashboard
    bad = tmp_path / 'bad.json'
    bad.write_text('{"a": 1}')
    with pytest.raises(SystemExit, match='Error'):
        run_dashboard(str(bad), show=False)
