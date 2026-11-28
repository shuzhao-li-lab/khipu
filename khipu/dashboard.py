'''
Khipu dashboard: browse khipugrams of khipu results in a web browser.

    khipu --viz results.json

The dashboard libraries are optional: pip install "khipu-metabolomics[viz]" (panel, bokeh).
Khipugrams are drawn with Bokeh (JavaScript in the browser: hover for feature details,
zoom, pan); the layout is the same as the matplotlib khipugram (khipu.plot).
'''
import html

import pandas as pd
import panel as pn
from bokeh.models import ColumnDataSource, HoverTool, Range1d
from bokeh.plotting import figure

from .khipugram import (feature_intensity, khipugram_layout, marker_area, read_khipu_json,
                        search_khipus)

# Panel 2 renames widget `name` to `label` and Button `button_type` to `color`;
# use whichever the installed Panel supports (panel >= 1.0).
_LABEL = 'label' if 'label' in pn.widgets.TextInput.param else 'name'
_COLOR = 'color' if 'color' in pn.widgets.Button.param else 'button_type'


def _labeled(widget, label, **kwargs):
    return widget(**{_LABEL: label}, **kwargs)


SEARCH_OPTIONS = {'Neutral mass': 'neutral_mass', 'Formula': 'formula', 'Feature m/z': 'mz'}
FEATURE_COLUMNS = ['id', 'mz', 'rtime', 'isotope', 'modification', 'ion_relation', 'intensity']


def khipugram_figure(empCpd, width=760, height=None, only_occupied=True):
    '''Interactive (Bokeh) khipugram of one empCpd: adducts as columns, isotopologues as
    rows (M0 on top), features as circles sized by log intensity, hover for details.
    only_occupied : show only rows and columns with at least one feature (default).'''
    layout = khipugram_layout(empCpd, only_occupied=only_occupied)
    isotopes, labels, points = layout['isotopes'], layout['labels'], layout['points']
    n_rows, n_cols = max(len(isotopes), 1), max(len(labels), 1)
    height = height or max(260, 70 + 34 * n_rows)

    p = figure(width=width, height=height, tools='pan,wheel_zoom,box_zoom,reset,save',
               x_range=Range1d(-0.7, n_cols - 0.3), y_range=Range1d(n_rows - 0.4, -0.8),
               toolbar_location='above', title=str(empCpd.get('interim_id', '')))
    # strings of the khipu: one dashed line per adduct; the M0 row is the main cord
    p.segment(x0=list(range(n_cols)), y0=[0] * n_cols, x1=list(range(n_cols)),
              y1=[n_rows - 1] * n_cols, line_dash='dashed', line_color='#8a8a8a', line_width=1)
    if 'M0' in isotopes:                    # main cord on the M0 row
        m0 = isotopes.index('M0')
        p.line([-0.7, n_cols - 0.3], [m0, m0], line_color='black', line_alpha=0.3, line_width=3)
    grid_x = [x for x in range(n_cols) for _ in range(n_rows)]
    grid_y = [y for _ in range(n_cols) for y in range(n_rows)]
    p.scatter(grid_x, grid_y, size=3, color='#b0b0b0', alpha=0.6)

    source = ColumnDataSource({
        'x': [pt['x'] for pt in points],
        'y': [pt['y'] for pt in points],
        'size': [max(4.0, 2.6 * marker_area(pt['intensity']) ** 0.5) for pt in points],
        'id': [pt['id'] for pt in points],
        'mz': [pt['mz'] for pt in points],
        'rtime': [pt['rtime'] for pt in points],
        'intensity': [pt['intensity'] for pt in points],
        'ion_relation': [pt['ion_relation'] for pt in points],
    })
    features = p.scatter('x', 'y', size='size', source=source, color='crimson', alpha=0.75,
                         line_color='darkred')
    p.add_tools(HoverTool(renderers=[features], tooltips=[
        ('feature', '@id'), ('m/z', '@mz{0.0000}'), ('rtime', '@rtime{0.00}'),
        ('intensity', '@intensity{0,0}'), ('ion', '@ion_relation')]))

    p.xaxis.ticker = list(range(n_cols))
    p.xaxis.major_label_overrides = {i: label for i, label in enumerate(labels)}
    p.xaxis.major_label_orientation = 0.9
    p.yaxis.ticker = list(range(n_rows))
    p.yaxis.major_label_overrides = {i: name for i, name in enumerate(isotopes)}
    p.xgrid.visible = p.ygrid.visible = False
    p.outline_line_color = None
    return p


def _summary_html(empCpd, number, total):
    layout = khipugram_layout(empCpd)
    mass = empCpd.get('neutral_formula_mass')
    rows = [
        ('Khipu', f"{number} of {total}"),
        ('ID', empCpd.get('interim_id', '')),
        ('Neutral mass', f"{mass:.5f}" if isinstance(mass, (int, float)) else ''),
        ('Formula', empCpd.get('neutral_formula') or ''),
        ('Features', f"{len(layout['points'])} on the grid"
                     + (f", {len(layout['undetermined'])} undetermined" if layout['undetermined'] else '')),
        ('Charge', (empCpd.get('khipugram') or {}).get('charge', '')),
    ]
    cells = ''.join(f"<tr><th style='text-align:left;padding-right:1em'>{html.escape(str(k))}</th>"
                    f"<td>{html.escape(str(v))}</td></tr>" for k, v in rows)
    return f"<table>{cells}</table>"


def _features_frame(empCpd):
    rows = []
    for p in empCpd.get('MS1_pseudo_Spectra', []):
        rows.append({'id': p.get('id'), 'mz': p.get('mz'), 'rtime': p.get('rtime'),
                     'isotope': p.get('isotope', ''), 'modification': p.get('modification', ''),
                     'ion_relation': p.get('ion_relation', ''), 'intensity': feature_intensity(p)})
    return pd.DataFrame(rows, columns=FEATURE_COLUMNS)


def build_dashboard(empCpds, title='khipu results'):
    '''Panel app for a list of empCpds (khipu results). Returns a Panel template.'''
    pn.extension('tabulator', sizing_mode='stretch_width')
    total = len(empCpds)
    last = max(total - 1, 0)

    player = _labeled(pn.widgets.Player, 'Khipu', start=0, end=last, value=0, step=1,
                               loop_policy='loop', interval=1500, show_value=False, width=420)
    goto = _labeled(pn.widgets.IntInput, 'Go to khipu number', value=1 if total else 0,
                               start=1 if total else 0, end=max(total, 1), width=160)

    def _player_to_goto(event):
        if goto.value != event.new + 1:
            goto.value = event.new + 1

    def _goto_to_player(event):
        if event.new is not None and 1 <= event.new <= total and player.value != event.new - 1:
            player.value = event.new - 1

    player.param.watch(_player_to_goto, 'value')
    goto.param.watch(_goto_to_player, 'value')

    # ---- search
    search_by = _labeled(pn.widgets.Select, 'Search by', options=SEARCH_OPTIONS, value='neutral_mass')
    query = _labeled(pn.widgets.TextInput, 'Query', placeholder='e.g. 180.0634, C6H12O6 or 181.0707')
    ppm = _labeled(pn.widgets.FloatInput, 'Tolerance (ppm)', value=5.0, start=0.0, step=1.0)
    search_button = _labeled(pn.widgets.Button, 'Search', **{_COLOR: 'primary'})
    message = pn.pane.Markdown('', sizing_mode='stretch_width')
    results = pn.widgets.Tabulator(
        pd.DataFrame(columns=['number', 'interim_id', 'neutral_formula_mass', 'match', 'ppm']),
        show_index=False, disabled=True, height=320, pagination=None,
        selectable=False, sizing_mode='stretch_width')

    def _search(event=None):
        if not query.value.strip():
            message.object = 'Enter a query.'
            return
        try:
            hits = search_khipus(empCpds, query.value, by=search_by.value, ppm=ppm.value)
        except ValueError as e:
            message.object = f'**{html.escape(str(e))}**'
            return
        frame = pd.DataFrame(hits, columns=['index', 'interim_id', 'neutral_formula_mass', 'match', 'ppm'])
        frame.insert(0, 'number', frame.pop('index') + 1)
        results.value = frame
        message.object = (f'{len(hits)} khipu(s) found; click a row to show it.' if hits
                          else 'No khipu found.')
        if hits:
            player.value = hits[0]['index']

    def _open_result(event):
        frame = results.value
        if event.row is not None and 0 <= event.row < len(frame):
            player.value = int(frame.iloc[event.row]['number']) - 1

    search_button.on_click(_search)
    if 'enter_pressed' in query.param:          # Enter in the query box (panel >= 1.4)
        query.param.watch(lambda event: _search(), 'enter_pressed')
    results.on_click(_open_result)

    # ---- khipu view
    def _view(index):
        if not total:
            return pn.pane.Markdown('No khipus in this file.')
        E = empCpds[index]
        return pn.Column(
            pn.pane.HTML(_summary_html(E, index + 1, total)),
            pn.pane.Bokeh(khipugram_figure(E), sizing_mode='fixed'),
            pn.pane.Markdown('**Features**'),
            pn.widgets.Tabulator(_features_frame(E), show_index=False, disabled=True,
                                 pagination=None, sizing_mode='stretch_width'),
        )

    sidebar = [pn.pane.Markdown('### Search khipus'), search_by, query, ppm, search_button,
               message, results]
    main = [pn.Row(player, goto, sizing_mode='stretch_width'), pn.bind(_view, player.param.value)]
    return pn.template.FastListTemplate(site='Khipu Dashboard', title=title,
                                        sidebar=sidebar, main=main, sidebar_width=420)


def dashboard(path, port=0, show=True):
    '''Serve the dashboard for a khipu results JSON file; open it in a web browser.'''
    import os
    empCpds = read_khipu_json(path)
    title = f"{os.path.basename(path)} ({len(empCpds)} khipus)"
    print("//*Khipu dashboard*//   Press Control-C to exit.")
    pn.serve(lambda: build_dashboard(empCpds, title=title), port=port, show=show,
             title='Khipu Dashboard')
