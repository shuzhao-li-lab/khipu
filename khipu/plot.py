'''
Khipugrams with matplotlib, an optional dependency: pip install "khipu-metabolomics[plot]".
For interactive khipugrams in a browser, see khipu.dashboard (`khipu --viz results.json`).
'''
import numpy as np


def _pyplot():
    '''Import matplotlib.pyplot on first use, so importing khipu does not load a GUI backend.
    matplotlib is optional; ImportError with an install hint if it is missing.'''
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:
        raise ImportError(
            "khipugram plots need matplotlib, which is optional for khipu. "
            'Install it with: pip install "khipu-metabolomics[plot]"'
        ) from e
    return plt


def plot_khipugram(df, savepdf='', relabel={}, only_occupied=True):
    '''Plot the khipu grid as diagram.
    df = KP.get_khipu_intensities()
    The trunk labels are updated here but not in KP instances, because
    we use the search adduct tables to index m/z distances to M+H+,
    and it's easier to keep the names consistent with the input tables.  
    only_occupied : show only rows and columns with at least one feature (default);
    False shows the full search grid.
    '''
    trunk_labels = list(df.columns)
    _base = trunk_labels[0]
    trunk_labels = [_base] + [_base+","+x for x in trunk_labels[1:]]
    if only_occupied:
        occupied = df.fillna(0) > 0
        rows, cols = occupied.any(axis=1), occupied.any(axis=0)
        trunk_labels = [x for x, keep in zip(trunk_labels, cols) if keep]
        df = df.loc[rows, cols]
    _M, _N = df.shape
    zdata = []
    for ii in range(_M):
        for jj in range(_N):
            zdata.append((jj, ii, df.iloc[ii, jj]))

    X = [d[0] for d in zdata]
    Y = [d[1] for d in zdata]
    S = [(np.log10(d[2]+1))**2 for d in zdata]

    if relabel:
        trunk_labels = [relabel.get(x, x) for x in trunk_labels]

    plt = _pyplot()
    fig, ax = plt.subplots()
    for jj in range(_N):
        ax.text(jj, -1, trunk_labels[jj], rotation=60)
        ax.plot([jj]*_M, range(_M), marker='o', linestyle='--', markersize=0.1)

    if 'M0' in list(df.index):          # main cord on the M0 row
        m0 = list(df.index).index('M0')
        ax.plot([-1, _N+1], [m0, m0], linestyle='-', linewidth=2, color='k', alpha=0.3)
    ax.scatter(X, Y, c='red', s=S, alpha=0.8)
    for ii in range(_M):
        ax.text(_N+1.6, ii, df.index[ii])

    ax.margins(0.2)
    ax.set_axis_off()
    ax.invert_yaxis()
    fig.tight_layout()
    if savepdf:
        plt.savefig(savepdf)
    else:
        plt.show()


def plot_json_khipu(jkp, figsize=(8,5), savepdf='', relabel={}, only_occupied=True):
    '''Plot the khipu from JSON dict (an empCpd from khipu results) as diagram.
    The grid order comes from jkp['khipugram'] (khipu >= 3), else it is inferred from
    the features (see khipugram.khipugram_layout).
    only_occupied : show only rows and columns with at least one feature (default).
    '''
    from .khipugram import khipugram_layout
    layout = khipugram_layout(jkp, only_occupied=only_occupied)
    isoList, adductList = layout['isotopes'], layout['adducts']
    _M, _N = len(isoList), len(adductList)
    itens = {(pt['y'], pt['x']): pt['intensity'] for pt in layout['points']}
    zdata = []
    for ii in range(_M):
        for jj in range(_N):
            zdata.append((jj, ii, itens.get((ii, jj), 1)))

    X = [d[0] for d in zdata]
    Y = [d[1] for d in zdata]
    S = [(np.log10(d[2]+1))**2 for d in zdata]

    trunk_labels = layout['labels']
    if relabel:
        trunk_labels = [relabel.get(x, x) for x in trunk_labels]

    plt = _pyplot()
    fig, ax = plt.subplots(figsize=figsize)
    for jj in range(_N):
        ax.text(jj, -1, trunk_labels[jj], rotation=60)
        ax.plot([jj]*_M, range(_M), marker='o', linestyle='--', markersize=0.1)

    if 'M0' in isoList:                 # main cord on the M0 row
        m0 = isoList.index('M0')
        ax.plot([-1, _N+1], [m0, m0], linestyle='-', linewidth=2, color='k', alpha=0.3)
    ax.scatter(X, Y, c='red', s=S, alpha=0.8)
    for ii in range(_M):
        ax.text(_N+1.6, ii, isoList[ii])

    ax.margins(0.2)
    ax.set_axis_off()
    ax.invert_yaxis()
    fig.tight_layout()
    if savepdf:
        plt.savefig(savepdf)
    else:
        plt.show()
