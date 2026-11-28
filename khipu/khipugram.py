'''
Khipugram data from khipu JSON results (a list of empirical compounds), for visualization
and browsing. Plain Python: used by the dashboard (khipu.dashboard, extra "viz") and by
khipu.plot (matplotlib, extra "plot"), but needs neither.

A khipugram draws a khipu as a grid: adducts are columns (the trunk, M+H+ or M-H- first),
isotopologues are rows (M0 at the top), and each feature is a circle sized by intensity.
'''
import json
import math

from .ion_patterns import count_13C
from .utils import relabel_dict

BASE_IONS = ('M+H+', 'M-H-')
SEARCH_FIELDS = ('neutral_mass', 'formula', 'mz')


# ---- reading results ------------------------------------------------------------------

def read_khipu_json(path):
    '''Read khipu results: the JSON list of empirical compounds written by the khipu CLI
    (or export_empCpd_khipu_list), or a dict of them indexed by ID (epdsConstructor).
    Returns a list of empCpds.
    '''
    with open(path, encoding='utf-8') as f:
        data = json.load(f)
    if isinstance(data, dict):
        data = list(data.values())
    if not isinstance(data, list) or not all(isinstance(E, dict) and 'MS1_pseudo_Spectra' in E
                                             for E in data):
        raise ValueError(f"{path}: expected khipu results, a JSON list of empirical compounds "
                         "with 'MS1_pseudo_Spectra'")
    return data


def feature_intensity(feature):
    '''Intensity shown in khipugrams: representative_intensity, else height, else peak_area.'''
    for key in ('representative_intensity', 'height', 'peak_area'):
        value = feature.get(key)
        if isinstance(value, (int, float)) and not (isinstance(value, float) and math.isnan(value)):
            return float(value)
    return 0.0


# ---- grid layout ----------------------------------------------------------------------

def _is_extended(adduct):
    '''Column added by the extended search, e.g. 'M+H+,H2O' or 'Na/H,-CO2' (khipu_grid).'''
    return any('charged' not in part for part in adduct.split(',')[1:])


def _is_base(adduct):
    return adduct.split(',')[0].strip() in BASE_IONS and \
        all('charged' in part for part in adduct.split(',')[1:])


def _infer_axes(features):
    '''Row/column order for JSON without 'khipugram' (khipu <= 2): isotopes by number of
    13C atoms (other isotopes after); adducts with the base ion first, extended last.'''
    isotopes, adducts = [], []
    for p in features:
        if p['isotope'] not in isotopes:
            isotopes.append(p['isotope'])
        if p['modification'] not in adducts:
            adducts.append(p['modification'])

    def iso_key(name):
        n = count_13C(name)
        return (n is None, n if n is not None else 0, name)

    def adduct_key(name):
        extended = (not _is_base(name)) and name.split(',')[0].strip() in BASE_IONS
        return (0 if _is_base(name) else (2 if extended else 1), adducts.index(name))

    return sorted(isotopes, key=iso_key), sorted(adducts, key=adduct_key)


def adduct_label(adduct, base):
    '''Readable trunk label: base ion as is; others relative to it (e.g. 'M+H+,Na/H' ->
    'M+Na+' via utils.relabel_dict); extended-search columns already start with the base.'''
    if adduct == base or adduct.split(',')[0].strip() in BASE_IONS:
        label = adduct
    else:
        label = base + ',' + adduct
    return relabel_dict.get(label, label)


def khipugram_layout(empCpd, only_occupied=True):
    '''Grid layout of one empirical compound (khipu) for a khipugram.

    only_occupied : show only rows (isotopologues) and columns (adducts) that have at least
    one feature (default); False keeps the full search grid of the khipu.

    Returns
    -------
    layout : dict
        isotopes: row names, M0 first;
        adducts: column names, base ion first;
        labels: readable column labels;
        points: list of dicts, one per feature on the grid, with x (column index),
        y (row index), id, mz, rtime, intensity, isotope, modification, ion_relation;
        undetermined: features not on the grid (ion_relation 'undetermined').

    Column labels are relative to the base ion of the full grid (e.g. 'M+Na+'), also when
    that column is not shown. With only_occupied=False, extended-search columns without
    features are still left out: khipu < 3 did not export features found by the extended
    search, while its grid had columns for them.
    '''
    features = [p for p in empCpd.get('MS1_pseudo_Spectra', [])
                if 'isotope' in p and 'modification' in p]
    undetermined = [p for p in empCpd.get('MS1_pseudo_Spectra', [])
                    if not ('isotope' in p and 'modification' in p)]
    axes = empCpd.get('khipugram')
    if axes and axes.get('isotopes') and axes.get('adducts'):
        isotopes, adducts = list(axes['isotopes']), list(axes['adducts'])
        for p in features:                      # robustness: names missing from the axes
            if p['isotope'] not in isotopes:
                isotopes.append(p['isotope'])
            if p['modification'] not in adducts:
                adducts.append(p['modification'])
    else:
        isotopes, adducts = _infer_axes(features)

    base = adducts[0] if adducts else ''
    used_adducts = {p['modification'] for p in features}
    if only_occupied:
        used_isotopes = {p['isotope'] for p in features}
        isotopes = [x for x in isotopes if x in used_isotopes]
        adducts = [a for a in adducts if a in used_adducts]
    else:
        adducts = [a for a in adducts if a in used_adducts or not _is_extended(a)]
    points = []
    for p in features:
        points.append({
            'x': adducts.index(p['modification']),
            'y': isotopes.index(p['isotope']),
            'id': str(p.get('id', '')),
            'mz': p.get('mz'),
            'rtime': p.get('rtime'),
            'intensity': feature_intensity(p),
            'isotope': p['isotope'],
            'modification': p['modification'],
            'ion_relation': p.get('ion_relation', ''),
        })
    return {
        'isotopes': isotopes,
        'adducts': adducts,
        'labels': [adduct_label(a, base) for a in adducts],
        'points': points,
        'undetermined': undetermined,
    }


def marker_area(intensity):
    '''Marker area as in the matplotlib khipugram: (log10(intensity + 1))**2.'''
    return math.log10(max(intensity, 0) + 1) ** 2


# ---- search ---------------------------------------------------------------------------

def _ppm(observed, expected):
    return (observed - expected) / expected * 1e6


def annotated_formulas(empCpd):
    '''Formulas assigned to an empCpd by annotation tools: neutral_formula, identity
    ('C6H12O6_180.063388' style) and list_matches entries.'''
    found = []
    if empCpd.get('neutral_formula'):
        found.append(str(empCpd['neutral_formula']))
    for x in empCpd.get('identity') or []:
        if isinstance(x, str):
            found.append(x.split('_')[0])
    for x in empCpd.get('list_matches') or []:
        if isinstance(x, (list, tuple)) and x and isinstance(x[0], str):
            found.append(x[0].split('_')[0])
    return found


def formula_mass(formula):
    '''Monoisotopic mass of a formula (mass2chem); ValueError if it cannot be parsed.'''
    from mass2chem.formula import calculate_formula_mass
    try:
        mass = calculate_formula_mass(formula.strip())
    except Exception as e:
        raise ValueError(f"cannot parse formula {formula!r}") from e
    if not mass:
        raise ValueError(f"cannot parse formula {formula!r}")
    return mass


def search_khipus(empCpds, query, by='neutral_mass', ppm=5):
    '''Search khipus.

    by : 'neutral_mass' (query is a mass), 'formula' (annotated formula, or neutral mass
    within ppm of the formula's monoisotopic mass) or 'mz' (a member feature within ppm).

    Returns a list of dicts {index, interim_id, neutral_formula_mass, match, ppm},
    best matches first. ValueError for an unparsable query.
    '''
    if by not in SEARCH_FIELDS:
        raise ValueError(f"by must be one of {SEARCH_FIELDS}, got {by!r}")
    query = str(query).strip()
    hits = []
    if by == 'formula':
        target = formula_mass(query)
        for i, E in enumerate(empCpds):
            mass = E.get('neutral_formula_mass')
            if query in annotated_formulas(E):
                hits.append((0, 0.0, i, f'annotated {query}', _ppm(mass, target) if mass else None))
            elif mass and abs(_ppm(mass, target)) <= ppm:
                hits.append((1, abs(_ppm(mass, target)), i, f'mass of {query} ({target:.5f})',
                             _ppm(mass, target)))
    else:
        try:
            target = float(query)
        except ValueError:
            raise ValueError(f"expected a number for {by}, got {query!r}")
        for i, E in enumerate(empCpds):
            if by == 'neutral_mass':
                mass = E.get('neutral_formula_mass')
                if mass and abs(_ppm(mass, target)) <= ppm:
                    hits.append((1, abs(_ppm(mass, target)), i, 'neutral mass', _ppm(mass, target)))
            else:
                best = None
                for p in E.get('MS1_pseudo_Spectra', []):
                    mz = p.get('mz')
                    if mz and abs(_ppm(mz, target)) <= ppm:
                        d = abs(_ppm(mz, target))
                        if best is None or d < best[0]:
                            best = (d, p)
                if best:
                    p = best[1]
                    hits.append((1, best[0], i,
                                 f"feature {p.get('id')} {p.get('ion_relation', '')}",
                                 _ppm(p['mz'], target)))
    hits.sort(key=lambda h: (h[0], h[1], h[2]))
    return [{'index': i, 'interim_id': empCpds[i].get('interim_id', ''),
             'neutral_formula_mass': empCpds[i].get('neutral_formula_mass'),
             'match': match, 'ppm': None if d is None else round(d, 2)}
            for _, _, i, match, d in hits]
