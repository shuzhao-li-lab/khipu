'''
Golden-output regression tests: khipu results must match tests/snapshots/.

If a change is *meant* to alter results, regenerate the snapshots and
review the diff deliberately:
    python tests/regression_cases.py --update [case_name ...]
'''
import gzip
import json
import math

import pytest

from regression_cases import CASES, run_case_subprocess, snapshot_path

REL_TOL = 1e-9      # tolerate BLAS/curve_fit rounding across platforms, nothing more


def _is_number_str(x):
    try:
        float(x)
        return True
    except (TypeError, ValueError):
        return False


def assert_same(expected, actual, path='$'):
    if isinstance(expected, float) or isinstance(actual, float):
        assert isinstance(actual, (int, float)) and isinstance(expected, (int, float)), \
            f'{path}: {expected!r} != {actual!r}'
        if math.isnan(expected) and math.isnan(actual):
            return
        assert math.isclose(expected, actual, rel_tol=REL_TOL, abs_tol=1e-12), \
            f'{path}: {expected!r} != {actual!r}'
    elif isinstance(expected, dict):
        assert isinstance(actual, dict), f'{path}: expected dict, got {type(actual).__name__}'
        missing, extra = set(expected) - set(actual), set(actual) - set(expected)
        assert not missing and not extra, \
            f'{path}: missing keys {sorted(missing)[:10]}, extra keys {sorted(extra)[:10]}'
        for k in expected:
            assert_same(expected[k], actual[k], f'{path}.{k}')
    elif isinstance(expected, list):
        assert isinstance(actual, list), f'{path}: expected list, got {type(actual).__name__}'
        assert len(expected) == len(actual), \
            f'{path}: length {len(expected)} != {len(actual)}'
        for i, (e, a) in enumerate(zip(expected, actual)):
            assert_same(e, a, f'{path}[{i}]')
    elif isinstance(expected, str) and expected != actual \
            and _is_number_str(expected) and _is_number_str(actual):
        # numbers written as text (TSV cells, str(neutral_mass))
        assert_same(float(expected), float(actual), path)
    else:
        assert expected == actual, f'{path}: {expected!r} != {actual!r}'


@pytest.mark.parametrize('name', list(CASES))
def test_matches_snapshot(name, tmp_path):
    with gzip.open(snapshot_path(name), 'rt', encoding='utf-8') as f:
        expected = json.load(f)
    actual = run_case_subprocess(name, str(tmp_path / 'out.json'))
    assert_same(expected, actual)


@pytest.mark.parametrize('seed', ['1', '4242'])
@pytest.mark.parametrize('name', list(CASES))
def test_independent_of_hash_seed(name, seed, tmp_path):
    '''Same results under any PYTHONHASHSEED (khipu < 3 varied between runs).'''
    with gzip.open(snapshot_path(name), 'rt', encoding='utf-8') as f:
        expected = json.load(f)
    actual = run_case_subprocess(name, str(tmp_path / 'out.json'), seed=seed)
    assert_same(expected, actual)
