import os
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(TESTS_DIR)
TESTDATA = os.path.join(REPO, 'testdata')

# make tests/regression_cases.py importable; prefer khipu from this source tree
for p in (TESTS_DIR, REPO):
    if p not in sys.path:
        sys.path.insert(0, p)
