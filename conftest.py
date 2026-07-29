"""Pytest configuration.

Puts ``src/python`` and the repository root on the import path so the tests can
``import clt``, ``import stats_tests`` and ``import run_analysis`` without the project
needing to be installed as a package.
"""

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent

for path in (REPO_ROOT, REPO_ROOT / "src" / "python"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))
