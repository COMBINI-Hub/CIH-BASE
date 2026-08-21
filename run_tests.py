# -*- coding: utf-8 -*-
"""Run the CIH-KG test suite.

The tests import the evaluation modules by bare name (`import kge_ablation_v2`),
which works when everything sits in one flat directory. This repository groups the
scripts under scripts/{construction,evaluation,utility}/ for readability, so this
runner puts those directories on sys.path first and then hands over to unittest.

The test files themselves are shipped byte-identical to the versions used for the
manuscript; nothing here modifies them.

Usage:
    python run_tests.py            # discover and run everything in tests/
    python run_tests.py -v         # verbose
"""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent

for sub in ("scripts/evaluation", "scripts/construction", "scripts/utility"):
    path = ROOT / sub
    if path.is_dir():
        sys.path.insert(0, str(path))
sys.path.insert(0, str(ROOT))


def main() -> int:
    verbosity = 2 if any(a in ("-v", "--verbose") for a in sys.argv[1:]) else 1
    suite = unittest.defaultTestLoader.discover(
        start_dir=str(ROOT / "tests"), pattern="test_*.py", top_level_dir=str(ROOT / "tests")
    )
    result = unittest.TextTestRunner(verbosity=verbosity).run(suite)
    if result.testsRun == 0:
        print("no tests were discovered", file=sys.stderr)
        return 1
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
