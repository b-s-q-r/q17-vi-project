"""Run the 32 supplied tests and ten added diagnostic tests."""
from pathlib import Path
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
if os.environ.get('BRYAN_EXTRA_PYTHONPATH'):
    sys.path.insert(0, os.environ['BRYAN_EXTRA_PYTHONPATH'])
sys.path.insert(0, str(ROOT / 'sources' / 'samarth'))
sys.path.insert(0, str(ROOT / 'code'))
import pytest

if __name__ == '__main__':
    raise SystemExit(pytest.main([
        str(ROOT / 'sources' / 'samarth' / 'tests'),
        str(ROOT / 'code' / 'test_diagnostics.py'), '-q',
    ]))
