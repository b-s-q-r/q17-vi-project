"""Optional slow reproduction of the three high-precision review points.

Imports Samarth's unchanged 45-digit solver. Does not refit any main CSV row.
The saved validation result already contains independently rerun values.
"""
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
if os.environ.get('BRYAN_EXTRA_PYTHONPATH'):
    sys.path.insert(0, os.environ['BRYAN_EXTRA_PYTHONPATH'])
sys.path.insert(0, str(ROOT / 'sources' / 'samarth'))
from high_precision import solve, mp

if __name__ == '__main__':
    rows = []
    for a in ('0.0125', '0.025', '0.05'):
        result = solve(a)
        rows.append(result)
        print(json.dumps(result), flush=True)
    archived = json.loads((ROOT / 'sources' / 'samarth' / 'results' / 'high_precision.json').read_text())
    old = {row['a']: row for row in archived}
    differences = {
        row['a']: str(mp.mpf(row['signed_error']) - mp.mpf(old[row['a']]['signed_error']))
        for row in rows if row['a'] in old
    }
    k = mp.sqrt(2 / mp.pi)
    output = dict(rows=rows, archived_signed_error_differences=differences,
                  independent_analytic_coefficient=str(k**3*(2*k*k-1)*(3*k*k-2)/3),
                  precision_digits=mp.mp.dps)
    (ROOT / 'validation' / 'high_precision_recomputed.json').write_text(json.dumps(output, indent=2), encoding='utf-8')
    print('Saved validation/high_precision_recomputed.json. Run analyze.py to refresh derived tables.')
