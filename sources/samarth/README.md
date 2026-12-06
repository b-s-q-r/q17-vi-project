# Q17 — VI Research Framework v3.0

Integrated computational work for Rutgers Data Mining, Fall 2026. Based directly on the uploaded mean-estimation R Markdown (sections 2–8) and correlation-theory PDF (sections 5–9). The original theory documents are not bundled in this shareable code archive; refer to the group’s original source documents for authorship and theoretical details. This package reproduces their experiments independently in Python; it does not replace their theory or assert a new peer-reviewed theorem.

## Start here

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q
python run_experiments.py --out results_reproduced
```

Optional: `python high_precision.py` reproduces the 45-digit small-skewness check and writes `results/high_precision.json`. The script integrates over [-14,14] in standard normal coordinates; precision and truncation are numerical choices, not rigorous interval certificates. `results/` already contains the executed outputs. Run locally on your Mac before sharing; the packaged environment was Linux/Python 3.13.5, not macOS. No network, R, or GPU needed after installing dependencies. `Rscript` was unavailable in the build environment, so the mean-theory R code was independently translated rather than executed verbatim.

## Project layout

- `q17/core.py`: preserved general-purpose full-covariance and fixed-location-scale VI engine (Cholesky parameterization, reverse KL, Gauss–Hermite quadrature, analytic gradients).
- `q17/group.py`: exact teammate target potentials, gradients, moment formulas, correlation benchmark and bound, adaptive stationarity refinement and seeded Haar diagnostic.
- `run_experiments.py`: 66 integrated experiment rows, independent checks, CSV and PNG generation.
- `high_precision.py`: separate arbitrary-precision check of near-Gaussian skew-normal errors.
- `tests/`: legacy and new tests. `pytest.ini` limits collection to current tests; legacy tests are preserved separately.
- `results/experiments.csv`: integrated primary dataset; `results/diagnostic_analysis.csv`: identical ready-to-analyze copy.
- `results/matrices.json`: full means and covariances linked by case ID, including benchmarks where applicable.
- `results/mean_*.csv`, `results/correlation_correlation.csv`: topic-specific tables.
- `results/summary.json`, `results/test_log.txt`, `run.log`, `high_precision.log`: execution evidence.
- `COMPUTATIONAL_REPORT.md`, `GROUP_HANDOFF.md`, `AI_RESEARCH_LOG.md`, `DATA_DICTIONARY.md`: handoff, method and limitations.
- `legacy_v2/`: prior implementation with neutral labels, experiments, documentation and v1 archive. To reproduce legacy results, `cd legacy_v2 && python run_experiments.py --mode full --out results_reproduced`. Legacy outputs are intentionally not pooled with the new group dataset because experimental designs and diagnostics differ.

## Research design and caveats

All integrated fits use Gaussian VI with a full covariance (1D scalar special case). Numerical integrals and convergence flags are not certified objective gaps. The correlation theorem is proposed in the teammate's document; numerical comparisons test implications, not the proof or novelty. The mean perturbation expressions are first-order terms, with unbounded remainders not controlled in the source. Mixtures intentionally violate log-concavity. A sampled score is not a certificate for a global supremum. The final diagnostic specification is still pending; the supplied dataset records provisional q-based reflections and the exact fixed-reference rotation score from the correlation-theory document’s section 8. The two diagnostics are deliberately separate. No broad claims of monotonicity or universal error guarantees are made.
