# Handoff to the Q17 group

## Mean estimation
Your prescribed models and predictions were reproduced independently in Python. `results/mean_skew_normal.csv`, `mean_perturbation.csv`, `mean_mixture.csv`, and `nd_moment_check.json` contain the evidence. Please review the near-zero discrepancy: original range slope 6.159, smaller range 6.942; 45-digit computations support a possible seventh-order leading term (not yet proved). The sign crossing, perturbation coefficients and mixture behavior reproduce the qualitative predictions. Retain remainder terms in the theoretical mean result.

## Correlation estimation
All A–D settings implemented with your exact B transformation, analytic moment calculations, benchmark formulas and theorem bound. See `results/correlation_correlation.csv` and the three `correlation_*.png` plots. All 25 numerical checks passed (including trivial caps); A–C covariance benchmark disagreement ≤1.87e−8. D was included because it lacks global strong convexity. Please independently review the proof and distinguish finite upper bounds from exact defects and numerical tolerance from a certified gap.

## Asymmetry diagnostics
Start with `results/diagnostic_analysis.csv`, `results/matrices.json`, and `DATA_DICTIONARY.md`. The fixed-reference Haar rotational score follows the correlation-theory document’s section 8 exactly in law; provisional q-based reflection scores are separate. Please send your final diagnostic definitions to add, if different. No regression or inferential conclusions across heterogeneous families are preassigned to you.

## Presentation suggestion (15–20 min total)
For the computational section (around 4–5 minutes): explain reverse-KL full-covariance fitting, ground truth, the skew-normal sign reversal, the perturbation prediction and the correlation benchmark plot. Show why the AI-assisted workflow required independent checking (tiny-error optimizer limitation and slope revision); distinguish analytical results from numerical checks. Coordinate slide allocation with the rest of the group. Do not claim independent manual verification before actually doing it.
