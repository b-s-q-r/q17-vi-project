# Data dictionary for asymmetry analysis

`results/diagnostic_analysis.csv` and `results/experiments.csv` contain the same 66 rows; a row is a parameter setting and initialization, not an independent random replicate. Multiple starts of mixtures are separate rows. Do not pool families by raw `parameter`: shape a, epsilon, weight w and a vector multiplier are different units. Blank/NaN means not applicable or not computed, `inf` is an analytically infinite defect. 1D correlation errors are blank by design. Legacy v2 cases are separately available.

| Columns | Definition |
|---|---|
| case_id, owner, family, parameter, dimension, base, fit_mode | Experiment identity. Full means joint location and covariance optimization. |
| mean_error_l2, signed_mean_error_0, corr_error_fro, cov_error_fro | Euclidean mean error; first coordinate signed mean difference; correlation and covariance Frobenius differences. |
| true_mean_0, vi_mean_0, true_sd_0, vi_sd_0, true_corr_01, vi_corr_01 | Scalar summaries; complete matrices in matrices.json. |
| objective, optimizer_success, gradient_max, iterations | Numerical optimization evidence; not certified optimality. Objective constants differ across normalized and unnormalized targets; compare only within the same target. For refined skew rows gradient_max is the stationarity residual and iterations is the preceding optimizer count. |
| quad_mean_diff, quad_corr_diff, quad_cov_diff | Difference between primary and secondary numerical fits (skew-normal: adaptive vs 480-node stationarity; other cases: two GH orders). |
| q_reflection_p90, q_reflection_mean | Absolute log-density difference under reflection about fitted mean, samples from fitted Gaussian; provisional normalizer-invariant score. |
| diagnostic_seed, diagnostic_n | Common random numbers, seed 1703 and 20,000 points. |
| defect_even_upper, defect_even_kind | Analytic reflection defect at recorded candidate (exact here); do not confuse with q_reflection_p90. |
| elliptical_defect_upper, elliptical_defect_kind | The correlation-theory document’s certified upper bounds or exact zero/infinity, not sampled estimates. |
| candidate_center, candidate_shape, candidate_root | Fixed reference center, M, and symmetric square root L for correlation experiments. |
| rotation_fixed_p90, rotation_fixed_mean, rotation_fixed_sample_max, reflection_fixed_p90 | Correlation-theory document §8: standard-normal Y, independent Haar O(2), common draws across epsilon, fixed candidate. Rotation computed in B coordinates (distribution equivalent to symmetric L coordinates by orthogonal change of basis). Sample maximum is NOT certified. |
| theorem_corr_bound, bound_nontrivial, bound_check_numerical, numerical_tolerance | Correlation-theory theorem (6) evaluated at analytic defect upper bound, cap 2 sqrt(2); comparison with numerical error plus tolerance. A pass is not a mathematical proof. |
| benchmark_cov_diff, benchmark_corr_diff, benchmark_truth_corr_error | Numerical optimum vs exact Gaussian VI benchmark A–C, and analytical benchmark vs target truth. Use last field for tiny errors below optimizer resolution. |
| truth_cov_sensitivity, truth_quad_tolerance, truth_quad_order, truth_truncation, vi_order, init_sensitivity, alternate_success | Quadrature and initialization checks. D uses positive quadrant [0,45]^2 with 240/320 nodes; no rigorous tail certificate. |
| objective_gap_certified | False: no certified objective gap. |
| adaptive_mu, adaptive_sd, adaptive_signed_error, adaptive_residual, adaptive_stationary_ok | Independent 1D root solve of mean and scale stationarity, adaptive quadrature. |
| generic_optimizer_mu, generic_optimizer_gradient_max, optimizer_to_adaptive_mu_diff, gh480_stationary_mu_diff | Numerical sensitivity for the skew-normal; generic optimizer may miss very small mean errors. |
| skewness, kl, kl_mean_bound, error_over_sd | Analytic standardized skewness; numerical reverse KL; Talagrand mean bound for 1-strongly-log-concave standard skew-normal; signed error divided by target SD. |
| first_order_coefficient, first_order_prediction, first_order_residual, ratio_observed | The mean-theory document’s Stein coefficient, epsilon times coefficient, observed signed error minus prediction, and observed signed error divided by epsilon. |
| weighted_leading_term, defect_leading_term, curvature_leading_term, leading_term_not_global | Leading terms in The mean-theory document’s inequalities, omitting unquantified remainder. Not non-asymptotic bounds. |
| init_mu, outside_log_concave_class | Mixture initialization and exclusion from the convex theorem's class. |

Suggested analyses: separate reflection vs mean (Mean) from rotation vs correlation (Correlation); report within-family patterns and rank correlations, avoid treating shared-draw settings as independent replicates or p-values as proof; use separate plots for infinite/zero/finite defect. Compare finite-defect correlation error with theoretical bound, report trivial cap explicitly. Check robustness when excluding points near numerical noise floors. Diagnostic's own final metrics can be added using the target functions and case IDs.
