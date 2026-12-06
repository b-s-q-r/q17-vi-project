# Analysis methods and data guide

This document records how the diagnostic comparisons were generated. The main interpretation is in [the results and discussion](results_discussion.md); definitions of inherited fields are in [Samarth's data dictionary](sources/samarth/DATA_DICTIONARY.md).

## Inputs and unit of analysis

The primary inputs are `sources/samarth/results/experiments.csv` and its matching `matrices.json`. The identical `diagnostic_analysis.csv` is checked against the primary CSV. There are 66 configurations: 18 one-dimensional skew-normal, six tanh, six rational-cubic, five two-dimensional skew-normal, six mixture fits, and 25 correlation configurations across A–D.

A row represents a parameter setting and, for mixtures, an initialization. Repeated starts are not independent observations. Parameters have different meanings across families and are not pooled into a common regression. `validation/source_manifest.json` records the hashes and sizes of the source files used.

## Selecting error endpoints

The original CSV fields remain unchanged in `data/analysis_cases.csv`. New comparison fields have an `analysis_` prefix or an explicit method label.

- **One-dimensional skew-normal, tanh, and rational cubic:** use the saved adaptive stationary mean and standard deviation. Both mean and scale were optimized in the inherited computation. Reflection diagnostics are recomputed around this selected fit so the diagnostic and error describe the same approximation.
- **Two-dimensional skew-normal and mixtures:** use the saved full-covariance numerical fit.
- **Correlation A and B:** use the analytical Gaussian VI covariance benchmark compared with the numerically integrated target covariance. This avoids treating optimizer residuals as very small true errors.
- **Correlation C:** use the exact elliptical-symmetry result, zero correlation error. The raw numerical residual remains available in the source fields.
- **Correlation D:** use the saved numerical full-covariance fit and target moments, with the inherited quadrature and sensitivity checks.

Raw mean error is \(\|\hat\mu-\mu_p\|_2\). The unit-free plotting endpoint is

\[
E_{\mathrm{mean,SD}}=
\sqrt{\frac1d\sum_{j=1}^d
\left(\frac{\hat\mu_j-\mu_{p,j}}{\sqrt{\Sigma_{p,jj}}}\right)^2}.
\]

It equals absolute error divided by target standard deviation in one dimension. Correlation error is the Frobenius norm of the difference between correlation matrices; in two dimensions this is \(\sqrt2\,|\hat\rho-\rho_p|\).

## Diagnostic definitions

The sampled diagnostics and Q17's global defects are different quantities. For a candidate center \(c\) and symmetric positive-definite \(L\), the latter are

\[
\delta_e(V;c)=\frac12\sup_z|V(c+z)-V(c-z)|,
\qquad U(y)=V(c+Ly),
\]
\[
\overline U(y)=\int_{O(d)}U(Oy)\,dH(O),
\qquad
\delta_\ell(V;c,L)=\sup_y|U(y)-\overline U(y)|.
\]

Here \(H\) is Haar probability measure on the full orthogonal group, including reflections. Both defects concern all of space and depend on the declared candidate. They do not require the unknown normalizer of the target.

**Reflection.** Draw \(X\) from the selected fitted Gaussian and calculate

\[
D_{\mathrm{ref}}(X)=|\log p(X)-\log p(2\hat\mu-X)|.
\]

The diagnostic is its empirical 90th percentile. Unknown additive log-density constants cancel. It uses the **full** reflection difference, whereas \(\delta_e\) uses **half the supremum**, and its candidate center is the selected fitted mean \(\hat\mu\). Halving this percentile would still not make it a certified global defect. This is an absolute log-density discrepancy, not a KL divergence or the relative-log-density statistic in Margossian and Saul. Absolute-difference diagnostics also appear in the subsequent literature; the [results and discussion](results_discussion.md) records the version-specific attribution and the differences in sampling laws.

**Fixed-reference rotation.** For A–D, draw \(Y\sim\mathcal N(0,I_2)\) and an independent Haar-uniform orthogonal matrix \(O\). The score is the empirical 90th percentile of \(|W(Y)-W(OY)|\), where \(W(y)=V(By)\) uses the fixed factor \(B\) in Ananya's theory. With \(BB^\top=M\), this factor differs from the symmetric root \(L=M^{1/2}\) by an orthogonal change of coordinates. The global defect and population score distribution are unchanged, but the finite seeded calculation specifically uses the source's \(B\) coordinates. The implementation follows the source's random-number sequence, including reflections as well as rotations. It is not the fitted-reference diagnostic retained in the older `sources/samarth/q17/diagnostics.py` module.

This samples a pairwise difference; the global elliptical defect instead compares the potential with its Haar average. If

\[
S=\sup_{y,O}|U(y)-U(Oy)|,
\]

then \(\delta_\ell\le S\le2\delta_\ell\), by averaging the pairwise difference and using invariance of \(\overline U\). These inequalities concern complete suprema, not sample percentiles or sample maxima. A–D's rotation scores and analytical defects use the same declared center zero and shape \(M=\left[\begin{smallmatrix}1.5&0.5\\0.5&1.5\end{smallmatrix}\right]\). Sampling uses the specified base coordinates, not target draws or estimated target moments.

**Absolute target skewness.** For one-dimensional targets, calculate the magnitude of the standardized third central moment. Skew-normal and mixture values use analytical formulas, checked with adaptive quadrature. Tanh and rational-cubic values use adaptive quadrature in target-standardized coordinates. Division by the integrated density removes its unknown normalizer. This calculation uses target moments and therefore serves as an oracle benchmark, not a generally available post-hoc diagnostic. Multivariate skewness is not imputed from marginal or Gaussian values.

Q17's restriction on supplied target draws and moments applies to a proposed **certification procedure**. It does not prohibit validating a diagnostic against known synthetic truth. Target skewness, standardized mean errors, and true correlations are legitimate validation quantities here, but cannot be advertised as inputs available to a general certifier. Sampling from the fitted Gaussian uses transformed draws from the base, rather than oracle target samples.

## Candidate centers and analytical defects

The source's tanh certificate is about the reference center zero, while the empirical reflection score is about \(\hat\mu\). For

\[
V_\varepsilon(x)=x^2/2+x^4/12+\varepsilon\tanh x,
\]

the distinction is exact:

\[
V_\varepsilon(c+z)-V_\varepsilon(c-z)
=2cz+\frac23c^3z+\frac23cz^3
+\varepsilon\{\tanh(c+z)-\tanh(c-z)\}.
\]

Thus \(\delta_e(V_\varepsilon;0)=|\varepsilon|\), but the cubic tail term makes \(\delta_e(V_\varepsilon;c)=\infty\) whenever \(c\ne0\). In particular, a finite fitted-Gaussian percentile at a nonzero \(\hat\mu\) is not an estimate of the finite certificate at center zero. The two columns are valid but describe different candidates.

The rational-cubic perturbation has infinite reflection defect at its reference center zero for nonzero perturbation. The standard one-dimensional skew-normal has infinite reflection defect for every nonzero shape and every finite center, as shown in [the appendix](appendix_seventh_order.md). Small shape or small sampled discrepancy therefore need not mean small global defect.

## Random-seed and numerical sensitivity

Each sampled diagnostic uses 20,000 draws for each seed, 1703, 1704, and 1705. Seed 1703 defines the primary value. Using common draws across parameter settings stabilizes comparisons; it does not supply independent experimental replications.

The reported relative range is `(maximum − minimum) / median` across the three seeds. It is left blank when the median is at most \(10^{-10}\), where a relative comparison of near-zero scores would be misleading. These ranges are descriptive sensitivity checks, not confidence intervals.

The analysis reproduces original means, correlation errors, reflection scores, rotation scores, and available analytical skewness before adding new fields. Numerical agreement is checked in code. The new tests also examine symmetry controls, normalizer invariance, rotation behavior, and target skewness.

## Rank comparisons

Spearman correlations describe within-family ordering. The primary table excludes zero-parameter controls and reports the number of retained settings. Mean ranks are supplied for both raw Euclidean and standardized errors; correlation ranks use the selected endpoint above. There are no pooled cross-family fits or inferential p-values. Mixtures are displayed by weight and initialization rather than collapsed into a single correlation. C is an exact-zero control, so its floating-point residuals are not ranked.

Two additional subsets test sensitivity to small errors:

- Mean error must exceed \(\max(10^{-10},5\times\text{method disagreement})\). Method disagreement is the larger of the change from the source mean to the selected mean and the source's alternate-method mean difference.
- Correlation error must exceed the source's `numerical_tolerance`, which is a bound-check allowance rather than a standard error.

These cutoffs are transparent sensitivity choices, not certified numerical error bounds. In A and B, the fixed-reference rotation score is proportional to the perturbation parameter by construction; high rank association can therefore reflect the experimental design.

## Bound and order comparisons

Ananya's proposed theorem concerns the **full correlation branch** of Q17's regular setting: arbitrary positive spherical bases normalized to covariance \(I\), finite base entropy and a finite feasible objective, and differentiable convex potentials strictly convex on some open set. It proves attainment and controls every exact joint location–full-scale minimizer, for every candidate center and shape, by a bound depending only on dimension and the elliptical defect. No global positive curvature lower bound, Gaussian-base restriction, or fixed target reference is required in that theorem. The A–D experiments are restricted Gaussian, two-dimensional illustrations with one fixed reference shape; their scope does not narrow the proof.

The analytical inputs used in the comparisons are:

| Family | Global elliptical-defect information at the declared reference |
|---|---|
| A: bounded cosine | \(\delta_\ell\le2\varepsilon\). |
| B: coordinate quartic | \(\delta_\ell=\infty\) for \(\varepsilon>0\); zero at \(\varepsilon=0\). |
| C: radial quartic | \(\delta_\ell=0\). |
| D: averaged shifted radial | \(\delta_\ell\le\varepsilon^2/2\). |

A and D supply genuine analytical certificates valid on all of space, not just a sampled or bounded region. The tanh formula likewise certifies its reflection defect at center zero. These use known functional structure; the project does not supply a general procedure that converts a small sampled score for an arbitrary target into a certified finite global defect.

The correlation analysis separates eight exact-zero defect cases, 11 positive finite-defect cases, and six infinite-defect cases. Among the positive finite-defect cases, six theoretical bounds are below the two-dimensional cap \(2\sqrt2\) and five reach it. `positive_finite_bounds.csv` adds the theoretical-bound-to-observed-error ratio. Sampled percentiles are never substituted for the analytical defect upper bound.

The theorem bounds the error of the **exact** optimum. A/B use analytical Gaussian VI benchmarks with numerical target integration, and C's primary zero is supplied by exact symmetry. D uses a numerical fit without a certified objective gap. Its quadrature and initialization checks support numerical consistency but do not certify the theorem for that computed fit; a finite integration cutoff is also not a rigorous tail bound. Ananya's §4 gives a separate bound adjustment when an objective-gap certificate is available. The eight zero-defect cases are theoretical controls, not eight independently observed exact numerical zeros.

David's perturbation coefficients are compared with signed mean error divided by the perturbation size. The weighted, defect-based, and curvature-based expressions in the source omit an uncontrolled remainder; they are leading terms, not verified global bounds.

These mean calculations optimize a Gaussian mean and variance/covariance jointly. Q17's core reflection-defect mean class instead uses a fixed-scale location family with an arbitrary even base. The local Gaussian results do not establish its general mean bound. In the perturbation calculation, David's \(q_0\) denotes the optimal Gaussian approximation to the symmetric reference target; this differs from Q17's use of \(q_0\) for the prespecified base density defining a variational family.

`high_precision_scaling.csv` combines Samarth's 45-digit records with the retained independent replication in `validation/high_precision_recomputed.json`. The signed errors are read directly from high-precision output, rather than reconstructed by subtracting rounded means. The analysis script imports these records without repeating the integrations. [The appendix](appendix_seventh_order.md) and `code/derive_order.py` give the separate joint-stationarity derivation of the seventh-order leading term. This is a small-shape result along one family, whose global reflection defect is infinite at every nonzero shape. No universal seventh-order rule or general finite-defect mean theorem is claimed.

## Added fields

| Group | Fields and meaning |
|---|---|
| Selected means | `analysis_mu_0`, `analysis_sd_0`: first-coordinate selected fit; `analysis_signed_mean_0`: signed first-coordinate error; `analysis_mean_l2`, `analysis_mean_rms_sd`: raw and standardized vector errors. |
| Mean provenance | `mean_estimator`: selected method; `mean_source_change`: Euclidean change from original mean; `mean_method_disagreement`: sensitivity quantity defined above. |
| Correlation endpoint | `analysis_corr_error`, `correlation_estimator`: selected correlation error and the method producing it. |
| Primary diagnostics | `analysis_reflection_p90`, `analysis_rotation_p90`: seed-1703 90th-percentile scores. Rotation is available only for A–D. |
| Seed checks | `reflection_p90_seed_*`, `rotation_p90_seed_*`: each seed's value; `*_seed_min`, `*_seed_max`, `*_seed_relative_range`: the three-seed summaries. |
| Target skewness | `target_signed_skewness`, `target_abs_skewness`, `skewness_method`, `skewness_quad_error_estimate`. The quadrature error estimate excludes uncertainty in supplied moments and is not a rigorous tail bound. |
| Control flag | `exact_symmetry_baseline` marks `parameter == 0`. It is not a general symmetry classifier: some positive-parameter targets are also exactly symmetric. |
| Bound comparison | `bound_to_error_ratio` appears in the positive finite-bound table only. |

Blank fields mean not applicable or not computed, not zero. Infinite source defects remain infinite in CSV; JSON summaries use `null` for nonfinite values. Original source fields, including optimizer status, quadrature differences, theoretical quantities, and raw residuals, are retained for audit.

## Scope of reproduction

Running `python code/analyze.py` recalculates diagnostics, skewness comparisons, tables, and plots from the saved fits. It does not rerun all 66 VI optimizations. The source's full runner and tests are included for further work. Numerical success flags, seed stability, and passing tests do not certify a global optimum, a supremum defect, or the novelty of the proposed correlation theorem.
