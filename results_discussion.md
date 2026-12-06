# Results and discussion: from symmetry guarantees to VI diagnostics

## What question does this contribution answer?

Variational inference (VI) approximates a target distribution \(p\) by choosing a simpler distribution \(q\) that minimizes \(\mathrm{KL}(q\|p)\). A good fit need not reproduce every feature of the target. The starting point for Q17 is more specific: under appropriate conditions, reflection symmetry guarantees exact mean recovery, and elliptical symmetry guarantees exact correlation recovery, even when variances or tails remain inaccurate. We investigate what survives when symmetry is approximate.

The [Q17 page][1] distinguishes the original authors' broad research direction from the editors' precise formulation. The broad question asks how measurable asymmetry relates to VI error and whether it can support diagnostics. Section 3.2 asks for uniform bounds on exact-optimizer errors that vanish as specified global symmetry defects vanish, with any additional curvature, scale, moment or tail parameters declared independently of the optimizer, error and defect. A related goal is a procedure that certifies a finite global defect from available computations. These are stronger requirements than observing a correlation between a sampled score and error.

Our project makes different amounts of progress on these parts:

| Component | Contribution and scope |
|---|---|
| Correlation stability | Ananya proposes a general theorem matching the correlation branch of §3.2: an arbitrary admissible spherical base, jointly optimized location and full scale matrix, and a uniform elliptical-defect bound. The Gaussian simulations below illustrate this broader claim. |
| Mean accuracy | David's local perturbation analysis and the seventh-order skew-normal correction concern Gaussian VI with jointly optimized mean and variance. They do not establish the full §3.2 mean bound, whose class allows an arbitrary even base and varies location at fixed scale. |
| Practical diagnostics | Samarth's computations and Bryan's comparisons evaluate sampled symmetry scores, known-truth errors and special-family analytical defect bounds. They do not provide a general conversion from a small sampled score to a certified global error bound. |

This separation matters because the theorem's scope is broader than its numerical examples, while the mean calculations address a narrower problem than the full mean branch.

The literature explains both the motivation and the remaining challenge. Margossian and Saul prove exact mean and correlation recovery under symmetry [2]. Margossian, Rankin and Saul extend exact-symmetry guarantees to other divergences and weaker target assumptions [3]. Marks, Paccagnan and van der Wilk explain statistic recovery through symmetry inheritance and uniqueness [4]. Katsevich and Rigollet analyze Gaussian-VI accuracy through derivative and concentration conditions [5]. Exact cancellation at symmetry does not itself quantify how the target moments and the optimizing approximation move away from symmetry. Nor does an accuracy result based on derivatives automatically turn a sampled asymmetry score into a global certificate.

## What we measured

For \(p(x)\propto e^{-V(x)}\), Q17's reflection defect at candidate center \(b\) is

\[
\delta_e(V;b)=\frac12\sup_z|V(b+z)-V(b-z)|.
\]

For candidate center \(b\) and symmetric positive-definite transformation \(L\), write \(U(y)=V(b+Ly)\). Its elliptical defect is

\[
\bar U(y)=\int_{O(d)}U(Oy)\,dH(O),\qquad
\delta_\ell(V;b,L)=\sup_y|U(y)-\bar U(y)|,
\]

where \(H\) is the uniform probability measure on the orthogonal group, including reflections. These quantities do not require the target normalizing constant. They do require control over the whole space.

We compared three empirical or known-truth measures:

| Measure | Definition | Interpretation |
|---|---|---|
| Fitted-Gaussian reflection score | The 90th percentile of \(|\log p(X)-\log p(2\hat\mu-X)|\), \(X\sim q\) | Local reflection mismatch around the fitted mean |
| Fixed-reference rotation score | The 90th percentile of \(|W(Y)-W(OY)|\), \(Y\sim\mathcal N(0,I_2)\), independent uniform \(O\in O(2)\) | Directional mismatch using the declared center zero and reference shape |
| Absolute target skewness | \(|\mathbb E_p[(X-\mu_p)^3]/\sigma_p^3|\), in one dimension | A third-moment benchmark using known target moments |

For the rotation computation, \(W(y)=V(By)\), using the source's fixed factor \(BB^\top=M=\begin{pmatrix}1.5&.5\\.5&1.5\end{pmatrix}\). This factor differs from the symmetric root \(L=M^{1/2}\) by an orthogonal change of coordinates, which preserves the global defect and the population score distribution. The reported seeded calculations use the source's B coordinates.

The first score uses a percentile of the **full** reflection difference; \(\delta_e\) uses **half its supremum**. The second uses sampled pairwise differences; \(\delta_\ell\) compares the potential with its group average. If \(S=\sup_{y,O}|U(y)-U(Oy)|\), then \(\delta_\ell\le S\le2\delta_\ell\), but this relation between complete suprema does not make a sampled percentile a certificate. More samples can stabilize a percentile without ruling out a large discrepancy in an unobserved tail.

These diagnostics build on existing work. The original paper uses a relative-log-density reflection score with target/MCMC draws [2, §5]. The later paper already includes an absolute reflection score in version 3 [3, §4.3, Eq. 36]; version 4 also specifies an elliptical diagnostic [3, Appendix B.3, Eq. 66]. Our contribution is the evaluation using fitted-Gaussian and fixed-reference sampling, the comparisons, and the interpretation—not the invention of reflection or rotation diagnostics.

The current computational handoff contains **66 configurations**, comprising 41 mean-focused and 25 correlation-focused fits. These are selected parameter settings and initializations, not independent population samples. All fitted approximations are Gaussian with optimized full covariance. Raw errors are Euclidean mean error and Frobenius correlation-matrix error. For mean plots, we also use

\[
E_{\mu,\mathrm{SD}}
=\sqrt{\frac1d\sum_{j=1}^d
\left(\frac{\hat\mu_j-\mu_{p,j}}{\sqrt{\Sigma_{p,jj}}}\right)^2},
\]

which becomes absolute mean error divided by target standard deviation in one dimension.

Known synthetic moments make these comparisons possible. Target skewness and standardized true errors are legitimate validation quantities, but are not inputs available to a general post-hoc certifier. A fitted Gaussian's own skewness would be zero.

Each sampled score uses 20,000 draws; seed 1703 defines the main result, and seeds 1704–1705 check sensitivity. We use the saved adaptive stationary mean-and-scale solutions for the one-dimensional skew-normal, tanh and rational-cubic cases, recomputing reflection scores around those same fits. Original fields remain available; the largest changes from the saved primary values are \(3.83\times10^{-10}\) in mean and \(5.83\times10^{-10}\) in reflection score. For correlation families A/B, analytical Gaussian covariance benchmarks are compared with quadrature target moments. C has exact zero correlation error; D uses the numerical fit. This analysis recalculates diagnostics from the supplied fits rather than rerunning all VI optimizations.

## Mean diagnostics: useful trends with important reversals

![Reflection discrepancy versus standardized mean error, separated by target family.](figures/01_mean_reflection.png)

*Figure 1. Reflection discrepancy and mean accuracy. Each panel has its own scale. Lines connect increasing parameter settings; they are not fitted predictive models. Horizontal ranges show the three-seed sensitivity of the score.*

For the tanh and rational-cubic perturbations, larger reflection scores accompany larger mean errors across the tested positive settings. This agrees with the local perturbation argument: the leading error depends on both the asymmetric perturbation and the mismatch between the symmetric target and its Gaussian approximation. Asymmetry alone does not determine the coefficient.

The skew-normal examples show why this relationship should not be interpreted as a universal error scale. In one dimension, increasing shape \(a\) from 3 to 5 raises the reflection score from 0.506 to 0.726, while absolute mean error falls from 0.00623 to 0.00251. Signed error crosses zero near \(a=5.763\); the small error there reflects cancellation, not restored symmetry. At \(a=10\), mean error is only 2.4% of the target standard deviation, although fitted standard deviation is 0.432 against the target's 0.608. Accurate means therefore do not establish accurate uncertainty estimates.

In two dimensions, increasing the prescribed shape-vector multiplier from 1 to 2 raises the reflection score from approximately 0.479 to 0.773 while reducing raw mean error from 0.00555 to 0.000327.

![Absolute target skewness versus standardized mean error in three one-dimensional families.](figures/02_skewness_comparison.png)

*Figure 2. Absolute target skewness versus mean error for the one-dimensional skew-normal, tanh and rational-cubic sweeps. Skewness is calculated from the target. The mixture examples are shown separately in Figure 7.*

Target skewness produces the same raw-error rankings as reflection for these three sweeps, but inherits the skew-normal reversal. A zero third moment does not establish symmetry in general, and target skewness cannot distinguish different fits to the same target. Both measures are informative descriptions; neither supplies a universal calibration of actual error. These reversals also do not disprove a monotone **upper bound**: a valid bound may increase while the actual error decreases.

## Reflection alone misses correlation-relevant asymmetry

![Rotation discrepancy versus correlation error, with an exact elliptical control.](figures/03_correlation_diagnostics.png)

*Figure 3. All A–D targets are reflection-symmetric about zero. Their reflection scores are essentially zero, while the rotation score detects departures from the specified elliptical reference. C is an exact elliptical control.*

Ananya's example families use bounded-cosine (A), coordinate-quartic (B), radial-quartic (C), and averaged shifted-radial (D) potentials. All have means at zero and fitted mean errors at numerical precision. Nevertheless, A, B and D develop nonzero correlation errors. Reflection tests the symmetry relevant to means; it cannot detect all departures relevant to correlation.

Rotation responds to those departures, but its magnitude is not an error estimate. In B, increasing \(\varepsilon\) from 2 to 4 doubles the score from approximately 3.974 to 7.949 while correlation error decreases from 0.03343 to 0.03182, about 4.8%. For A and B, the fixed-draw rotation score is proportional to \(\varepsilon\) by construction: the radial baseline cancels, leaving a perturbation multiplied by \(\varepsilon\). High rank association can therefore partly reflect the design.

C retains elliptical symmetry despite its non-Gaussian radial quartic term. Its exact Gaussian optimum recovers correlation, although covariance need not be recovered. We do not rank its floating-point residuals as substantive errors.

The following descriptive Spearman correlations exclude zero-parameter controls. Mean endpoints are raw Euclidean errors; standardized-error versions are retained in the [rank table](data/diagnostic_rank_summary.csv).

| Family | Positive settings | Diagnostic versus error | Spearman \(\rho\) |
|---|---:|---|---:|
| 1D skew-normal | 17 | Reflection or absolute skewness versus mean error | 0.980 |
| Tanh | 5 | Reflection or absolute skewness versus mean error | 1.000 |
| Rational cubic | 5 | Reflection or absolute skewness versus mean error | 1.000 |
| 2D skew-normal | 4 | Reflection versus mean error | 0.400 |
| A | 7 | Rotation versus correlation error | 1.000 |
| B | 6 | Rotation versus correlation error | 0.943 |
| D | 4 | Rotation versus correlation error | 1.000 |

We report no pooled correlation or inferential p-values. All primary rankings were unchanged across the three seeds. Among scores with median above \(10^{-10}\), the largest ranges divided by their three-seed median were 3.67% for reflection and 1.66% for rotation. Common draws stabilize comparisons but do not create independent experimental replicates.

A sensitivity screen requiring mean error above \(\max(10^{-10},5\times\text{method disagreement})\) changes the 1D skew-normal rank correlation to 0.971, retaining 15 settings. Screening correlation errors against the source's numerical allowance retains five A settings and leaves the rankings unchanged. These are sensitivity choices, not certified numerical error floors or confidence intervals.

## A general correlation theorem and narrower numerical evidence

Ananya's proposed theorem [7] addresses the full correlation branch of Q17's precise formulation, rather than only Gaussian examples. It permits an admissible positive spherical base, a convex potential strictly convex on some open set, the stated moment/integrability conditions, arbitrary candidate center and shape, and jointly optimized location and full positive-definite scale. It justifies attainment of the finite variational minimum. It does not require a global positive curvature lower bound.

For \(t>0\), let \(r_-(t)<1<r_+(t)\) solve \(r-1-\log r=2t\), and define

\[
h(t)=\max\{1-r_-(t)^2,\ r_+(t)^2-1\},\qquad
B_c(t;d)=2\sqrt{d(d-1)}
\min\{1,h(t)+e^{2t}-1\}.
\]

The proposed conclusion is \(\Delta_{\mathrm{corr}}\le B_c(\delta_\ell;d)\), with zero bound at zero defect and the universal cap for infinite defect. It tends to zero at order \(O(\sqrt t)\). The final bound depends only on dimension and defect; reference scales used inside the proof cancel. This is a proposed general answer to the correlation branch. Our mathematical review supports that scope, while independent academic review and novelty assessment remain separate from the computations.

![Observed correlation errors and the theoretical bounds for finite-defect families.](figures/04_correlation_bounds.png)

*Figure 4. Positive finite-defect A/D cases compared with the proposed theorem at analytical defect upper bounds. The cap \(2\sqrt2\) is the largest Frobenius difference between two-dimensional correlation matrices. Numerical agreement illustrates the theorem; it does not prove it.*

The source supplies all-space analytical bounds \(\delta_\ell\le2\varepsilon\) for A and \(\delta_\ell\le\varepsilon^2/2\) for D, exact zero for C, and infinite defect for positive B. These are genuine special-family defect guarantees based on their formulas, not estimates inferred from small sampled scores.

All 25 recorded correlation comparisons satisfy the proposed bound within the supplied numerical tolerances. There are 19 finite-defect configurations: eight exact-zero cases and 11 positive finite-defect cases. Among the latter, six bounds are below the trivial cap and five attain it. The six positive B cases have infinite defect and supply only the cap.

The theorem concerns an **exact global optimizer**. A/B have independent analytical Gaussian benchmarks and C an exact-symmetry result. D has numerical quadrature, optimizer and initialization checks, but no certified objective gap. Its observed agreement is consequently a numerical consistency check, not a certified application to an exact optimizer. A rigorous bound for an approximate fit would need to include a certified optimization-error allowance.

The positive-bound/error ratios range from more than 421 to approximately \(5.4\times10^8\). Thus these bounds are conservative on the tested examples. A finite sampled percentile also coexists with infinite global defect in B. Replacing the theorem's analytical defect bound with that percentile would have no justification.

## Local mean predictions and the role of the reference target

David's mean analysis [6] considers \(V_\varepsilon=V_s+\varepsilon W\), with an even reference \(V_s\) and an odd perturbation \(W\). Let \(p_s\propto e^{-V_s}\), and let \(g_s\) be its optimal Gaussian approximation. Using separate notation avoids confusing \(g_s\) with Q17's prespecified base density. Under a normalizable, sufficiently smooth perturbation neighborhood and an appropriately identified optimizing branch,

\[
\mu_{\mathrm{VI}}-\mu_p
=\varepsilon\int xW(x)\{p_s(x)-g_s(x)\}\,dx
+O(\varepsilon^2).
\]

This is a local statement for jointly optimized Gaussian mean and scale. Its assumptions must justify differentiation and the optimizing branch; smooth polynomial growth of \(W\) alone does not ensure normalizability.

![Observed mean-error response compared with the first-order perturbation predictions.](figures/05_mean_perturbation.png)

*Figure 5. Signed mean error divided by \(\varepsilon\) approaches coefficients calculated from the reference target and its Gaussian approximation. The horizontal predictions are not fitted slopes.*

For \(V_s=x^2/2+x^4/12\), the observed ratios approach approximately 0.0257357 for \(W=\tanh x\) and 0.00970550 for \(W=x^3/(1+x^2)\). The quartic reference makes these particular perturbations well behaved locally.

For tanh, \(\delta_e(V_\varepsilon;0)=|\varepsilon|\). However, the empirical reflection score is centered at \(\hat\mu\), not zero. At any nonzero candidate center, the quartic reference creates a cubic tail term in the reflection difference, making the global defect infinite. The finite analytical defect and the finite fitted-mean percentile therefore concern different candidates.

The rational perturbation has infinite global reflection defect for nonzero \(\varepsilon\), although its weighted first-order integral remains finite. It is a useful local extension, not an example of finite-global-defect convergence.

The relative sizes of David's comparison terms are visible at tanh \(\varepsilon=.01\), where observed absolute error is 0.000257324:

| First-order comparison term | Value | Term / observed error |
|---|---:|---:|
| Weighted: \(|\varepsilon|\int |xW(x)|\,|p_s-g_s|\,dx\) | 0.000569418 | 2.213 |
| Defect: \(\delta_e(V_\varepsilon;0)\int |x|\,|p_s-g_s|\,dx\) | 0.000721628 | 2.804 |
| Curvature: \((1+\sqrt{2/\pi})\delta_e/\sqrt{\alpha_s}\) | 0.017978846 | 69.868 |

Here \(\alpha_s=1\) is the **reference** curvature bound. The perturbed tanh target does not generally retain curvature at least one. These terms omit an unquantified remainder and are not established finite-\(\varepsilon\) upper bounds. Their differing sizes show the cost of discarding information about the reference mismatch.

Separately, for a target with curvature at least \(\alpha_p>0\), the genuine global inequality

\[
\|\mathbb E_qX-\mathbb E_pX\|
\le\sqrt{2\,\mathrm{KL}(q\|p)/\alpha_p}
\]

holds for any admissible \(q\). It is useful context, but is not the missing symmetry-defect bound: KL can remain positive for a non-Gaussian symmetric target whose VI mean error is zero. Neither this inequality nor the local expansion supplies \(B_\mu\) over Q17's complete arbitrary-even-base, fixed-scale location class.

## Resolving the sixth-versus-seventh-order discrepancy

![Small-skewness scaling and convergence toward the seventh-order coefficient.](figures/06_seventh_order.png)

*Figure 6. Finite-range slopes and high-precision ratios for the standard skew-normal. Both Gaussian mean and variance are optimized. The added \(a=.0125\) calculation extends the numerical check toward symmetry.*

David's supplied draft described a sixth-order small-shape error. Samarth's calculations raised a conflict: the log–log slope is 6.159 over \(a\in[.2,.8]\), 6.942 over \([.05,.2]\), and 6.996 for the three high-precision settings from .0125 to .05. A finite-range slope is not a limiting exponent. Numerical optimization introduces another obstacle: at \(a=.05\), the saved generic mean equals the true mean at saved precision, obscuring an error near \(-3.24\times10^{-12}\).

The high-precision stationary calculation resolves these small errors without imposing an exponent. The diagnostic review reproduced the archived .025 and .05 results and added .0125. The signed error divided by \(a^7\) is approximately −0.00414722, −0.00416449 and −0.00416882 as these positive shape values decrease.

A separate expansion of the joint mean and variance equations for \(p_a(x)=2\phi(x)\Phi(ax)\) gives

\[
\mu_{\mathrm{VI}}-\mu_p
=c_7\,a^7+O(a^9),\qquad
c_7=\frac{k^3(2k^2-1)(3k^2-2)}3
\approx-0.00417026186542,\quad k=\sqrt{2/\pi}.
\]

The means agree through fifth order and first differ at order seven. The [appendix](appendix_seventh_order.md) supplies coefficient matching, regularity and uniqueness arguments; the exact-arithmetic script checks the required stationary residuals. This derivation is distinct from Samarth's numerical evidence. It corrects a claim of nonzero leading sixth-order behavior, while remaining compatible with a loose \(O(a^6)\) upper-order statement. Because target skewness is proportional to \(a^3\) near zero, the leading absolute error has exponent \(7/3\) in absolute skewness.

The scope limitation is decisive: for every \(a\ne0\), the skew-normal has **infinite global reflection defect at every finite candidate center**. Its two tails have different quadratic contributions to the potential; shifting the center cannot remove that difference. Thus \(a\to0\) is not a limit in which Q17's finite global defect tends to zero. Seventh order is a specific local Gaussian-accuracy result relevant to the broad question, not the general reflection-defect theorem. It also cannot be transferred to fixed-variance VI or other target families without a new calculation.

## Mixtures expose what local sampling can miss

![Mixture fits illustrate a limitation of diagnostics sampled from the fitted approximation.](figures/07_mixture_failure.png)

*Figure 7. Gaussian fits from three initial means for symmetric and asymmetric mixtures. These targets fall outside the convex class. Comparing starts assesses optimization sensitivity; it does not certify a global optimum.*

For the equally weighted mixture of \(\mathcal N(-3,1)\) and \(\mathcal N(3,1)\), the target mean is zero, but the two mode-centered fits have means near \(\pm2.984\), an error of about 0.944 target standard deviations. Their reflection scores are only about 0.051. A Gaussian concentrated near one component mostly inspects that component, so its local score can miss substantial mass elsewhere.

The centered symmetric fit has a higher objective than the side fits. We identify the best values among the tested starts, rather than claiming a global certificate. In the asymmetric mixture, starting points again produce different fits and errors although the target skewness is unchanged.

These examples explain a practical failure mode; they do not refute Q17's convex-setting bounds. A formal negative answer would need an in-class construction with admissible exact minimizers and the declared parameters kept bounded.

## Obstacles, AI-assisted revision and remaining questions

The research process required distinguishing several superficially similar claims. The supplied sixth-order interpretation was investigated with AI assistance; there is no basis to claim that AI originated it. We compared the original parameter range with smaller shapes, separated generic optimization from stationary-equation refinement, checked selected cases with high-precision integration, and then developed and checked the separate expansion. This sequence changed the claimed leading order and clarified which numerical results could support it.

Other revisions followed the same evaluation-and-feedback pattern. Source/code comparisons aligned the diagnostics with the selected fits and distinguished legacy tests from active-target tests. Reviewing the full Q17 formulation corrected an overly narrow reading of Ananya's theorem: its Gaussian examples do not limit its general spherical-base claim. Literature checks clarified that absolute and elliptical diagnostics already exist. Auditing the defect definitions exposed candidate-center and tail issues that seed stability could not address.

Samarth's [research log](sources/samarth/AI_RESEARCH_LOG.md) records a ChatGPT-assisted computational build. Bryan's diagnostic synthesis used Codex assistance for code inspection, separate mathematical and scope reviews, diagnostics, plotting and drafting. The validation record includes 32 supplied tests—13 legacy and 19 active-target checks—ten added diagnostic tests, source-score reproduction, analytical benchmarks, exact coefficient residuals and selected high-precision reruns. These checks have different roles: passing a gradient or sampling test is not a theorem proof, and matching a stored score does not independently establish the target moments. They describe the documented AI-assisted workflow, not independent manual replication by every team member.

The remaining numerical limits are substantial. The experiments are synthetic and only one- or two-dimensional; their selected grids do not establish predictive validity on new posteriors. Numerical stopping criteria, finite quadrature cutoffs and method agreement are not rigorous optimization or tail certificates. High precision resolves cancellation but does not alone certify every integration error.

The resulting answer is therefore specific. We have a **proposed general correlation-stability theorem**, conservative numerical illustrations, **restricted Gaussian mean results including the seventh-order correction**, and evidence about when empirical symmetry scores succeed or mislead. The full mean bound over Q17's stated class and a general score-to-certificate procedure remain unresolved. Productive next steps are to quantify a remainder on a declared mean-perturbation class, or combine a local diagnostic with justified tail coverage and numerical-optimization error control. Neither step follows merely from collecting more samples.

## References and project sources

[1]: https://claude.ai/artifact/Ty4H7qhKYVS6o5SJsN9tRv

1. [Q17: approximate-symmetry research question][1]. The original authors' direction is in §3.1; the editors' precise reading, accepted scope and restricted versions are in §§3.2–4.2.
2. Margossian, C. C., and Saul, L. K. (2025). *Variational Inference in Location-Scale Families: Exact Recovery of the Mean and Correlation Matrix*. AISTATS, PMLR 258, 3466–3474. [arXiv:2410.11067v3](https://arxiv.org/html/2410.11067v3).
3. Margossian, C. C., Rankin, I. E., and Saul, L. K. *Generalized Guarantees for Variational Inference in the Presence of Even and Elliptical Symmetry*. [Version 3](https://arxiv.org/html/2511.01064v3), cited by the Q17 page, and [version 4](https://arxiv.org/html/2511.01064v4), including the later elliptical-diagnostic specification.
4. Marks, D., Paccagnan, D., and van der Wilk, M. (2026). *Symmetry Guarantees Statistic Recovery in Variational Inference*. [arXiv:2604.18310v1](https://arxiv.org/html/2604.18310v1).
5. Katsevich, A., and Rigollet, P. (2024). *On the Approximation Accuracy of Gaussian Variational Inference*. [arXiv:2301.02168v2](https://arxiv.org/html/2301.02168v2).
6. David Wang. [Mean-estimation theory and test distributions](sources/theory/mean_estimation_theory.Rmd), §§4–8. Supplied project source; the sixth-order interpretation is corrected above.
7. Ananya. [Correlation stability under approximate elliptical symmetry](sources/theory/correlation_theory.pdf), Theorem 1 and numerical examples. Supplied project manuscript.
8. Samarth. [Current v3 computational handoff](sources/samarth/README.md), [experiment definitions](sources/samarth/run_experiments.py), and [data dictionary](sources/samarth/DATA_DICTIONARY.md). Numerical source for the comparisons. Reproduction details for Bryan's analysis are in [analysis_methods.md](analysis_methods.md).
