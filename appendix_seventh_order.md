# Appendix: the small-skewness mean error has a seventh-order leading term

This project derivation was developed while reconciling the mean-theory draft with the numerical experiments. It concerns the **standard skew-normal target and a Gaussian approximation whose mean and variance are both optimized**. Samarth's high-precision script supplies complementary numerical evidence; it does not contain this derivation. The result should be reviewed with the theory section before the final group submission.

Here \(a\) denotes the skew-normal shape parameter. We use \(c\) for a candidate reflection center and \(c_7\) for the seventh-order coefficient. This is a local result for one target family; its relationship to Q17's global-defect question is explained below.

## Statement

Let

\[
p_a(x)=2\phi(x)\Phi(ax),\qquad q_a=\mathcal N(m(a),v(a)),
\]

where \(\phi\) and \(\Phi\) are the standard normal density and distribution function, and \(q_a\) minimizes \(\mathrm{KL}(q\|p_a)\) over Gaussian means and positive variances. Write \(k=\sqrt{2/\pi}\). As \(a\to0\),

\[
m(a)-\mathbb E_{p_a}X=c_7\,a^7+O(a^9),
\qquad
c_7=\frac{k^3(2k^2-1)(3k^2-2)}{3}
\approx-0.00417026186542.
\]

In particular, the first nonzero term in the signed mean error is seventh order. This does not contradict a loose \(O(a^6)\) upper-order statement, but it does contradict a claim that the leading error is a nonzero multiple of \(a^6\).

## Joint stationarity equations

Define the inverse Mills ratio \(r(t)=\phi(t)/\Phi(t)\). It satisfies

\[
r'(t)=-t\,r(t)-r(t)^2.
\]

The target potential, up to an additive constant, is

\[
V_a(x)=\frac{x^2}{2}-\log\Phi(ax).
\]

For \(X\sim\mathcal N(m,v)\), the mean and variance stationarity conditions give

\[
m=a\,\mathbb E_q[r(aX)],\qquad
v\{1-a^2\mathbb E_q[r'(aX)]\}=1.
\tag{A1}
\]

The second equation is essential: treating the fitted variance as fixed would describe a different optimization problem.

## Coefficient calculation

Expand \(r(t)=\sum_{n\ge0}r_nt^n\), with \(r_0=k\). The differential identity yields the coefficient recurrence

\[
(n+1)r_{n+1}
=-\mathbf1_{\{n\ge1\}}r_{n-1}
-\sum_{j=0}^{n}r_jr_{n-j}.
\tag{A2}
\]

Gaussian raw moments are polynomials in \(m\) and \(v\):

\[
\mathbb E_q[X^n]
=\sum_{j=0}^{\lfloor n/2\rfloor}
\frac{n!}{(n-2j)!\,2^j j!}\,m^{n-2j}v^j.
\tag{A3}
\]

Substituting (A2) and (A3) into both equations in (A1), and matching coefficients, gives

\[
\begin{aligned}
m(a)&=ka-\frac{k}{2}a^3+\frac{3k}{8}a^5
+\left[-\frac{5k}{16}+c_7\right]a^7+O(a^9),\\
v(a)&=1-k^2a^2+k^2a^4
+\left[-\frac{3k^2}{2}+2k^4-2k^6\right]a^6+O(a^8).
\end{aligned}
\tag{A4}
\]

The target mean is available exactly:

\[
\mathbb E_{p_a}X=\frac{ka}{\sqrt{1+a^2}}
=ka-\frac{k}{2}a^3+\frac{3k}{8}a^5-\frac{5k}{16}a^7+O(a^9).
\tag{A5}
\]

Thus all displayed terms below order seven cancel. Subtracting (A5) from (A4) proves the stated coefficient. The accompanying [exact rational-polynomial calculation](code/derive_order.py) verifies zero stationarity residuals through the required orders. The factorization of \(c_7\), with \(k^2=2/\pi\), shows that it is nonzero and negative.

## Why the local expansion describes the VI optimum

A finite Taylor expansion requires differentiability near zero; it does not require assuming convergence of an infinite power series. The relevant regularity follows directly here.

For \(x\ge0\),

\[
\frac{\Phi(-x)}{\phi(x)}
=\int_0^\infty e^{-xu-u^2/2}\,du.
\]

Restricting this integral to \([0,1/(x+1)]\) shows that \(r(-x)\le e^{3/2}(x+1)\). On the positive half-line \(r\) is bounded. Its differential recurrence then gives polynomial growth bounds on every derivative needed above. In a neighborhood of \((a,m,v)=(0,0,1)\), these derivatives have integrable Gaussian envelopes, which justify differentiation of the expectations in (A1).

The Jacobian of the left-hand sides of (A1), after moving the constants to the left, with respect to \((m,v)\) is the identity at \((0,0,1)\). The implicit function theorem therefore supplies a smooth local solution.

To identify it with the global variational optimum, write \(s=\sqrt v>0\). The objective, apart from constants, is

\[
J_a(m,s)=\frac{m^2+s^2}{2}
-\mathbb E_{Z\sim\mathcal N(0,1)}[\log\Phi(a(m+sZ))]
-\log s.
\]

The normal distribution function is log-concave: \(r'(t)<0\), using \(r(t)>-t\) for \(t<0\) and the differential identity above. Hence the expectation term with its minus sign is convex in \((m,s)\). The quadratic term makes the entire objective strongly convex. It is coercive and diverges as \(s\downarrow0\), so its stationary point is the unique global minimum.

Finally, reflection of the target under \(a\mapsto-a\), together with uniqueness, gives \(m(-a)=-m(a)\) and \(v(-a)=v(a)\). The mean and signed error contain only odd powers. Smoothness through order nine therefore justifies the \(O(a^9)\) remainder following the seventh-order term.

## Scope relative to Q17

[Q17 §§2–3.2](https://claude.ai/artifact/Ty4H7qhKYVS6o5SJsN9tRv) asks for a general reflection-defect mean bound over a **fixed-scale location family with an arbitrary positive even base**. The calculation here instead uses a Gaussian base and jointly optimizes mean and variance. Freezing the variance removes the second equation in (A1), so the cancellation above cannot be transferred to that different problem. This derivation answers the narrower question of how the joint Gaussian VI mean error behaves along the standard skew-normal family as its shape tends to zero.

There is also a distinction between small shape and small global defect. For a candidate center \(c\), Q17 defines

\[
\delta_e(V_a;c)
=\frac12\sup_{z\in\mathbb R}|V_a(c+z)-V_a(c-z)|.
\]

For every fixed nonzero shape \(a\) and every finite \(c\), this defect is infinite. To see this, write

\[
V_a(c+z)-V_a(c-z)
=2cz-\log\Phi(a(c+z))+\log\Phi(a(c-z)).
\]

The normal-tail expansion, as \(u\to\infty\), is

\[
\log\Phi(-u)
=-\frac{u^2}{2}-\log u-\frac12\log(2\pi)+O(u^{-2}).
\]

For \(a>0\), apply it to \(u=a(z-c)\) as \(z\to\infty\); the other log-CDF term tends to zero. The result is

\[
V_a(c+z)-V_a(c-z)
=-\frac{a^2}{2}z^2+O(z+\log z).
\]

For \(a<0\), reflection reverses the sign of the leading quadratic term. Its magnitude diverges in either case, and a fixed change of center cannot cancel it. Therefore

\[
\boxed{\delta_e(V_a;c)=\infty
\quad\text{for every }a\ne0\text{ and every finite }c.}
\]

At \(a=0\), the target is standard Gaussian: the defect is zero at \(c=0\) and infinite at any nonzero \(c\), since the reflection difference is then \(2cz\).

Consequently, sending \(a\) to zero through nonzero values does **not** send Q17's uniform reflection defect to zero. The seventh-order result is useful local progress on the broader approximate-symmetry question, but it is not a finite-global-defect mean bound or a solution of Q17's whole mean-recovery class. It also does not contradict such a bound: the global-defect formulation permits a vacuous conclusion when its defect is infinite.

## Relation to the numerical results

The finite-range fitted slopes are approximately 6.159 on \([0.2,0.8]\) and 6.942 on \([0.05,0.2]\). They describe the selected intervals; they are not limiting exponents. High-precision evaluations give

| \(a\) | \((m(a)-\mathbb E_{p_a}X)/a^7\) |
|---:|---:|
| 0.05 | −0.004147220532 |
| 0.025 | −0.004164489098 |
| 0.0125 | −0.004168817895 |
| Derived limit | −0.004170261865 |

The first two entries reproduce Samarth's [archived high-precision calculation](sources/samarth/high_precision.py); the third extends the diagnostic check closer to zero. The numerical quadrature is truncated and is not an interval-arithmetic certificate. Its agreement with the independently obtained coefficient is corroboration, while the expansion above supplies the mathematical argument.

The skew-normal's standardized skewness is proportional to \(a^3\) near zero. Consequently, the leading absolute mean error in this family is proportional to \(|\mathrm{skewness}|^{7/3}\), rather than skewness squared. No corresponding exponent is claimed for the other target families.
