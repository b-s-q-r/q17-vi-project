"""Reproducible asymmetry diagnostics for Bryan's Q17 contribution.

The reflection and rotation scores are empirical absolute *log-density*
discrepancies. They are not KL divergences, and neither a percentile nor a
sample maximum certifies a global supremum defect. Adding a constant to the
log density or potential leaves the scores unchanged in exact arithmetic.

All supplied density/potential callables receive an array of shape (n, d)
and must return one value per row. No function fits a variational model.
"""
from __future__ import annotations

from collections.abc import Callable
import math

import numpy as np
from scipy.integrate import quad

ArrayFunction = Callable[[np.ndarray], np.ndarray]


def _sample_count(n: int) -> int:
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError("n must be a positive integer")
    return int(n)


def _values(function: ArrayFunction, points: np.ndarray) -> np.ndarray:
    values = np.asarray(function(points), dtype=float)
    if values.shape != (len(points),):
        raise ValueError("the callable must return one scalar per input row")
    if not np.isfinite(values).all():
        raise ValueError("the callable returned a non-finite value")
    return values


def q_reflection(
    log_density: ArrayFunction,
    mu: np.ndarray,
    cov: np.ndarray,
    n: int = 20_000,
    seed: int = 1703,
) -> dict[str, float | int]:
    """Summarize |log p(X)-log p(2 mu-X)| for X ~ N(mu, cov).

    The fitted mean is the reflection center and the fitted Gaussian supplies
    the sampling law. This reproduces v3's current q-based score, not the
    original paper's normalized relative-log score based on target samples.
    The RNG and lower-Cholesky transformation match v3's ``record`` function.
    A fit concentrated on one mode may overlook asymmetry outside that mode.
    """
    n = _sample_count(n)
    mu = np.atleast_1d(np.asarray(mu, dtype=float))
    cov = np.asarray(cov, dtype=float)
    if mu.ndim != 1 or not np.isfinite(mu).all():
        raise ValueError("mu must be a finite vector")
    if cov.shape != (mu.size, mu.size) or not np.isfinite(cov).all():
        raise ValueError("cov must be a finite square matrix matching mu")
    if not np.allclose(cov, cov.T, rtol=1e-12, atol=1e-14):
        raise ValueError("cov must be symmetric")
    factor = np.linalg.cholesky(cov)
    z = np.random.default_rng(seed).normal(size=(n, mu.size))
    x = mu + z @ factor.T
    discrepancy = np.abs(_values(log_density, x) - _values(log_density, 2 * mu - x))
    return {
        "p90": float(np.quantile(discrepancy, 0.9)),
        "mean": float(discrepancy.mean()),
        "sample_max": float(discrepancy.max()),
        "n": n,
        "seed": int(seed),
    }


def fixed_rotation_2d(
    potential: ArrayFunction,
    n: int = 20_000,
    seed: int = 1703,
) -> dict[str, float | int]:
    """Fixed-reference rotational score for a potential in 2D reference coordinates.

    Let Y ~ N(0,I_2) and O be an independent Haar-uniform element of O(2).
    Summarize |W(Y)-W(OY)|, and compute reflection p90 from |W(Y)-W(-Y)|.
    The potential must already be expressed in the declared fixed center/shape
    coordinates. Passing a potential whitened by the fitted covariance would
    define a different score. The draw order exactly matches v3's
    ``q17.group.fixed_rotation_draws`` (normal points, angles, then signs).
    """
    n = _sample_count(n)
    rng = np.random.default_rng(seed)
    y = rng.normal(size=(n, 2))
    angles = rng.uniform(0, 2 * np.pi, n)
    cosine, sine = np.cos(angles), np.sin(angles)
    reflected_y = y.copy()
    reflected_y[:, 1] *= rng.choice([-1, 1], n)
    rotated_y = np.column_stack([
        cosine * reflected_y[:, 0] - sine * reflected_y[:, 1],
        sine * reflected_y[:, 0] + cosine * reflected_y[:, 1],
    ])
    values = _values(potential, y)
    rotation = np.abs(values - _values(potential, rotated_y))
    reflection = np.abs(values - _values(potential, -y))
    return {
        "rotation_p90": float(np.quantile(rotation, 0.9)),
        "rotation_mean": float(rotation.mean()),
        "rotation_sample_max": float(rotation.max()),
        "reflection_p90": float(np.quantile(reflection, 0.9)),
        "n": n,
        "seed": int(seed),
    }


def target_skewness_1d(
    log_density: ArrayFunction,
    true_mean: float,
    true_sd: float,
    epsabs: float = 2e-11,
    epsrel: float = 2e-11,
) -> dict[str, float]:
    """Target standardized third central moment by adaptive quadrature.

    The caller supplies the target's mean and standard deviation, rather than
    the fitted Gaussian's moments. We integrate in standardized coordinates
    u=(x-true_mean)/true_sd. Dividing by the integrated density also permits an
    unnormalized log density and removes any additive log-density constant.
    Subtracting the largest log density on a short fixed reference grid avoids
    unnecessary under/overflow for the supplied project targets. This is a
    numerical calculation, not a tail certificate for arbitrary densities.

    ``integration_error_estimate`` propagates QUADPACK's reported errors in
    the numerator and denominator only; it excludes uncertainty in the supplied
    target moments and is not a rigorous error bound. Existence of a finite
    third absolute moment is required.
    """
    mean, sd = float(true_mean), float(true_sd)
    if not math.isfinite(mean) or not math.isfinite(sd) or sd <= 0:
        raise ValueError("true_mean must be finite and true_sd finite and positive")
    if epsabs <= 0 or epsrel <= 0:
        raise ValueError("quadrature tolerances must be positive")
    grid = mean + sd * np.array([-8., -4., -2., -1., 0., 1., 2., 4., 8.])
    log_reference = float(np.max(_values(log_density, grid[:, None])))

    def weight(u: float) -> float:
        point = np.array([[mean + sd * u]])
        log_value = float(_values(log_density, point)[0])
        return math.exp(log_value - log_reference)

    # Split about the supplied mean so opposite-sign contributions are visible
    # to the integrator separately. QUADPACK itself handles the infinite tails.
    numerator = denominator = error_num = error_den = 0.0
    for low, high in [(-np.inf, 0.), (0., np.inf)]:
        z, zerr = quad(weight, low, high, epsabs=epsabs, epsrel=epsrel, limit=300)
        m3, m3err = quad(lambda u: u**3 * weight(u), low, high,
                        epsabs=epsabs, epsrel=epsrel, limit=300)
        denominator += z
        error_den += zerr
        numerator += m3
        error_num += m3err
    if not math.isfinite(denominator) or denominator <= 0 or not math.isfinite(numerator):
        raise ValueError("quadrature did not produce finite normalizer and third moment")
    skewness = numerator / denominator
    error = (error_num + abs(skewness) * error_den) / denominator
    return {
        "skewness": float(skewness),
        "abs_skewness": float(abs(skewness)),
        "integration_error_estimate": float(error),
        "scaled_normalizer": float(denominator),
    }
