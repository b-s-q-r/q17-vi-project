"""Scientific invariants and independent checks of the chosen diagnostics."""
import math

import numpy as np
import pytest
from scipy.special import log_ndtr, logsumexp

from diagnostics import q_reflection, fixed_rotation_2d, target_skewness_1d


def test_reflection_centered_correlated_gaussian_is_zero():
    mu = np.array([2., -1.])
    cov = np.array([[2., .6], [.6, 1.]])
    precision = np.linalg.inv(cov)
    def log(x):
        centered = x - mu
        return -.5 * np.sum((centered @ precision) * centered, axis=1)
    result = q_reflection(log, mu, cov, n=1000)
    assert result['p90'] < 1e-13


def test_reflection_is_invariant_to_log_normalizer():
    log = lambda x: -.5*x[:, 0]**2 + log_ndtr(3*x[:, 0])
    baseline = q_reflection(log, [.7], [[.4]], n=1000)
    shifted = q_reflection(lambda x: log(x) + 12.5, [.7], [[.4]], n=1000)
    assert baseline['p90'] > 0
    np.testing.assert_allclose([baseline['p90'], baseline['mean']],
                               [shifted['p90'], shifted['mean']], rtol=1e-13, atol=1e-13)


def test_radial_rotation_is_zero():
    def potential(x):
        radius_sq = np.sum(x*x, axis=1)
        return radius_sq/2 + radius_sq**2/4
    result = fixed_rotation_2d(potential, n=2000)
    assert result['rotation_p90'] < 1e-12
    assert result['reflection_p90'] < 1e-13


def test_reflection_cannot_detect_even_nonradial_potential():
    potential = lambda x: np.sum(x*x, axis=1)/2 + x[:, 1]**4/4
    result = fixed_rotation_2d(potential, n=2000)
    assert result['rotation_p90'] > .5
    assert result['reflection_p90'] < 1e-13
    shifted = fixed_rotation_2d(lambda x: potential(x) + 5, n=2000)
    np.testing.assert_allclose(result['rotation_p90'], shifted['rotation_p90'], atol=1e-13)


def test_fixed_rotation_reproduces_v3_reference_value():
    # Published v3 family-B epsilon=1 uses the same seed and 20,000 points.
    potential = lambda x: np.sum(x*x, axis=1)/2 + x[:, 1]**4/4
    result = fixed_rotation_2d(potential)
    np.testing.assert_allclose(result['rotation_p90'], 1.987223, rtol=1e-6)


def test_normal_target_skewness_is_zero():
    mean, sd = 1.7, .8
    log = lambda x: -.5*((x[:, 0]-mean)/sd)**2
    result = target_skewness_1d(log, mean, sd)
    assert abs(result['skewness']) < 1e-12


def test_mixture_target_skewness_matches_analytic_moment():
    weights = np.array([.7, .3])
    means = np.array([-3., 3.])
    mean = float(weights @ means)
    offsets = means - mean
    variance = float(weights @ (1 + offsets**2))
    third = float(weights @ (offsets**3 + 3*offsets))
    log = lambda x: logsumexp(np.log(weights) - .5*(x-means)**2, axis=1)
    result = target_skewness_1d(log, mean, math.sqrt(variance))
    np.testing.assert_allclose(result['skewness'], third/variance**1.5, rtol=1e-10, atol=1e-12)
    shifted = target_skewness_1d(lambda x: log(x)+80., mean, math.sqrt(variance))
    np.testing.assert_allclose(shifted['skewness'], result['skewness'], rtol=1e-11, atol=1e-12)


@pytest.mark.parametrize('a', [.05, 2., 10.])
def test_skew_normal_target_skewness_matches_analytic_formula(a):
    mean = math.sqrt(2/math.pi)*a/math.sqrt(1+a*a)
    sd = math.sqrt(1-mean*mean)
    expected = (4-math.pi)/2 * mean**3/sd**3
    log = lambda x: -.5*x[:, 0]**2 + log_ndtr(a*x[:, 0])
    result = target_skewness_1d(log, mean, sd)
    np.testing.assert_allclose(result['skewness'], expected, rtol=1e-8, atol=1e-12)
