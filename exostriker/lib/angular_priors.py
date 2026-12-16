"""Wrapped Gaussian densities and hard angular domains, in degrees."""

import numpy as np
from scipy.special import log_ndtr, logsumexp, ndtr
from scipy.stats import truncnorm
from scipy.optimize import brentq


PERIOD = 360.


def angular_indices(session):
    """Use packed orbital coordinates, never editable parameter labels."""
    start = 2 * len(session.mcmc_dataset_slots)
    columns = (4, 6) if session.hkl else (3, 4, 6)
    return {start + 7 * planet + column
            for planet in range(len(session.mcmc_planet_slots)) for column in columns}


def prepare(session):
    """Mark wrapped normal priors without changing saved Gaussian settings."""
    indices = angular_indices(session)
    session.angular_pr_for_mcmc = np.array(
        [int(index) in indices for index in session.f_for_mcmc], dtype=bool)
    session.nr_pr_for_mcmc = np.array(session.nr_pr_for_mcmc, dtype=float, copy=True)
    for position in np.flatnonzero(session.angular_pr_for_mcmc):
        if session.nr_pr_for_mcmc[position, 2]:
            session.nr_pr_for_mcmc[position, 2] = 2.


def full_circle(bounds, angular):
    bounds = np.asarray(bounds, float).reshape(-1, 2)
    return np.asarray(angular, bool) & np.isfinite(bounds).all(axis=1) & np.isclose(
        bounds[:, 1] - bounds[:, 0], PERIOD, rtol=0., atol=1.e-10)


def wrap_parameters(values, bounds, periodic):
    """Canonicalize full circles; restricted coordinates remain unchanged."""
    result = np.array(values, dtype=float, copy=True)
    bounds = np.asarray(bounds, float)
    result[periodic] = bounds[periodic, 0] + (
        result[periodic] - bounds[periodic, 0]) % PERIOD
    return result


def _log_interval(a, b):
    if a >= 0.:
        return _log_interval(-b, -a)
    if b <= 0.:
        high, low = log_ndtr(b), log_ndtr(a)
        return high + np.log(-np.expm1(low-high))
    return np.log(ndtr(b)-ndtr(a))


def _images(mean, sigma, lower, upper):
    center = lower + (mean-lower) % PERIOD
    count = int(np.ceil((upper-lower)/PERIOD)) + 2
    centers = center + PERIOD*np.arange(-count, count+1)
    weights = np.array([_log_interval((lower-c)/sigma, (upper-c)/sigma)
                        for c in centers])
    return centers, weights


def _fourier(value, mean, sigma):
    n = np.arange(1., 17.)
    frequency = n * (2.*np.pi/PERIOD)
    coefficients = np.exp(-.5*(sigma*frequency)**2)
    phase = frequency*(value-mean)
    density = (1.+2.*np.sum(coefficients*np.cos(phase)))/PERIOD
    return density, coefficients, frequency


def _fourier_integral(lower, upper, mean, sigma):
    _, coefficients, frequency = _fourier(lower, mean, sigma)
    return ((upper-lower) + 2.*np.sum(coefficients * (
        np.sin(frequency*(upper-mean))-np.sin(frequency*(lower-mean))) / frequency))/PERIOD


def logpdf(value, mean, sigma, lower, upper):
    """Normalized wrapped normal truncated to the supplied hard bounds."""
    if (not np.isfinite([value, mean, sigma, lower, upper]).all()
            or sigma <= 0. or lower >= upper or not lower <= value <= upper):
        return -np.inf
    if sigma >= 60.:
        density, _, _ = _fourier(value, mean, sigma)
        return np.log(density)-np.log(_fourier_integral(lower, upper, mean, sigma))
    centers, weights = _images(mean, sigma, lower, upper)
    exponents = -.5*((value-centers)/sigma)**2
    return logsumexp(exponents)-np.log(sigma)-.5*np.log(2.*np.pi)-logsumexp(weights)


def transform(probability, mean, sigma, lower, upper):
    """Map a unit probability to the wrapped density inside hard bounds."""
    if (not np.isfinite([probability, mean, sigma, lower, upper]).all()
            or not 0. <= probability <= 1. or sigma <= 0. or lower >= upper):
        raise ValueError('Wrapped Gaussian requires finite bounds, positive sigma, and a unit probability.')
    if probability == 0.:
        return lower
    if probability == 1.:
        return upper
    if sigma >= 60.:
        norm = _fourier_integral(lower, upper, mean, sigma)
        return brentq(lambda value: _fourier_integral(lower, value, mean, sigma)/norm-probability,
                      lower, upper, xtol=1.e-12)
    # A mixture of truncated Gaussian images has exactly the wrapped density.
    centers, logweights = _images(mean, sigma, lower, upper)
    weights = np.exp(logweights-logsumexp(logweights))
    cumulative = np.cumsum(weights)
    index = min(int(np.searchsorted(cumulative, probability, side='right')), len(centers)-1)
    previous = cumulative[index-1] if index else 0.
    local = np.clip((probability-previous)/weights[index], 0., 1.)
    center = centers[index]
    value = truncnorm.ppf(local, (lower-center)/sigma, (upper-center)/sigma,
                         loc=center, scale=sigma)
    return float(np.clip(value, lower, upper))
