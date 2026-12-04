"""Absolute sampler counts with compatibility for dimension-scaled sessions."""
import math


SETTINGS = {
    'mcmc': ('mcmc_nwalkers', 'nwalkers_fact', 100, 10),
    'nested': ('ns_nlive', 'live_points_fact', 1000, 4),
}


def ensure_sampling_counts(session):
    """Mark legacy count settings before session defaults are copied into them."""
    for absolute, factor, _, default_factor in SETTINGS.values():
        if factor not in session.__dict__:
            session.__dict__[factor] = default_factor
        if not hasattr(session, absolute):
            # None retains the old factor interpretation until explicitly edited.
            setattr(session, absolute, None)


def _positive_integer(value, label):
    """Reject invalid counts without truncating fractional script inputs."""
    if isinstance(value, bool):
        raise ValueError(f'{label} must be a positive integer.')
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f'{label} must be a positive integer.') from None
    if not math.isfinite(number) or not number.is_integer() or number <= 0.:
        raise ValueError(f'{label} must be a positive integer.')
    return int(number)


def sampling_count(session, sampler, ndim=None):
    """Resolve direct counts, or reproduce a legacy factor times current ndim.

    For GUI display, prepare the actual parameter packing only for old sessions.
    A model with no free parameters displays the new default; sampling such a
    model is rejected separately. Merely viewing settings never changes them.
    """
    absolute, factor, default_count, default_factor = SETTINGS[sampler]
    count = getattr(session, absolute, None)
    if count is not None:
        return _positive_integer(count, absolute)
    multiplier = _positive_integer(getattr(session, factor, default_factor), factor)
    if ndim is None:
        session.prepare_for_mcmc()
        ndim = len(session.par_for_mcmc)
    if ndim == 0:
        return default_count
    return multiplier * ndim


def validate_sampling_count(count, ndim, sampler):
    """Fail before starting worker pools for unsupported sampler dimensions."""
    if ndim <= 0:
        raise ValueError('Select at least one free parameter before sampling.')
    if sampler == 'mcmc' and count < 2 * ndim:
        raise ValueError(
            f'MCMC requires at least {2 * ndim} walkers for {ndim} free parameters; '
            f'the requested count is {count}.'
        )
    if sampler == 'nested' and count <= ndim:
        raise ValueError(
            f'Nested sampling requires more than {ndim} live points for '
            f'{ndim} free parameters; the requested count is {count}.'
        )
