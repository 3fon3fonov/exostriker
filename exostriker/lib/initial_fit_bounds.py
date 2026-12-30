"""Validate the starting inference coordinates before launching a GUI worker."""

import numpy as np


def validate_initial_bounds(session):
    """Use the same free coordinates and effective limits as the samplers."""
    session.bound_error = False
    session.bound_error_msg = ''

    try:
        session.prepare_for_mcmc(rtg=session.rtg)
        for index, (value, limits, label) in enumerate(zip(
                session.par_for_mcmc, session.b_for_mcmc, session.e_for_mcmc)):
            lower, upper = limits
            if (not np.isfinite(value) or np.isnan(lower) or np.isnan(upper)
                    or not lower <= value <= upper):
                priors = getattr(session, 'jeff_pr_for_mcmc', [])
                if index < len(priors):
                    prior_lower, prior_upper, enabled = priors[index]
                    if enabled and (value < prior_lower or value > prior_upper):
                        raise ValueError(
                            f'Parameter {label} = {value:g} is outside the enabled '
                            f'Jeffreys prior support [{prior_lower:g}, {prior_upper:g}]. '
                            'Wider hard bounds do not override this prior. '
                            'In Limits and Priors, open the Jeffreys tab for this '
                            'parameter and adjust its limits or disable the prior, '
                            'or choose a starting value within its support.'
                        )
                raise ValueError(
                    f'Parameter {label} is initially out of bounds: '
                    f'{value:g} outside [{lower:g}, {upper:g}]. '
                    'Please set the initial parameters within the parameter limits!'
                )
    except ValueError as error:
        session.bound_error = True
        session.bound_error_msg = str(error)
        return False

    return True
