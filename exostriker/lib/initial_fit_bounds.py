"""Validate the starting inference coordinates before launching a GUI worker."""

import numpy as np


def validate_initial_bounds(session):
    """Use the same free coordinates and effective limits as the samplers."""
    session.bound_error = False
    session.bound_error_msg = ''

    try:
        session.prepare_for_mcmc(rtg=session.rtg)
        for value, limits, label in zip(
                session.par_for_mcmc, session.b_for_mcmc, session.e_for_mcmc):
            lower, upper = limits
            if (not np.isfinite(value) or np.isnan(lower) or np.isnan(upper)
                    or not lower <= value <= upper):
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
