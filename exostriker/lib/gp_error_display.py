"""Display saved GP uncertainties without assuming a complete kernel array."""
import numpy as np


def gp_error_text(errors, index):
    """Keep available errors; show unavailable entries explicitly in old sessions."""
    try:
        values = np.asarray(errors[index], dtype=float).reshape(-1)
    except (IndexError, KeyError, TypeError, ValueError):
        return '+/- n.a.'
    if not values.size:
        return '+/- n.a.'
    return '+/- %.3f' % np.max(np.abs(values))
