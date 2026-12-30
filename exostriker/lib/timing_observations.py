"""Independent observation masks for optional transit duration and depth."""
import numpy as np


def optional_mask(record, kind, shape=None):
    """Keep valid optional measurements without dropping their transit times."""
    value_index, error_index = (8, 9) if kind == 'duration' else (6, 7)
    values = np.asarray(record[value_index], float)
    errors = np.asarray(record[error_index], float)
    if shape is None:
        shape = np.shape(record[1])
    if values.shape != shape or errors.shape != values.shape:
        raise ValueError('Optional timing measurements must match the transit rows.')
    return np.isfinite(values) & np.isfinite(errors) & (errors > 0.)
