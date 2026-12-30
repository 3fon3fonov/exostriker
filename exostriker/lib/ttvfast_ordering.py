"""Keep TTVFast's Jacobi ordering internal to legacy timing calls."""

import numpy as np
import ttvfast


def ttvfast_positions(planets, stellar_mass, start, step, end):
    """Integrate in stable period order and restore public planet indices."""
    order = np.argsort([planet.period for planet in planets], kind='stable')
    sorted_planets = [planets[index] for index in order]
    result = ttvfast.ttvfast(
        sorted_planets, stellar_mass, start, step, end, input_flag=0)

    # Copy the output so remapping never mutates the integrator's buffers.
    positions = [list(column) for column in result['positions']]
    positions[0] = [int(order[int(index)]) for index in positions[0]]
    return dict(result, positions=positions)
