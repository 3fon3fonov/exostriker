"""Sign-independent AMD Hill penalty for classical Jacobi orbital rows."""
import numpy as np


def penalized_loglik(total, rows, stellar_mass):
    """Decrease an unstable model's score for either sign of log likelihood.

    Inclinations affect inferred masses; the existing planar AMD criterion
    remains unchanged and is not a full mutual-inclination stability test.
    """
    from RV_mod.jacobi import mass_a_from_jacobi_el

    rows = np.asarray(rows, dtype=float)
    masses, axes = mass_a_from_jacobi_el(rows, len(rows), stellar_mass)
    order = np.argsort(axes, kind='stable')
    for inner, outer in zip(order[:-1], order[1:]):
        alpha = axes[inner] / axes[outer]
        gamma = masses[inner] / masses[outer]
        epsilon = (masses[inner] + masses[outer]) / (stellar_mass * 1047.5654817267318)
        amd = gamma * np.sqrt(alpha) * (1. - np.sqrt(1. - rows[inner, 2]**2))
        amd += 1. - np.sqrt(1. - rows[outer, 2]**2)
        correction = 3.**(4./3.) * epsilon**(2./3.) * gamma / (1. + gamma)**2
        hill = gamma * np.sqrt(alpha) + 1.
        hill -= (1. + gamma)**1.5 * np.sqrt(alpha / (gamma + alpha) * (1. + correction))
        if amd >= hill:
            if amd <= 0:
                return -np.inf
            multiplier = 2. * np.exp(1. - hill / amd)
            return total - max(abs(total), 1.) * (multiplier - 1.)
    return total
