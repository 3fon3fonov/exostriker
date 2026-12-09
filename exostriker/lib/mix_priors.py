"""Additional one-dimensional priors shared by optimization and sampling.

Angles are stored in degrees. Each registered family supplies its physical
domain, normalized log density, and inverse CDF. New families belong here so
MCMC and nested sampling cannot acquire different prior definitions.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class AngularPrior:
    """Describe isotropic inclination density, including its uniform-cos alias.

    Both UI choices induce the same sine density with respect to inclination.
    Separate persistent names retain the user's chosen expression of the prior.
    """

    name: str
    maximum: float

    def integral(self, lower, upper):
        """Integrate the angular factor over an interval in radians."""
        midpoint = (upper + lower) / 2.0
        half_width = (upper - lower) / 2.0
        return 2.0 * np.sin(midpoint) * np.sin(half_width)

    def logpdf(self, value, lower, upper):
        """Return the normalized density with respect to degrees."""
        if not np.isfinite(value) or not lower <= value <= upper:
            return -np.inf
        angle = np.deg2rad(value)
        density = np.sin(angle)
        if value == 0.0 or value == 180.0:
            return -np.inf
        normalization = self.integral(np.deg2rad(lower), np.deg2rad(upper))
        return np.log(density) + np.log(np.pi / 180.0) - np.log(normalization)

    def transform(self, probability, lower, upper):
        """Map a unit-cube coordinate to the truncated angular density."""
        if not np.isfinite(probability) or not 0.0 <= probability <= 1.0:
            raise ValueError('Prior probabilities must be between zero and one.')
        if probability == 0.0:
            return lower
        if probability == 1.0:
            return upper
        low_angle = np.deg2rad(lower)
        high_angle = np.deg2rad(upper)
        # Half-angle forms retain precision near the poles.
        if lower > 90.0:
            low_tail = np.sin(np.deg2rad(180.0 - lower) / 2.0)**2
            high_tail = np.sin(np.deg2rad(180.0 - upper) / 2.0)**2
            tail = (1.0 - probability) * low_tail + probability * high_tail
            angle = np.pi - 2.0 * np.arcsin(np.sqrt(np.clip(tail, 0.0, 1.0)))
        else:
            low_cdf = np.sin(low_angle / 2.0)**2
            high_cdf = np.sin(high_angle / 2.0)**2
            cdf = (1.0 - probability) * low_cdf + probability * high_cdf
            angle = 2.0 * np.arcsin(np.sqrt(np.clip(cdf, 0.0, 1.0)))
        return float(np.clip(np.rad2deg(angle), lower, upper))


# Zero means no additional prior. Codes are persistent session/sampler values.
FAMILIES = {
    1: AngularPrior('sin', 180.0),
    2: AngularPrior('cos', 180.0),
}


def ensure_settings(session):
    """Add disabled defaults to old sessions without replacing saved settings."""
    for family in FAMILIES.values():
        attribute = 'i_' + family.name + '_pr'
        if not hasattr(session, attribute):
            setattr(session, attribute, {})
        settings = getattr(session, attribute)
        for slot in range(9):
            if slot not in settings:
                settings[slot] = np.array([0.0, family.maximum, False])


def enabled(session):
    """Whether an active planet has an additional prior on a free inclination."""
    ensure_settings(session)
    selected = any(
        bool(row[2])
        for family in FAMILIES.values()
        for row in getattr(session, 'i_' + family.name + '_pr').values()
    )
    if not selected:
        return False
    for slot in np.flatnonzero(session.use_planet):
        if not session.i_use[slot]:
            continue
        for family in FAMILIES.values():
            if getattr(session, 'i_' + family.name + '_pr')[slot][2]:
                return True
    return False


def prepare(session):
    """Pack extra priors in free-parameter order and intersect their supports.

    Existing bounds on the session are preserved. Only the prepared inference
    bounds are narrowed. A fixed inclination contributes no sampled prior.
    """
    ensure_settings(session)
    table = np.zeros((len(session.f_for_mcmc), 3))
    free_positions = {int(index): j for j, index in enumerate(session.f_for_mcmc)}
    dataset_count = len(session.mcmc_dataset_slots)

    for planet, slot in enumerate(session.mcmc_planet_slots):
        packed_index = 2 * dataset_count + 7 * planet + 5
        position = free_positions.get(packed_index)
        if position is None:
            continue
        selected = []
        for code, family in FAMILIES.items():
            row = getattr(session, 'i_' + family.name + '_pr')[slot]
            if row[2]:
                selected.append((code, family, row))
        if not selected:
            continue
        label = f'Planet {slot + 1} inclination'
        normal_enabled = session.nr_pr_for_mcmc[position, 2]
        jeffreys_enabled = session.jeff_pr_for_mcmc[position, 2]
        if len(selected) != 1 or normal_enabled or jeffreys_enabled:
            raise ValueError(label + ': select only one of Gaussian, Jeffreys, sin(i), or uniform cos(i).')

        code, family, row = selected[0]
        lower, upper = np.asarray(row[:2], dtype=float)
        if not np.isfinite([lower, upper]).all() or not 0.0 <= lower < upper <= family.maximum:
            raise ValueError(label + f': {family.name}(i) requires 0 <= minimum < maximum <= {family.maximum:g} degrees.')
        bounds = session.b_for_mcmc[position]
        lower = max(lower, bounds[0])
        upper = min(upper, bounds[1])
        if lower >= upper:
            raise ValueError(label + ': Mix prior range and inclination bounds do not overlap.')
        # Python callers may supply integer bounds; retain fractional limits.
        session.b_for_mcmc = np.asarray(session.b_for_mcmc, dtype=float)
        session.b_for_mcmc[position] = [lower, upper]
        table[position] = [code, lower, upper]

    session.mix_pr_for_mcmc = table


def prior_bundle(session):
    """Keep the established Gaussian/Jeffreys API and append the extra table."""
    priors = [np.asarray(session.nr_pr_for_mcmc),
              np.asarray(session.jeff_pr_for_mcmc)]
    if hasattr(session, 'mix_pr_for_mcmc'):
        priors.append(np.asarray(session.mix_pr_for_mcmc))
    return priors


def logprior(parameters, table):
    """Sum additional normalized log densities in prepared parameter order."""
    result = 0.0
    for position in np.flatnonzero(table[:, 0]):
        code, lower, upper = table[position]
        family = FAMILIES[int(code)]
        result += family.logpdf(parameters[position], lower, upper)
    return result


def transform(probability, row):
    """Use the registered inverse CDF for one prepared prior row."""
    code, lower, upper = row
    return FAMILIES[int(code)].transform(probability, lower, upper)
