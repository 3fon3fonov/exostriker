"""Read-only circular sky-motion searches in absolute along-scan astrometry."""
from dataclasses import dataclass
import math

import numpy as np


@dataclass
class ScanSeries:
    """One independent along-scan measurement per row, in days and mas."""

    times: np.ndarray
    residuals: np.ndarray
    errors: np.ndarray
    scan_ra: np.ndarray
    scan_dec: np.ndarray
    baseline: np.ndarray
    labels: tuple


def session_series(snapshot, source='catalogue', mission='both', baseline='five'):
    """Extract selected datasets from a private session copy, never the live fit.

    Model O-C reuses the established ExTRA evaluator, including its perspective
    mode and orbital conventions. Projecting its sky residuals back onto the
    scan recovers the original scalar residual without counting it twice.
    """
    from RV_mod.gaia_data import prepare_gaia_dataset
    from RV_mod.hipparcos_data import prepare_hipparcos_dataset
    from RV_mod.standard_astrometry import standard_astrometry_iad

    if source not in ('catalogue', 'model'):
        raise ValueError('Unknown astrometric residual source.')
    if mission not in ('both', 'gaia', 'hipp'):
        raise ValueError('Unknown astrometric mission selection.')
    columns = {
        'fixed': [], 'position': [0, 1],
        'motion': [0, 1, 3, 4], 'five': [0, 1, 2, 3, 4],
    }
    if baseline not in columns:
        raise ValueError('Unknown astrometric baseline.')

    model_parameters = None
    if source == 'model':
        import RV_mod as rv
        from mass_parameterization import model_vector

        snapshot.prepare_for_mcmc()
        model_parameters = model_vector(snapshot)
        velocity_files = [row[5] for row in snapshot.rv_data_sets.values() if len(row)]
        model_times = list(snapshot.ast_times)
        if getattr(snapshot, 'use_ast_imaging', False):
            from model_epoch import imaging_epoch
            model_times[0] = imaging_epoch(snapshot.epoch, snapshot.ast_times)

    blocks = []
    labels = []
    for kind in ('hipp', 'gaia'):
        if mission not in ('both', kind):
            continue
        datasets = getattr(snapshot, 'ast_data_sets_' + kind)
        slots = [slot for slot in range(len(datasets))
                 if len(datasets[slot]) and bool(datasets[slot][2])]
        if not slots:
            continue

        model = None
        if model_parameters is not None:
            evaluator = getattr(rv, 'ast_loglik_' + kind)
            selected_datasets = {
                slot: datasets[slot] if slot in slots else []
                for slot in range(len(datasets))
            }
            other_kind = 'hipp' if kind == 'gaia' else 'gaia'
            other_argument = {'ast_files_' + other_kind:
                              getattr(snapshot, 'ast_data_sets_' + other_kind)}
            model = evaluator(
                model_parameters, velocity_files, selected_datasets, snapshot.npl,
                snapshot.params.stellar_mass, model_times, snapshot.hkl,
                return_model=True, model_samp=2,
                v_rad=getattr(snapshot, 'ast_radial_velocity', 0.),
                astrometric_cartesian=getattr(snapshot, 'astrometric_cartesian', False),
                node_convention=getattr(snapshot, 'astrometric_node_convention', 'legacy_stellar'),
                **other_argument,
            )
            if model is None or np.isscalar(model):
                raise ValueError('The current astrometric model could not be evaluated.')

        for slot in slots:
            dataset = datasets[slot]
            if kind == 'gaia':
                data = prepare_gaia_dataset(dataset, allow_residuals=True)
                reference_year = 2017.5
            else:
                data = prepare_hipparcos_dataset(dataset)
                reference_year = 1991.25
            data = np.asarray(data, dtype=float)
            scan_norm = data[0] ** 2 + data[1] ** 2
            if not np.all(np.isfinite(scan_norm)) or np.any(scan_norm <= 0.):
                raise ValueError('Astrometric scan directions must be finite and nonzero.')
            # Hipparcos IAD coefficients are rounded. Keep their published scale
            # in the trial model, as the existing astrometric likelihood does.
            # Recover IAD times without dividing by a vanishing scan component.
            relative_years = (data[0] * data[3] + data[1] * data[4]) / scan_norm
            times = 2451545. + (reference_year - 2000. + relative_years) * 365.25
            if source == 'catalogue':
                residuals = standard_astrometry_iad(
                    data, dataset[3], gaia=kind == 'gaia',
                )[-2]
            else:
                sky_residuals = model[1][slot][3]
                residuals = data[0] * sky_residuals[0] + data[1] * sky_residuals[2]
                # hip_2d uses the unit direction from atan2, even when the IAD
                # coefficients are rounded. Undo that projection's scale here.
                residuals /= np.sqrt(scan_norm)
                times = np.asarray(model[1][slot][2], dtype=float)
            nuisance = data[columns[baseline]].T
            blocks.append((times, residuals, data[-1], data[0], data[1], nuisance))
            name = 'Gaia' if kind == 'gaia' else 'Hipparcos'
            labels.append(f'{name}: {dataset[-1]} ({len(times)} scans)')

    if not blocks:
        raise ValueError('No selected Hipparcos/Gaia epoch astrometry. Enable its Fit checkbox first.')
    # Catalogue reference frames differ. Fit local baseline corrections separately
    # for each dataset, while the four trial orbital coefficients remain shared.
    count = sum(len(block[0]) for block in blocks)
    width = sum(block[-1].shape[1] for block in blocks)
    design = np.zeros((count, width))
    row_start = 0
    column_start = 0
    for block in blocks:
        nuisance = block[-1]
        row_end = row_start + nuisance.shape[0]
        column_end = column_start + nuisance.shape[1]
        design[row_start:row_end, column_start:column_end] = nuisance
        row_start = row_end
        column_start = column_end
    arrays = [np.concatenate([block[index] for block in blocks]) for index in range(5)]
    return ScanSeries(*arrays, design, tuple(labels))


def frequency_grid(times, minimum_period, maximum_period, oversampling=10., limit=200000):
    """Uniform frequencies with spacing no larger than 1/(span*oversampling)."""
    settings = np.array([minimum_period, maximum_period, oversampling], dtype=float)
    if not np.all(np.isfinite(settings)) or np.any(settings <= 0.):
        raise ValueError('Period limits and oversampling must be finite and positive.')
    if maximum_period <= minimum_period:
        raise ValueError('Maximum period must exceed minimum period.')
    span = float(np.ptp(times))
    if not np.isfinite(span) or span <= 0.:
        raise ValueError('At least two distinct observation times are required.')
    low = 1. / maximum_period
    high = 1. / minimum_period
    count = max(2, math.ceil((high - low) * span * oversampling) + 1)
    if count > limit:
        raise ValueError(
            f'The requested grid has {count:,} frequencies (limit {limit:,}). '
            'Increase the minimum period or reduce oversampling.'
        )
    return np.linspace(low, high, count)


def _column_space(design):
    """Use a scaled SVD to handle degenerate baseline columns safely."""
    if not design.shape[1]:
        return np.empty((len(design), 0))
    scales = np.linalg.norm(design, axis=0)
    nonzero = scales > 0.
    if not np.any(nonzero):
        return np.empty((len(design), 0))
    scaled = design[:, nonzero] / scales[nonzero]
    vectors, values, _ = np.linalg.svd(scaled, full_matrices=False)
    tolerance = np.finfo(float).eps * max(scaled.shape) * values[0]
    return vectors[:, values > tolerance]


def grid_fap_bounds(power, chi2_null, ranks, count, baseline_rank):
    """Bound the FAP of the largest normalized power on this finite grid.

    At each frequency the null distribution is Beta(r/2, (n-p-r)/2),
    with r the additional design rank (Delisle & Segransan 2022, Table 1).
    Summing the single-frequency tails gives a Bonferroni upper bound,
    valid without assuming independent frequencies. This is conditional on
    fixed session orbits and independent Gaussian errors with the given weights.
    """
    from scipy.optimize import brentq
    from scipy.special import betaincc

    rank_values, rank_counts = np.unique(ranks, return_counts=True)
    active = rank_values > 0
    rank_values = rank_values[active]
    rank_counts = rank_counts[active]
    residual_dof = count - baseline_rank - rank_values
    if chi2_null <= 0. or not len(rank_values) or np.any(residual_dof <= 0):
        return None

    def upper_bound(normalized_power):
        tails = betaincc(rank_values / 2., residual_dof / 2., normalized_power)
        return min(1., float(rank_counts @ tails))

    peak = float(np.clip(2. * np.max(power) / chi2_null, 0., 1.))
    thresholds = {}
    for level in (.1, .01, .001):
        thresholds[level] = brentq(
            lambda value: upper_bound(value) - level, 0., 1., xtol=1e-14,
        )
    return dict(peak_upper_bound=upper_bound(peak), thresholds=thresholds)


def scan_periodogram(series, frequencies, progress=None, cancelled=None):
    """Profile linear baseline and sky sine coefficients at every frequency.

    Fixed independent Gaussian scan errors imply delta lnL = delta chi2 / 2.
    RA-only and Dec-only traces are separate projected two-coefficient searches,
    not independent data or additive pieces of the joint periodogram.
    """
    times, residuals, errors, scan_ra, scan_dec = (
        np.asarray(value, dtype=float) for value in (
            series.times, series.residuals, series.errors,
            series.scan_ra, series.scan_dec,
        )
    )
    count = len(times)
    if any(value.shape != (count,) for value in (times, residuals, errors, scan_ra, scan_dec)):
        raise ValueError('Astrometric data arrays must have matching lengths.')
    design = np.asarray(series.baseline, dtype=float)
    if design.ndim != 2 or design.shape[0] != count:
        raise ValueError('Baseline design does not match the observations.')
    if not all(np.all(np.isfinite(value)) for value in
               (times, residuals, errors, scan_ra, scan_dec, design)):
        raise ValueError('Astrometric inputs must be finite.')
    if np.any(errors <= 0.):
        raise ValueError('Astrometric uncertainties must be positive.')
    frequencies = np.asarray(frequencies, dtype=float)
    if (frequencies.ndim != 1 or not frequencies.size
            or not np.all(np.isfinite(frequencies)) or np.any(frequencies <= 0.)):
        raise ValueError('Trial frequencies must be finite and positive.')

    nuisance = _column_space(design / errors[:, None])
    if count <= nuisance.shape[1] + 4:
        raise ValueError('Too few scans for the selected baseline and a four-coefficient orbit.')
    weighted = residuals / errors
    baseline_residual = weighted - nuisance @ (nuisance.T @ weighted)
    chi2_null = float(baseline_residual @ baseline_residual)
    normalization = float(np.sum(np.log(2. * np.pi * errors ** 2)))
    null_lnlike = -.5 * (chi2_null + normalization)
    centered_times = times - np.min(times)
    weights = 1. / errors ** 2
    weights /= np.sum(weights)
    improvements = np.zeros((3, len(frequencies)))
    window = np.zeros(len(frequencies))
    ranks = np.zeros((3, len(frequencies)), dtype=int)

    for index, frequency in enumerate(frequencies):
        if cancelled is not None and cancelled():
            raise InterruptedError('Astrometric periodogram cancelled.')
        angle = 2. * np.pi * frequency * centered_times
        cosine = np.cos(angle)
        sine = np.sin(angle)
        orbit = np.column_stack((
            scan_ra * cosine, scan_ra * sine,
            scan_dec * cosine, scan_dec * sine,
        )) / errors[:, None]
        orbit -= nuisance @ (nuisance.T @ orbit)
        for trace, columns in enumerate((slice(None), slice(0, 2), slice(2, 4))):
            basis = _column_space(orbit[:, columns])
            ranks[trace, index] = basis.shape[1]
            projection = basis.T @ baseline_residual
            improvement = float(projection @ projection)
            improvements[trace, index] = min(chi2_null, max(0., improvement)) / 2.
        window[index] = (weights @ cosine) ** 2 + (weights @ sine) ** 2
        if progress is not None and (index % 32 == 0 or index == len(frequencies) - 1):
            progress(int(100 * (index + 1) / len(frequencies)))

    fap = {}
    for trace, name in enumerate(('joint', 'ra', 'dec')):
        fap[name] = grid_fap_bounds(
            improvements[trace], chi2_null, ranks[trace], count, nuisance.shape[1],
        )

    return dict(
        frequencies=frequencies.copy(), periods=1. / frequencies,
        joint=improvements[0], ra=improvements[1], dec=improvements[2],
        window=window, chi2_null=chi2_null, null_lnlike=null_lnlike,
        baseline_rank=nuisance.shape[1], orbit_rank=ranks[0],
        ra_rank=ranks[1], dec_rank=ranks[2], fap=fap,
        span=float(np.ptp(times)), count=count, labels=series.labels,
    )
