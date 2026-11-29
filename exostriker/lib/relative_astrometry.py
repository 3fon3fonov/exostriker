"""Relative companion astrometry in mas, with explicit coordinate conventions."""
from pathlib import Path
import re

import numpy as np


def enabled(session):
    """Whether relative astrometry is an active fitted component."""
    return bool(session.type_fit.get('AST') and getattr(session, 'use_ast_imaging', False))


def metadata(record):
    """Retain the eight legacy fields; optional metadata occupies field eight."""
    if len(record) > 8 and isinstance(record[8], dict):
        return record[8]
    return {'format': 'xy', 'units': 'mas', 'correlation': np.zeros(len(record[0]))}


def load_dataset(path, planet=1, use=False):
    """Read BJD, coordinate1, error1, coordinate2, error2[, correlation].

    Defaults are east (Delta RA cos Dec), north in mas. Optional comment headers:
    # relative_astrometry format=sep_pa units=arcsec
    # parallax_mas 51.94
    PA is always degrees, north through east. Stored angular distances are mas.
    """
    path = Path(path)
    text = path.read_text()
    info = {'format': 'xy', 'units': 'mas'}
    for line in text.splitlines():
        if not line.lstrip().startswith('#'):
            continue
        for key, value in re.findall(r'(format|units)\s*=\s*([\w]+)', line):
            info[key] = value.lower()
        fields = line.lstrip('# ').split()
        if fields[:1] == ['parallax_mas']:
            info['parallax_mas'] = float(fields[1])
    if info['format'] not in ('xy', 'sep_pa') or info['units'] not in ('mas', 'arcsec'):
        raise ValueError('Relative astrometry requires format=xy or sep_pa and units=mas or arcsec.')
    table = np.loadtxt(path, ndmin=2)
    if table.shape[1] not in (5, 6) or not len(table) or not np.all(np.isfinite(table)):
        raise ValueError('Provide five or six finite columns: BJD, position, error, position, error[, correlation].')
    if np.any(table[:, [2, 4]] <= 0.):
        raise ValueError('Relative astrometry uncertainties must be strictly positive.')
    correlation = table[:, 5] if table.shape[1] == 6 else np.zeros(len(table))
    if np.any(abs(correlation) >= 1.):
        raise ValueError('Relative astrometry correlations must be strictly between -1 and 1.')
    if info['format'] == 'sep_pa' and np.any(table[:, 1] < 0.):
        raise ValueError('Relative separations must be nonnegative.')
    if 'parallax_mas' in info and (not np.isfinite(info['parallax_mas']) or info['parallax_mas'] <= 0.):
        raise ValueError('Parallax must be finite and positive, in mas.')
    if int(planet) != planet or not 1 <= planet <= 9:
        raise ValueError('Assign relative astrometry to planet 1 through 9.')
    if info['units'] == 'arcsec':
        table[:, 1:3] *= 1000.
        if info['format'] == 'xy':
            table[:, 3:5] *= 1000.
    info['units'] = 'mas'
    info['correlation'] = correlation.copy()
    record = np.empty(9, dtype=object)
    record[:] = [*table[:, :5].T.copy(), int(planet), bool(use), path.name, info]
    return record


def pack_observations(record, dataset, planet, epoch, first_index):
    """Whiten correlated coordinate pairs for the native scalar Gaussian score."""
    info = metadata(record)
    times, first, sigma1, second, sigma2 = [np.asarray(value, float) for value in record[:5]]
    correlation = np.broadcast_to(np.asarray(info.get('correlation', 0.), float), times.shape)
    if not all(value.shape == times.shape for value in (first, sigma1, second, sigma2)):
        raise ValueError('Relative astrometry arrays have different lengths.')
    if np.any(sigma1 <= 0.) or np.any(sigma2 <= 0.) or np.any(abs(correlation) >= 1.):
        raise ValueError('Invalid relative astrometry uncertainties or correlation.')
    kinds = (6, 7) if info.get('format', 'xy') == 'xy' else (8, 9)
    meta, data = [], []
    for index, time in enumerate(times):
        coefficient = correlation[index] * sigma2[index] / sigma1[index]
        partner = first_index + len(meta) + 1
        meta.extend([[kinds[0], dataset + 1, planet + 1, 1],
                     [kinds[1], dataset + 1, planet + 1, partner]])
        data.extend([[time - epoch, first[index], sigma1[index], 0.],
                     [time - epoch, second[index] - coefficient * first[index],
                      sigma2[index] * np.sqrt(1. - correlation[index] ** 2), coefficient]])
    return meta, data


def sky_observations(record):
    """Return east/north points and propagated marginal errors for plotting."""
    if metadata(record).get('format', 'xy') == 'xy':
        return tuple(np.asarray(value) for value in (record[1], record[2], record[3], record[4]))
    separation, sigma_rho, angle, sigma_angle = [np.asarray(value, float) for value in record[1:5]]
    angle = np.deg2rad(angle)
    sigma_angle = np.deg2rad(sigma_angle)
    correlation = np.asarray(metadata(record).get('correlation', 0.))
    covariance = correlation * sigma_rho * sigma_angle
    east = separation * np.sin(angle)
    north = separation * np.cos(angle)
    var_east = (np.sin(angle) * sigma_rho) ** 2 + (separation * np.cos(angle) * sigma_angle) ** 2
    var_east += 2. * separation * np.sin(angle) * np.cos(angle) * covariance
    var_north = (np.cos(angle) * sigma_rho) ** 2 + (separation * np.sin(angle) * sigma_angle) ** 2
    var_north -= 2. * separation * np.sin(angle) * np.cos(angle) * covariance
    return east, np.sqrt(np.maximum(0., var_east)), north, np.sqrt(np.maximum(0., var_north))


def model_positions(planets, times, epoch, stellar_mass, parallax, dynamic=False,
                    step=1., tolerance=1.e-12, jacobi_mode=0, node_convention='legacy_stellar'):
    """Project companion-minus-primary offsets from primary-star RV parameters."""
    from native_transit_model import _native, _LOCK, _mass_axes, jacobi_axis_factor
    rows = np.asarray(planets, float).reshape(-1, 7).copy()
    if not len(rows):
        raise ValueError('Relative astrometry requires at least one active companion.')
    masses, axes = _mass_axes(rows, stellar_mass)
    from absolute_astrometry import imaging_orientation
    # The backend returns the Orvara relative projection. Historical ExTRA
    # sessions require the opposite companion projection at the same angles.
    orientation = imaging_orientation(node_convention)
    order = np.argsort(rows[:, 1], kind='stable')
    if dynamic:
        axes *= jacobi_axis_factor(rows, masses, stellar_mass, 'ttvfast' if jacobi_mode else 'standard')
    with _LOCK:
        east, north, status = _native().relative_astrometry_model(
            np.asarray(times, float) - epoch, rows[order, 1:], masses[order],
            axes[order] * 1.49597892e11 / 6.957e8, float(stellar_mass), 1.,
            float(parallax), int(dynamic), float(step), float(tolerance),
            1000000, int(jacobi_mode),
        )
    if status:
        raise ValueError(f'Relative astrometry model failed (status {status}).')
    original_order = np.argsort(order)
    east = east[:, original_order]
    north = north[:, original_order]
    return orientation * east, orientation * north


def ast_loglik(par, vel_files, ast_files, npl, stellar_mass, times, hkl,
               fit_results=False, return_model=False, parallax=0., model_samp=1000,
               dynamic=False, step=1., tolerance=1.e-12, planet_slots=None,
               node_convention='legacy_stellar'):
    """Evaluate the native relative model with the established GUI vector."""
    rows = np.asarray(par[2 * len(vel_files):2 * len(vel_files) + 7 * npl], float).reshape(-1, 7).copy()
    if hkl:
        omega = np.rad2deg(np.arctan2(rows[:, 2], rows[:, 3]))
        rows[:, 2] = np.hypot(rows[:, 2], rows[:, 3])
        rows[:, 3] = omega
        rows[:, 4] = (rows[:, 4] - omega) % 360.
    slots = list(range(npl)) if planet_slots is None else list(planet_slots)
    score = 0.
    calc_data = {slot: [] for slot in range(10)}
    calc_model = {slot: [] for slot in range(npl)}
    for slot, record in ast_files.items():
        if not len(record):
            continue
        assigned = int(record[5]) - 1
        if assigned not in slots:
            if record[6]:
                raise ValueError('Relative astrometry refers to an inactive companion.')
            continue
        planet = slots.index(assigned)
        if not record[6] and not return_model:
            continue
        grid = np.asarray(record[0], float)
        east, north = model_positions(
            rows, grid, times[0], stellar_mass, parallax, dynamic, step, tolerance,
            node_convention=node_convention,
        )
        # The same conditional residual construction as native_joint_fit.
        if record[6]:
            info = metadata(record)
            first, second = east[:, planet], north[:, planet]
            if info.get('format', 'xy') == 'sep_pa':
                first = np.hypot(first, second)
                second = np.rad2deg(np.arctan2(east[:, planet], north[:, planet]))
                second = record[3] + (second - record[3] + 180.) % 360. - 180.
            residual1 = record[1] - first
            residual2 = record[3] - second
            corr = np.asarray(info.get('correlation', 0.))
            z1 = residual1 / record[2]
            z2 = (residual2 / record[4] - corr * z1) / np.sqrt(1. - corr ** 2)
            logdet = 2. * np.log(record[2]) + 2. * np.log(record[4]) + np.log(1. - corr ** 2)
            score -= .5 * np.sum(z1 ** 2 + z2 ** 2 + logdet + 2. * np.log(2. * np.pi))
        if return_model:
            dense = np.linspace(min(grid), max(max(grid), min(grid) + rows[planet, 1]), model_samp)
            model_east, model_north = model_positions(
                rows, dense, times[0], stellar_mass, parallax, dynamic, step, tolerance,
                node_convention=node_convention,
            )
            calc_data[slot] = [east[:, planet], north[:, planet], grid]
            calc_model[planet] = [model_east[:, planet], model_north[:, planet], dense]
    return [score, calc_data, calc_model] if return_model else score
