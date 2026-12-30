"""Shared native orbital predictions for Python likelihood and stability paths."""
import numpy as np
from native_transit_model import _native, _LOCK, _mass_axes

AU = 1.49597892e11
RSUN = 6.957e8


def classical_rows(parameters, ndset, npl, hkl=False, reference=None):
    """Unpack classical elements without modifying the sampler's coordinates."""
    rows = np.array(parameters[2 * ndset:2 * ndset + 7 * npl], float).reshape(npl, 7)
    if hkl and npl:
        h = rows[:, 2].copy()
        k = rows[:, 3].copy()
        rows[:, 2] = np.hypot(h, k)
        rows[:, 3] = np.degrees(np.arctan2(h, k))
        rows[:, 4] -= rows[:, 3]
    if reference is not None and npl:
        rows[:, 5] = rows[reference, 5]
    return rows


def timing_events(rows, stellar_mass, epoch, start, end, step,
                  convention='standard', dynamic=True, tolerance=1.e-12):
    """Native conjunctions with distinct element epoch and search boundaries."""
    rows = np.asarray(rows, float).reshape(-1, 7)
    if convention not in ('standard', 'ttvfast'):
        raise ValueError('Unknown Jacobi convention.')
    if not len(rows):
        return []
    masses, axes = _mass_axes(rows, stellar_mass)
    order = np.argsort(rows[:, 1], kind='stable')
    capacity = max(32, int(2 * (end - start) / rows[:, 1].min()) + 32)
    if end <= start or capacity > 200000:
        raise ValueError('Invalid or excessively long timing search interval.')
    with _LOCK:
        counts, table, status = _native().timing_model(
            rows[order, 1:], masses[order], stellar_mass, epoch, start, end,
            int(dynamic), axes[order] * AU / RSUN, step, tolerance,
            1000000, int(convention == 'ttvfast'), 512, 1000000, capacity,
        )
    if status:
        raise ValueError(f'Native timing search failed (status {status}).')
    events = [None] * len(rows)
    for index, original in enumerate(order):
        events[original] = table[:counts[index], index].copy()
    return events


def rv_parts(rows, times, stellar_mass, epoch, step, tolerance,
             convention='standard', dynamical_planets=None):
    """Use the same Jacobi initial state as native timing and astrometry."""
    from mixed_dynamics import native_mode
    rows = np.asarray(rows, float).reshape(-1, 7)
    times = np.asarray(times, float)
    if not len(rows):
        return np.zeros((len(times), 0))
    order = np.argsort(rows[:, 1], kind='stable')
    time_order = np.argsort(times, kind='stable')
    flags = np.ones(len(rows), dtype=bool) if dynamical_planets is None else np.asarray(dynamical_planets)[order]
    mode = native_mode(True, flags)
    with _LOCK:
        parts, _, _, status = _native().mixed_orbit_model(
            times[time_order] - epoch, rows[order, 1:], rows[order, 0],
            stellar_mass, mode, step, tolerance, 1000000,
            int(convention == 'ttvfast'),
        )
    if status:
        raise ValueError(f'Native RV integration failed (status {status}).')
    return parts[np.argsort(time_order)][:, np.argsort(order)]


def synchronize_rv(result, rows, jitters, trend, stellar_mass,
                   epoch, step, tolerance, convention, dynamical_planets=None):
    """Replace a legacy RV publication's orbital backbone with shared dynamics."""
    options = dict(stellar_mass=stellar_mass, epoch=epoch, step=step,
                   tolerance=tolerance, convention=convention,
                   dynamical_planets=dynamical_planets)
    parts = rv_parts(rows, result.jd, **options)
    elapsed = result.jd - epoch
    model = parts.sum(axis=1) + trend[0] * elapsed + trend[1] * elapsed ** 2
    result.model_rvs = model
    # The legacy adapter has already subtracted instrument offsets from rvs.
    result.o_c = result.rvs - model
    variance = result.rv_err ** 2 + np.array([jitters[int(slot)] ** 2 for slot in result.idset])
    result.loglik = -.5 * float(np.sum(result.o_c ** 2 / variance + np.log(2 * np.pi * variance)))
    result.chi2 = float(np.sum(result.o_c ** 2 / variance))
    result.rms = float(np.sqrt(np.mean(result.o_c ** 2)))
    for container_name in ('res_dict', 'res'):
        container = getattr(result, container_name, None)
        if isinstance(container, dict):
            container.update(model_rvs=result.model_rvs.copy(), o_c=result.o_c.copy(),
                             loglik=result.loglik, chi2=result.chi2, rms=result.rms)
    if getattr(result, 'rv_model', None) is not None:
        result.rv_model.o_c = result.o_c
    if len(getattr(result, 'model_jd', [])):
        grid = result.model_jd
        elapsed = grid - epoch
        result.model = rv_parts(rows, grid, **options).sum(axis=1)
        result.model += trend[0] * elapsed + trend[1] * elapsed ** 2


def initial_state(session, slots):
    """Export fitted heliocentric positions (AU) and velocities (AU/day).

    This is the actual Cartesian state at the osculating epoch, including the
    TTVFast velocity convention. Stability codes must not reinterpret its a/e/M.
    """
    from mass_parameterization import mass_model_session, session_rows
    from native_transit_model import session_jacobi_convention
    model_session = mass_model_session(session)
    rows = session_rows(model_session, slots)
    masses, axes = _mass_axes(rows, session.params.stellar_mass)
    order = np.argsort(rows[:, 1], kind='stable')
    convention = session_jacobi_convention(session)
    geometry_scale = 1.e-6
    with _LOCK:
        backend = (_native().rv_transit_geometry_ttvfast if convention == 'ttvfast'
                   else _native().rv_transit_geometry)
        state, status = backend(
            np.array([0.]), rows[order, 1:], masses[order],
            axes[order] * AU / (RSUN * geometry_scale), session.params.stellar_mass, geometry_scale,
            1, session.time_step_model, session.dyn_model_accuracy * 1.e-13,
            1000000,
        )
    if status:
        raise ValueError(f'Cannot export fitted initial state (status {status}).')
    return masses, state[0, np.argsort(order)] * (RSUN * geometry_scale) / AU
