"""Pack mission metadata and adapt the shared Fortran astrometry predictions.

Python handles dataset selection and display containers. All trial sky positions,
AL predictions, perspective propagation and frame rotation are evaluated natively.
"""
import numpy as np
from orbital_conventions import reference_index

from native_transit_model import _native, _LOCK, _mass_axes

WIDTH = 28


class AstrometryIntegrationError(ValueError):
    """A trial orbit exceeded the native N-body integration step budget."""


def selected(session):
    """Whether absolute astrometry participates in this session's likelihood."""
    return bool(session.type_fit.get('AST') and getattr(session, 'use_ast_hipp_gaia', False))


def backend(session):
    """Keep the ExTRA implementation available through an explicit legacy flag."""
    name = getattr(session, 'astrometry_backend', 'native')
    if name not in ('native', 'legacy'):
        raise ValueError('astrometry_backend must be native or legacy.')
    return name


def session_options(session):
    """Use identical physics settings for likelihoods, statistics and GUI plots."""
    from native_transit_model import session_jacobi_convention
    from mixed_dynamics import dynamical_mask
    return dict(
        backend=backend(session),
        astrometric_extras=getattr(session, 'ast_extras', None),
        dynamic=bool(getattr(session, 'mod_dynamical', False)),
        step=float(getattr(session, 'time_step_model', 1.)),
        tolerance=float(getattr(session, 'dyn_model_accuracy', 10.)) * 1.e-13,
        jacobi_mode=int(session_jacobi_convention(session) == 'ttvfast'),
        copl_incl=bool(getattr(session, 'copl_incl', False)),
        coplanar_reference=reference_index(session),
        dynamical_planets=dynamical_mask(session),
    )


def timestamps(data, mission):
    """Recover mission dates using both scan components, including zero sine."""
    norm = data[0] ** 2 + data[1] ** 2
    if np.any(norm <= 0):
        raise ValueError('Astrometric scan directions must be nonzero.')
    elapsed = (data[0] * data[3] + data[1] * data[4]) / norm
    epoch = 2457936.875 if mission == 'gaia' else 2448349.0625
    return epoch + 365.25 * elapsed


def records(datasets):
    return datasets.items() if isinstance(datasets, dict) else enumerate(datasets)


def pack_dataset(record, mission, gaia, rigorous, convention, mask, *, times=None):
    """Return raw AL measurements and a fixed-width native catalogue table."""
    from RV_mod.gaia_data import prepare_gaia_dataset
    from RV_mod.hipparcos_data import prepare_hipparcos_dataset
    if mission == 'gaia':
        data = prepare_gaia_dataset(record, allow_residuals=not rigorous)
    else:
        prepare_hipparcos_dataset(record)
        data = np.asarray(record[0], float)
    observed_times = timestamps(data, mission)
    query = observed_times if times is None else np.asarray(times, float)
    header = record[3]
    anchor = None
    if rigorous and mission == 'hipp':
        anchor = next((row for _, row in records(gaia) if len(row) and row[2]), None)
    source = anchor[3] if anchor is not None else header
    table = np.zeros((len(query), WIDTH))
    if times is None:
        table[:, :5] = data[:5].T
    table[:, 5] = source.get('delta_RA', source.get('ALOffsetRA', 0.)) if mission == 'gaia' or anchor is not None else 0.
    table[:, 6] = source.get('deltaDE', source.get('ALOffsetDE', 0.)) if mission == 'gaia' or anchor is not None else 0.
    table[:, 7:10] = [source['Plx'], source['pm_RA'], source['pm_DE']]
    table[:, 10:12] = [source['RAdeg'], source['DEdeg']]
    reference_year = source.get('RefEpoch', 2017.5 if mission == 'gaia' or anchor is not None else 1991.25)
    table[:, 12] = 2451545. + (reference_year - 2000.) * 365.25
    table[:, 13] = rigorous
    table[:, 14] = anchor is not None
    table[:, 15:17] = [header['RAdeg'], header['DEdeg']]
    table[:, 17] = 1. if convention == 'legacy_stellar' else -1.
    if convention not in ('legacy_stellar', 'relative'):
        raise ValueError('Unknown astrometric node convention: ' + str(convention))
    table[:, 18] = source['Plx']
    if mask is None:
        table[:, 19:] = 1.
    else:
        table[:, 19:19 + len(mask)] = mask
    if not rigorous and mission == 'gaia':
        elapsed = 2017.5 - reference_year
        table[:, 5:7] += elapsed * table[:, 8:10]
        if header.get('ALModelRemoved', 0.):
            table[:, 14] = -1.
    return query, data, table


def evaluate(planets, times, catalogue, correction, *, stellar_mass=1., stellar_radius=1.,
             epoch=0., dynamic=False, step=1., tolerance=1.e-12, jacobi_mode=0,
             dynamical_planets=None):
    """Return native sky, reflex and AL predictions in original observation order."""
    planets = np.asarray(planets, float).reshape(-1, 7)
    times = np.asarray(times, float)
    catalogue = np.asarray(catalogue, float)
    correction = np.asarray(correction, float)
    if times.ndim != 1 or catalogue.shape != (len(times), WIDTH) or correction.shape != (6,):
        raise ValueError('Invalid absolute-astrometry input shapes.')
    if not np.isfinite(stellar_mass) or stellar_mass <= 0. or not np.isfinite(stellar_radius) or stellar_radius <= 0.:
        raise ValueError('Stellar mass and radius must be positive and finite.')
    if len(planets) > 9 or np.any(planets[:, 0] < 0.) or np.any(planets[:, 1] <= 0.):
        raise ValueError('Supply up to nine planets with K >= 0 and P > 0.')
    if np.any(planets[:, 2] < 0.) or np.any(planets[:, 2] >= 1.) or np.any(planets[:, 5] <= 0.) or np.any(planets[:, 5] >= 180.):
        raise ValueError('Require 0 <= e < 1 and 0 < inclination < 180 degrees.')
    if not len(times) or not all(np.all(np.isfinite(v)) for v in (planets, times, catalogue, correction)):
        raise ValueError('Absolute-astrometry inputs must be finite and nonempty.')
    if not len(planets):
        # f2py rejects empty input buffers on some supported NumPy versions.
        planets = np.array([[0., 1., 0., 0., 0., 90., 0.]])
        catalogue = catalogue.copy()
        catalogue[:, 19:] = 0.
        dynamical_planets = None
    order = np.argsort(planets[:, 1], kind='stable')
    planets = planets[order]
    catalogue = catalogue.copy()
    catalogue[:, 19:19 + len(planets)] = catalogue[:, 19 + order]
    # A single-star baseline has no orbital contribution. Its perspective
    # propagation is identical without integrating the hidden planetary system.
    integrate = dynamic and np.any(catalogue[:, 19:19 + len(planets)])
    from mixed_dynamics import native_mode
    flags = None
    if dynamical_planets is not None:
        flags = np.asarray(dynamical_planets)
        if flags.shape != (len(planets),):
            raise ValueError('Supply one dynamical flag per planet.')
        flags = flags[order]
    mode = native_mode(integrate, flags)
    masses, axes = _mass_axes(planets, stellar_mass, flags)
    axes = axes * 1.49597892e11 / (stellar_radius * 6.957e8)
    if dynamic and jacobi_mode:
        from native_transit_model import jacobi_axis_factor
        axes *= jacobi_axis_factor(planets, masses, stellar_mass, 'ttvfast')
    with _LOCK:
        result = _native().absolute_astrometry_model(
            times, planets[:, 1:7], masses, axes, planets[:, 0],
            stellar_mass, stellar_radius, epoch, correction, catalogue,
            mode, int(jacobi_mode), step, tolerance, 1000000,
        )
    if dynamic and result[-1] == 4:
        raise AstrometryIntegrationError(
            'Native absolute astrometry exceeded the N-body integration step limit (status 4).')
    if result[-1] != 0:
        raise ValueError(f'Native absolute astrometry failed (status {result[-1]}).')
    return result[:-1]


def likelihood(mission, par, vel_files, datasets, npl, stellar_mass, times, hkl,
               *, return_model=False, model_max=0., model_samp=1000, v_rad=0.,
               astrometric_cartesian=False, node_convention='legacy_stellar',
               astrometric_orbit_mask=None, other=None, plot_planet=None,
               dynamic=False, step=1., tolerance=1.e-12, jacobi_mode=0, copl_incl=False,
               dynamical_planets=None, astrometric_extras=None, coplanar_reference=0, **unused):
    """Adapt native predictions to the existing Gaia/Hipparcos plot API."""
    from astrometric_extras import validate, resolve_t_ref
    from astrometric_extras import acceleration_prediction, noise_loglikelihood
    extras = validate(astrometric_extras)
    gaia = datasets if mission == 'gaia' else (other or {})
    hip = datasets if mission == 'hipp' else (other or {})
    extras = resolve_t_ref(extras, gaia, hip)
    acceleration = (extras or {}).get('acceleration') or {}
    shared_adjustment = 0.
    if acceleration.get('mode') in ('profile', 'marginal'):
        # Mission scores and plots use the optimum of the combined likelihood.
        from RV_mod import ast_loglik_all
        joint_score = ast_loglik_all(
            par, vel_files, hip, gaia, npl, stellar_mass, times, hkl,
            v_rad=v_rad, astrometric_cartesian=astrometric_cartesian,
            node_convention=node_convention,
            astrometric_orbit_mask=astrometric_orbit_mask,
            dynamic=dynamic, step=step, tolerance=tolerance,
            jacobi_mode=jacobi_mode, copl_incl=copl_incl, coplanar_reference=coplanar_reference,
            dynamical_planets=dynamical_planets, astrometric_extras=extras,
        )
        result = extras['acceleration']['result']
        if result is None:
            if return_model:
                raise ValueError('Acceleration could not be evaluated.')
            return -np.inf
        estimate = result['a']
        fixed_score = result['lnL_fixed']
        has_gaia = any(len(row) and row[2] for _, row in records(gaia))
        # Attribute the shared prior-volume term once so mission scores sum
        # to the marginal likelihood, including in the statistics panel.
        if mission == 'gaia' or not has_gaia:
            shared_adjustment = joint_score - fixed_score
        acceleration = dict(acceleration, mode='fixed', a=estimate)
    if (extras or {}).get('nbody') and not dynamic:
        raise ValueError('ast_extras nbody requires a dynamical fit.')
    noise = ((extras or {}).get('noise') or {}).get('hip' if mission == 'hipp' else 'gaia')
    par = np.asarray(par, float)
    planets = par[2 * len(vel_files):2 * len(vel_files) + 7 * npl].reshape(-1, 7).copy()
    if hkl and npl:
        planets[:, 2] = np.hypot(planets[:, 2], planets[:, 3])
        planets[:, 3] = np.degrees(np.arctan2(
            par[2 * len(vel_files) + 2:2 * len(vel_files) + 7 * npl:7],
            par[2 * len(vel_files) + 3:2 * len(vel_files) + 7 * npl:7],
        ))
        planets[:, 4] -= planets[:, 3]
    if dynamic and copl_incl and npl:
        planets[:, 5] = planets[coplanar_reference, 5]
    correction = np.r_[par[-6:-1], v_rad]
    options = dict(stellar_mass=stellar_mass, epoch=float(times[0]), dynamic=dynamic,
                   step=step, tolerance=tolerance, jacobi_mode=jacobi_mode,
                   dynamical_planets=dynamical_planets)
    anchor = next((row for _, row in records(datasets) if len(row) and row[2]), None)
    orbit_parallax = anchor[3]['Plx'] if anchor is not None else None
    if astrometric_cartesian and mission == 'hipp':
        gaia_anchor = next((row for _, row in records(gaia) if len(row) and row[2]), None)
        if gaia_anchor is not None:
            orbit_parallax = gaia_anchor[3]['Plx']
    score = shared_adjustment
    plot_data = {slot: [] for slot in range(10)}
    plot_model = {slot: [] for slot in range(10)}
    for slot, record in records(datasets):
        if not len(record) or not (record[2] or return_model):
            continue
        dates, iad, table = pack_dataset(record, mission, gaia, astrometric_cartesian,
                                        node_convention, astrometric_orbit_mask)
        if orbit_parallax is not None:
            table[:, 18] = orbit_parallax
        try:
            prediction = evaluate(planets, dates, table, correction, **options)
        except AstrometryIntegrationError:
            # Samplers and optimizers must reject an uncomputable trial rather
            # than abort the run. Plot requests still surface the failure.
            if return_model:
                raise
            return -np.inf
        if acceleration.get('mode') == 'fixed':
            prediction = acceleration_prediction(prediction, dates, table, correction, acceleration)
        residual = iad[-2] - prediction[4]
        if record[2]:
            if noise:
                score += noise_loglikelihood(residual, iad[-1], dates, noise)
            else:
                score -= .5 * np.sum((residual / iad[-1]) ** 2 + np.log(2 * np.pi * iad[-1] ** 2))
        if not return_model:
            continue
        zero_table = table.copy()
        zero_table[:, 19:] = 0.
        baseline = evaluate(planets, dates, zero_table, correction, **options)
        orbit_x = prediction[0] - baseline[0]
        orbit_y = prediction[1] - baseline[1]
        corrected = iad[-2] - baseline[4]
        if plot_planet is not None:
            chosen = table.copy()
            chosen[:, 19:] = 0.
            chosen[:, 19 + plot_planet] = table[:, 19 + plot_planet]
            isolated = evaluate(planets, dates, chosen, correction, **options)
            corrected -= prediction[4] - isolated[4]
            orbit_x = isolated[0] - baseline[0]
            orbit_y = isolated[1] - baseline[1]
        # Published IAD derivatives are rounded and need not have unit norm.
        # The AL likelihood uses the supplied derivatives; sky-plane display
        # projects that AL residual onto a normalized scan direction.
        norm = np.hypot(iad[0], iad[1])
        c, s, err = iad[0] / norm, iad[1] / norm, iad[-1]
        projected = np.array([corrected * c, err * c, corrected * s, err * s])
        sky_residual = np.array([residual * c, err * c, residual * s, err * s])
        on_orbit = np.array([residual * c + orbit_x, err * c, residual * s + orbit_y, err * s])
        packed = np.empty(4, dtype=object)
        packed[:] = [projected, on_orbit, dates, sky_residual]
        plot_data[slot] = packed
        end = dates.max() + model_max
        if plot_planet is not None:
            one_orbit_end = dates.min() + planets[plot_planet, 1]
            # A dynamical phased model must include successive orbits so the
            # folded display retains precession across the observing window.
            end = max(end, one_orbit_end) if dynamic else one_orbit_end
        grid = np.linspace(dates.min(), end, int(model_samp))
        _, _, grid_table = pack_dataset(record, mission, gaia, astrometric_cartesian,
                                        node_convention, astrometric_orbit_mask, times=grid)
        grid_table[:, 18] = table[0, 18]
        if plot_planet is not None:
            grid_table[:, 19:] = 0.
            grid_table[:, 19 + plot_planet] = table[0, 19 + plot_planet]
        full = evaluate(planets, grid, grid_table, correction, **options)
        grid_table[:, 19:] = 0.
        base = evaluate(planets, grid, grid_table, correction, **options)
        if plot_planet is None and acceleration.get('mode') == 'fixed':
            full = acceleration_prediction(full, grid, grid_table, correction, acceleration)
        plot_model[slot] = np.array([full[0] - base[0], full[1] - base[1], grid])
    return [float(score), plot_data, plot_model] if return_model else float(score)
