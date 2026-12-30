"""Optional fixed noise and sky acceleration for absolute astrometry.

Acceleration is in mas/year**2 in the reference catalogue tangent plane.
Noise fields are lambda (formal error scale), s (independent mas noise), and
sT (mas offset shared within a transit; consecutive gaps <= 0.2 days).
All options are disabled by default. N-body motion uses the existing native
backend and the session's dynamical settings.
"""
import numpy as np

_BLOCK_GAP = 0.2


def validate(extras):
    """Validate opt-in configuration without changing a saved session."""
    if extras is None:
        return None
    if not isinstance(extras, dict):
        raise ValueError('ast_extras must be a dictionary or None.')
    if set(extras) - {'acceleration', 'noise', 'nbody'}:
        raise ValueError('Unknown ast_extras option.')
    if extras.get('nbody') not in (None, False, True):
        raise ValueError('nbody accepts a boolean; use session dynamical settings.')
    acceleration = extras.get('acceleration') or {}
    if set(acceleration) - {'mode', 'a', 'sigma', 't_ref', 'result'}:
        raise ValueError('Unknown acceleration option.')
    if acceleration.get('mode') not in (None, 'fixed', 'profile', 'marginal'):
        raise ValueError('Acceleration mode must be fixed, profile or marginal.')
    values = np.asarray(acceleration.get('a', (0., 0.)), float)
    if values.shape != (2,) or not np.all(np.isfinite(values)):
        raise ValueError('Acceleration requires two finite components.')
    sigma = float(acceleration.get('sigma', 1.))
    if not np.isfinite(sigma) or sigma <= 0.:
        raise ValueError('Acceleration prior sigma must be positive and finite.')
    reference = acceleration.get('t_ref')
    if reference is not None and not np.isfinite(float(reference)):
        raise ValueError('Acceleration reference epoch must be finite (JD).')
    noise = extras.get('noise') or {}
    if set(noise) - {'hip', 'gaia'}:
        raise ValueError('Noise datasets must be hip or gaia.')
    for settings in noise.values():
        if set(settings) - {'lambda', 's', 'sT'}:
            raise ValueError('Noise fields must be lambda, s or sT.')
        values = np.array([settings.get('lambda', 1.), settings.get('s', 0.), settings.get('sT', 0.)], float)
        if not np.all(np.isfinite(values)) or values[0] <= 0. or np.any(values[1:] < 0.):
            raise ValueError('Noise requires finite lambda > 0 and s, sT >= 0.')
    return extras


def reference_epoch(ast_files_gaia=None, ast_files_hipp=None):
    """Reference epoch [JD] of the first selected Gaia solution (header RefEpoch, default J2017.5), else of the
    first selected Hipparcos solution (default J1991.25)."""
    for files, default in ((ast_files_gaia, 2017.5), (ast_files_hipp, 1991.25)):
        if files is None:
            continue
        sets = files.values() if isinstance(files, dict) else files
        for dataset in sets:
            if len(dataset) and bool(dataset[2]):
                return 2451545.0 + (float(dataset[3].get('RefEpoch', default)) - 2000.0) * 365.25
    raise ValueError('acceleration reference epoch: no selected Hipparcos or Gaia data set; give acceleration["t_ref"]')


def resolve_t_ref(extras, ast_files_gaia=None, ast_files_hipp=None):
    """Copy of `extras` whose acceleration has a numerical t_ref (None -> reference_epoch)."""
    acc = (extras or {}).get('acceleration')
    if not acc or acc.get('t_ref') is not None or not acc.get('mode'):
        return extras
    out = dict(extras)
    out['acceleration'] = dict(acc, t_ref=reference_epoch(ast_files_gaia, ast_files_hipp))
    return out


def blocks(t, gap=_BLOCK_GAP):
    """Block index of every measurement; a new block starts where the sorted times jump by more than `gap` days."""
    t = np.asarray(t, dtype=float)
    order = np.argsort(t)
    index = np.zeros(len(t), dtype=int)
    if len(t):
        index[order] = np.concatenate([[0], np.cumsum(np.diff(t[order]) > gap)])
    return index


def noise_loglikelihood(residual, error, dates, settings):
    """Gaussian log likelihood with a rank-one covariance per transit."""
    variance = (float(settings.get('lambda', 1.)) * np.asarray(error)) ** 2
    variance += float(settings.get('s', 0.)) ** 2
    transit_variance = float(settings.get('sT', 0.)) ** 2
    weight = 1. / variance
    quadratic = np.sum(weight * residual ** 2)
    logdet = np.sum(np.log(variance))
    if transit_variance and len(residual):
        labels = blocks(dates)
        sum_weight = np.bincount(labels, weight)
        sum_residual = np.bincount(labels, weight * residual)
        denominator = 1. + transit_variance * sum_weight
        quadratic -= np.sum(transit_variance * sum_residual ** 2 / denominator)
        logdet += np.sum(np.log(denominator))
    return -.5 * float(quadratic + logdet + len(residual) * np.log(2. * np.pi))


def normalization_errors(error, dates, settings):
    """Equivalent errors whose determinant matches the transit covariance.

    This is only for deriving covariance-weighted chi-square from lnL and
    its normalization in the statistics panel, not for plotting error bars.
    """
    variance = (float(settings.get('lambda', 1.)) * np.asarray(error)) ** 2
    variance += float(settings.get('s', 0.)) ** 2
    effective = np.sqrt(variance)
    transit_variance = float(settings.get('sT', 0.)) ** 2
    if transit_variance and len(effective):
        labels = blocks(dates)
        sum_weight = np.bincount(labels, 1. / variance)
        counts = np.bincount(labels)
        factors = (1. + transit_variance * sum_weight) ** (1. / (2. * counts))
        effective *= factors[labels]
    return effective


def acceleration_prediction(prediction, dates, table, correction, acceleration):
    """Add fixed acceleration before mission projection and frame rotation."""
    import ExTRA as ex
    epoch = float(acceleration['t_ref'])
    query = dates
    rigorous = bool(table[0, 13])
    if rigorous:
        standard = table[0, 5:10] + correction[:5]
        xi, eta, _, query = ex.propagate_lpc(
            standard, table[0, 10:12], dates,
            v_rad=correction[5], Sepoch=table[0, 12],
        )
    scale = .5 * ((query - epoch) / 365.25) ** 2
    dx, dy = np.asarray(acceleration.get('a', (0., 0.)))[:, None] * scale
    if rigorous and table[0, 14]:
        east = xi + prediction[2]
        north = eta + prediction[3]
        x0, y0 = ex.gaia_lpc_to_hip_lpc(east, north, dates, table[0, 10:12], table[0, 15:17])
        x1, y1 = ex.gaia_lpc_to_hip_lpc(east + dx, north + dy, dates, table[0, 10:12], table[0, 15:17])
        dx = x1 - x0
        dy = y1 - y0
    result = [np.array(value, copy=True) for value in prediction]
    result[0] += dx
    result[1] += dy
    result[4] += table[:, 0] * dx + table[:, 1] * dy
    return result


def quadratic_form(values, step):
    """g, H of ln L(a) = L0 + g.a - 1/2 a.H.a from the six evaluations at a = 0, +-h e1, +-h e2, h(e1 + e2)."""
    f0, fp1, fm1, fp2, fm2, f11 = values
    g = np.array([fp1 - fm1, fp2 - fm2]) / (2 * step)
    cross = -(f11 - fp1 - fp2 + f0) / step ** 2
    H = np.array([[-(fp1 + fm1 - 2 * f0) / step ** 2, cross],
                  [cross, -(fp2 + fm2 - 2 * f0) / step ** 2]])
    return f0, g, H


def profile_or_marginal(evaluate, acc, step=1.):
    """Log-likelihood of an acceleration mode 'profile' or 'marginal'.

    evaluate(a): ln L of the astrometric data at the fixed acceleration a (array of two).
    Stores the best a, its covariance and the ln L values in acc['result'] and returns the number.
    """
    points = [(0, 0), (step, 0), (-step, 0), (0, step), (0, -step), (step, step)]
    values = [float(evaluate(np.array(p, dtype=float))) for p in points]
    if not np.all(np.isfinite(values)):
        acc['result'] = None
        return -np.inf
    f0, g, H = quadratic_form(values, step)
    precision = H.copy()
    if acc['mode'] == 'marginal':
        precision += np.eye(2) / float(acc.get('sigma', 1.)) ** 2
    if not np.all(np.linalg.eigvalsh(precision) > 0.):
        raise ValueError('Acceleration is not identifiable for these data.')
    covariance = np.linalg.inv(precision)
    estimate = np.linalg.solve(precision, g)
    # Publish the actual likelihood at the solution to avoid cancellation
    # when the zero-acceleration model has a very large chi-square.
    fixed_value = float(evaluate(estimate))
    value = fixed_value
    if acc['mode'] == 'marginal':
        variance = float(acc.get('sigma', 1.)) ** 2
        value -= .5 * float(estimate @ estimate) / variance
        value -= .5 * np.linalg.slogdet(np.eye(2) + variance * H)[1]
    acc['result'] = dict(a=estimate, a_posterior=estimate, cov=covariance,
                         H=H, g=g, lnL0=f0, lnL_fixed=fixed_value, lnL=value)
    return value


def combined(core, arguments):
    """Profile a single shared acceleration against both mission likelihoods."""
    arguments = dict(arguments)
    arguments.pop('combined', None)
    user_extras = arguments.pop('astrometric_extras')
    extras = validate(user_extras)
    extras = resolve_t_ref(extras, arguments['ast_files_gaia'], arguments['ast_files_hipp'])
    acceleration = extras.get('acceleration') or {}
    mode = acceleration.get('mode')
    if mode not in ('profile', 'marginal'):
        return core(**arguments, astrometric_extras=extras)
    if arguments['astrometric_cartesian']:
        selected_hip = any(len(row) and row[2] for row in (
            arguments['ast_files_hipp'].values() if isinstance(arguments['ast_files_hipp'], dict)
            else arguments['ast_files_hipp']))
        selected_gaia = any(len(row) and row[2] for row in (
            arguments['ast_files_gaia'].values() if isinstance(arguments['ast_files_gaia'], dict)
            else arguments['ast_files_gaia']))
        if selected_hip and selected_gaia:
            raise ValueError(
                'Analytic acceleration profile/marginal requires a linear tangent plane; '
                'use fixed acceleration for rigorous joint Hipparcos/Gaia.'
            )

    def evaluate(a, model=False):
        fixed = dict(extras, acceleration=dict(acceleration, mode='fixed', a=a))
        options = dict(arguments, return_model=model)
        return core(**options, astrometric_extras=fixed)

    # Recompute at the current orbital trial, never reuse a previous trial's a.
    value = profile_or_marginal(evaluate, acceleration)
    user_extras['acceleration']['result'] = acceleration.get('result')
    result = acceleration.get('result')
    if arguments['return_model']:
        if result is None:
            raise ValueError('Acceleration is not identifiable for these data.')
        a = result['a'] if mode == 'profile' else result['a_posterior']
        output = evaluate(a, model=True)
        output[0] = value
        return output
    return value
