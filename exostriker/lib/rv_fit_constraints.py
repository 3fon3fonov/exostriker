"""Bounds and normalized priors for the established Fortran RV optimizers.

Rows retain GUI units. The native backend converts degrees/days to its own
coordinates and differentiates the prior in those coordinates.
"""

import numpy as np


# lower, upper, Gaussian mean/sigma/enabled, Jeffreys lower/upper/enabled,
# angular-family code/lower/upper (sin(i) and uniform cos(i) share a density).
WIDTH = 11


def jeffreys_bounds(bounds, prior, label='Parameter'):
    """Intersect hard bounds with an enabled log-uniform prior's support."""
    lower, upper = bounds
    if prior[2]:
        a, b = prior[:2]
        if not np.isfinite([a, b]).all() or a <= 0 or b <= a:
            raise ValueError(f'{label}: Jeffreys limits must satisfy 0 < a < b.')
        lower = max(lower, a)
        upper = min(upper, b)
        if lower >= upper:
            raise ValueError(f'{label}: Jeffreys support and bounds do not overlap.')
    return [lower, upper]


def _default_rows(shape):
    rows = np.zeros((*shape, WIDTH), dtype=float)
    rows[..., 0] = -np.inf
    rows[..., 1] = np.inf
    return rows


def _row(session, name, slot, plural=False):
    row = _default_rows(())
    bounds = getattr(session, name + ('_bounds' if plural else '_bound'), None)
    if bounds is not None:
        row[:2] = bounds[slot]
    for suffix, start in (('_norm_pr', 2), ('_jeff_pr', 5)):
        priors = getattr(session, name + suffix, None)
        if priors is not None:
            row[start:start+3] = priors[slot]
    if name == 'i':
        selected = []
        for code, family in ((1, 'sin'), (2, 'cos')):
            settings = getattr(session, 'i_' + family + '_pr', {})
            value = settings.get(slot) if hasattr(settings, 'get') else settings[slot]
            if value is not None and value[2]:
                selected.append((code, value))
        if len(selected) > 1 or (selected and (row[4] or row[7])):
            raise ValueError(f'Planet {slot+1} inclination: select only one prior family.')
        if selected:
            code, value = selected[0]
            row[8:] = [code, value[0], value[1]]
    row[:2] = jeffreys_bounds(row[:2], row[5:8], f'{name} {slot+1}')
    return row


def session_constraints(session):
    """Snapshot RV constraints in the same compact input order as create_args."""
    slots = [slot for slot in range(9) if session.use_planet[slot]]
    data = session.rv_data_sets
    datasets = [slot for slot in range(len(data)) if len(data[slot])]
    planets = _default_rows((len(slots), 17))
    fields = ((0, 'K'), (1, 'P'), (2, 'e'), (3, 'w'), (4, 'M0'),
              (5, 'i'), (6, 'Node'), (7, 'omega_dot'), (14, 'e_sinw'),
              (15, 'e_cosw'), (16, 'lamb'))
    for index, slot in enumerate(slots):
        for column, name in fields:
            # Mass fits derive K from the orbit. Its saved limits and priors
            # belong to the inactive K coordinate, not to the derived value.
            if name == 'K' and getattr(session, 'mass_parameterization', False):
                continue
            planets[index, column] = _row(session, name, slot, name == 'omega_dot')
    offsets = _default_rows((len(datasets),))
    jitters = _default_rows((len(datasets),))
    for index, slot in enumerate(datasets):
        offsets[index] = _row(session, 'rvoff', slot, True)
        jitters[index] = _row(session, 'jitt', slot, True)
    trends = np.array([_row(session, name, 0, True)
                       for name in ('rv_lintr', 'rv_quadtr')])
    return dict(planets=planets, offsets=offsets, jitters=jitters, trends=trends)


def pack_constraints(constraints, order, ndset, hkl, model, method):
    """Map compact GUI rows to the selected native model/optimizer layout."""
    npl = len(order)
    expected = dict(planets=(npl, 17, WIDTH), offsets=(ndset, WIDTH),
                    jitters=(ndset, WIDTH), trends=(2, WIDTH))
    arrays = {}
    for name, shape in expected.items():
        values = np.asarray(constraints[name], dtype=float)
        if values.shape != shape:
            raise ValueError(f'{name} constraints must have shape {shape}.')
        arrays[name] = values
    rows = _default_rows((200,))
    columns = [0, 1, 14, 15, 16] if hkl else [0, 1, 2, 3, 4]
    columns += [7] if model == 'kep' else [5, 6]
    stride = len(columns)
    for index, original in enumerate(order):
        rows[index*stride:(index+1)*stride] = arrays['planets'][original, columns]
    base = stride*npl
    rows[base:base+ndset] = arrays['offsets']
    base += ndset
    if method == 'simplex':
        rows[base:base+ndset] = arrays['jitters']
        base += ndset
    rows[base:base+2] = arrays['trends']
    return dict(parameter_bounds=np.asfortranarray(rows[:, :2]),
                prior_options=np.asfortranarray(rows[:, 2:8]),
                angular_prior_options=np.asfortranarray(rows[:, 8:]))
