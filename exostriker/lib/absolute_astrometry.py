"""Session migration for independent Hipparcos/Gaia likelihood selection."""


def ensure_orbit_convention(session):
    """Preserve a session's explicit sky convention across dataset selections.

    Missing markers retain historical RV+ExTRA predictions. Relative/orvara
    sessions use the opposite absolute projection through our adapter only.
    Never rewrite fitted angles, priors or samples when loading a session.
    """
    convention = getattr(session, 'astrometric_node_convention', 'legacy_stellar')
    imaging_orientation(convention)
    session.astrometric_node_convention = convention
    return convention


def absolute_omega(omega, convention):
    """Translate the session's sky convention to the unchanged ExTRA interface."""
    imaging_orientation(convention)
    if convention == 'relative':
        return (omega + 180.) % 360.
    return omega


def imaging_orientation(convention):
    """Convert the stored sky orientation to companion-minus-primary offsets."""
    if convention == 'relative':
        return 1.
    if convention == 'legacy_stellar':
        return -1.
    raise ValueError('Unknown astrometric node convention: ' + str(convention))


def imaging_parallax(par, hipparcos, gaia, fallback, use_absolute=False):
    """Share the corrected catalogue distance with companion imaging.

    Match ExTRA's Gaia-first reference choice. Imaging-only fits retain their
    explicitly supplied parallax, independent of loaded absolute datasets.
    """
    if use_absolute:
        for datasets in (gaia, hipparcos):
            records = datasets.values() if isinstance(datasets, dict) else datasets
            for record in records:
                if len(record) and record[2]:
                    return float(record[3]['Plx'] + par[-4])
        raise ValueError('Select a Hipparcos or Gaia dataset for absolute astrometry.')
    return float(fallback)


def session_imaging_parallax(session):
    """Return the current distance scale for imaging plots and fit summaries."""
    par = [0., 0., session.ast_pi[0], 0., 0., 0.]
    return imaging_parallax(
        par, session.ast_data_sets_hipp, session.ast_data_sets_gaia,
        getattr(session, 'relative_astrometry_parallax', 0.),
        session.type_fit.get('AST', False) and getattr(session, 'use_ast_hipp_gaia', False),
    )


def ensure_dataset_selection(session):
    """Old sessions evaluated every loaded dataset regardless of legacy flags.

    Preserve that behavior once on migration; subsequent choices live in the
    existing dataset use flag and survive session serialization.
    """
    if getattr(session, '_absolute_astrometry_selection_version', 0) >= 1:
        return
    for name in ('ast_data_sets_hipp', 'ast_data_sets_gaia'):
        datasets = getattr(session, name, {})
        for dataset in datasets.values() if isinstance(datasets, dict) else datasets:
            if len(dataset):
                dataset[2] = True
    session._absolute_astrometry_selection_version = 1


def normalize_planet_selection(planets):
    """Use one-based GUI planet numbers; None includes every active orbit."""
    import operator

    if planets is None:
        return None
    selected = []
    for planet in planets:
        if isinstance(planet, bool):
            raise ValueError('Use planet numbers 1 through 9, not booleans.')
        try:
            number = operator.index(planet)
        except TypeError as error:
            raise ValueError('Absolute astrometry needs integer planet numbers 1 through 9.') from error
        if not 1 <= number <= 9:
            raise ValueError('Absolute astrometry needs planet numbers 1 through 9.')
        if number in selected:
            raise ValueError('Absolute astrometry planet numbers must be unique.')
        selected.append(number)
    return tuple(selected)


def orbit_mask(session, planet_slots=None):
    """Map public planet numbers onto the likelihood's packed active slots."""
    selected = normalize_planet_selection(getattr(session, 'absolute_astrometry_planets', None))
    if selected is None:
        return None
    if planet_slots is None:
        flags = session.use_planet
        slots = sorted(flags) if isinstance(flags, dict) else range(len(flags))
        planet_slots = [slot for slot in slots if flags[slot]]
    return tuple(slot + 1 in selected for slot in planet_slots)


def select_orbital_signal(planet_parameters, mask):
    """Suppress only the astrometric reflex amplitude, retaining packed indices."""
    import numpy as np

    if mask is None:
        return planet_parameters
    mask = np.asarray(mask)
    if mask.shape != (len(planet_parameters),) or (mask.size and mask.dtype.kind != 'b'):
        raise ValueError('Absolute astrometry orbit mask must contain one boolean per active planet.')
    parameters = np.array(planet_parameters, copy=True)
    parameters[:, 6] *= mask
    return parameters
