"""Session-owned full and per-planet astrometry models for inexpensive redraws."""
import hashlib
import pickle

def plot_results(session, mission, evaluator, *args, **kwargs):
    """Build all planet views once per scientific state and plotting grid.

    Results retain the established ast_results layout. Phase folding, symbols,
    colors and RA/Dec selection operate on these arrays without model calls.
    """
    selected_planet = kwargs.pop('plot_planet', None)
    signature_options = dict(kwargs)
    fit_results = signature_options.pop('fit_results', False)
    if signature_options.get('backend', 'native') == 'legacy':
        signature_options['masses'] = getattr(fit_results, 'mass', None)
    signature = hashlib.sha256(pickle.dumps(
        (args, sorted(signature_options.items())), protocol=4)).digest()
    cache = getattr(session, 'ast_plot_results', None)
    if not isinstance(cache, dict):
        cache = {}
        session.ast_plot_results = cache
    stored = cache.get(mission)
    if stored is None or stored['signature'] != signature:
        # Publish only a complete family. A failed build cannot leave arrays
        # from different orbital solutions mixed together in the session.
        views = {}
        for planet in [None, *range(int(args[3]))]:
            views[planet] = evaluator(*args, plot_planet=planet, **kwargs)
        stored = dict(signature=signature, views=views)
        cache[mission] = stored
    return stored['views'][selected_planet]


def prepare_results(session):
    """Generate both mission model families in the calculation worker."""
    if not session.type_fit.get('AST') or not getattr(session, 'use_ast_hipp_gaia', False):
        return
    import RV_mod as rv
    from absolute_astrometry import orbit_mask
    from mass_parameterization import model_vector
    from model_epoch import imaging_epoch
    from native_absolute_astrometry import session_options

    session.prepare_for_mcmc()
    times = list(session.ast_times)
    if (getattr(session, 'use_ast_imaging', False)
            or getattr(session, 'astrometry_backend', 'native') == 'native'):
        times[0] = imaging_epoch(session.epoch, session.ast_times)
    files = [record[5] for record in session.rv_data_sets.values() if len(record)]
    for mission, other in (('gaia', 'hipp'), ('hipp', 'gaia')):
        datasets = getattr(session, 'ast_data_sets_' + mission)
        records = datasets.values() if isinstance(datasets, dict) else datasets
        if not any(len(record) for record in records):
            continue
        options = dict(
            fit_results=session.fit_results if session.rtg[0] else False,
            return_model=True,
            model_max=getattr(session, 'ast_plot_model_max', 0.),
            model_samp=getattr(session, 'ast_plot_model_samples', 1000),
            v_rad=getattr(session, 'ast_radial_velocity', 0.),
            astrometric_cartesian=getattr(session, 'astrometric_cartesian', False),
            node_convention=getattr(session, 'astrometric_node_convention', 'legacy_stellar'),
            astrometric_orbit_mask=orbit_mask(session, session.mcmc_planet_slots),
            **session_options(session),
        )
        options['ast_files_' + other] = getattr(session, 'ast_data_sets_' + other)
        result = plot_results(
            session, mission, getattr(rv, 'ast_loglik_' + mission),
            model_vector(session), files, datasets, session.npl,
            session.params.stellar_mass, times, session.hkl, **options)
        session.ast_results = result
