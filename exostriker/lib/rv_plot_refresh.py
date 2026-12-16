"""Refresh dense RV curves while retaining the fitted session and its scores."""
import copy

import dill
import numpy as np


def refresh_rv_plot(session, npoints, before, after):
    """Evaluate a private orbital snapshot and publish only plotting arrays.

    The established RV backend handles joint fits, GR and mixed dynamics. Its
    result publication may update parameters and statistics, so it runs on a
    copy. Posterior samplers are omitted: plotting never needs their samples.
    """
    from magnetic_cycle import orbital_refresh, apply_rv_model, active as cycle_active
    from native_model_results import model_time_grid

    working = copy.copy(session)
    state = {name: value for name, value in vars(session).items()
             if name not in ('ns_sampler', 'mcmc_sampler')}
    working.__dict__ = dill.copy(state)
    working.model_npoints = npoints
    working.model_min = before
    working.model_max = after
    model_time_grid(working, working.epoch)

    flag = orbital_refresh(
        working, minimize_fortran=True, minimize_loglik=True,
        amoeba_starts=0, doGP=False, outputfiles=[1, 1, 1], return_flag=True,
        npoints=npoints, model_min=before, model_max=after,
        eps=working.dyn_model_accuracy, dt=working.time_step_model,
    )
    if flag != 1:
        raise RuntimeError('The RV model could not be evaluated on the requested grid.')
    apply_rv_model(working)
    if getattr(session, 'doGP', False):
        from RV_mod import get_RV_gps_model
        get_RV_gps_model(working, get_lnl=False)

    result = working.fit_results
    if (len(result.model_jd) != int(npoints)
            or np.shape(result.model) != np.shape(result.model_jd)
            or not np.all(np.isfinite(result.model))):
        raise RuntimeError('The RV backend returned an invalid plotting curve.')

    # Keep result objects, data residuals, likelihoods and uncertainties intact.
    for target in (session.fit_results, session.rvmod):
        for name in ('model_jd', 'model', 'fit'):
            setattr(target, name, np.array(getattr(result, name), copy=True))
        for name in ('res', 'res_dict'):
            mapping = getattr(target, name, None)
            if isinstance(mapping, dict) and 'fit' in mapping:
                mapping['fit'] = np.array(result.fit, copy=True)
    if getattr(session, 'doGP', False):
        session.gp_model_curve = dill.copy(working.gp_model_curve)
    if cycle_active(working):
        # Component curves must follow the same new grid as the total model.
        session.magnetic_cycle_model_curve = np.array(working.magnetic_cycle_model_curve, copy=True)
    session.model_npoints = npoints
    session.model_min = before
    session.model_max = after
