#!/usr/bin/python3

##
######## this is the file where all experiments are happening!
## the code below is still work in progress.
from __future__ import print_function


import sys, os

# Set numerical thread limits before importing NumPy or its dependencies.
# Worker processes provide parallelism without nested BLAS/OpenMP pools.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

#sys.path.insert(0, '../lib')
#sys.path.append('./lib/RV_mod/')
#import prior_functions as pr
#import emcee
import emcee_ES as emcee
import numpy as np
from orbital_conventions import resolve_jacobi as session_jacobi_convention
from orbital_conventions import reference_index, reference_slot
from fit_statistics import joint_information_criteria
#import matplotlib.pyplot as plt
#plt.switch_backend('SVG')


import time
#import multiprocessing
from pathos import multiprocessing

import celerite
from celerite import terms
import dill
dill.settings['fmode']

#import gc
import dynesty_2_0 as dynesty
#import dynesty
import dynesty_patch
dynesty.results =  dynesty_patch 


import scipy.optimize as op
from scipy import stats

####### fixes https://github.com/3fon3fonov/exostriker/issues/80   ??? ####
import wrapt_ES
import tqdm.std

methods = ['__del__', 'close']
for method_name in methods:
    @wrapt_ES.patch_function_wrapper(tqdm.std.tqdm, method_name)
    def new_del(wrapped, instance, args, kwargs):
        try:
            return wrapped(*args, **kwargs)
        except AttributeError:
            pass
##########################################################################


try:
    import batman as batman

    try:
        bat_test = batman.TransitParams()
        batman_not_found = False
        bat_test = 0
    except (ImportError, KeyError, AttributeError) as e:
        batman_not_found = True

except (ImportError, KeyError) as e:
    batman_not_found = True
    pass
    


try:
    import ttvfast as ttvfast
    ttvfast_not_found = False
except (ImportError, KeyError) as e:
    ttvfast_not_found = True
    pass

try:
    import astropy.io.fits as pyfits
    
    pyfits_not_found = False
except (ImportError, KeyError) as e:
    pyfits_not_found = True
    pass


from .parameters import *
from .CustomSampler import CustomSampler
from .posterior import posterior_summary, posterior_errors, centered_samples
from .dilution import ensure_dilution_parameters, validate_dilution
from .Warning_log import Warning_log
from .functions import *
from astrometric_velocity import (
    pack_velocity, publish_velocity, velocity_from_parameters,
    use_rigorous_astrometry,
)
from .gaia_data import prepare_gaia_dataset
from .hipparcos_data import prepare_hipparcos_dataset
from .standard_astrometry import standard_astrometry_iad, standard_astrometry_plot

from .errors import Error, InputError, FittingError
from .rv_files import rvfile, rvfile_list

from .astrometry_ES import *
from relative_astrometry import ast_loglik
from absolute_astrometry import imaging_parallax, ensure_orbit_convention, absolute_omega
from absolute_astrometry import orbit_mask, select_orbital_signal
from model_epoch import imaging_epoch

TAU= 2.0*np.pi

from . import GP_kernels
from .rvmod import *

import ExTRA as ex
 
 


def initiate_RV_gps(obj,  kernel_id=-1):
    """Short summary.

    Parameters
    ----------
    obj : type
        Description of parameter `obj`.
    kernel_id : type
        Description of parameter `kernel_id`.

    Returns
    -------
    type
        Description of returned object.

    """

    # Prepare objects for Gaussian Processes

    if len(obj.GP_rot_params) != 0:
        obj.params.update_GP_params(obj.GP_rot_params, kernel_id=kernel_id)
        obj.use.update_use_GP_params(obj.GP_rot_use)

    if obj.gp_kernel == 'RotKernel':
        kernel = terms.TermSum(GP_kernels.RotationTerm(
                log_amp=np.log(obj.GP_rot_params[0]),
                log_timescale=np.log(obj.GP_rot_params[1]),
                log_period=np.log(obj.GP_rot_params[2]),
                log_factor=np.log(obj.GP_rot_params[3])))

    elif obj.gp_kernel == 'SHOKernel':
        kernel = terms.SHOTerm(log_S0=np.log(obj.GP_sho_params[0]),
                               log_Q=np.log(obj.GP_sho_params[1]),
                               log_omega0=np.log(obj.GP_sho_params[2]))

    elif obj.gp_kernel == 'Matern32':
        kernel = terms.Matern32Term(log_sigma=np.log(obj.GP_mat_params[0]), 
                                    log_rho=np.log(obj.GP_mat_params[1]), 
                                    eps=obj.GP_mat_params[2])    
        
    elif obj.gp_kernel == 'RealTerm':
        kernel = terms.RealTerm(log_a=np.log(obj.GP_drw_params[0]), 
                                log_c=np.log(obj.GP_drw_params[1]))   

    elif obj.gp_kernel == 'dSHOKernel':
        kernel =GP_kernels.double_SHOTerm(
                sigma_dSHO=obj.GP_double_sho_params[0],
                period_dSHO=obj.GP_double_sho_params[1],
                Q0_dSHO=obj.GP_double_sho_params[2],
                dQ_dSHO=obj.GP_double_sho_params[3], 
                f_dSHO=obj.GP_double_sho_params[4])

 
    gps = celerite.GP(kernel, mean=0.0)
    #gps.compute(obj.filelist.time, obj.filelist.rv_err)

    obj.gps = gps
    return


def init_dSHOKernel(params):
    kernel =GP_kernels.double_SHOTerm(
            sigma_dSHO=params[0],
            period_dSHO=params[1],
            Q0_dSHO=params[2],
            dQ_dSHO=params[3], 
            f_dSHO=params[4])


    gps = celerite.GP(kernel, mean=0.0)
    return gps

def get_RV_gps_model(obj,  kernel_id=-1, get_lnl=False):
    from magnetic_cycle import apply_rv_model
    apply_rv_model(obj)
    
    initiate_RV_gps(obj,  kernel_id=-1)
    from activity_gp import selected, publish_model
    if obj.rtg[1] and selected(obj):
        return publish_model(obj, get_lnl)
    #gp_model_data  = []

    ############ DATA ####################
    #for i in range(obj.filelist.ndset):
        #gp.set_parameter_vector(

    y = obj.fit_results.rv_model.o_c
    x = obj.fit_results.rv_model.jd

    errors_with_jitt = np.array([np.sqrt(obj.fit_results.rv_err[i]**2 + obj.jitt[ii]**2)  for i,ii in enumerate(obj.fit_results.idset)])

    obj.gps.compute(x,yerr=errors_with_jitt)    
   #gps.compute(obj.filelist.time, obj.filelist.rv_err)

    
    mu, var = obj.gps.predict(y, x, return_var=True)
    std = np.sqrt(var)

    obj.gp_model_data = [mu,var,std]

    ############ MODEL ####################

    x = obj.fit_results.model_jd
    #x= np.linspace(min(x2), max(x2), 5000)
    #y = obj.fit_results.model

   # kernel = obj.params.GP_params.rot_kernel
   # gps = celerite.GP(kernel, mean=0.0)
   # gps.compute(x,[0]*len(x))
    #gps.compute(obj.filelist.time, obj.filelist.rv_err)


    mu, var = obj.gps.predict(y, x, return_var=True)
    std = np.sqrt(var)

    obj.gp_model_curve = [mu,var,std]
    
 
    if get_lnl == True:
        
        gp_rv_loglik = obj.gps.log_likelihood(obj.fit_results.o_c)
        
        gp_pred = obj.gps.predict(obj.fit_results.o_c,obj.fit_results.jd, return_cov=False)
        o_c_kep = dill.copy(obj.fit_results.o_c) - gp_pred
        
        gp_rv_chi = 0

        for i in range(max(obj.fit_results.idset)+1):
            sig2i_gp = 1.0 / (obj.fit_results.rv_err[obj.fit_results.idset==i]**2 + obj.jitt[i]**2 )
       #     gp_rv_loglik += -0.5*(np.sum((o_c_kep[obj.fit_results.idset==i])**2 * sig2i_gp - np.log(sig2i_gp / 2./ np.pi)))
            gp_rv_chi    += np.sum((o_c_kep[obj.fit_results.idset==i])**2 * sig2i_gp)


            
        obj.fit_results.chi2 = gp_rv_chi
        # Recompute from the prepared free-parameter count on every refresh.
        # Subtracting GP parameters from the stored dof counts them repeatedly.
        dof = len(o_c_kep) - len(obj.par_for_mcmc)
        obj.fit_results.stat.dof = dof
        obj.fit_results.reduced_chi2 = gp_rv_chi / dof if dof > 0 else np.nan

        obj.fit_results.rms = np.sqrt(np.average(o_c_kep**2))
        obj.fit_results.wrms =  np.sqrt(np.average(o_c_kep**2, weights=1/obj.fit_results.rv_err**2))

        obj.loglik = gp_rv_loglik

    return



def initiate_tansit_gps(obj,  kernel_id=-1):

    # Prepare objects for Gaussian Processes

    if obj.tra_gp_kernel == 'RotKernel':
        tra_kernel = terms.TermSum(GP_kernels.RotationTerm(
                log_amp=np.log(obj.tra_GP_rot_params[0]),
                log_timescale=np.log(obj.tra_GP_rot_params[1]),
                log_period=np.log(obj.tra_GP_rot_params[2]),
                log_factor=np.log(obj.tra_GP_rot_params[3])))

    elif obj.tra_gp_kernel == 'SHOKernel':
        tra_kernel = terms.SHOTerm(log_S0=np.log(obj.tra_GP_sho_params[0]),
                               log_Q=np.log(obj.tra_GP_sho_params[1]),
                               log_omega0=np.log(obj.tra_GP_sho_params[2]))

    elif obj.tra_gp_kernel == 'Matern32':
        tra_kernel = terms.Matern32Term(log_sigma=np.log(obj.tra_GP_mat_params[0]), 
                                    log_rho=np.log(obj.tra_GP_mat_params[1]), 
                                    eps=obj.tra_GP_mat_params[2])     

    elif obj.tra_gp_kernel == 'RealTerm':
        tra_kernel = terms.RealTerm(log_a=np.log(obj.tra_GP_drw_params[0]), 
                                    log_c=np.log(obj.tra_GP_drw_params[1]))   

    elif obj.tra_gp_kernel == 'dSHOKernel':
        tra_kernel =GP_kernels.double_SHOTerm(
                sigma_dSHO=obj.tra_GP_double_sho_params[0],
                period_dSHO=obj.tra_GP_double_sho_params[1],
                Q0_dSHO=obj.tra_GP_double_sho_params[2],
                dQ_dSHO=obj.tra_GP_double_sho_params[3], 
                f_dSHO=obj.tra_GP_double_sho_params[4])

    tra_gps = celerite.GP(tra_kernel, mean=0.0)


    if len([obj.tra_data_sets[j][9] for j in range(60) if len(obj.tra_data_sets[j]) != 0 and obj.tra_data_sets[j][9] ==True]) ==0:
        print("No transit data ready for GP modeling!!! Reverting to 'GP==False'")
        obj.tra_gps = tra_gps
        obj.tra_doGP = False
        #obj.hkl[3] = False
        return        

    else:
        y = np.concatenate([obj.tra_data_sets[j][2] for j in range(60) if len(obj.tra_data_sets[j]) != 0 and obj.tra_data_sets[j][9] ==True])
        x = np.concatenate([obj.tra_data_sets[j][0] for j in range(60) if len(obj.tra_data_sets[j]) != 0 and obj.tra_data_sets[j][9] ==True])
        
        
        from transit_gp import compute_sorted
        obj.tra_gp_order = compute_sorted(tra_gps, x, y)

        obj.tra_gps = tra_gps
        return




def get_transit_gps_model(obj, x_model = [], y_model = [],  kernel_id=-1):

    from transit_gp import predict_original

    get_transit_ts(obj)
    initiate_tansit_gps(obj,  kernel_id=-1)
    #gp_model_data  = []

    ############ DATA ####################

    y = np.concatenate([obj.tra_data_sets[j][4] for j in range(60) if len(obj.tra_data_sets[j]) != 0 and obj.tra_data_sets[j][9] ==True])
    x = np.concatenate([obj.tra_data_sets[j][0] for j in range(60) if len(obj.tra_data_sets[j]) != 0 and obj.tra_data_sets[j][9] ==True])

   # y_no_gp = np.concatenate([obj.tra_data_sets[j][4] for j in range(10) if len(obj.tra_data_sets[j]) != 0 and obj.tra_data_sets[j][9] !=True])


    if len(x_model) == 0 or len(y_model) == 0:
        x_model = dill.copy(x)
        y_model = dill.copy(y)

    GP_var = False
    if GP_var == True:
        mu, var = predict_original(obj.tra_gps, y, obj.tra_gp_order, x, return_var=True)
        std = np.sqrt(var)

        obj.tra_gp_model_data = [mu,var,std]

        ############ MODEL ####################

        mu, var = predict_original(obj.tra_gps, y, obj.tra_gp_order, x, return_var=True)
        std = np.sqrt(var)
        obj.tra_gp_model_curve = [mu,var,std]

    else:

        mu = predict_original(obj.tra_gps, y, obj.tra_gp_order, x)
        #std = np.sqrt(var)
        obj.tra_gp_model_data = [mu,np.zeros(len(mu)),np.zeros(len(mu))]

        ############ MODEL ####################
       # obj.tra_gps.compute(x_model, y_model)

        mu = predict_original(obj.tra_gps, y, obj.tra_gp_order, x_model)
       # std = np.sqrt(var)
       

        obj.tra_gp_model_curve= [mu,np.zeros(len(mu)),np.zeros(len(mu))]


    return 



def get_transit_ts(obj,  kernel_id=-1):

    tr_files = []


    for j in range(60):

        if len(obj.tra_data_sets[j]) == 0:
            continue
        else:
    
            t = np.array(obj.tra_data_sets[j][0])
            flux = np.array(obj.tra_data_sets[j][1] + obj.tra_off[j])
            flux_err = np.sqrt(obj.tra_data_sets[j][2]**2 + obj.tra_jitt[j]**2)



        obj.prepare_for_mcmc(rtg = obj.rtg)
        par = np.array(obj.parameters)

        flux_model = np.ones(len(flux))
        m =  {k: [] for k in range(9)}


        #### a quick fix, TBD! ########
        if obj.rtg[1]:
            if obj.gp_kernel == 'RotKernel':
                rv_gp_npar = 4
            if obj.gp_kernel == 'SHOKernel':
                rv_gp_npar = 3
            if obj.gp_kernel == 'Matern32':
                rv_gp_npar = 3   
            if obj.gp_kernel == 'RealTerm':
                rv_gp_npar = 2                   
            if obj.gp_kernel == 'dSHOKernel':
                rv_gp_npar = 6                   
            #fit.gps = []
        else:
            rv_gp_npar = 0

        obj.tr_params.limb_dark = str(obj.ld_m[j])      #limb darkening model
        obj.tr_params.u = obj.ld_u[j]


        for i in range(9):
            if not bool(obj.use_planet[i]):
                continue

            if obj.hkl == True:
                obj.tr_params.ecc = np.sqrt(par[obj.ndset*2 +7*i+2]**2 + par[obj.ndset*2 +7*i+3]**2)
                obj.tr_params.w  = np.degrees(np.arctan2(par[obj.ndset*2 +7*i+2],par[obj.ndset*2 +7*i+3]))%360
            else:
                obj.tr_params.ecc = par[obj.ndset*2 +7*i+2] #0.0
                obj.tr_params.w   = par[obj.ndset*2 +7*i+3] #90

            obj.tr_params.per = par[obj.ndset*2 +7*i+1] #1.0    #orbital period
            obj.tr_params.inc = par[obj.ndset*2 +7*i+5]#90. #orbital inclination (in degrees)

            obj.tr_params.t0  = par[obj.ndset*2  +7*obj.npl +2+rv_gp_npar + 3*i]
            obj.tr_params.a   = par[obj.ndset*2  +7*obj.npl +2+rv_gp_npar + 3*i+1] #15  #semi-major axis (in units of stellar radii)
            obj.tr_params.rp  = par[obj.ndset*2  +7*obj.npl +2+rv_gp_npar + 3*i+2] #0.15   #planet radius (in units of stellar radii)

            m[i] = batman.TransitModel(obj.tr_params, t)    #initializes model

            flux_model = flux_model * m[i].light_curve(obj.tr_params)

        obj.tra_data_sets[j][4] = flux - flux_model

    return


def ttvs_mod(par,vel_files,npl, stellar_mass, times, planet_N, hkl, fit_results=False,
             epoch=None, jacobi_convention=None, dynamic=True, coplanar_reference=None):

    pl_par = []
    for i in range(npl):
        
        if hkl == True:
            ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
            om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            Ma_  = (par[len(vel_files)*2 +7*i+4] - om_)%360.0
                     
            
            # reject e > 0 
            if ecc_ >= 1.0: 
                return -np.inf  
        else:
            ecc_, om_, Ma_ = par[len(vel_files)*2 +7*i+2], par[len(vel_files)*2 +7*i+3], par[len(vel_files)*2 +7*i+4]         
        
        
        pl_par.append([par[len(vel_files)*2 + 7*i],
                                            par[len(vel_files)*2 +7*i+1],
                                            ecc_,
                                            om_,
                                            Ma_,
                                            par[len(vel_files)*2 +7*i+5],
                                            par[len(vel_files)*2 +7*i+6]])
        
    if fit_results == False:
        pl_mass,ap = mass_a_from_jacobi_el(pl_par,npl,stellar_mass) ##################
    else:
        pl_mass = fit_results.mass


    planets = []            
    for i in range(npl):            
        pl_params = [pl_mass[i]/1047.5654817267318,
                                            par[len(vel_files)*2 +7*i+1],
                                                                pl_par[i][2],
                                            par[len(vel_files)*2 +7*i+5],
                                            par[len(vel_files)*2 +7*i+6],
                                            pl_par[i][3],
                                            pl_par[i][4]]

        planet = ttvfast.models.Planet(*pl_params)
        planets.append(planet)

    if jacobi_convention is not None:
        from shared_dynamics import classical_rows, timing_events
        rows = classical_rows(par, len(vel_files), npl, hkl, coplanar_reference)
        events = timing_events(rows, stellar_mass, times[0] if epoch is None else epoch,
                               times[0], times[2], times[1], jacobi_convention, dynamic)
        return [events[planet_N][:, column] for column in range(4)]
    from ttvfast_ordering import ttvfast_positions
    results = ttvfast_positions(planets, stellar_mass, times[0], times[1], times[2])
    result_rows = list(zip(*results['positions']))

    n1   = [item[0] for item in result_rows]
 
    n2              = np.array([item[1]+1 for i, item in enumerate(result_rows) if n1[i] == planet_N])
    transits_calc   = np.array([item[2]   for i, item in enumerate(result_rows) if n1[i] == planet_N])    

    rsky   = np.array([item[3]   for i, item in enumerate(result_rows) if n1[i] == planet_N])[np.where(transits_calc > 0)]
    vsky   = np.array([item[4]   for i, item in enumerate(result_rows) if n1[i] == planet_N])[np.where(transits_calc > 0)]

    #print(rsky)
    #print(vsky)

    n2               = n2[np.where(transits_calc > 0)]
    transits_calc    = transits_calc[np.where(transits_calc > 0)]
    rsky             = rsky[np.where(transits_calc > 0)]
    vsky             = vsky[np.where(transits_calc > 0)]

    calc_model = [n2,transits_calc,rsky,vsky]
 
 
    return calc_model
 
def ast_loglik_all(par, vel_files, ast_files_hipp, ast_files_gaia, npl,
                   stellar_mass, times, hkl, fit_results=False,
                   return_model=False, model_max=0, model_samp=1000, v_rad=0.,
                   astrometric_cartesian=False, node_convention='legacy_stellar',
                   astrometric_orbit_mask=None, backend='native', dynamic=False,
                   step=1., tolerance=1.e-12, jacobi_mode=0, copl_incl=False,
                   dynamical_planets=None, astrometric_extras=None, coplanar_reference=0):
    """Use classical or perspective likelihoods according to the selected mode."""
    if astrometric_extras:
        from astrometric_extras import combined
        return combined(_ast_loglik_all, locals())
    return _ast_loglik_all(
        par, vel_files, ast_files_hipp, ast_files_gaia, npl, stellar_mass,
        times, hkl, fit_results=fit_results, return_model=return_model,
        model_max=model_max, model_samp=model_samp, v_rad=v_rad,
        astrometric_cartesian=astrometric_cartesian, node_convention=node_convention,
        astrometric_orbit_mask=astrometric_orbit_mask, backend=backend,
        dynamic=dynamic, step=step, tolerance=tolerance, jacobi_mode=jacobi_mode,
        copl_incl=copl_incl, coplanar_reference=coplanar_reference, dynamical_planets=dynamical_planets,
    )


def _ast_loglik_all(par, vel_files, ast_files_hipp, ast_files_gaia, npl,
                   stellar_mass, times, hkl, fit_results=False,
                   return_model=False, model_max=0, model_samp=1000, v_rad=0.,
                   astrometric_cartesian=False, node_convention='legacy_stellar',
                   astrometric_orbit_mask=None, backend='native', dynamic=False,
                   step=1., tolerance=1.e-12, jacobi_mode=0, copl_incl=False,
                   dynamical_planets=None, astrometric_extras=None, coplanar_reference=0):
    """Use classical or perspective likelihoods according to the selected mode."""
    hip_result = ast_loglik_hipp(
        par, vel_files, ast_files_hipp, npl, stellar_mass, times, hkl,
        fit_results=fit_results, return_model=return_model,
        model_max=model_max, model_samp=model_samp, v_rad=v_rad,
        ast_files_gaia=ast_files_gaia,
        astrometric_cartesian=astrometric_cartesian,
        node_convention=node_convention,
        astrometric_orbit_mask=astrometric_orbit_mask,
        backend=backend, dynamic=dynamic, step=step, tolerance=tolerance,
        jacobi_mode=jacobi_mode, copl_incl=copl_incl, coplanar_reference=coplanar_reference,
        dynamical_planets=dynamical_planets, astrometric_extras=astrometric_extras,
    )
    gaia_result = ast_loglik_gaia(
        par, vel_files, ast_files_gaia, npl, stellar_mass, times, hkl,
        fit_results=fit_results, return_model=return_model,
        model_max=model_max, model_samp=model_samp, v_rad=v_rad,
        ast_files_hipp=ast_files_hipp,
        astrometric_cartesian=astrometric_cartesian,
        node_convention=node_convention,
        astrometric_orbit_mask=astrometric_orbit_mask,
        backend=backend, dynamic=dynamic, step=step, tolerance=tolerance,
        jacobi_mode=jacobi_mode, copl_incl=copl_incl, coplanar_reference=coplanar_reference,
        dynamical_planets=dynamical_planets, astrometric_extras=astrometric_extras,
    )
    
    
    if return_model:
        return [hip_result[0] + gaia_result[0], hip_result[1], hip_result[2],
                gaia_result[1], gaia_result[2]]
    return hip_result + gaia_result


def ast_loglik_hipp(par, vel_files, ast_files_hipp, npl, stellar_mass, times,
                    hkl, fit_results=False, return_model=False, model_max=0,
                    model_samp=1000, use_with_gaia=False, v_rad=0.0,
                    ast_files_gaia=None, plot_planet=None,
                    astrometric_cartesian=False, node_convention='legacy_stellar',
                   astrometric_orbit_mask=None, backend='native', dynamic=False,
                   step=1., tolerance=1.e-12, jacobi_mode=0, copl_incl=False,
                   dynamical_planets=None, astrometric_extras=None, coplanar_reference=0):
    """Use L_hip in Standard mode and perspective propagation in Cartesian mode.

    plot_planet isolates one orbit for display, preserving full-model residuals.
    Classical corrections refer to the local Hipparcos catalogue. Cartesian
    joint corrections refer to the selected Gaia solution at its epoch.
    """
    if astrometric_extras and backend == 'legacy':
        raise ValueError('ast_extras requires the native astrometry backend.')
    if backend != 'legacy':
        if backend != 'native':
            raise ValueError('astrometry backend must be native or legacy.')
        from native_absolute_astrometry import likelihood
        return likelihood(
            'hipp', par, vel_files, ast_files_hipp, npl, stellar_mass, times, hkl,
            return_model=return_model, model_max=model_max, model_samp=model_samp,
            v_rad=v_rad, astrometric_cartesian=astrometric_cartesian,
            node_convention=node_convention, astrometric_orbit_mask=astrometric_orbit_mask,
            other=ast_files_gaia, plot_planet=plot_planet, dynamic=dynamic,
            step=step, tolerance=tolerance, jacobi_mode=jacobi_mode, copl_incl=copl_incl, coplanar_reference=coplanar_reference,
        dynamical_planets=dynamical_planets, astrometric_extras=astrometric_extras,
        )
    


 
    loglik_ast_hipp = 0
    calc_data   = {kx: [] for kx in range(10)}
    calc_model  = {kx: [] for kx in range(10)}
    
    pl_params = []
 
    # Absolute measurements constrain the star, not a selected planet.
    # The planet-assignment field is legacy; the use flag selects datasets.
    loaded_slots = [slot for slot in range(len(ast_files_hipp)) if len(ast_files_hipp[slot])]
    dataset_slots = [slot for slot in loaded_slots if bool(ast_files_hipp[slot][2])]
    if not dataset_slots and not (return_model and loaded_slots):
        return [loglik_ast_hipp, calc_data, calc_model] if return_model else loglik_ast_hipp
    # Older sessions retain catalogue residuals. Restore their baseline once,
    # just as for a new import, before either likelihood or plot evaluation.
    for slot in loaded_slots:
        if slot in dataset_slots or return_model:
            prepare_hipparcos_dataset(ast_files_hipp[slot])

    gaia_reference = None
    if ast_files_gaia is not None:
        gaia_datasets = (
            ast_files_gaia.values() if isinstance(ast_files_gaia, dict)
            else ast_files_gaia
        )
        gaia_reference = next(
            (dataset for dataset in gaia_datasets if len(dataset) and dataset[2]),
            None,
        )
    if use_with_gaia and gaia_reference is None:
        raise ValueError('A selected Gaia dataset is needed to propagate its solution')
    rigorous = use_rigorous_astrometry(
        astrometric_cartesian, ast_files_hipp, ast_files_gaia or {},
    )
    use_with_gaia = rigorous and gaia_reference is not None
    reference = gaia_reference if use_with_gaia else ast_files_hipp[(dataset_slots or loaded_slots)[0]]
    parallax = reference[3]['Plx'] + par[-4]
    correction = np.array([par[-6], par[-5], par[-4], par[-3], par[-2]])

    def reference_solution(hip_header):
        """Return the propagation solution, comparison point and epoch."""
        if use_with_gaia:
            header = gaia_reference[3]
            offsets = [
                header.get('delta_RA', header.get('ALOffsetRA', 0.)),
                header.get('deltaDE', header.get('ALOffsetDE', 0.)),
            ]
            epoch = 2451545. + (header.get('RefEpoch', 2017.5) - 2000.) * 365.25
        else:
            header = hip_header
            offsets = [0., 0.]
            epoch = 2451545. + (header.get('RefEpoch', 1991.25) - 2000.) * 365.25
        solution = np.array([
            *offsets, header['Plx'], header['pm_RA'], header['pm_DE'],
        ], dtype=float)
        comparison_point = np.array([header['RAdeg'], header['DEdeg']], dtype=float)
        return solution, comparison_point, epoch

    for i in range(npl):
        
        if hkl == True:
            ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
            om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            Ma_  = (par[len(vel_files)*2 +7*i+4] - om_)%360.0
            # reject e > 0 
            if ecc_ >= 1.0: 
                return -np.inf  
        else:
            ecc_, om_, Ma_ = par[len(vel_files)*2 +7*i+2], par[len(vel_files)*2 +7*i+3], par[len(vel_files)*2 +7*i+4]         

        T0 = transit_tperi(par[len(vel_files)*2 +7*i+1],ecc_, om_, Ma_ ,times[0])[0] #%par[len(vel_files)*2 +7*i+1] 

        incl = par[len(vel_files)*2 +7*i+5]
        Om_ = par[len(vel_files)*2 + 7*i + 6] % 360.0
 

 
        a = a_from_K_in_mas(
        par[len(vel_files)*2 +7*i+1],
        par[len(vel_files)*2 +7*i+0],
        ecc_,
        incl,
        parallax)
        

        pl_params.append([par[len(vel_files)*2 +7*i+1], 
                 ecc_, 
                 np.radians(absolute_omega(om_, node_convention)), 
                 np.radians(incl),
                 np.radians(Om_),                         
                 T0,a])

    pl_params = np.asarray(pl_params, dtype=float).reshape(-1, 7)
    pl_params = select_orbital_signal(pl_params, astrometric_orbit_mask)
    
    for slot in dataset_slots:
        header = ast_files_hipp[slot][3]
        sss_hip = np.array([
            header['RAdeg'], header['DEdeg'], header['Plx'],
            header['pm_RA'], header['pm_DE'],
        ], dtype=float)
        sss_reference, cpo_reference, reference_epoch = reference_solution(header)
        if use_with_gaia:
            
            loglik_ast_hipp -= ex.L_hip_rigorous(
                pl_params, correction, ast_files_hipp[slot][0], sss_hip,
                cpo_reference, sss_reference, Sepoch=reference_epoch,
                v_rad=v_rad, s=0
            )
        elif rigorous:
            loglik_ast_hipp -= ex.L_gaia_rigorous(
                pl_params, correction, ast_files_hipp[slot][0],
                cpo_reference, sss_reference, 
                v_rad=v_rad, s=0, Sepoch=ex.J1991()
            )
        else:
                    
            residual_iad = standard_astrometry_iad(ast_files_hipp[slot][0], header)
            loglik_ast_hipp -= ex.L_hip(residual_iad, correction, pl_params)

    if return_model:
    
        for slot in loaded_slots:

            # Read the observations and set the time range for the plotted orbit.
            data = ast_files_hipp[slot][0]
            timestamps = ex.hip_JD(data)

            if not rigorous:
                residual_iad = standard_astrometry_iad(data, ast_files_hipp[slot][3])
                calc_data[slot], calc_model[slot] = standard_astrometry_plot(
                    ex, residual_iad, correction, pl_params, timestamps,
                    model_max, model_samp, plot_planet,
                )
                continue

            model_start = min(timestamps)
            model_end = max(timestamps) + model_max
            
            if plot_planet is not None:
                model_end = model_start + pl_params[plot_planet, 0]
            model_times = np.linspace(model_start, model_end, model_samp)

            header = ast_files_hipp[slot][3]
            cpo_hip = np.array([header['RAdeg'], header['DEdeg']], dtype=float)
            
            sss_reference, cpo_reference, reference_epoch = reference_solution(header)
            
            xi, eta, parallax_at_data, orbit_times = ex.propagate_lpc(
                sss_reference + correction, cpo_reference, timestamps,
                v_rad=v_rad, Sepoch=reference_epoch,
            )
            
            orbit_x, orbit_y = ex.orbit_total(pl_params, orbit_times)
            baseline_x, baseline_y = ex.gaia_lpc_to_hip_lpc(
                xi, eta,  timestamps, cpo_reference, cpo_hip,
            )
            
            total_x, total_y = ex.gaia_lpc_to_hip_lpc(
                xi + orbit_x, eta + orbit_y, timestamps, cpo_reference, cpo_hip,
            )
            
            ast_x_data = total_x - baseline_x
            ast_y_data = total_y - baseline_y
            
            
            ####################
          
            
           # alpha_degh,delta_degh=cpo_hip
           #alphah=np.radians(alpha_degh)
           # deltah=np.radians(delta_degh)

           # e=np.array([-0.401,-1.138,+0.335]) #+-0.004
           # M = np.array([
           # [-np.sin(deltah)*np.cos(alphah), -np.sin(deltah)*np.sin(alphah), np.cos(deltah)],
           # [ np.sin(alphah),               np.cos(alphah),                0           ]
           # ])

           # s_a,s_d = M @ e            
            
            
           # corrected_residuals = (
           #     data[-2] - data[0] * baseline_x - data[1] * baseline_y
           #     - data[2] * parallax_at_data - data[0] * s_a - data[1] * s_d
            #)
 #    res_final=A8-(A3*xi_h+A4*eta_h)-plx_g*A5 -A3*s_a -A4*s_d  
 
            ####################
            
            corrected_residuals = (
                data[-2] - data[0] * baseline_x - data[1] * baseline_y
                - data[2] * parallax_at_data 
            )           
                     
            residuals = corrected_residuals - data[0] * ast_x_data - data[1] * ast_y_data

            model_xi, model_eta, _, model_orbit_times = ex.propagate_lpc(
                sss_reference + correction, cpo_reference, model_times,
                v_rad=v_rad, Sepoch=reference_epoch,
            )
            
            model_orbit_x, model_orbit_y = ex.orbit_total(pl_params, model_orbit_times)
            baseline_model_x, baseline_model_y = ex.gaia_lpc_to_hip_lpc(
                model_xi, model_eta, model_times, cpo_reference, cpo_hip,
            )
            
            total_model_x, total_model_y = ex.gaia_lpc_to_hip_lpc(
                model_xi + model_orbit_x, model_eta + model_orbit_y, model_times, 
                cpo_reference, cpo_hip,
            )
            
            ast_x_model = total_model_x - baseline_model_x
            ast_y_model = total_model_y - baseline_model_y

            plot_iad = data.copy()
            plot_iad[-2] = corrected_residuals
            

            observed = ex.hip_2d(plot_iad)
            plot_iad[-2] = residuals
            
            
            #print(corrected_residuals)
            
            residual_x, error_x, residual_y, error_y = ex.hip_2d(plot_iad)
            observations_on_orbit = (
                residual_x + ast_x_data, error_x,
                residual_y + ast_y_data, error_y,
            )

            if plot_planet is not None:
                # Transform the selected displacement into the Hipparcos frame.
                selected = pl_params[plot_planet:plot_planet + 1]
                
                selected_x, selected_y = ex.orbit_total(selected, orbit_times)
                
                selected_total_x, selected_total_y = ex.gaia_lpc_to_hip_lpc(
                    xi + selected_x, eta + selected_y,timestamps, cpo_reference, cpo_hip,
                )
                selected_x = selected_total_x - baseline_x
                selected_y = selected_total_y - baseline_y
                other_al = data[0] * (ast_x_data - selected_x)
                other_al += data[1] * (ast_y_data - selected_y)
                plot_iad[-2] = corrected_residuals - other_al
                observed = ex.hip_2d(plot_iad)
                observations_on_orbit = (
                    residual_x + selected_x, error_x,
                    residual_y + selected_y, error_y,
                )
                selected_model_x, selected_model_y = ex.orbit_total(
                    selected, model_orbit_times,
                )
                selected_total_x, selected_total_y = ex.gaia_lpc_to_hip_lpc(
                    model_xi + selected_model_x, model_eta + selected_model_y,model_times,
                    cpo_reference, cpo_hip,
                )
                ast_x_model = selected_total_x - baseline_model_x
                ast_y_model = selected_total_y - baseline_model_y

            # Keep the original entries and append exact residuals at observation times.
            sky_residuals = (residual_x, error_x, residual_y, error_y)
            plot_data = np.empty(4, dtype=object)
            plot_data[:] = [observed, observations_on_orbit, timestamps, sky_residuals]

            calc_data[slot] = plot_data
            calc_model[slot] = np.array([ast_x_model, ast_y_model, model_times])

    if return_model == True:
        return [loglik_ast_hipp, calc_data, calc_model]
    else:
        return loglik_ast_hipp

 
def ast_loglik_gaia(par, vel_files, ast_files_gaia, npl, stellar_mass, times,
                    hkl, fit_results=False, return_model=False, model_max=0,
                    model_samp=1000, v_rad=0., plot_planet=None,
                    astrometric_cartesian=False, ast_files_hipp=None,
                    node_convention='legacy_stellar', astrometric_orbit_mask=None, backend='native', dynamic=False,
                   step=1., tolerance=1.e-12, jacobi_mode=0, copl_incl=False,
                   dynamical_planets=None, astrometric_extras=None, coplanar_reference=0):
    """Use L_gaia in Standard mode and perspective propagation in Cartesian mode."""
    if astrometric_extras and backend == 'legacy':
        raise ValueError('ast_extras requires the native astrometry backend.')
    if backend != 'legacy':
        if backend != 'native':
            raise ValueError('astrometry backend must be native or legacy.')
        from native_absolute_astrometry import likelihood
        return likelihood(
            'gaia', par, vel_files, ast_files_gaia, npl, stellar_mass, times, hkl,
            return_model=return_model, model_max=model_max, model_samp=model_samp,
            v_rad=v_rad, astrometric_cartesian=astrometric_cartesian,
            node_convention=node_convention, astrometric_orbit_mask=astrometric_orbit_mask,
            other=ast_files_hipp, plot_planet=plot_planet, dynamic=dynamic,
            step=step, tolerance=tolerance, jacobi_mode=jacobi_mode, copl_incl=copl_incl, coplanar_reference=coplanar_reference,
        dynamical_planets=dynamical_planets, astrometric_extras=astrometric_extras,
        )
 
    loglik_ast_gaia = 0
    calc_data   = {kx: [] for kx in range(10)}
    calc_model  = {kx: [] for kx in range(10)}
    
    pl_params = []

    # Absolute measurements constrain the star, not a selected planet.
    # The planet-assignment field is legacy; the use flag selects datasets.
    loaded_slots = [slot for slot in range(len(ast_files_gaia)) if len(ast_files_gaia[slot])]
    dataset_slots = [slot for slot in loaded_slots if bool(ast_files_gaia[slot][2])]
    if not dataset_slots and not (return_model and loaded_slots):
        return [loglik_ast_gaia, calc_data, calc_model] if return_model else loglik_ast_gaia
    rigorous = use_rigorous_astrometry(
        astrometric_cartesian, ast_files_hipp or {}, ast_files_gaia,
    )
    reference = ast_files_gaia[(dataset_slots or loaded_slots)[0]]
    parallax = reference[3]['Plx'] + par[-4]
    correction = np.array([par[-6], par[-5], par[-4], par[-3], par[-2]])

    for i in range(npl):
        
        if hkl == True:
            ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
            om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            Ma_  = (par[len(vel_files)*2 +7*i+4] - om_)%360.0
            # reject e > 0 
            if ecc_ >= 1.0: 
                return -np.inf  
        else:
            ecc_, om_, Ma_ = par[len(vel_files)*2 +7*i+2], par[len(vel_files)*2 +7*i+3], par[len(vel_files)*2 +7*i+4]         

        T0 = transit_tperi(par[len(vel_files)*2 +7*i+1],ecc_, om_, Ma_ ,times[0])[0] #%par[len(vel_files)*2 +7*i+1] 

        #om_ = (om_ - 180.0)%360.0
        #Ma_ = (Ma_ + 0.0)%360.0
        
        incl = par[len(vel_files)*2 +7*i+5]
        Om_ = par[len(vel_files)*2 + 7*i + 6] % 360.0
 
 
        a = a_from_K_in_mas(
        par[len(vel_files)*2 +7*i+1],
        par[len(vel_files)*2 +7*i+0],
        ecc_,
        incl,
        parallax)
        

        pl_params.append([par[len(vel_files)*2 +7*i+1], 
                 ecc_, 
                 np.radians(absolute_omega(om_, node_convention)), 
                 np.radians(incl),
                 np.radians(Om_),                         
                 T0,a])

    pl_params = np.asarray(pl_params, dtype=float).reshape(-1, 7)
    pl_params = select_orbital_signal(pl_params, astrometric_orbit_mask)
    
    
    for slot in dataset_slots:
        dataset = ast_files_gaia[slot]
        gaia_iad = prepare_gaia_dataset(dataset, allow_residuals=not rigorous)
        
        header = dataset[3]

        if not rigorous:
            residual_iad = standard_astrometry_iad(gaia_iad, header, gaia=True)
            loglik_ast_gaia -= ex.L_gaia(residual_iad, correction, pl_params)
            continue
        
        cpo_gaia = np.array([header['RAdeg'], header['DEdeg']], dtype=float)
        sss_gaia = np.array([
            header.get('delta_RA', header.get('ALOffsetRA', 0.)),
            header.get('deltaDE', header.get('ALOffsetDE', 0.)),
            header['Plx'], header['pm_RA'], header['pm_DE'],
        ], dtype=float)
        
        reference_epoch = 2451545. + (header.get('RefEpoch', 2017.5) - 2000.) * 365.25
        
        loglik_ast_gaia -= ex.L_gaia_rigorous(
            pl_params, correction, gaia_iad, cpo_gaia, sss_gaia,
            Sepoch=reference_epoch, v_rad=v_rad,
        )

    if return_model:
        for slot in loaded_slots:

            # Read the observations and set the time range for the plotted orbit.
            data = prepare_gaia_dataset(ast_files_gaia[slot], allow_residuals=not rigorous)
            timestamps = ex.gaia_JD(data)

            if not rigorous:
                residual_iad = standard_astrometry_iad(
                    data, ast_files_gaia[slot][3], gaia=True,
                )
                calc_data[slot], calc_model[slot] = standard_astrometry_plot(
                    ex, residual_iad, correction, pl_params, timestamps,
                    model_max, model_samp, plot_planet,
                )
                continue

            model_start = min(timestamps)
            model_end = max(timestamps) + model_max
            
            if plot_planet is not None:
            
                model_end = model_start + pl_params[plot_planet, 0]
            model_times = np.linspace(model_start, model_end, model_samp)

            header = ast_files_gaia[slot][3]
            cpo_gaia = np.array([header['RAdeg'], header['DEdeg']], dtype=float)
            sss_gaia = np.array([
                header.get('delta_RA', header.get('ALOffsetRA', 0.)),
                header.get('deltaDE', header.get('ALOffsetDE', 0.)),
                header['Plx'], header['pm_RA'], header['pm_DE'],
            ], dtype=float)
            reference_epoch = 2451545. + (header.get('RefEpoch', 2017.5) - 2000.) * 365.25
            
            xi, eta, parallax_at_data, orbit_times = ex.propagate_lpc(
                sss_gaia + correction, cpo_gaia, timestamps,
                v_rad=v_rad, Sepoch=reference_epoch,
            )
            
            corrected_residuals = (
                data[-2] - data[0] * xi - data[1] * eta
                - data[2] * parallax_at_data
            )
            
            model_orbit_times = ex.propagate_lpc(
                sss_gaia + correction, cpo_gaia, model_times,
                v_rad=v_rad, Sepoch=reference_epoch,
            )[-1]
            
            ast_x_model, ast_y_model = ex.orbit_total(pl_params, model_orbit_times)
            ast_x_model = np.broadcast_to(ast_x_model, model_times.shape)
            ast_y_model = np.broadcast_to(ast_y_model, model_times.shape)
            ast_x_data, ast_y_data = ex.orbit_total(pl_params, orbit_times)

            # Project the orbital displacement onto each measurement's scan direction.
            scan_x = data[0]
            scan_y = data[1]
            along_scan_model = scan_x * ast_x_data + scan_y * ast_y_data
            residuals = corrected_residuals - along_scan_model

            # Reconstruct sky-plane points using the same light-time orbit
            # as the rigorous likelihood.
            plot_iad = data.copy()
            plot_iad[-2] = corrected_residuals
                        
            
            observed = ex.hip_2d(plot_iad)
            residual_iad = data.copy()
            residual_iad[-2] = residuals
            
            residual_x, error_x, residual_y, error_y = ex.hip_2d(residual_iad)
            
            observations_on_orbit = (
                residual_x + ast_x_data, error_x,
                residual_y + ast_y_data, error_y,
            )

            if plot_planet is not None:
                # Isolate this orbit while retaining residuals of the full fit.
                selected = pl_params[plot_planet:plot_planet + 1]
                
                selected_x, selected_y = ex.orbit_total(selected, orbit_times)
                
                other_al = scan_x * (ast_x_data - selected_x)
                other_al += scan_y * (ast_y_data - selected_y)
                
                plot_iad[-2] = corrected_residuals - other_al
                
                observed = ex.hip_2d(plot_iad)
                
                observations_on_orbit = (
                    residual_x + selected_x, error_x,
                    residual_y + selected_y, error_y,
                )
                ast_x_model, ast_y_model = ex.orbit_total(selected, model_orbit_times)

            # Keep the original entries and append exact residuals at observation times.
            sky_residuals = (residual_x, error_x, residual_y, error_y)
            plot_data = np.empty(4, dtype=object)
            plot_data[:] = [observed, observations_on_orbit, timestamps, sky_residuals]

            calc_data[slot] = plot_data
            calc_model[slot] = np.array([ast_x_model, ast_y_model, model_times])

    if return_model == True:
        return [loglik_ast_gaia, calc_data, calc_model]
    else:
        return loglik_ast_gaia

 


def ttvs_loglik(par,vel_files,ttv_files,npl,stellar_mass,times, hkl, fit_results=False,
                return_model=False, components=None, epoch=None, jacobi_convention=None,
                dynamic=True, coplanar_reference=None):



    fit_times,fit_duration,fit_depth=ttv_component_selection(components)
    pl_par = []
    for i in range(npl):
        
        if hkl == True:
            ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
            om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            Ma_  = (par[len(vel_files)*2 +7*i+4] - om_)%360.0
                     
            
            # reject e > 0 
            if ecc_ >= 1.0: 
                return -np.inf  
        else:
            ecc_, om_, Ma_ = par[len(vel_files)*2 +7*i+2], par[len(vel_files)*2 +7*i+3], par[len(vel_files)*2 +7*i+4]         
        
        
        pl_par.append([par[len(vel_files)*2 + 7*i],
                                            par[len(vel_files)*2 +7*i+1],
                                            ecc_,
                                            om_,
                                            Ma_,
                                            par[len(vel_files)*2 +7*i+5],
                                            par[len(vel_files)*2 +7*i+6]])
        
    if fit_results == False:
        pl_mass,ap = mass_a_from_jacobi_el(pl_par,npl,stellar_mass) ##################
    else:
        pl_mass = fit_results.mass


    planets = []            
    for i in range(npl):            
        pl_params = [pl_mass[i]/1047.5654817267318,
                                            par[len(vel_files)*2 +7*i+1],
                                                                pl_par[i][2],
                                            par[len(vel_files)*2 +7*i+5],
                                            par[len(vel_files)*2 +7*i+6],
                                            pl_par[i][3],
                                            pl_par[i][4]]

        planet = ttvfast.models.Planet(*pl_params)
        planets.append(planet)
        # print(stellar_mass)
        # print(pl_params)
  
    #print(pl_mass)
    
    if jacobi_convention is not None:
        from shared_dynamics import classical_rows, timing_events
        rows = classical_rows(par, len(vel_files), npl, hkl, coplanar_reference)
        events = timing_events(rows, stellar_mass, times[0] if epoch is None else epoch,
                               times[0], times[2], times[1], jacobi_convention, dynamic)
        result_rows = [[body, event[0] - 1, *event[1:]]
                       for body, table in enumerate(events) for event in table]
    else:
        from ttvfast_ordering import ttvfast_positions
        results = ttvfast_positions(planets, stellar_mass, times[0], times[1], times[2])
        result_rows = list(zip(*results['positions']))
    #result_rows_rv = list(results['rv'])
 

    n1   = [item[0] for item in result_rows]

    loglik_ttv  = 0
    
    calc_data   = {kx: [] for kx in range(10)}
    calc_model  = {kx: [] for kx in range(10)}

    for x in range(10):
        if len(ttv_files[x]) == 0 or ttv_files[x][4] == False:
            continue
        else:
        
            from timing_observations import optional_mask
            valid_depth = optional_mask(ttv_files[x], 'depth') if ttv_files[x][-2] else None
            valid_duration = optional_mask(ttv_files[x], 'duration') if ttv_files[x][-1] else None
            # Depth and duration terms belong only to this dataset.
            # Add them once below, without carrying earlier datasets forward.
            loglik_tdv1 = 0
            loglik_tdv2 = 0

            calc_n     = []
            calc_tran  = []
            calc_rsky  = []
            calc_vsky  = []
            calc_dept  = []
            calc_dur   = []    
                
            #n2   = np.array([item[1]+1 for i, item in enumerate(result_rows) if n1[i] == 0])
            #transits_calc   = np.array([item[2] for i, item in enumerate(result_rows) if n1[i] == 0])
            n2              = np.array([item[1]+1 for i, item in enumerate(result_rows) if n1[i] == int(ttv_files[x][3])-1])# if ttv_files[0][4] == True])
            transits_calc   = np.array([item[2]   for i, item in enumerate(result_rows) if n1[i] == int(ttv_files[x][3])-1])# if ttv_files[0][4] == True])        
            rsky            = np.array([item[3]   for i, item in enumerate(result_rows) if n1[i] == int(ttv_files[x][3])-1])
            vsky            = np.array([item[4]   for i, item in enumerate(result_rows) if n1[i] == int(ttv_files[x][3])-1])
            
 
            if ttv_files[x][-2] == True or ttv_files[x][-1] == True:
                T14_day, T23_day, depth_uniform, b, Rstar_AU = transit_duration_depth_from_rsky_vsky(
                rsky,
                vsky,
                ttv_files[x][-4],
                stellar_mass,
                ttv_files[x][-3])
                depth_uniform = 1 - depth_uniform 
 
            if len(n2) == 0 or max(n2) < max(ttv_files[x][0]):
                if return_model == True:
                    print("Number of calc. transits:",len(n2))
                    print("Number of obs.  transits:",max(ttv_files[x][0]) )
                    return None
                else:
                    return -np.inf
                
            for i in range(len(ttv_files[x][1])):
        
                calc_n.append(n2[int(ttv_files[x][0][i] -1)])
                calc_tran.append(transits_calc[int(ttv_files[x][0][i])-1])
                calc_rsky.append(rsky[int(ttv_files[x][0][i] -1)])
                calc_vsky.append(vsky[int(ttv_files[x][0][i] -1)])
        
                sig2i_ttv = 1.0 / (ttv_files[x][2][i])**2
                if fit_times:loglik_ttv += -0.5*(np.sum(((ttv_files[x][1][i] - calc_tran[i])**2 * sig2i_ttv - np.log(sig2i_ttv / 2./ np.pi))))
                
            if ttv_files[x][-2] == True:    
                for i in range(len(ttv_files[x][1])):         
                       
                    calc_dept.append(depth_uniform[int(ttv_files[x][0][i] -1)])
     
                    if not valid_depth[i]:
                        continue
                    sig2i_tdv1 = 1.0 / (ttv_files[x][7][i])**2
                    if fit_depth:loglik_tdv1 += -0.5*(np.sum(((ttv_files[x][6][i] - calc_dept[i])**2 * sig2i_tdv1 - np.log(sig2i_tdv1 / 2./ np.pi))))       
 
            if ttv_files[x][-1] == True:    
                for i in range(len(ttv_files[x][1])):     
                                 
                    calc_dur.append(T14_day[int(ttv_files[x][0][i] -1)])
                    
                    if not valid_duration[i]:
                        continue
                    sig2i_tdv2 = 1.0 / (ttv_files[x][9][i])**2
                    if fit_duration:loglik_tdv2 += -0.5*(np.sum(((ttv_files[x][8][i] - calc_dur[i])**2 * sig2i_tdv2 - np.log(sig2i_tdv2 / 2./ np.pi))))                      
                                  
                            
            #print(loglik_ttv, loglik_tdv1, loglik_tdv2)
            loglik_ttv  = loglik_ttv + loglik_tdv1+loglik_tdv2     


###########################################            
            testtt = False
            if testtt:
                ecc_, om_, Ma_ = par[len(vel_files)*2 +7*1+2], par[len(vel_files)*2 +7*1+3], par[len(vel_files)*2 +7*1+4]         
                T02 = transit_tperi(par[len(vel_files)*2 +7*1+1],ecc_, om_, Ma_ ,times[0])[1] #%par[len(vel_files)*2 +7*i+1] 

                loglik_test = -0.5*(np.sum(((2460892.081 - T02)**2 * 0.01 - np.log(0.01 / 2./ np.pi))))                                        
                loglik_ttv  = loglik_ttv + loglik_test
                print(T02, 2460892.081 - T02,    loglik_test)               
###########################################



                  
            n2  = n2[np.where(transits_calc > 0)]
            transits_calc  = transits_calc[np.where(transits_calc > 0)]
            rsky             = rsky[np.where(transits_calc > 0)]
            vsky             = vsky[np.where(transits_calc > 0)]   
            
            if ttv_files[x][-2] == True or ttv_files[x][-1] == True:            
                depth_uniform    = depth_uniform[np.where(transits_calc > 0)]    
                T14_day          = T14_day[np.where(transits_calc > 0)]     
            else:
                depth_uniform    = np.array([1]*len(n2))  
                T14_day          = np.array([0]*len(n2))                             
                    
        calc_data[x] = [calc_n,calc_tran,ttv_files[x][2],calc_rsky,calc_vsky,calc_dept,calc_dur]
        calc_model[x] = [n2,transits_calc,rsky,vsky,depth_uniform,T14_day]

    if return_model == True:
        return [loglik_ttv, [calc_n,calc_tran],[n2,transits_calc,rsky,vsky,depth_uniform,T14_day],calc_data,calc_model]
    else:
        return loglik_ttv


def transit_loglik(program, tr_files,vel_files,tr_params,tr_model,par,rv_gp_npar,tra_gp_npar,npl,hkl, rtg, tra_gps, stmass, ttv_times, epoch, get_TTVs, opt, return_model = False, tra_model_fact = 10 ,fit_results=False):

    from transit_gp import compute_sorted, predict_original

    # Older saved sessions store the dense-model sampling factor as a float.
    tra_model_fact = int(tra_model_fact)
    if tra_model_fact < 1:
        raise ValueError("Transit model sampling factor must be positive.")

    dilution = {slot: par[index] for slot, index in opt.get('dilution_indices', {}).items()}


    tr_loglik     = 0
    flux_model    = []
    flux          = []
    t             = []
    flux_err      = []
    sig2i         = []
    flux_o_c      = []
    flux_o_c_gp   = []
    tra_gp_model  = []
    tra_ln_model  = []    
    use_gp_model  = []
    t_os  = []
    t_rich  = []
    flux_model_rich  = []

    N_transit_files = len([x for x in range(60) if len(tr_files[x]) != 0])

    if opt['rho'] == True:   
        rho = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*0+1]

    l = 0

    dynamic_transits = program.endswith("dyn+") or program.endswith("dyn")
    chord_transits = dynamic_transits and opt.get('tdv', False) and opt.get('ttvfast_transit_method', 'rsky_vsky') == 'rsky_vsky'
    if dynamic_transits and opt.get('ttvfast_transit_method', 'rsky_vsky') not in ('legacy', 'rsky_vsky'):
        raise ValueError("ttvfast_transit_method must be 'legacy' or 'rsky_vsky'.")
    if chord_transits:
        from ttvfast_transit_model import predict_events, event_light_curve, physical_radius
        rows = np.array([par[len(vel_files)*2+7*i:len(vel_files)*2+7*i+7] for i in range(npl)], dtype=float).reshape(-1, 7)
        if hkl:
            eccentricity = np.hypot(rows[:, 2], rows[:, 3])
            omega = np.degrees(np.arctan2(rows[:, 2], rows[:, 3])) % 360
            rows[:, 4] = (rows[:, 4]-omega) % 360
            rows[:, 2] = eccentricity
            rows[:, 3] = omega
        if opt.get('copl_incl', False) and len(rows):
            rows[:, 5] = rows[opt.get('coplanar_reference', 0), 5]
        # Current trial parameters define the masses. Do not reuse potentially
        # stale/sparse stored fit_results masses during a transit-only fit.
        masses, _ = mass_a_from_jacobi_el(rows, npl, stmass)
        loaded_times = [np.asarray(data[0], dtype=float) for data in (tr_files.values() if hasattr(tr_files, 'values') else tr_files) if len(data)]
        padding = max(rows[:, 1])/2 if npl else 1.
        last_time = max(float(np.max(t)) for t in loaded_times)
        event_end = max(last_time+padding, epoch+padding)
        backup_events = predict_events(rows, masses/1047.5654817267318, stmass, epoch, event_end, ttv_times[1],
                                       jacobi_convention=opt.get('jacobi_convention', 'standard'))
        backup_radius = physical_radius(stmass, opt.get('St_radius', 1.), rho if opt['rho'] else None)
    elif dynamic_transits:
        for i in range(npl):
            t_os.append(ttvs_mod(par,vel_files,npl, stmass, [epoch,ttv_times[1],ttv_times[2]], i, hkl, fit_results=fit_results, epoch=epoch,
                                 jacobi_convention=opt.get('jacobi_convention', 'standard'),
                                 coplanar_reference=opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None))


    for j in range(60):

        if len(tr_files[j]) == 0:
            flux_model.append([])
            flux.append([])
            flux_err.append([])
            t.append([])
            sig2i.append([])
            flux_o_c.append([])
            flux_o_c_gp.append([])
            tra_gp_model.append([])
            tra_ln_model.append([])            
            use_gp_model.append([])
            continue

        t_        = tr_files[j][0]
        flux_     = tr_files[j][1] + par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + l] #* tr_files[j][8]

        sig2i_    = 1./(tr_files[j][2]**2 + par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files + l]**2)
        flux_err_ = np.sqrt(tr_files[j][2]**2 + par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files + l]**2)
        flux_model_ =np.ones(len(flux_))
       


        m  =  {z: [] for z in range(9)}
        tr_params.limb_dark = str(tr_model[0][j])

        
        if tr_model[0][j] == "linear":
            tr_params.u = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] +  npl]]
#            k += 1
        elif tr_model[0][j] == "quadratic":
            tr_params.u = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + npl], 
                           par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 1+ npl]]
#            k += 2
        elif tr_model[0][j] == "nonlinear":
            tr_params.u = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + npl], 
                           par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 1+ npl],
                           par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 2+ npl], 
                           par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 3+ npl]]
#            k += 4
        else:
            tr_params.u = []


        for i in range(npl):


            if opt['rho'] == True:
                tr_params.a   = get_aR_from_rho(rho, par[len(vel_files)*2 +7*i+1])      
            else:      
                tr_params.a   = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+1]

            if hkl == True:
                tr_params.ecc = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
                tr_params.w  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            else:
                tr_params.ecc = par[len(vel_files)*2 +7*i+2]
                tr_params.w   = par[len(vel_files)*2 +7*i+3]

            tr_params.per = par[len(vel_files)*2 +7*i+1]
            tr_params.inc = par[len(vel_files)*2 +7*i+5]

            tr_params.t0  = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i]
            tr_params.rp  = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+2]

            

            if program.endswith("dyn+") or program.endswith("dyn"):

                if chord_transits:
                    flux_model_ *= event_light_curve(t_, backup_events[i], tr_params.rp,
                        backup_radius, tr_params.limb_dark, tr_params.u)
                    continue
                #t_os = ttvs_mod(par,vel_files,npl, stmass, [epoch,ttv_times[1],max(t_)], i, hkl, fit_results=fit_results)
 
                for yy in range(len(t_os[i][1])):
                    tran_t0 = t_os[i][1][yy]
                    tr_params.t0  = float(tran_t0)
                    #print(j,tran_t0)
                    
                    if opt['tdv']:
                    
                        if opt['rho'] == False: 
                            rho = get_rho_from_aR(tr_params.a, tr_params.per, aR_e=None, P_e=None)
                        #inc, imp_b, aR = inc_from_rsky_rho(t_os[2][yy], rho, tr_params.per, stmass)
                        inc, imp_b, aR, Rstar_AU = inc_from_rsky_rho_eomega(t_os[i][2][yy], rho, tr_params.per, stmass,tr_params.ecc,tr_params.w)                        
                        tr_params.inc = float(inc)
                        tr_params.a   = float(aR)                        
                        #print(i,tran_t0)
                    m[i] = batman.TransitModel(tr_params, t_)
                    tr_ind = np.where(np.logical_and(t_ >= tran_t0-0.3, t_ <= tran_t0+0.3))
                    flux_model_[tr_ind] *= m[i].light_curve(tr_params)[tr_ind]


            elif get_TTVs[0] == True:
                
                t_os = par[get_TTVs[1][i][0]:get_TTVs[1][i][1]]
                
                for tran_t0 in t_os:
                    tr_params.t0  = float(tran_t0)
        
                    m[i] = batman.TransitModel(tr_params, t_)
                    tr_ind = np.where(np.logical_and(t_ >= tran_t0-0.3, t_ <= tran_t0+0.3))
                    flux_model_[tr_ind] *= m[i].light_curve(tr_params)[tr_ind]    
            else:
                m[i] = batman.TransitModel(tr_params, t_)
                flux_model_ = flux_model_ * m[i].light_curve(tr_params) 


        if tr_files[j][10] == True:
            flux_model_ln_ = get_airmass_model(tr_files[j][3],np.zeros(len(flux_model_)),0.0,
                                                    par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*2 + tra_gp_npar + l],
                                                    par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*3 + tra_gp_npar + l]) 
                                                    
            flux_model_ =   flux_model_ +  flux_model_ln_                                                       
        else:
            flux_model_ln_ = get_quad_model(t_,np.zeros(len(flux_model_)),0.0,
                                                    par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*2 + tra_gp_npar + l],
                                                    par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*3 + tra_gp_npar + l])
            flux_model_ =   flux_model_ +  flux_model_ln_                                                       


        flux_model_ = flux_model_*dilution.get(j, tr_files[j][8]) + (1.0 - dilution.get(j, tr_files[j][8])) 
        

        #flux_model_ = (flux_model_*tr_files[j][8]  + (1.0 - tr_files[j][8])) /  (1+ tr_files[j][8])

        #flux_model_ =  (flux_model_*tr_files[j][8]  + (1.0 - tr_files[j][8]))/  (1+ tr_files[j][8]*par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + l])
        #flux_model_ = flux_model_ + par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + l]

        l +=1

        flux_o_c_ = np.array(flux_) - np.array(flux_model_)

        # Accumulate all selected observations before conditioning the shared GP.
        flux_model.append(flux_model_)
        flux.append(flux_)
        flux_err.append(flux_err_)
        t.append(t_)
        sig2i.append(sig2i_)
        flux_o_c.append(flux_o_c_)
        use_gp_model.append(tr_files[j][9])

        if rtg[3]:
            # Fill selected datasets after conditioning on all GP observations.
            # Unselected datasets have no GP contribution to subtract in plots.
            flux_o_c_gp.append(flux_o_c_)
            tra_gp_model.append(np.zeros_like(flux_o_c_))

        elif tr_files[j][10] == True:            

            flux_o_c_gp.append(flux_o_c_)
            tra_gp_model.append(flux_model_ln_)            
        else:
            flux_o_c_gp.append(flux_o_c_)
            tra_gp_model.append(flux_model_)

    
    flux_model_all  = np.concatenate(flux_model)#[flux_model_ < 1]
    flux_all        = np.concatenate(flux)#[flux_model_ < 1]
    flux_err_all    = np.concatenate(flux_err)#[flux_model_ < 1]
    t_all           = np.concatenate(t)#[flux_model_ < 1]
    sig2i_all       = np.concatenate(sig2i)#[flux_model_ < 1]

    flux_o_c_all   = flux_all -flux_model_all
 
    if rtg[3] == False:

        tr_loglik = tr_loglik -0.5*(np.sum((flux_all  -flux_model_all)**2 * sig2i_all  - np.log(sig2i_all  / 2./ np.pi)))
        
        if return_model == True:
            tra_gp_model_all = flux_model_all
            flux_o_c_gp_all = flux_o_c_all
    else:
        

        param_vect = []

        if opt["tra_GP_kernel"] == "dSHOKernel":
            for k in range(len(tra_gps.get_parameter_vector())-1):
                param_vect.append(par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + k])

            tra_gps = init_dSHOKernel(param_vect)

        else:

            for k in range(len(tra_gps.get_parameter_vector())):
                param_vect.append(np.log(par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + k]))
            tra_gps.set_parameter_vector(np.array(param_vect))

        ##### data that will be modeled with a GP ######
        flux_err_all_gp = np.concatenate([flux_err[x] for x in range(len(flux_err)) if use_gp_model[x] == True])
        flux_o_c_all_gp = np.concatenate([flux_o_c[x] for x in range(len(flux_o_c)) if use_gp_model[x] == True])
        t_all_gp        = np.concatenate([t[x] for x in range(len(t)) if use_gp_model[x] == True])
        flux_model_all_ = np.concatenate([flux_model[x] for x in range(len(flux_model)) if use_gp_model[x] == True])     

        gp_order = compute_sorted(tra_gps, t_all_gp, flux_err_all_gp)
        tr_loglik_gp = tr_loglik + tra_gps.log_likelihood(flux_o_c_all_gp[gp_order])
 
        
        ##### data that will NOT be modeled with a GP ######

        flux_all_no_gp       = np.concatenate([flux[x] for x in range(len(flux)) if use_gp_model[x] != True] or [np.array([])])
        flux_model_all_no_gp = np.concatenate([flux_model[x] for x in range(len(flux_model)) if use_gp_model[x] != True] or [np.array([])])
        sig2i_all_no_gp      = np.concatenate([sig2i[x] for x in range(len(sig2i)) if use_gp_model[x] != True] or [np.array([])])
       
        flux_o_c_all_no_gp   = flux_all_no_gp - flux_model_all_no_gp
 
        tr_loglik_no_gp = tr_loglik -0.5*(np.sum((flux_o_c_all_no_gp)**2 * sig2i_all_no_gp  - np.log(sig2i_all_no_gp  / 2./ np.pi)))
                    

        tr_loglik = tr_loglik_gp + tr_loglik_no_gp

#        tra_gp_model_all = tra_gps.predict(flux_o_c_all , t_all , return_cov=False)
#        flux_o_c_gp_all = flux_o_c_all  - tra_gp_model_all       
#        tr_loglik2 = -0.5*(np.sum((flux_o_c_gp_all)**2           * sig2i_all  - np.log(sig2i_all  / 2./ np.pi))) # - np.log(sig2i / 2./ np.pi)
        if return_model == True:        
            flux_model_all_gp   = predict_original(tra_gps, flux_o_c_all_gp, gp_order, t_all_gp)
            flux_o_c_gp_all_gp  = flux_o_c_all_gp  - flux_model_all_gp  

            # Preserve the same dataset/sample order as t_all and flux_all.
            gp_mask = np.concatenate([np.full(len(t[k]), use_gp_model[k] == True, dtype=bool)
                                      for k in range(len(t))])
            tra_gp_model_all = np.array(flux_model_all, copy=True)
            flux_o_c_gp_all = np.array(flux_o_c_all, copy=True)
            tra_gp_model_all[gp_mask] = flux_model_all_gp + flux_model_all_
            flux_o_c_gp_all[gp_mask] = flux_o_c_gp_all_gp

            # The per-dataset plots must use the same posterior as all_data.
            gp_cursor = 0
            for dataset, uses_gp in enumerate(use_gp_model):
                if uses_gp != True:
                    continue
                sample_count = len(t[dataset])
                gp_slice = slice(gp_cursor, gp_cursor + sample_count)
                tra_gp_model[dataset] = flux_model_all_gp[gp_slice]
                flux_o_c_gp[dataset] = flux_o_c_gp_all_gp[gp_slice]
                gp_cursor += sample_count
            
      

    if return_model == True:

        l = 0

        for j in range(60):

            if len(tr_files[j]) == 0:
                t_rich.append([])
                flux_model_rich.append([])
                continue

            t_all_ = tr_files[j][0]
            
            t_rich_ = np.hstack([np.linspace(t_all_[:-1]-0.3, t_all_[1:]+0.3, tra_model_fact + 1, axis=1)[:, :-1]]).flatten()
            t_rich_ = np.append(t_rich_, t_all_[-1])             
 
            t_all2  = np.concatenate([tr_files[x][0] for x in range(60) if len(tr_files[x]) != 0])
            t_rich2 = np.linspace(min(t_all),max(t_all),len(t_all)*tra_model_fact) 
            
            #t_rich_ =np.linspace(min(t_all_),max(t_all_),len(t_all_)*tra_model_fact)
            flux_model_rich_ = np.ones(len(t_rich_))
            
            

            m  =  {k: [] for k in range(9)}
            tr_params.limb_dark = str(tr_model[0][j])
            
       
            if tr_model[0][j] == "linear":
                tr_params.u = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] +  npl]]
    #            k += 1
            elif tr_model[0][j] == "quadratic":
                tr_params.u = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + npl], 
                               par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 1+ npl]]
    #            k += 2
            elif tr_model[0][j] == "nonlinear":
                tr_params.u = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + npl], 
                               par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 1+ npl],
                               par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 2+ npl], 
                               par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][j] + 3+ npl]]
    #            k += 4
            else:
                tr_params.u = []       
 


            for i in range(npl):

                if opt['rho'] == True:
                    tr_params.a   = get_aR_from_rho(rho, par[len(vel_files)*2 +7*i+1])      
                else:      
                    tr_params.a   = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+1]

                if hkl == True:
                    tr_params.ecc = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
                    tr_params.w  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
                else:
                    tr_params.ecc = par[len(vel_files)*2 +7*i+2]
                    tr_params.w   = par[len(vel_files)*2 +7*i+3]

                tr_params.per = par[len(vel_files)*2 +7*i+1]
                tr_params.inc = par[len(vel_files)*2 +7*i+5]

                tr_params.t0  = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i]
                tr_params.rp  = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+2]
                
                
                if program.endswith("dyn+") or program.endswith("dyn"):

                    if chord_transits:
                        flux_model_rich_ *= event_light_curve(t_rich_, backup_events[i], tr_params.rp,
                            backup_radius, tr_params.limb_dark, tr_params.u)
                        continue
                    t_os = ttvs_mod(par,vel_files,npl, stmass, [epoch,ttv_times[1],max(t_rich_)], i,hkl,
                                     fit_results=fit_results, epoch=epoch,
                                     jacobi_convention=opt.get('jacobi_convention', 'standard'),
                                     coplanar_reference=opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None)
        
                    for tran_t0 in t_os[1]:
                        tr_params.t0  = float(tran_t0)

                        
                        m[i] = batman.TransitModel(tr_params, t_rich_)
                        tr_ind = np.where(np.logical_and(t_rich_ >= tran_t0-0.3, t_rich_ <= tran_t0+0.3))
                        flux_model_rich_[tr_ind] *= m[i].light_curve(tr_params)[tr_ind]
                        
                elif get_TTVs[0] == True:
                    
                    t_os = par[get_TTVs[1][i][0]:get_TTVs[1][i][1]]
                    
                    for tran_t0 in t_os:
                        tr_params.t0  = float(tran_t0)

                        m[i] = batman.TransitModel(tr_params, t_rich_)
                        tr_ind = np.where(np.logical_and(t_rich_ >= tran_t0-0.3, t_rich_ <= tran_t0+0.3))
                        flux_model_rich_[tr_ind] *= m[i].light_curve(tr_params)[tr_ind]  
                        
                else:
                    m[i] = batman.TransitModel(tr_params, t_rich_)
                    flux_model_rich_ = flux_model_rich_ * m[i].light_curve(tr_params) 



            # Apply the same baseline reference as the observation-time
            # model; dense samples extend beyond the first observation.
            if tr_files[j][10]:
                order = np.argsort(t_all_, kind='stable')
                covariate = np.interp(t_rich_, np.asarray(t_all_)[order],
                                      np.asarray(tr_files[j][3])[order])
            else:
                covariate = t_rich_-t_all_[0]
            linear = par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*2 + tra_gp_npar + l]
            quadratic = par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*3 + tra_gp_npar + l]
            flux_model_rich_ += linear*covariate + quadratic*covariate**2

            flux_model_rich_ = flux_model_rich_*dilution.get(j, tr_files[j][8]) + (1.0 - dilution.get(j, tr_files[j][8])) 

            l +=1
        
            t_rich.append(t_rich_)
            flux_model_rich.append(flux_model_rich_)

 
 
         # Concatenate
        t_rich = np.concatenate(t_rich)
        flux_model_rich = np.concatenate(flux_model_rich)

        # Sort
        sort_idx = np.argsort(t_rich)
        t_rich = t_rich[sort_idx]
        flux_model_rich = flux_model_rich[sort_idx]               

        rich_model = np.array([t_rich,flux_model_rich],dtype=object)
        sep_data = np.array([t, flux,flux_err,flux_model, flux_o_c, flux_o_c_gp,tra_gp_model],dtype=object)
        all_data = np.array([t_all, flux_all,flux_err_all,flux_model_all, flux_o_c_all, flux_o_c_gp_all,tra_gp_model_all],dtype=object)

        tr_chi     = np.sum((flux_o_c_gp_all)**2 * sig2i_all ) # - np.log(sig2i / 2./ np.pi)
        tr_chi_red = tr_chi/len(flux_o_c_gp_all)

        tr_rms = np.sqrt(np.average(flux_o_c_gp_all**2))
        tr_wrms =  np.sqrt(np.average(flux_o_c_gp_all**2, weights=1/flux_err_all**2))
        tr_Ndata = len(flux_o_c_gp_all)

        tr_stat = [tr_chi,tr_chi_red,tr_rms,tr_wrms, tr_Ndata]

        return np.array([tr_loglik, sep_data, all_data,rich_model,tr_stat],dtype=object)
    else:
        return tr_loglik
 
#from threadpoolctl import threadpool_limits
#@threadpool_limits.wrap(limits=1, user_api='blas')
def model_loglik(p, program, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch, stmass, gps, tra_gps, rtg, mix_fit, opt, outputfiles = [1,1,0], amoeba_starts=0, prior=0, eps='1.0E-8',dt=864000, when_to_kill=10, npoints=5000, model_max = 100, model_min =0):

    rv_loglik = 0
    gp_rv_loglik = 0
    tr_loglik = 0
    gp_tr_loglik = 0
    ttv_loglik = 0
    astr_loglik = 0

    dt = opt["dt"]
    eps = opt["eps"]
    when_to_kill = opt["when_to_kill"]
    copl_incl = opt["copl_incl"]
    jit_flag = opt["jit_flag"]    
    hkl = opt["hkl"]
    cwd = opt["cwd"]

    rv_mode = None
    dyn_planets = None
    if rtg[0]:
        modes = {f"{cwd}/lib/fr/loglik_kep": "kep",
                 f"{cwd}/lib/fr/loglik_dyn": "dyn",
                 f"{cwd}/lib/fr/loglik_dyn+": "dyn"}
        if program not in modes:
            raise ValueError(f"Unknown RV likelihood program: {program!r}")
        rv_mode = modes[program]
        if program == f"{cwd}/lib/fr/loglik_dyn+":
            # Parameters are packed in active-slot order before the wrapper
            # sorts planets by period. Preserve that same order for the mask.
            slots = np.asarray(opt.get("planet_slots", np.arange(npl)), dtype=int)
            mask = np.asarray(mix_fit[1])
            if (slots.shape != (npl,) or mask.ndim != 1 or
                    np.any(slots < 0) or np.any(slots >= len(mask))):
                raise ValueError("Mixed RV planet mask does not match active planet slots")
            dyn_planets = mask[slots]
            if not np.all(np.isin(dyn_planets, [0, 1])):
                raise ValueError("Mixed RV planet flags must be 0 or 1")

    gr_flag = opt["gr_flag"]

    rvs_files = opt["RVS_files"]
    ttv_files = opt["TTV_files"]
    ast_files = opt["AST_files"]
    ast_files_hipp = opt["AST_files_hipp"]    
    ast_files_gaia = opt["AST_files_gaia"]        
    ttv_times = opt["TTV_times"]
    ast_times = opt["AST_times"]
    get_TTVs  = opt["get_TTVs"]
    

#    re = opt["re"]

   
    N_transit_files = len([x for x in range(60) if len(tr_files[x]) != 0])

    if np.isnan(p).any():
        return -np.inf

    for j in range(len(flags)):
        par[flags[j]] = p[j]

    # Optimizers may probe a zero-period bound. Reject nonphysical orbital
    # trials before phase conversion or a native model can raise an exception.
    for i in range(npl):
        start = 2 * len(vel_files) + 7 * i
        period = par[start + 1]
        eccentricity = np.hypot(par[start + 2], par[start + 3]) if hkl else par[start + 2]
        if not np.isfinite(period) or period <= 0.0:
            return -np.inf
        if not np.isfinite(eccentricity) or not 0.0 <= eccentricity < 1.0:
            return -np.inf

    if rtg[2]:
        for slot, index in opt.get('dilution_indices', {}).items():
            lo, hi = opt['dilution_bounds'][slot]
            if not np.isfinite(par[index]) or not lo <= par[index] <= hi:
                return -np.inf

        

    if (rtg[1]):
        outputfiles = [1,1,0]
        # Fixed Matérn eps occupies a session entry but is not in celerite's
        # parameter vector. Offsets into par must include that stored entry.
        if opt['RV_GP_kernel'] == 'Matern32':
            rv_gp_npar = 3
        else:
            rv_gp_npar = len(gps.get_parameter_vector())
    else:
        rv_gp_npar = 0

    if (rtg[3]):
        outputfiles = [1,1,0]
        if opt['tra_GP_kernel'] == 'Matern32':
            tra_gp_npar = 3
        else:
            tra_gp_npar = len(tra_gps.get_parameter_vector())
    else:
        tra_gp_npar = 0

#    if(opt["TTV"]):
#        outputfiles = [1,1,1]        

    if hkl == True:
        for i in range(npl): 
            ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
            if ecc_ >= 0.95 or ecc_ < 0.0: 
                return -np.inf  


    if opt.get('native_context') is not None:
        from native_inference import evaluate_loglik
        try:
            return evaluate_loglik(par, npl, len(vel_files), tr_model, opt)
        except (ValueError, FloatingPointError, OverflowError):
            return -np.inf

    stmass = float(par[-1])
    if not np.isfinite(stmass) or stmass <= 0:
        return -np.inf
    if opt.get('mass_parameterization', False):
        from mass_parameterization import vector_to_k
        try:
            par = vector_to_k(par, npl, len(vel_files), opt)
        except (ValueError, FloatingPointError, OverflowError):
            return -np.inf

    if rtg[2] == True:
        

        for i in range(npl): 

            if hkl == True:
                ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
                om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            else:
                ecc_, om_, = par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]

            #par[len(vel_files)*2 +7*i+4] = ma_from_t0(par[len(vel_files)*2 +7*i+1],
            #                                      ecc_, om_, par[len(vel_files)*2 +7*i+6], par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i],epoch)
            #if program.endswith("kep"):
            #    par[len(vel_files)*2 +7*i+4] = get_m0(par[len(vel_files)*2 +7*i+1], ecc_, om_ ,par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i], epoch)

            if program.endswith("kep"):
                Ma_= get_m0(    par[len(vel_files)*2 +7*i+1], ecc_, om_ ,par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i], epoch)
                #Ma_= ma_from_t0(par[len(vel_files)*2 +7*i+1], ecc_, om_, par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i],epoch)
                if hkl == True:              
                    par[len(vel_files)*2 +7*i+4] = (Ma_ + om_)%360.0  
                else:
                    par[len(vel_files)*2 +7*i+4] =  Ma_
    
    else:
        for i in range(npl):
            if hkl == True:
                ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
                om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
                Ma_  = (par[len(vel_files)*2 +7*i+4] - om_)%360.0
            else:
                ecc_, om_, Ma_ = par[len(vel_files)*2 +7*i+2], par[len(vel_files)*2 +7*i+3], par[len(vel_files)*2 +7*i+4]

            par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i] = transit_tperi(par[len(vel_files)*2 +7*i+1],
                                                                  ecc_, om_, Ma_ ,epoch)[1]%par[len(vel_files)*2 +7*i+1]
 
###################################################################
###################################################################
###################################################################
    if(rtg[0]):

        rvmod = Rvfit()

        rv_off = []
        rv_jit = []
        for i in range(len(vel_files)):

            if (rtg[1]):
                rv_off.append([par[i],0])
                rv_jit.append([0,0])
            else:
                rv_off.append([par[i],0])
                rv_jit.append([par[i+ len(vel_files)],0])


######## Ugly fix with many limitations! incilation of planet 1 is given to all. TBD in fortran!!!! #############
#        if copl_incl == True:
#            incl_c = par[len(vel_files)*2 +7*i+5]
#            for i in range(npl):
#                par[len(vel_files)*2 +7*i+5] = incl_c 


        array_npl = []
        
        
        for i in range(npl): # K,P,e,w,M,i,cap0m for each planet, and information which ones we use

            ######### TEST TVRemoved #####
           # if i == 1:
           #     KK = 0            
           # else:
           #     KK = par[len(vel_files)*2 + 7*i] 
          #  print(KK)
            KK = par[len(vel_files)*2 + 7*i] 
            array_npl.append([[KK, 0],
                               [par[len(vel_files)*2 +7*i+1], 0],
                               [par[len(vel_files)*2 +7*i+2], 0],
                               [par[len(vel_files)*2 +7*i+3], 0],
                               [par[len(vel_files)*2 +7*i+4], 0],
                               [par[len(vel_files)*2 +7*i+5], 0],
                               [par[len(vel_files)*2 +7*i+6], 0],
                               [par[len(vel_files)*2 +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*4 + tra_gp_npar + 2 + i ], 0],
                               [0, 0],
                               [0, 0],
                               [0, 0],
                               [0, 0],
                               [0, 0],
                               [0, 0],
                               [par[len(vel_files)*2 +7*i+2], 0],
                               [par[len(vel_files)*2 +7*i+3], 0],
                               [par[len(vel_files)*2 +7*i+4], 0]])

        
        rvmod.init_args(rvs_files, array_npl, epoch, hkl,
                     get_RV=outputfiles[0], get_best_par=outputfiles[1], get_fit_model=outputfiles[2],
                     rv_jitt=rv_jit, rv_ofset=rv_off,
                     lin_trend_in=[par[len(vel_files) * 2 + 7 * npl], 0],
                     quad_trend_in=[par[len(vel_files) * 2 + 7 * npl + 1], 0],
                     dyn_eps=eps, dyn_dt=dt, amoeba_iter=amoeba_starts, timeout=when_to_kill,
                     rv_model_npoints=npoints, rv_model_max=model_max, rv_model_min=model_min,
                     rv_gr_flag=int(gr_flag), stellar_mass=stmass,
                     ndset=None, ndata=None, nplanet=None,
                     dyn_planets=dyn_planets,coplar_inc=int(copl_incl),jit_flag = int(jit_flag),
                     coplanar_reference=opt.get("coplanar_reference", 0) if rv_mode == "dyn" else None)

        try:
            status = rvmod.run_amoeba(rv_mode)
        except Exception:
            return -np.inf
        if status != 1 or not np.isfinite(rvmod.loglik):
            return -np.inf

        if rv_mode == 'dyn' and (opt.get('TTV') or rtg[2]
                                 or opt.get('jacobi_convention') == 'ttvfast'):
            from shared_dynamics import classical_rows, synchronize_rv
            rows = classical_rows(par, len(vel_files), npl, hkl,
                                  opt.get('coplanar_reference', 0) if copl_incl else None)
            slots = opt.get('dataset_slots', range(len(vel_files)))
            jitters = {slot: par[len(vel_files) + (0 if jit_flag else j)]
                       for j, slot in enumerate(slots)}
            synchronize_rv(rvmod, rows, jitters,
                           par[2 * len(vel_files) + 7 * npl:2 * len(vel_files) + 7 * npl + 2],
                           stmass, epoch, dt / 86400., eps,
                           opt.get('jacobi_convention', 'standard'), dyn_planets)
        rv_loglik = float(rvmod.loglik)
        from magnetic_cycle import mean as cycle_mean, independent_activity
        cycle = opt.get('magnetic_cycle')
        rv_residual = rvmod.o_c-cycle_mean(cycle, par, rvmod.jd)
        if cycle and not rtg[1]:
            slots = opt.get('dataset_slots', np.arange(len(vel_files)))
            jitters = {slot:par[len(vel_files)+(0 if jit_flag else j)] for j,slot in enumerate(slots)}
            variance = np.array([err**2+jitters[int(slot)]**2 for err,slot in zip(rvmod.rv_err,rvmod.idset)])
            rv_loglik = -.5*float(np.sum(rv_residual**2/variance+np.log(2*np.pi*variance)))
         
        if(rtg[1]):

            gp_rv_loglik = 0

            param_vect = []
            # Saved links refer to corresponding parameters of the same kernel.
            compatible_transit_gp = (rtg[3]
                                     and opt['RV_GP_kernel'] == opt['tra_GP_kernel'])

            if opt["RV_GP_kernel"] == "dSHOKernel":
               # print(len(gps.get_parameter_vector()))
                for j in range(len(gps.get_parameter_vector())-1):
                    if opt["link_RV_GP"][j] and compatible_transit_gp:
                        param_vect.append(par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + j])
                    else:
                        param_vect.append(par[len(vel_files)*2  +7*npl +2 +j])

                gps = init_dSHOKernel(param_vect)

            else:

                for j in range(len(gps.get_parameter_vector())):
                    if opt["link_RV_GP"][j] and compatible_transit_gp:
                        param_vect.append(np.log(par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + j]))
                    else:
                        param_vect.append(np.log(par[len(vel_files)*2  +7*npl +2 +j]))
         

                gps.set_parameter_vector(np.array(param_vect))

            dataset_slots = opt.get("dataset_slots", np.arange(len(vel_files)))
            if len(dataset_slots) != len(vel_files) or len(set(dataset_slots)) != len(vel_files):
                raise ValueError("RV dataset slots do not match the packed parameters")
            jitter_by_slot = {slot: par[len(vel_files) + (0 if jit_flag else j)]
                              for j, slot in enumerate(dataset_slots)}
            errors_with_jitt = np.array([
                np.sqrt(err**2 + jitter_by_slot[int(slot)]**2)
                for err, slot in zip(rvmod.rv_err, rvmod.idset)])
            if opt.get("activity_gp"):
                from activity_gp import evaluate as activity_loglik
                gp_rv_loglik = activity_loglik(gps.kernel, rvmod.jd, rv_residual, errors_with_jitt, opt["activity_gp"], par)
            else:
                gps.compute(rvmod.jd,yerr=errors_with_jitt)
                gp_rv_loglik = gp_rv_loglik + gps.log_likelihood(rv_residual)

            rv_loglik =  gp_rv_loglik
        rv_loglik += independent_activity(cycle, par)[0]
        
         
        
    else:
        rv_loglik = 0


################################################################ast_loglik_gaia###
 
    if(rtg[2]):
        
        if N_transit_files == 0:
            tr_loglik = 0
        elif rtg[0] ==False:      
            tr_loglik = transit_loglik(program, tr_files,vel_files,tr_params,tr_model,par,rv_gp_npar,tra_gp_npar,
            npl,hkl,rtg,tra_gps,stmass,ttv_times,epoch,get_TTVs,opt,fit_results=False )
        else:
            tr_loglik = transit_loglik(program, tr_files,vel_files,tr_params,tr_model,par,rv_gp_npar,tra_gp_npar,
            npl,hkl,rtg,tra_gps,stmass,ttv_times,epoch,get_TTVs,opt,fit_results=rvmod )

 
    if opt["AST"]:
        if opt.get("use_ast_hipp_gaia", True):

            rigorous_astrometry = use_rigorous_astrometry(
                opt.get('astrometric_cartesian', False), ast_files_hipp, ast_files_gaia,
            )
            astrometric_velocity = velocity_from_parameters(par, opt) if rigorous_astrometry else 0.
            astr_loglik += ast_loglik_all(
                par, vel_files, ast_files_hipp, ast_files_gaia, npl,
                stmass, [imaging_epoch(epoch, ast_times), *ast_times[1:]] if opt.get("use_ast_imaging") else ast_times, hkl,
                fit_results=rvmod if rtg[0] else False,
                v_rad=astrometric_velocity,
                astrometric_cartesian=opt.get("astrometric_cartesian", False),
                node_convention=opt.get("astrometric_node_convention", "legacy_stellar"),
                astrometric_orbit_mask=opt.get("astrometric_orbit_mask"),
                astrometric_extras=opt.get("astrometric_extras"),
                backend=opt.get("astrometry_backend", "native"),
                copl_incl=opt.get("astrometry_native_options", {}).get("copl_incl", False),
                coplanar_reference=opt.get("coplanar_reference", 0),
                jacobi_mode=opt.get("astrometry_native_options", {}).get("jacobi_mode", 0),
                dynamical_planets=opt.get("astrometry_native_options", {}).get("dynamical_planets"),
                dynamic=bool(opt.get("relative_astrometry_dynamic", False)),
                step=opt.get("dt", 86400.) / 86400., tolerance=opt.get("eps", 1.e-12),
            )

    if opt.get('AST') and opt.get('use_ast_imaging'):
        parallax = imaging_parallax(
            par, ast_files_hipp, ast_files_gaia,
            opt.get('relative_astrometry_parallax', 0.),
            opt.get('use_ast_hipp_gaia', False),
        )
        if not np.isfinite(parallax) or parallax <= 0.:
            return -np.inf
        astr_loglik += ast_loglik(
            par, vel_files, ast_files, npl, stmass,
            [imaging_epoch(epoch, ast_times), *ast_times[1:]], hkl,
            parallax=parallax,
            dynamic=bool(opt.get('relative_astrometry_dynamic', False)),
            step=opt['dt'] / 86400., tolerance=opt['eps'],
            planet_slots=opt.get('planet_slots'),
            node_convention=opt.get('astrometric_node_convention', 'legacy_stellar'),
        )

    if(opt["TTV"]):
        if(rtg[0])==False:
            ttv_loglik = ttvs_loglik(par,vel_files,ttv_files,npl,stmass,ttv_times,hkl,fit_results=False, return_model = False,components=opt.get("TTV_fit_components"), epoch=epoch,
                jacobi_convention=opt.get('jacobi_convention', 'standard'),
                dynamic=bool(opt.get('relative_astrometry_dynamic', False)),
                coplanar_reference=opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None)
        else:
            ttv_loglik = ttvs_loglik(par,vel_files,ttv_files,npl,stmass,ttv_times,hkl,fit_results=rvmod, return_model = False,components=opt.get("TTV_fit_components"), epoch=epoch,
                jacobi_convention=opt.get('jacobi_convention', 'standard'),
                dynamic=bool(opt.get('relative_astrometry_dynamic', False)),
                coplanar_reference=opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None)
 
    if opt["AMD_stab"] and npl >= 2:
        from amd_penalty import penalized_loglik
        from shared_dynamics import classical_rows

        reference = opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None
        rows = classical_rows(par, len(vel_files), npl, hkl, reference)
        total = rv_loglik + tr_loglik + ttv_loglik + astr_loglik
        return penalized_loglik(total, rows, stmass)

    if rtg[0]:
        del rvmod
            
    #print(   rv_loglik, tr_loglik,ttv_loglik,astr_loglik     )
    if np.isnan(rv_loglik).any() or np.isnan(tr_loglik).any() or np.isnan(astr_loglik).any():
        return -np.inf
    return rv_loglik + tr_loglik + ttv_loglik +  astr_loglik


def run_Fort(obj,mod,minimize_loglik=True):


    # The backend checks its own timeout cooperatively. A Python thread cannot
    # interrupt a stuck native call, so run directly and preserve its status.
    start_time = time.perf_counter()
    obj.flag = 0
    try:
        runner = obj.rvmod.run_amoeba if minimize_loglik else obj.rvmod.run_lm
        obj.flag = int(runner(mod) == 1 and np.isfinite(obj.rvmod.loglik))
    except Exception as exc:
        print(repr(exc))
    method = "Simplex" if minimize_loglik else "LM"
    model = {"kep": "Keplerian", "dyn": "N-body"}.get(mod, mod)
    mixed = getattr(obj, 'mixed_fit', {0: [False]})
    if mod == 'dyn' and bool(np.asarray(mixed[0]).item()):
        model = 'Keplerian + N-body (mixed)'
    outcome = "" if obj.flag else " (failed)"
    print(f"--- {method} ({model}){outcome}: {time.perf_counter() - start_time:.5f} seconds ---")
    return obj

    
    
def scipy_minimizer_bounds(method, bounds):
    return bounds if method in ('TNC', 'L-BFGS-B', 'SLSQP', 'Powell', 'Nelder-Mead') else None


def scipy_minimizer_options(method, options):
    """Translate option names in older sessions without modifying them."""
    options = dict(options)
    aliases = {'TNC': {'maxiter': 'maxfun'},
               'Nelder-Mead': {'xtol': 'xatol', 'ftol': 'fatol'}}.get(method, {})
    for old, new in aliases.items():
        if old in options:
            options.setdefault(new, options.pop(old))
    if method == 'Powell':
        options.pop('func', None)
    return options


def tnc_parameter_scales(obj, parameters):
    """Physical reference sizes, including meaningful scales at zero."""
    scale = np.maximum(np.abs(np.asarray(parameters, dtype=float)), 1.)
    datasets = getattr(obj, 'mcmc_dataset_slots', ())
    planets = getattr(obj, 'mcmc_planet_slots', ())
    flags = getattr(obj, 'f_for_mcmc', ())
    ndset = len(datasets)
    for j, packed in enumerate(flags):
        if packed < 2 * ndset:
            slot = datasets[packed % ndset]
            # Session datasets also contain filenames and metadata; convert
            # only the observation columns used for the reference scale.
            data = obj.rv_data_sets[slot]
            velocities = np.asarray(data[1], dtype=float).reshape(-1)
            errors = np.asarray(data[2], dtype=float).reshape(-1)
            velocities = velocities[np.isfinite(velocities)]
            errors = errors[np.isfinite(errors) & (errors > 0)]
            reference = max(float(np.std(velocities)) if velocities.size else 0.,
                            float(np.median(errors)) if errors.size else 0., 1.)
            scale[j] = max(scale[j], reference)
        elif packed < 2 * ndset + 7 * len(planets):
            component = (packed - 2 * ndset) % 7
            if component in (2, 3) and getattr(obj, 'hkl', False):
                scale[j] = 1.  # e sin(w), e cos(w)
            elif component == 2:
                scale[j] = 1.  # eccentricity
            elif component in (3, 4, 5, 6):
                scale[j] = 360.  # angular parameters in degrees
    return scale


def suggest_tnc_options(parameters, bounds, dynamical=False, percentage=None, reference_scales=None):
    """Conservative starting settings; these do not guarantee convergence."""
    x = np.asarray(parameters, dtype=float)
    b = np.asarray(bounds, dtype=float).reshape((-1, 2))
    if x.ndim != 1 or b.shape != (len(x), 2) or not np.isfinite(x).all():
        raise ValueError('Suggestions require finite parameters and matching bounds')
    if np.isnan(b).any() or np.any(b[:, 0] > b[:, 1]):
        raise ValueError('Invalid parameter bounds')
    if np.any(x < b[:, 0]) or np.any(x > b[:, 1]):
        raise ValueError('Initial parameters must be within their bounds')
    scale = (np.maximum(np.abs(x), 1.) if reference_scales is None
             else np.asarray(reference_scales, dtype=float).copy())
    if scale.shape != x.shape or not np.isfinite(scale).all() or np.any(scale <= 0):
        raise ValueError('Parameter reference scales must be finite and positive')
    width = b[:, 1] - b[:, 0]
    scale = np.where(np.isfinite(width) & (width > 0), np.minimum(scale, width), scale)
    if percentage is None:
        percentage = .01 if dynamical else .0001
    if not np.isfinite(percentage) or not 0 < percentage <= 100:
        raise ValueError('TNC eps percentage must be greater than 0 and at most 100')
    relative_step = percentage / 100.
    return dict(scale=scale, offset=x.copy(), eps=relative_step * scale,
                maxfun=max(5000, 200 * len(x)), maxCGit=-1, eta=-1,
                stepmx=0., accuracy=0., minfev=0., rescale=-1,
                ftol=1e-6, xtol=1e-6, gtol=1e-4)


def suggest_simplex_options(obj, parameters, bounds):
    """Build a bounded, nonzero simplex around the current free parameters."""
    x = np.asarray(parameters, dtype=float)
    b = np.asarray(bounds, dtype=float).reshape((-1, 2))
    scales = suggest_tnc_options(x, b, reference_scales=tnc_parameter_scales(obj, x))['scale']
    simplex = np.tile(x, (len(x) + 1, 1))
    percentage = getattr(obj, 'Simplex_step_percent', 5.)
    if not np.isfinite(percentage) or not 0 < percentage <= 100:
        raise ValueError('Initial Simplex step must be greater than 0 and at most 100 percent')
    for j in range(len(x)):
        step = percentage / 100. * scales[j]
        forward, backward = b[j, 1] - x[j], x[j] - b[j, 0]
        if forward >= min(step, backward):
            step = min(step, forward)
        else:
            step = -min(step, backward)
        if step == 0 or x[j] + step == x[j]:
            raise ValueError('A free Simplex parameter has no usable range; fix it or widen its bounds')
        simplex[j + 1, j] += step
    return dict(initial_simplex=simplex, adaptive=getattr(obj, 'Simplex_adaptive', True),
                maxiter=max(5000, 1000 * len(x)), maxfev=max(10000, 2000 * len(x)),
                xatol=1e-4, fatol=1e-4)


def scipy_stage_options(obj, method, options, parameters, bounds):
    options = scipy_minimizer_options(method, options)
    if method == 'Nelder-Mead':
        options['adaptive'] = getattr(obj, 'Simplex_adaptive', options.get('adaptive', True))
        if getattr(obj, 'Simplex_auto', False) or getattr(obj, 'Simplex_custom_steps', False):
            options['initial_simplex'] = suggest_simplex_options(obj, parameters, bounds)['initial_simplex']
    return options


def repair_simplex_jitter_boundary(obj, result, objective, args, bounds, options):
    """Escape clipped RV-jitter faces only when an inward probe improves the fit."""
    if not getattr(obj, 'Simplex_boundary_recovery', True):
        return result
    ndset = len(getattr(obj, 'mcmc_dataset_slots', ()))
    positions = [j for j, packed in enumerate(getattr(obj, 'f_for_mcmc', ()))
                 if ndset <= packed < 2 * ndset]
    if not positions:
        return result
    b = np.asarray(bounds, dtype=float)
    evaluations, iterations = result.nfev, result.get('nit', 0)
    maxfev = options.get('maxfev') or 200 * len(result.x)
    maxiter = options.get('maxiter') or 200 * len(result.x)
    tolerance = max(1e-12, .1 * options.get('fatol', 1e-4))
    for attempt in range(2):
        scales = tnc_parameter_scales(obj, result.x)
        best_x, best_fun = None, result.fun
        for j in positions:
            if evaluations >= maxfev:
                break
            if abs(result.x[j] - b[j, 0]) > 1e-10 * scales[j]:
                continue
            candidate = result.x.copy()
            candidate[j] += min(getattr(obj, 'Simplex_step_percent', 5.) / 100. * scales[j],
                                .5 * (b[j, 1] - candidate[j]))
            if candidate[j] == result.x[j]:
                continue
            value = objective(candidate, *args)
            evaluations += 1
            if np.isfinite(value) and value < best_fun - tolerance:
                best_x, best_fun = candidate, value
        if best_x is None or maxfev - evaluations <= len(result.x) + 1 or iterations >= maxiter:
            break
        print('SciPy Simplex: restarting after an improving RV-jitter boundary probe')
        restart = dict(options, initial_simplex=suggest_simplex_options(obj, best_x, b)['initial_simplex'],
                       maxfev=maxfev - evaluations, maxiter=maxiter - iterations)
        refined = op.minimize(objective, best_x, args=args, method='Nelder-Mead', bounds=b, options=restart)
        evaluations += refined.nfev
        iterations += refined.get('nit', 0)
        if np.isfinite(refined.fun) and refined.fun < result.fun:
            result = refined
        else:
            break
    result.nfev, result.nit = evaluations, iterations
    return result


def report_scipy_result(obj, result, method='optimizer'):
    finite = bool(np.isfinite(result.fun) and np.isfinite(result.x).all())
    summary = dict(success=bool(result.success) and finite, status=result.status,
                   message=str(result.message), nfev=result.get('nfev'),
                   nit=result.get('nit'), fun=float(result.fun))
    obj.scipy_fit_diagnostics.append(summary)
    print(f"SciPy {'converged' if summary['success'] else 'did not converge'}: "
          f"{summary['message']} (evaluations={summary['nfev']}, iterations={summary['nit']})")
    if not finite:
        obj.flag = 0
        obj.bound_error = True
        obj.bound_error_msg = (f'SciPy {method} returned non-finite parameters or objective. '
                               f'Status {result.status}: {result.message}. '
                               'The failed stage was not applied. Check parameter bounds, '
                               'enabled priors, and whether the initial model evaluates successfully.')
        print(obj.bound_error_msg)
    return finite


def run_SciPyOp(obj,   threads=1,  kernel_id=-1,  save_means=False, fileoutput=False, save_sampler=False, evaluate_only=False, **kwargs):
    """Evaluate the joint model, optionally running the configured optimizers."""

    start_time = time.perf_counter()
    obj.scipy_fit_diagnostics = []
    obj.scipy_covariance = None
    obj.scipy_correlation = None
    obj.scipy_uncertainty_labels = []
    obj.scipy_uncertainty_flags = []
    obj.scipy_uncertainty_diagnostics = dict(status='disabled', message='Uncertainty calculation is disabled.', nfev=0)
    if (obj.init_fit or evaluate_only) and getattr(obj, 'SciPy_estimate_errors', False):
        obj.scipy_uncertainty_diagnostics.update(status='skipped', message='Model initialization does not estimate uncertainties.')
    rtg = obj.rtg

#    check_temp_RV_file(obj)


    vel_files = [0]*obj.ndset

    N_transit_files = len([x for x in range(60) if len(obj.tra_data_sets[x]) != 0])

    tr_files = obj.tra_data_sets
    tr_mo    = obj.ld_m
    tr_ld    = obj.ld_u
    tr_gr    = obj.ld_gr
    tr_gr_ind= obj.ld_gr_ind
    
    tr_model = np.array([tr_mo,tr_ld,tr_gr,tr_gr_ind], dtype=object)

    tr_params = obj.tr_params


    final_array = []
    jd, rvs, sig, ids = [], [], [], []


    for z in range(len(obj.rv_data_sets)):
        if len(obj.rv_data_sets[z]) == 0:
            continue
 
        jd = np.append(jd, obj.rv_data_sets[z][0], axis = 0)
        rvs = np.append(rvs, obj.rv_data_sets[z][1], axis = 0)
        sig = np.append(sig, obj.rv_data_sets[z][2], axis = 0)
        ids = np.append(ids, np.asarray(obj.rv_data_sets[z][3], dtype=float)+1, axis = 0)
    final_array = np.array([jd, rvs, sig, ids]).T

    rvs_files  = final_array 
    ttv_files  = obj.ttv_data_sets
    ast_files  = obj.ast_data_sets
    ast_files2 = obj.ast_data_sets_hipp
    ast_files3 = obj.ast_data_sets_gaia

    npl = obj.npl
    epoch = obj.epoch
    stmass = obj.stellar_mass
    stradi = obj.stellar_radius

    mix_fit = obj.mixed_fit

    if (obj.mod_dynamical):
        if bool(np.asarray(mix_fit[0]).item()):
            mod='%s/lib/fr/loglik_dyn+'%obj.cwd
            when_to_kill =  obj.dyn_model_to_kill
        else:
            mod='%s/lib/fr/loglik_dyn'%obj.cwd
            when_to_kill =  obj.dyn_model_to_kill
    else:
        mod='%s/lib/fr/loglik_kep'%obj.cwd
        when_to_kill =  obj.kep_model_to_kill


    nll = lambda *args: -lnprob_new(*args)

    obj.prepare_for_mcmc(rtg = rtg)
    pp = obj.par_for_mcmc
    ee = obj.e_for_mcmc 
    bb = np.asarray(obj.b_for_mcmc, dtype=float).reshape(-1, 2)
    pr_nr = np.array(obj.nr_pr_for_mcmc)
    jeff_nr = np.array(obj.jeff_pr_for_mcmc)

    flags = obj.f_for_mcmc
    par = np.array(obj.parameters)
 
    obj.bound_error = False
    obj.bound_error_msg = ""

 
    for l in range(len(pp)):

        if not bb[l,0] <= pp[l] <= bb[l,1]:
            obj.bound_error = True
            obj.bound_error_msg = "Parameter %s is initially out of bounds. Please set the initial parametrs within the parameter limits!"%ee[l]
            return obj

    from mix_priors import prior_bundle
    priors = prior_bundle(obj)
    from angular_priors import full_circle, wrap_parameters
    periodic = full_circle(bb, getattr(obj, 'angular_pr_for_mcmc', np.zeros(len(pp), bool)))
    periodic &= ~np.asarray(priors[1][:, 2], bool)
    solver_bounds = bb.copy()
    solver_bounds[periodic] = [-np.inf, np.inf]

    def nll(point, *arguments):
        canonical = wrap_parameters(point, bb, periodic)
        return -lnprob_new(canonical, *arguments)
    
#    re = Rvfit()
    opt = {"eps":obj.dyn_model_accuracy*1e-13,
           "dt":obj.time_step_model*86400.0,
           "when_to_kill":when_to_kill,
           "copl_incl":obj.copl_incl,
           "jacobi_convention":session_jacobi_convention(obj),
           "coplanar_reference":reference_index(obj),
           "jit_flag":obj.jit_flag,
           "hkl":obj.hkl,
           "rho":obj.rho, 
           "tdv":obj.tdv,
           "ttvfast_transit_method":getattr(obj, "ttvfast_transit_method", "rsky_vsky"),                      
           "St_radius":stradi,                     
           "cwd":obj.cwd,
           "planet_slots":obj.mcmc_planet_slots,
           "dataset_slots":obj.mcmc_dataset_slots,
           "dilution_indices":getattr(obj, "tra_dil_parameter_indices", {}),
           "dilution_bounds":getattr(obj, "tra_dil_bounds", {}),
           "gr_flag":obj.gr_flag,
           "TTV":obj.type_fit["TTV"],
           "TTV_fit_components":getattr(obj,"ttv_fit_components",None),
           "AST":obj.type_fit["AST"],
           "RVS_files":rvs_files,
           "TTV_files":ttv_files, 
           "AST_files":ast_files, 
           "AST_files_hipp":ast_files2, 
           "AST_files_gaia":ast_files3,                                  
           "TTV_times":obj.ttv_times,
           "AST_times":obj.ast_times,
           "relative_astrometry_dynamic":obj.mod_dynamical,
           "use_ast_imaging":getattr(obj, "use_ast_imaging", False),
           "use_ast_hipp_gaia":getattr(obj, "use_ast_hipp_gaia", False),
           "astrometry_backend":getattr(obj, "astrometry_backend", "native"),
           "astrometric_extras":getattr(obj, "ast_extras", None),
           "astrometric_orbit_mask":orbit_mask(obj, obj.mcmc_planet_slots),
           "astrometric_node_convention":ensure_orbit_convention(obj),
           "relative_astrometry_parallax":getattr(obj, "relative_astrometry_parallax", 0.),
           "astrometric_cartesian":getattr(obj, "astrometric_cartesian", False),
           "ast_radial_velocity":getattr(obj, "ast_radial_velocity", 0.0),
           "ast_radial_velocity_index":getattr(obj, "ast_radial_velocity_index", None),
           "AMD_stab":obj.optim_AMD_stab, 
           "Nbody_stab":obj.optim_Nbody_stab,
           "get_TTVs":obj.get_TTVs,
           "link_RV_GP":obj.link_RV_GP,
           "tra_GP_kernel":obj.tra_gp_kernel,
           "RV_GP_kernel":obj.gp_kernel}
#            "re":re}

    if obj.init_fit == True:
        flags = []

    from native_inference import configure as configure_native_inference
    from mass_parameterization import configure_mass_options
    configure_mass_options(obj, opt)
    configure_native_inference(obj, opt)

    gps = []
    if (rtg[1]):
        initiate_RV_gps(obj, kernel_id=kernel_id)
        gps = obj.gps
        if obj.gp_kernel == 'Matern32':
            rv_gp_npar = 3
        else:
            rv_gp_npar = len(gps.get_parameter_vector())
    else:
        rv_gp_npar = 0

    tra_gps = []
    if (rtg[3]) and N_transit_files != 0:
        initiate_tansit_gps(obj)
        tra_gps = obj.tra_gps
        if obj.tra_gp_kernel == 'Matern32':
            tra_gp_npar = 3
        else:
            tra_gp_npar = len(tra_gps.get_parameter_vector())
    else:
        tra_gp_npar = 0

    if obj.SciPy_min_use_1 == obj.SciPy_min[0]:
         options1=obj.Simplex_opt
    elif obj.SciPy_min_use_1 == obj.SciPy_min[1]:
         options1=obj.Powell_opt
    elif obj.SciPy_min_use_1 == obj.SciPy_min[2]:
         options1=obj.CG_opt
    elif obj.SciPy_min_use_1 == obj.SciPy_min[3]:
         options1=obj.BFGS_opt
    elif obj.SciPy_min_use_1 == obj.SciPy_min[4]:
         options1=obj.Newton_cg_opt
    elif obj.SciPy_min_use_1 == obj.SciPy_min[5]:
         options1=obj.L_BFGS_B_opt
    elif obj.SciPy_min_use_1 == obj.SciPy_min[6]:
         options1=obj.TNC_opt
   # elif obj.SciPy_min_use_1 == obj.SciPy_min[7]:
   #      options1=obj.COBYLA_opt
   #      fit_bounds = None
    elif obj.SciPy_min_use_1 == obj.SciPy_min[7]:
         options1=obj.SLSQP_opt
   # elif obj.SciPy_min_use_1 == obj.SciPy_min[9]:
   #      options1=obj.TNC_opt
   # elif obj.SciPy_min_use_1 == obj.SciPy_min[10]:
   #      options1=obj.TNC_opt
    else:
         options1={'disp': True}


    if obj.SciPy_min_use_2 == obj.SciPy_min[0]:
         options2=obj.Simplex_opt
    elif obj.SciPy_min_use_2 == obj.SciPy_min[1]:
         options2=obj.Powell_opt
    elif obj.SciPy_min_use_2 == obj.SciPy_min[2]:
         options2=obj.CG_opt
    elif obj.SciPy_min_use_2 == obj.SciPy_min[3]:
         options2=obj.BFGS_opt
    elif obj.SciPy_min_use_2 == obj.SciPy_min[4]:
         options2=obj.Newton_cg_opt
    elif obj.SciPy_min_use_2 == obj.SciPy_min[5]:
         options2=obj.L_BFGS_B_opt
    elif obj.SciPy_min_use_2 == obj.SciPy_min[6]:
         options2=obj.TNC_opt
  #  elif obj.SciPy_min_use_2 == obj.SciPy_min[7]:
#         options2=obj.COBYLA_opt
#         fit_bounds = None
    elif obj.SciPy_min_use_2 == obj.SciPy_min[7]:
         options2=obj.SLSQP_opt
    else:
        options2={'disp': True}

    tnc_active = any(getattr(obj, f'SciPy_min_use_{stage}') == 'TNC' and
                     getattr(obj, f'SciPy_min_N_use_{stage}') > 0 for stage in (1, 2))
    if tnc_active and len(flags) and (getattr(obj, 'SciPy_auto_scale', False) or getattr(obj, 'TNC_relative_eps', False)) and len(pp):
        suggested = suggest_tnc_options(pp, bb, obj.mod_dynamical,
                    percentage=getattr(obj, 'TNC_eps_percent', None),
                    reference_scales=tnc_parameter_scales(obj, pp))
        if obj.SciPy_min_use_1 == 'TNC':
            options1 = dict(options1, scale=suggested['scale'], offset=suggested['offset'],
                            eps=suggested['eps'])
        if obj.SciPy_min_use_2 == 'TNC':
            options2 = dict(options2, scale=suggested['scale'], offset=suggested['offset'],
                            eps=suggested['eps'])

    if evaluate_only or len(flags) == 0:
        # Keep the free-parameter flags for evaluation, but run neither solver.
        method1 = 'TNC'
        n1 = 0
        n2 = 0
    else:
        method1 = obj.SciPy_min_use_1
        method2 = obj.SciPy_min_use_2
        n1 = obj.SciPy_min_N_use_1
        n2 = obj.SciPy_min_N_use_2

    ############ TESTS begin ####################
    #bounds = [(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),
  #            (-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),
  #            (-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05),(-1.00e+05, 1.00e+05)]
    
    #from mystic.samplers import BuckshotSampler
    #solution = BuckshotSampler(bounds, nll,disp=1,retall=1,args=(mod, par,flags, npl,vel_files, 
    #                                                         tr_files, tr_model, tr_params,  epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt ))
    #obj.mys = solution                         
   # import mystic
   # from mystic.solvers import fmin
   # solution = fmin(nll,pp,disp=0,retall=1,args=(mod, par,flags, npl,vel_files, tr_files, tr_model, tr_params,  epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt ),
    #                         method=method1, bounds=bb, options=options1)
    #allvecs = solution[-1]
    
   # print(allvecs[])
   ############ TESTS end ####################


#    print(pp)
#    print(mod, par,flags, npl,vel_files, tr_files, tr_model, tr_params,  epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt )



    ########################### Primary minimizer #########################
    for k in range(n1): # run at least 3 times the minimizer
        #eps = eps/10.0
        #print('running %s %s %s'%(obj.SciPy_min_use_1, obj.SciPy_min_N_use_1, k))
        minimizer_start = time.perf_counter()
        result = op.minimize(nll,  pp, args=(mod, par,flags, npl,vel_files, tr_files, tr_model, tr_params,  epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt ),
                             method=method1, bounds=scipy_minimizer_bounds(method1, solver_bounds),
                             options=scipy_stage_options(obj, method1, options1, pp, bb))
                            #  bounds=bb, tol=None, callback=None, options={'eps': 1e-08, 'scale': None, 'offset': None, 'mesg_num': None, 'maxCGit': -1, 'maxfun': None, 'eta': -1, 'stepmx': 0, 'accuracy': 0, 'minfev': 0, 'ftol': -1, 'xtol': -1, 'gtol': -1, 'rescale': -1, 'disp': True})
        if method1 == 'Nelder-Mead':
            result = repair_simplex_jitter_boundary(obj, result, nll,
                     (mod, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch,
                      stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt), solver_bounds,
                     scipy_minimizer_options(method1, options1))
        result.x = wrap_parameters(result.x, bb, periodic)
        if not report_scipy_result(obj, result, method1):
            return obj
        pp = result["x"]
        print(f"--- SciPy {method1} (primary, run {k + 1}/{n1}): "
              f"{time.perf_counter() - minimizer_start:.5f} seconds ---")
       # print("Best fit par.:", result["x"])

    ########################### Secondary minimizer #########################

    for k in range(n2): # run at least 3 times the minimizer
        #print(k,xtol)
      #  print('running %s %s %s'%(obj.SciPy_min_use_2, obj.SciPy_min_N_use_2, k))
        minimizer_start = time.perf_counter()
        result = op.minimize(nll, pp, args=(mod,par,flags, npl,vel_files, tr_files, tr_model, tr_params, epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt ),
                             method=method2, bounds=scipy_minimizer_bounds(method2, solver_bounds),
                             options=scipy_stage_options(obj, method2, options2, pp, bb))
        if method2 == 'Nelder-Mead':
            result = repair_simplex_jitter_boundary(obj, result, nll,
                     (mod, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch,
                      stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt), solver_bounds,
                     scipy_minimizer_options(method2, options2))
        result.x = wrap_parameters(result.x, bb, periodic)
        if not report_scipy_result(obj, result, method2):
            return obj
        pp = result["x"]
        print(f"--- SciPy {method2} (secondary, run {k + 1}/{n2}): "
              f"{time.perf_counter() - minimizer_start:.5f} seconds ---")

    #print(pp)
    errors = [[0.0,0.0] for i in range(len(pp))]
    if getattr(obj, 'SciPy_estimate_errors', False) and not obj.init_fit and not evaluate_only:
        from scipy_uncertainties import numerical_uncertainties
        args = (mod, par, flags, npl, vel_files, tr_files, tr_model, tr_params,
                epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, opt)
        print('Estimating SciPy parameter uncertainties from numerical curvature...', flush=True)
        uncertainty = numerical_uncertainties(
            lambda point: nll(point, *args), pp, solver_bounds,
            scales=tnc_parameter_scales(obj, pp),
            converged=bool(obj.scipy_fit_diagnostics and obj.scipy_fit_diagnostics[-1]['success']),
            progress=True)
        if uncertainty.get('parameter_indices'):
            names = ', '.join(str(ee[index]) for index in uncertainty['parameter_indices'])
            uncertainty['message'] += ' Affected parameters: ' + names + '.'
        obj.scipy_covariance = uncertainty['covariance']
        obj.scipy_correlation = uncertainty['correlation']
        obj.scipy_uncertainty_labels = list(ee)
        obj.scipy_uncertainty_flags = list(flags)
        obj.scipy_uncertainty_diagnostics = {key: uncertainty[key] for key in ('status', 'message', 'nfev')}
        obj.scipy_uncertainty_diagnostics['includes_priors'] = bool(
            len(pp) and (np.any(pr_nr[:, 2]) or np.any(jeff_nr[:, 2])
                         or np.any(priors[2][:, 0])))
        errors = np.repeat(uncertainty['errors'][:, None], 2, axis=1).tolist()
        print(f"SciPy uncertainties: {uncertainty['message']} (evaluations={uncertainty['nfev']})", flush=True)

    obj.par_for_mcmc = pp
#    newparams = obj.generate_newparams_for_mcmc(obj.par_for_mcmc)

#    if obj.copl_incl == True:
#        incl_c = par[len(vel_files)*2 +7*0+5]
#        for i in range(npl):
#            par[len(vel_files)*2 +7*i+5] = incl_c 
#            obj.i[i] = incl_c

#    obj.overwrite_params(newparams)
#    obj.correct_elements()
#    obj.hack_around_rv_params()

    obj = return_results(obj, pp, ee, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, errors, mod,opt)

  #  obj.init_fit = False
    methods = ([str(method1)] if n1 else []) + ([str(method2)] if n2 else [])
    method_label = " + ".join(methods) if methods else "model evaluation"
    print(f"--- SciPy {method_label} total: {time.perf_counter() - start_time:.5f} seconds ---")

    return obj






def return_results(obj, pp, ee, par,flags, npl,vel_files, tr_files, tr_model, tr_params, epoch, stmass, bb, pr_nr, gps, tra_gps, rtg, mix_fit, errors, mod,opt):


    dataset_slots = tuple(opt.get("dataset_slots", getattr(
        obj, "mcmc_dataset_slots", tuple(i for i in range(len(obj.rv_data_sets))
                                         if len(obj.rv_data_sets[i])))))
    planet_slots = tuple(opt.get("planet_slots", getattr(
        obj, "mcmc_planet_slots", tuple(np.flatnonzero(obj.use_planet)))))
    if (len(dataset_slots) != len(vel_files) or len(set(dataset_slots)) != len(vel_files)
            or len(planet_slots) != npl or len(set(planet_slots)) != npl):
        raise ValueError("Active slots do not match the packed parameters")

    N_transit_files = len([x for x in range(60) if len(tr_files[x]) != 0]) 
    
    get_TTVs = opt["get_TTVs"]
    
    e_par = [[0.0,0.0]]*len(par)
    for j in range(len(flags)):
        par[flags[j]]   = pp[j]
        e_par[flags[j]] = [errors[j][0],errors[j][1]]

    from activity_gp import publish_parameters as publish_activity_parameters
    publish_activity_parameters(obj, par, e_par, opt)
    from magnetic_cycle import publish_parameters as publish_cycle_parameters
    publish_cycle_parameters(obj, par, e_par, opt)

    for slot, index in opt.get('dilution_indices', {}).items():
        obj.tra_dil[slot] = float(par[index])
        obj.tra_dil_err[slot] = np.asarray(e_par[index], dtype=float)
        obj.tra_data_sets[slot][8] = obj.tra_dil[slot]



    for i, slot in enumerate(dataset_slots):

        obj.rvoff[slot] = par[i]
        obj.jitt[slot] = par[(0 if opt.get("jit_flag") else i) + len(vel_files)]


#        if obj.copl_incl == True:
#            incl_c = par[len(vel_files)*2 +7*0+5]
#            obj.i[i] = incl_c
 

    for i, slot in enumerate(planet_slots):

        from mass_parameterization import amplitude_root
        getattr(obj, amplitude_root(obj))[slot] = par[len(vel_files)*2 + 7*i]
        obj.P[slot]  = par[len(vel_files)*2 + 7*i+1]
        obj.i[slot]  = par[len(vel_files)*2 + 7*i+5]
        obj.Node[slot] = par[len(vel_files)*2 + 7*i+6]

        if obj.hkl == True:

            obj.e_sinw[slot]  = par[len(vel_files)*2 + 7*i+2]
            obj.e_cosw[slot]  = par[len(vel_files)*2 + 7*i+3]
            obj.lamb[slot]    = par[len(vel_files)*2 + 7*i+4]

            obj.e[slot]   = np.sqrt(obj.e_sinw[slot]**2 + obj.e_cosw[slot]**2)
            obj.w[slot]   = np.degrees(np.arctan2(np.radians(obj.e_sinw[slot]),np.radians(obj.e_cosw[slot])))
            obj.M0[slot]  = (obj.lamb[slot] - obj.w[slot])%360.0
            

        else:

            obj.e[slot]  = par[len(vel_files)*2 + 7*i+2]
            obj.w[slot]  = par[len(vel_files)*2 + 7*i+3]
            obj.M0[slot] = par[len(vel_files)*2 + 7*i+4]
            obj.e_sinw[slot] = obj.e[slot]*np.sin(np.radians(obj.w[slot]))
            obj.e_cosw[slot] = obj.e[slot]*np.cos(np.radians(obj.w[slot]))
            obj.lamb[slot]   = (obj.w[slot] + obj.M0[slot])%360.0
 

        obj.t_peri[slot] = transit_tperi(obj.P[slot],obj.e[slot], obj.w[slot], obj.M0[slot] ,obj.epoch)[0]

    obj.rv_lintr = par[len(vel_files)*2  +7*npl]
    obj.rv_quadtr = par[len(vel_files)*2  +7*npl +1]
 

    if (rtg[1]):
        if obj.gp_kernel == 'RotKernel':
            
            rv_gp_npar =4 
                
            for j in range(len(gps.get_parameter_vector())):
        
                if opt["link_RV_GP"][j]==True and rtg[3] == True and obj.gp_kernel == obj.tra_gp_kernel:
                    obj.GP_rot_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + j]
                else:
                    obj.GP_rot_params[j] = par[len(vel_files)*2  +7*npl +2 +j]
 
    
        elif obj.gp_kernel == 'SHOKernel':
            
            rv_gp_npar =3 
            
            for j in range(len(gps.get_parameter_vector())):
    
                if opt["link_RV_GP"][j]==True and rtg[3] == True and obj.gp_kernel == obj.tra_gp_kernel:
                    obj.GP_sho_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + j]
                else:
                    obj.GP_sho_params[j] = par[len(vel_files)*2  +7*npl +2 +j]
    
        elif obj.gp_kernel == 'Matern32':
            for j in range(len(gps.get_parameter_vector())):
                obj.GP_mat_params[j] = par[len(vel_files)*2  +7*npl +2 +j]
            rv_gp_npar =3 
             
        elif obj.gp_kernel == 'RealTerm':
            for j in range(len(gps.get_parameter_vector())):
                obj.GP_drw_params[j] = par[len(vel_files)*2  +7*npl +2 +j]
            rv_gp_npar =2                

        elif obj.gp_kernel == 'dSHOKernel':
            rv_gp_npar =6
            
            for j in range(len(gps.get_parameter_vector())-1):
    
                if opt["link_RV_GP"][j]==True and rtg[3] == True and obj.gp_kernel == obj.tra_gp_kernel:
                    obj.GP_double_sho_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 + j]
                else:
                    obj.GP_double_sho_params[j] = par[len(vel_files)*2  +7*npl +2 +j]
    else:
        rv_gp_npar = 0



    if (rtg[3]) and N_transit_files != 0:
        if obj.tra_gp_kernel == 'RotKernel':
            for j in range(len(tra_gps.get_parameter_vector())):
                obj.tra_GP_rot_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 +j]
            tra_gp_npar = 4
        
        elif obj.tra_gp_kernel == 'SHOKernel':
            for j in range(len(tra_gps.get_parameter_vector())):
                obj.tra_GP_sho_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 +j]
            tra_gp_npar = 3

        elif obj.tra_gp_kernel == 'Matern32':
            for j in range(len(tra_gps.get_parameter_vector())):
                obj.tra_GP_mat_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 +j]
            tra_gp_npar = 3

        elif obj.tra_gp_kernel == 'RealTerm':
            for j in range(len(tra_gps.get_parameter_vector())):
                obj.tra_GP_drw_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 +j]
            tra_gp_npar = 2

        elif obj.tra_gp_kernel == 'dSHOKernel':
            for j in range(len(tra_gps.get_parameter_vector())-1):
                obj.tra_GP_double_sho_params[j] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*2 + 2 +j]
            tra_gp_npar = 6
        #tra_gp_npar = len(tra_gps.get_parameter_vector())
    else:
        tra_gp_npar = 0


    if opt['rho'] == True:
        
        rho = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*0+1]
        
        for i, slot in enumerate(planet_slots):  
            aR = get_aR_from_rho(rho, par[len(vel_files)*2 +7*i+1])
 
            print("Planet %s, derived a/Rstar =%s"%(i+1,aR))
            obj.t0[slot]     = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i]
            obj.pl_a[slot]   = rho
            obj.pl_rad[slot] = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+2]
     
    else:
        for i, slot in enumerate(planet_slots):
     
            obj.t0[slot]     = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i]
            obj.pl_a[slot]   = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+1]
            obj.pl_rad[slot] = par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+2]
 
    j = 0
    for i in range(60):
        if len(obj.tra_data_sets[i]) == 0:
            continue
        else:
            obj.tra_off[i] =      par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + j]
            obj.tra_jitt[i] = abs(par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + N_transit_files + j])
             
            obj.tra_lintr[i] =      par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + N_transit_files*2 + tra_gp_npar + j]
            obj.tra_quadtr[i] =     par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + N_transit_files*3 + tra_gp_npar + j] 
 
            j = j +1
 

        if tr_model[0][i] == "linear":
            obj.ld_u_lin[i] = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] +  npl]]


        elif tr_model[0][i] == "quadratic":
            obj.ld_u_quad[i] = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + npl], 
                                par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 1+ npl]]
 

        elif tr_model[0][i] == "nonlinear":
            obj.ld_u_nonlin[i] = [par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + npl], 
                                  par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 1+ npl],
                                  par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 2+ npl], 
                                  par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 3+ npl]]
 


    # Update precession before rebuilding the fitted model for plotting.
    for i, slot in enumerate(planet_slots):
        obj.omega_dot[slot] = par[len(vel_files)*2  +7*npl  + rv_gp_npar  + 3*npl + N_transit_files*4 + tra_gp_npar + 2 + i ]

    if obj.type_fit["AST"] and obj.use_ast_hipp_gaia == True: 

        publish_velocity(obj, par)
        obj.ast_alpha[0]    =    par[-6]
        obj.ast_delta[0]    =    par[-5]
        obj.ast_pi[0]       =    par[-4]       
        obj.ast_mu_alpha[0] =    par[-3]       
        obj.ast_mu_delta[0] =    par[-2]



#    if obj.get_TTVs[0] == True:
#           # for i in range(self.npl):
#        for i in range(9):
#            if not bool(obj.use_planet[i]):
#                continue
#            #obj.get_TTVs[1][i] = [len(par),len(par)+len(obj.tra_ttv[i])]   
#            for z in range(len(obj.tra_ttv[i])):
#            
#                #obj.tra_ttv[i][z] = 
#                print(par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar +  npl + z] )

    from mass_parameterization import sync_amplitudes
    stmass = float(par[-1])
    obj.params.stellar_mass = stmass
    obj.stellar_mass = stmass
    obj.stellar_mass_err = np.asarray(e_par[-1], dtype=float)
    from stellar_parameters import publish_stellar
    native_result = opt.get('native_joint_result')
    covariance = native_result.covariance if native_result is not None else None
    publish_stellar(obj, par, e_par, covariance, flags)

    sync_amplitudes(obj)
    if getattr(obj, 'mass_parameterization', False) and opt.get('native_context') is None and opt.get('native_joint_result') is None:
        from mass_parameterization import vector_to_k
        par = vector_to_k(par, npl, len(vel_files), opt)

#################### Get the models for plotting ############################
 

    if opt.get('native_joint_result') is not None:
        from native_joint_fit import publish_results
        publish_results(obj, par, opt, tr_model, e_par, flags)

    elif opt.get('native_context') is not None:
        if opt.get('native_joint_problem') is not None:
            from native_joint_fit import publish_results
            problem=opt['native_joint_problem']
            problem.initial=np.asarray(par,dtype=float).copy()
            result=problem.solve('evaluate')
            result.free_indices=np.asarray(flags,dtype=np.int32).copy()
            result.errors=np.array([max(e_par[i]) for i in flags],float)
            result.covariance=np.full((len(flags),len(flags)),np.nan)
            result.diagnostics['covariance_method']='external parameter uncertainties'
            opt['native_joint_result']=result
            opt['native_external_errors']=True
            publish_results(obj, par, opt, tr_model, e_par, flags)
        else:
            from native_inference import publish_results
            publish_results(obj, par, opt, tr_model, e_par, flags)

    elif obj.type_fit["RV"] == True and obj.type_fit["Transit"] == False and obj.type_fit["TTV"] == False and obj.type_fit["AST"] == False:

        from magnetic_cycle import orbital_refresh
        orbital_refresh(obj, outputfiles=[1,1,1], minimize_fortran=True, minimize_loglik=True, amoeba_starts=0, doGP=False, npoints= obj.model_npoints, eps=float(opt["eps"])/1e-13, dt=float(opt["dt"])/86400.0)

        if rtg[1]:
            get_RV_gps_model(obj, get_lnl=True)
 

    elif obj.type_fit["RV"] == False and obj.type_fit["Transit"] == True:

        for i, slot in enumerate(planet_slots): 


            if obj.hkl == True:
                ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
                om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            else:
                ecc_, om_, = par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]

            if mod.endswith("kep"):
                Ma_= get_m0(par[len(vel_files)*2 +7*i+1], ecc_, om_ ,par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i], epoch)
                #Ma_= ma_from_t0(par[len(vel_files)*2 +7*i+1], ecc_, om_, par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i],epoch)
                if obj.hkl == True:              
                    par[len(vel_files)*2 +7*i+4] = (Ma_ + om_)%360.0  
                else:
                    par[len(vel_files)*2 +7*i+4] =  Ma_



        obj.transit_results = transit_loglik(mod, tr_files,vel_files,tr_params,tr_model,par,rv_gp_npar,tra_gp_npar,obj.npl,obj.hkl, obj.rtg, obj.tra_gps,stmass, obj.ttv_times, obj.epoch,get_TTVs,opt,return_model = True, tra_model_fact=obj.tra_model_fact)

        obj.loglik = obj.transit_results[0]

        obj.fit_results.Ndata    = obj.transit_results[4][4]
        obj.fit_results.stat.dof = obj.transit_results[4][4] - len(pp)
        
        obj.fit_results.chi2 = obj.transit_results[4][0]
       # obj.fit_results.reduced_chi2 = obj.transit_results[4][1]
        obj.fit_results.reduced_chi2 = obj.fit_results.chi2 / obj.fit_results.stat.dof
        
        obj.fit_results.rms = obj.transit_results[4][2]
        obj.fit_results.wrms = obj.transit_results[4][3]



    elif obj.type_fit["RV"] == True and obj.type_fit["Transit"] == True:

        for i, slot in enumerate(planet_slots): 

            if obj.hkl == True:
                ecc_ = np.sqrt(par[len(vel_files)*2 +7*i+2]**2 + par[len(vel_files)*2 +7*i+3]**2)
                om_  = np.degrees(np.arctan2(par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]))%360
            else:
                ecc_, om_, = par[len(vel_files)*2 +7*i+2],par[len(vel_files)*2 +7*i+3]

            if mod.endswith("kep"):
                Ma_= get_m0(par[len(vel_files)*2 +7*i+1], ecc_, om_ ,par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i], epoch)
                #Ma_= ma_from_t0(par[len(vel_files)*2 +7*i+1], ecc_, om_, par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*i],epoch)
 
                if obj.hkl == True:              
                    par[len(vel_files)*2 +7*i+4] = (Ma_ + om_)%360.0  
                else:
                    par[len(vel_files)*2 +7*i+4] =  Ma_

                #obj.params.update_M0(i,par[len(vel_files)*2 +7*i+4])
                obj.M0[slot] = Ma_
                obj.lamb[slot] = (Ma_ + om_)%360.0


        from magnetic_cycle import orbital_refresh
        orbital_refresh(obj, outputfiles=[1,1,1], minimize_fortran=True, minimize_loglik=True, amoeba_starts=0, doGP=False, npoints= obj.model_npoints, eps=float(opt["eps"])/1e-13, dt=float(opt["dt"])/86400.0)
        
        obj.transit_results = transit_loglik(mod, tr_files,vel_files,tr_params,tr_model,par,rv_gp_npar,tra_gp_npar,obj.npl,obj.hkl, obj.rtg , obj.tra_gps, stmass, obj.ttv_times, obj.epoch, get_TTVs, opt, return_model = True, tra_model_fact=obj.tra_model_fact, fit_results=obj.fit_results)
        
        if rtg[1]:
            get_RV_gps_model(obj, get_lnl=True)

       # if rtg[3]:
       #     get_transit_gps_model(obj)
 
        obj.loglik     =   obj.loglik +  obj.transit_results[0]

 
    elif obj.type_fit["RV"] == True and obj.type_fit["TTV"] == True:
        
        from magnetic_cycle import orbital_refresh
        orbital_refresh(obj, outputfiles=[1,1,1], minimize_fortran=True, minimize_loglik=True, amoeba_starts=0, doGP=False, npoints= obj.model_npoints, eps=float(opt["eps"])/1e-13, dt=float(opt["dt"])/86400.0)
 
        # Use the fitted vector; obj.parameters still holds the pre-fit snapshot.
        ttv_loglik = ttvs_loglik(par,vel_files, obj.ttv_data_sets,obj.npl,obj.params.stellar_mass,obj.ttv_times,obj.hkl,
                                 fit_results=obj.fit_results, return_model = False,components=opt.get("TTV_fit_components"), epoch=epoch,
                jacobi_convention=opt.get('jacobi_convention', 'standard'),
                dynamic=bool(opt.get('relative_astrometry_dynamic', False)),
                coplanar_reference=opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None)
        #print(obj.fit_results.mass, obj.ttv_times, obj.parameters, obj.loglik, ttv_loglik)


        print(obj.loglik +  ttv_loglik,obj.loglik, ttv_loglik)
        if rtg[1]:
            get_RV_gps_model(obj, get_lnl=True)

        obj.loglik     =   obj.loglik +  ttv_loglik

    elif obj.type_fit["RV"] == True and obj.type_fit["AST"] == True:
        
        from magnetic_cycle import orbital_refresh
        orbital_refresh(obj, outputfiles=[1,1,1], minimize_fortran=True, minimize_loglik=True, amoeba_starts=0, doGP=False, npoints= obj.model_npoints, eps=float(opt["eps"])/1e-13, dt=float(opt["dt"])/86400.0)


        astr_loglik2 = 0.
        if obj.use_ast_hipp_gaia:
            astr_loglik2 = ast_loglik_all(
                par, vel_files, obj.ast_data_sets_hipp, obj.ast_data_sets_gaia,
                obj.npl, obj.params.stellar_mass,
                [imaging_epoch(epoch, obj.ast_times), *obj.ast_times[1:]] if obj.use_ast_imaging else obj.ast_times, obj.hkl,
                fit_results=obj.fit_results,return_model=False,
                v_rad=getattr(obj, "ast_radial_velocity", 0.0),
                astrometric_cartesian=getattr(obj, "astrometric_cartesian", False),
                node_convention=ensure_orbit_convention(obj),
                astrometric_orbit_mask=orbit_mask(obj, obj.mcmc_planet_slots),
                astrometric_extras=getattr(obj, "ast_extras", None),
                backend=getattr(obj, "astrometry_backend", "native"), dynamic=obj.mod_dynamical,
                copl_incl=obj.copl_incl, coplanar_reference=reference_index(obj),
                jacobi_mode=opt.get("astrometry_native_options", {}).get("jacobi_mode", 0),
                dynamical_planets=opt.get("astrometry_native_options", {}).get("dynamical_planets"),
                step=obj.time_step_model, tolerance=obj.dyn_model_accuracy * 1.e-13,
            )

        if getattr(obj, 'use_ast_imaging', False):
            astr_loglik2 += ast_loglik(
                par, vel_files, obj.ast_data_sets, npl, stmass,
                [imaging_epoch(epoch, obj.ast_times), *obj.ast_times[1:]], obj.hkl,
                parallax=imaging_parallax(
                    par, obj.ast_data_sets_hipp, obj.ast_data_sets_gaia,
                    obj.relative_astrometry_parallax, obj.use_ast_hipp_gaia,
                ),
                dynamic=obj.mod_dynamical, step=obj.time_step_model,
                tolerance=obj.dyn_model_accuracy * 1.e-13,
                planet_slots=obj.mcmc_planet_slots,
                node_convention=ensure_orbit_convention(obj),
            )

        if rtg[1]:
            get_RV_gps_model(obj, get_lnl=True)

        obj.loglik     =   obj.loglik +  astr_loglik2


    elif obj.type_fit["RV"] == False and obj.type_fit["Transit"] == False and obj.type_fit["TTV"] == True:
        ttv_loglik = ttvs_loglik(par,vel_files,obj.ttv_data_sets,npl,stmass,obj.ttv_times,obj.hkl,fit_results=False, return_model = False,components=opt.get("TTV_fit_components"), epoch=epoch,
                jacobi_convention=opt.get('jacobi_convention', 'standard'),
                dynamic=bool(opt.get('relative_astrometry_dynamic', False)),
                coplanar_reference=opt.get('coplanar_reference', 0) if opt.get('copl_incl') else None)
        obj.loglik     =  ttv_loglik


    elif obj.type_fit["RV"] == False and obj.type_fit["Transit"] == False and obj.type_fit["AST"] == True:

        astr_loglik = 0.
        if obj.use_ast_hipp_gaia:
            astr_loglik = ast_loglik_all(
                par, vel_files, obj.ast_data_sets_hipp, obj.ast_data_sets_gaia,
                npl, stmass,
                [imaging_epoch(epoch, obj.ast_times), *obj.ast_times[1:]] if obj.use_ast_imaging else obj.ast_times,
                obj.hkl, return_model=False,
                v_rad=getattr(obj, "ast_radial_velocity", 0.0),
                astrometric_cartesian=getattr(obj, "astrometric_cartesian", False),
                node_convention=ensure_orbit_convention(obj),
                astrometric_orbit_mask=orbit_mask(obj, obj.mcmc_planet_slots),
                astrometric_extras=getattr(obj, "ast_extras", None),
                backend=getattr(obj, "astrometry_backend", "native"), dynamic=obj.mod_dynamical,
                copl_incl=obj.copl_incl, coplanar_reference=reference_index(obj),
                jacobi_mode=opt.get("astrometry_native_options", {}).get("jacobi_mode", 0),
                dynamical_planets=opt.get("astrometry_native_options", {}).get("dynamical_planets"),
                step=obj.time_step_model, tolerance=obj.dyn_model_accuracy * 1.e-13,
            )

        if getattr(obj, 'use_ast_imaging', False):
            astr_loglik += ast_loglik(
                par, vel_files, obj.ast_data_sets, npl, stmass,
                [imaging_epoch(epoch, obj.ast_times), *obj.ast_times[1:]], obj.hkl,
                parallax=imaging_parallax(
                    par, obj.ast_data_sets_hipp, obj.ast_data_sets_gaia,
                    obj.relative_astrometry_parallax, obj.use_ast_hipp_gaia,
                ),
                dynamic=obj.mod_dynamical, step=obj.time_step_model,
                tolerance=obj.dyn_model_accuracy * 1.e-13,
                planet_slots=obj.mcmc_planet_slots,
                node_convention=ensure_orbit_convention(obj),
            )
        obj.loglik     =  astr_loglik
 
    if any(obj.type_fit.get(kind, False) for kind in ('RV', 'AST', 'TTV')) and not obj.mod_dynamical:
        update_jacobi_masses(obj)

    if opt.get('magnetic_cycle'):
        from magnetic_cycle import apply_rv_model, publish_activity, publish_summary
        apply_rv_model(obj)
        publish_activity(obj)
        publish_summary(obj)
        # Evaluate the data likelihood at the adopted point, without priors.
        obj.loglik = model_loglik(np.asarray(par)[flags], mod, par, flags, npl,
            vel_files, tr_files, tr_model, tr_params, epoch, stmass, gps, tra_gps,
            rtg, mix_fit, opt)

############# Errors here ##############

    if rtg[1]:
        start = len(vel_files)*2 + 7*npl + 2
        transit_start = start + rv_gp_npar + 3*npl + N_transit_files*2
        gp_errors = []
        for j in range(rv_gp_npar):
            linked = opt['link_RV_GP'][j] and rtg[3] and obj.gp_kernel == obj.tra_gp_kernel
            gp_errors.append(e_par[transit_start + j if linked else start + j])
        obj.param_errors.GP_params_errors = np.asarray(gp_errors)
    if rtg[3] and N_transit_files:
        field = {'RotKernel': 'tra_GP_rot_err', 'SHOKernel': 'tra_GP_sho_err',
                 'Matern32': 'tra_GP_mat_err', 'RealTerm': 'tra_GP_drw_err',
                 'dSHOKernel': 'tra_GP_double_sho_err'}[obj.tra_gp_kernel]
        start = len(vel_files)*2 + 7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*2
        setattr(obj, field, np.asarray(e_par[start:start + tra_gp_npar]))

    for i, slot in enumerate(dataset_slots):

        obj.rvoff_err[slot] = e_par[i]
        obj.jitt_err[slot] = e_par[(0 if opt.get("jit_flag") else i) + len(vel_files)]


#        if obj.copl_incl == True:
#            incl_err = e_par[len(vel_files)*2 +7*0+5]
#            obj.i_err[i] = incl_err
 


 
    for i, slot in enumerate(planet_slots):


        getattr(obj, amplitude_root(obj) + '_err')[slot] = e_par[len(vel_files)*2 + 7*i]
        obj.P_err[slot] = e_par[len(vel_files)*2 + 7*i+1]
        obj.i_err[slot] = e_par[len(vel_files)*2 + 7*i+5]
        obj.Node_err[slot] = e_par[len(vel_files)*2 + 7*i+6]

        obj.e_err[slot] = e_par[len(vel_files)*2 + 7*i+2]
        obj.w_err[slot] = e_par[len(vel_files)*2 + 7*i+3]
        obj.M0_err[slot] = e_par[len(vel_files)*2 + 7*i+4]
 
        if obj.hkl == True:

            obj.e_sinw_err[slot]  = e_par[len(vel_files)*2 + 7*i+2]
            obj.e_cosw_err[slot]  = e_par[len(vel_files)*2 + 7*i+3]
            obj.lamb_err[slot]    = e_par[len(vel_files)*2 + 7*i+4]

            obj.e_err[slot]   = np.array([0.0,0.0]) #.sqrt(obj.e_sinw[slot]**2 + obj.e_cosw[slot]**2)
            obj.w_err[slot]   = np.array([0.0,0.0])   # np.degrees(np.arctan2(np.radians(obj.e_sinw[slot]),np.radians(obj.e_cosw[slot])))
            obj.M0_err[slot]  = np.array([0.0,0.0])   #(obj.lamb[slot] - obj.w[slot])%360.0

        else:

            obj.e_err[slot] = e_par[len(vel_files)*2 + 7*i+2]
            obj.w_err[slot] = e_par[len(vel_files)*2 + 7*i+3]
            obj.M0_err[slot] = e_par[len(vel_files)*2 + 7*i+4]

            obj.e_sinw_err[slot] = np.array([0.0,0.0]) #obj.e[slot]*np.sin(np.radians(obj.w[slot]))
            obj.e_cosw_err[slot] = np.array([0.0,0.0])  #obj.e[slot]*np.cos(np.radians(obj.w[slot]))
            obj.lamb_err[slot]   = np.array([0.0,0.0])  #(obj.w[slot] + obj.M0[slot])%360.0




    obj.rv_lintr_err = e_par[len(vel_files)*2  +7*npl]
    obj.rv_quadtr_err = e_par[len(vel_files)*2  +7*npl +1]     

 
 
    for i, slot in enumerate(planet_slots):
         
        obj.t0_err[slot]     = e_par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i]
        obj.pl_a_err[slot]   = e_par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+1]
        obj.pl_rad_err[slot] = e_par[len(vel_files)*2 +7*npl +2 +rv_gp_npar + 3*i+2]

        obj.omega_dot_err[slot] = e_par[len(vel_files)*2 + 7*npl + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + 2 + i]

    j = 0

    for i in range(60):
        if len(obj.tra_data_sets[i]) == 0:
            continue
        else:
            
            obj.tra_off_err[i] =      e_par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + j]
            obj.tra_jitt_err[i] =     e_par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + N_transit_files + j]
             
            obj.tra_lintr_err[i] =      e_par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + N_transit_files*2 + tra_gp_npar + j]
            obj.tra_quadtr_err[i] =     e_par[len(vel_files)*2 +7*npl + 2 +rv_gp_npar + 3*npl + N_transit_files*3 + tra_gp_npar + j]            

            j = j +1



        if tr_model[0][i] == "linear":
            obj.ld_u_lin_err[i] = [e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] +  npl]]

        elif tr_model[0][i] == "quadratic":
            obj.ld_u_quad_err[i] = [e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + npl], 
                                    e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 1+ npl]]

        elif tr_model[0][i] == "nonlinear":
            obj.ld_u_nonlin_err[i] = [e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + npl], 
                                  e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 1+ npl],
                                  e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 2+ npl], 
                                  e_par[len(vel_files)*2 +7*npl + 2 + rv_gp_npar + 3*npl + N_transit_files*4 + tra_gp_npar + tr_model[3][i] + 3+ npl]]



    if obj.type_fit["AST"] and obj.use_ast_hipp_gaia == True: 

        publish_velocity(obj, par, errors=e_par)
        obj.ast_alpha_err[0]    =    e_par[-6]
        obj.ast_delta_err[0]    =    e_par[-5]
        obj.ast_pi_err[0]       =    e_par[-4]       
        obj.ast_mu_alpha_err[0] =    e_par[-3]       
        obj.ast_mu_delta_err[0] =    e_par[-2]

   #####################

    if len(flags) != 0:
        print("Best lnL: %s"%obj.loglik)
        # Native fits already evaluate priors in their packed parameter order.
        native_result = opt.get('native_joint_result')
        has_mix_prior = pr_nr is not None and len(pr_nr) > 2 and np.any(pr_nr[2][:, 0])
        if has_mix_prior:
            log_prior = lnprior(pp, bb, pr_nr)
            if native_result is not None:
                native_result.diagnostics['logprior'] = log_prior
                native_result.diagnostics['logposterior'] = obj.loglik + log_prior
        elif native_result is not None:
            log_prior = native_result.diagnostics['logprior']
        else:
            log_prior = lnprior(pp, bb, pr_nr)
        print("ln prior: %s" % log_prior)
        print("Best lnL + ln prior: %s" % (obj.loglik + log_prior))
        print("Best fit par.:")

        for j in range(len(pp)):
            print("{0:{width2}s} = {1:{width}.{precision}f}  -{2:{width}.{precision}f} +{3:{width}.{precision}f}".format(ee[j], pp[j],errors[j][0],errors[j][1], width2 = 16, width = 10, precision = 9))

    obj.gps = []
    obj.tra_gps = []
    if not obj.type_fit.get("RV", False) and opt.get("native_context") is None:
        obj.update_model_curves()

    if getattr(obj,'rho',False):
        density_slots=np.flatnonzero(obj.use_planet)
        if len(density_slots):
            slot=int(density_slots[0])
            obj.stellar_rho=float(obj.pl_a[slot])
            obj.stellar_rho_err=dill.copy(obj.pl_a_err[slot])

    sync_amplitudes(obj)
    return obj



def lnprior(p,b,priors):
    """Evaluate hard bounds and enabled prior families in free-parameter order."""

    loglik_lnpr = 0
    for j in range(len(p)):
        if not np.isfinite(p[j]) or p[j] < b[j,0] or p[j] > b[j,1]:
            return -np.inf
        if priors[0][j,2]:
            if priors[0][j,2] == 2:
                from angular_priors import logpdf as wrapped_logpdf
                loglik_lnpr += wrapped_logpdf(p[j], *priors[0][j,:2], *b[j])
            else:
                loglik_lnpr = loglik_lnpr + normalprior(p[j],priors[0][j])
        if priors[1][j,2] == True:
            loglik_lnpr = loglik_lnpr + jeffereys_prior(p[j],priors[1][j])
    if len(priors) > 2:
        from mix_priors import logprior as mix_logprior
        loglik_lnpr += mix_logprior(p, priors[2])
    return loglik_lnpr



def jeffereys_prior(p,b):
    """Normalized log-uniform density on its finite positive support."""
    lower, upper = b[:2]
    if not np.isfinite([p, lower, upper]).all():
        return -np.inf
    if lower <= 0 or upper <= lower or p < lower or p > upper:
        return -np.inf
    return -np.log(p) - np.log(np.log(upper) - np.log(lower))

def normalprior(p,b):
    if not np.isfinite(b[1]) or b[1] <= 0:
        return -np.inf
    loglik = -.5 * ((p-b[0]) / b[1])**2 - np.log(b[1]) - .5 * np.log(2.0*np.pi)
    return loglik



def lnprob_new(p, program, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch, stmass, b, priors , gps, tra_gps, rtg, mix_fit, opt):

    lp = lnprior(p,b,priors)
    if not np.isfinite(lp):
        return -np.inf
    return lp + model_loglik(p, program, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch, stmass, gps, tra_gps, rtg, mix_fit, opt)




    ########## Dynesty Work in progress!!! #######

def run_nestsamp_bg(obj):
    start_time = time.perf_counter()

    target_name = 'ns_run'

    print("Nested Sampling is running behind the GUI. For status, see the main terminal.")
    file_ses = open("%s.ses"%target_name, 'wb')
    dill.dump(obj, file_ses)
    file_ses.close()

    #if sys.version_info[0] == 2:
   #     os.system("python2 ./lib/run_ns_from_ses.py -ses ./%s.ses %s"%(target_name,target_name))
   # elif sys.version_info[0] == 3:
    #    os.system("python3 ./lib/run_ns_from_ses.py -ses ./%s.ses %s"%(target_name,target_name))

    os.system("python%s.%s ./lib/run_ns_from_ses.py -ses ./%s.ses %s"%(
        sys.version_info[0],sys.version_info[1],target_name,target_name))

    file_ses2 = open("%s_out.ses"%target_name, 'rb')
    obj = dill.load(file_ses2)
    file_ses2.close()

    print(f"--- Nested sampling (background): {time.perf_counter() - start_time:.5f} seconds ---")
    os.system("rm %s.ses"%target_name)
    os.system("rm %s_out.ses"%target_name)

    return obj




def run_nestsamp(obj, **kwargs):

    '''Performs nested sampling and saves results. Work in progress.....'''

    start_time = time.perf_counter()
    rtg = obj.rtg
    check_temp_RV_file(obj)


#    vel_files = []
#    for i in range(obj.ndset):
#        # path for each dataset
#        vel_files.append(obj.filelist.files[i].path)

    vel_files = [0]*obj.ndset

    N_transit_files = len([x for x in range(60) if len(obj.tra_data_sets[x]) != 0])

    tr_files = obj.tra_data_sets
    tr_mo    = obj.ld_m
    tr_ld    = obj.ld_u
    tr_gr    = obj.ld_gr
    tr_gr_ind= obj.ld_gr_ind
    
    tr_model = np.array([tr_mo,tr_ld,tr_gr,tr_gr_ind], dtype=object)
    tr_params = obj.tr_params


    final_array = []
    jd, rvs, sig, ids = [], [], [], []


    for z in range(len(obj.rv_data_sets)):
        if len(obj.rv_data_sets[z])==0:
            continue
 
        jd = np.append(jd, obj.rv_data_sets[z][0], axis = 0)
        rvs = np.append(rvs, obj.rv_data_sets[z][1], axis = 0)
        sig = np.append(sig, obj.rv_data_sets[z][2], axis = 0)
        ids = np.append(ids, np.asarray(obj.rv_data_sets[z][3], dtype=float)+1, axis = 0)
    final_array = np.array([jd, rvs, sig, ids]).T



    rvs_files  = final_array
    ttv_files  = obj.ttv_data_sets
    ast_files  = obj.ast_data_sets
    ast_files2 = obj.ast_data_sets_hipp
    ast_files3 = obj.ast_data_sets_gaia    
    
    npl = obj.npl
    epoch = obj.epoch
    stmass = obj.stellar_mass
    stradi = obj.stellar_radius

    mix_fit = obj.mixed_fit

    if (obj.mod_dynamical):
        if bool(np.asarray(mix_fit[0]).item()):
            mod='%s/lib/fr/loglik_dyn+'%obj.cwd
            when_to_kill =  obj.dyn_model_to_kill
        else:
            mod='%s/lib/fr/loglik_dyn'%obj.cwd
            when_to_kill =  obj.dyn_model_to_kill

    else:
        mod='%s/lib/fr/loglik_kep'%obj.cwd
        when_to_kill =  obj.kep_model_to_kill


    obj.prepare_for_mcmc(rtg = rtg)
    pp = obj.par_for_mcmc
    ee = obj.e_for_mcmc
    bb = np.asarray(obj.b_for_mcmc, dtype=float).reshape(-1, 2)
    pr_nr = np.array(obj.nr_pr_for_mcmc)
    jeff_nr = np.array(obj.jeff_pr_for_mcmc)

    flags = obj.f_for_mcmc
    par = np.array(obj.parameters)

    obj.bound_error = False
    obj.bound_error_msg = ""

    for l in range(len(pp)):
        if not bb[l,0] <= pp[l] <= bb[l,1]:
            obj.bound_error = True
            obj.bound_error_msg = "Parameter %s is initially out of bounds. Please set the initial parametrs within the parameter limits!"%ee[l]
            return obj


    from mix_priors import prior_bundle
    priors = prior_bundle(obj)

    level = (100.0- obj.nest_percentile_level)/2.0

#    re = Rvfit()
    opt = {"eps":obj.dyn_model_accuracy*1e-13,
           "dt":obj.time_step_model*86400.0,
           "when_to_kill":when_to_kill,
           "copl_incl":obj.copl_incl,
           "jacobi_convention":session_jacobi_convention(obj),
           "coplanar_reference":reference_index(obj),
           "jit_flag":obj.jit_flag,
           "hkl":obj.hkl,
           "rho":obj.rho,    
           "tdv":obj.tdv,
           "ttvfast_transit_method":getattr(obj, "ttvfast_transit_method", "rsky_vsky"),
           "St_radius":stradi,                                       
           "cwd":obj.cwd,
           "planet_slots":obj.mcmc_planet_slots,
           "dataset_slots":obj.mcmc_dataset_slots,
           "dilution_indices":getattr(obj, "tra_dil_parameter_indices", {}),
           "dilution_bounds":getattr(obj, "tra_dil_bounds", {}),
           "gr_flag":obj.gr_flag,
           "ns_samp_method":obj.ns_samp_method,
           "TTV":obj.type_fit["TTV"],
           "TTV_fit_components":getattr(obj,"ttv_fit_components",None),
           "AST":obj.type_fit["AST"],
           "RVS_files":rvs_files,
           "TTV_files":ttv_files,
           "AST_files":ast_files,
           "AST_files_hipp":ast_files2,    
           "AST_files_gaia":ast_files3,                                
           "TTV_times":obj.ttv_times,
           "AST_times":obj.ast_times,
           "relative_astrometry_dynamic":obj.mod_dynamical,
           "use_ast_imaging":getattr(obj, "use_ast_imaging", False),
           "use_ast_hipp_gaia":getattr(obj, "use_ast_hipp_gaia", False),
           "astrometry_backend":getattr(obj, "astrometry_backend", "native"),
           "astrometric_extras":getattr(obj, "ast_extras", None),
           "astrometric_orbit_mask":orbit_mask(obj, obj.mcmc_planet_slots),
           "astrometric_node_convention":ensure_orbit_convention(obj),
           "relative_astrometry_parallax":getattr(obj, "relative_astrometry_parallax", 0.),
           "astrometric_cartesian":getattr(obj, "astrometric_cartesian", False),
           "ast_radial_velocity":getattr(obj, "ast_radial_velocity", 0.0),
           "ast_radial_velocity_index":getattr(obj, "ast_radial_velocity_index", None),
           "AMD_stab":obj.NS_AMD_stab, 
           "Nbody_stab":obj.NS_Nbody_stab,
           "get_TTVs":obj.get_TTVs,
           "link_RV_GP":obj.link_RV_GP,
           "tra_GP_kernel":obj.tra_gp_kernel,
           "RV_GP_kernel":obj.gp_kernel,
           "nest_weighted":obj.nest_weighted}
#            "re":re}

    from native_inference import configure as configure_native_inference
    from mass_parameterization import configure_mass_options
    configure_mass_options(obj, opt)
    configure_native_inference(obj, opt)

    gps = []
    if (rtg[1]):
        initiate_RV_gps(obj)
        gps = obj.gps

    tra_gps = []
    if (rtg[3]) and N_transit_files != 0:
        initiate_tansit_gps(obj)
        tra_gps = obj.tra_gps

    from sampling_counts import sampling_count, validate_sampling_count
    ndim = len(pp)
    nwalkers = sampling_count(obj, 'nested', ndim)
    validate_sampling_count(nwalkers, ndim, 'nested')

    ################## prior TESTS ########################

    def prior_transform(p):
        """Map the nested unit cube through each parameter's selected prior."""

        u_trans = np.zeros(len(p))
        for j in range(len(p)):

            
            #u_trans[j] = trans_uni(p[j],bb[j][0],bb[j][1])
            
            if len(priors) > 2 and priors[2][j, 0]:
                from mix_priors import transform as transform_mix_prior
                u_trans[j] = transform_mix_prior(p[j], priors[2][j])
            elif priors[0][j,2] == 2:
                from angular_priors import transform as wrapped_transform
                u_trans[j] = wrapped_transform(p[j], *priors[0][j,:2], *bb[j])
            elif priors[0][j,2]:
               # u_trans[j] = trans_norm(p[j],priors[0][j,0],priors[0][j,1])
                u_trans[j] = truncated_trans_norm(p[j],priors[0][j,0],priors[0][j,1],bb[j][0],bb[j][1])                
                
            elif priors[1][j,2] == True:
                #u_trans[j] = trans_loguni(p[j],priors[1][j,0],priors[1][j,1])
                u_trans[j] = truncated_trans_loguni(p[j],priors[1][j,0],priors[1][j,1],bb[j][0],bb[j][1])                   
                
            else:
                u_trans[j] = trans_uni(p[j],bb[j][0],bb[j][1])

            #if p[j] <= bb[j][0] or p[j] >= bb[j][1]:
            #    u_trans[j] = 0  
 
        return u_trans


    def truncated_trans_norm(p, loc, scale, lower, upper):
        """
        Computes the inverse CDF (PPF) of a normal distribution truncated within [lower, upper].
        
        Parameters:
            p (float): Probability value, can be any number.
            loc (float): Mean of the normal distribution.
            scale (float): Standard deviation of the normal distribution.
            lower (float): Lower bound of truncation.
            upper (float): Upper bound of truncation.
            
        Returns:
            float: Truncated value of the inverse CDF.
        """
        # Calculate the CDF of the bounds
        cdf_lower = stats.norm.cdf(lower, loc=loc, scale=scale)
        cdf_upper = stats.norm.cdf(upper, loc=loc, scale=scale)

        # Rescale p to the truncated range, clamping if p is out of bounds
        p_clamped = max(0.0, min(1.0, p))  # Ensure p is within [0, 1]
        p_truncated = cdf_lower + p_clamped * (cdf_upper - cdf_lower)

        # Compute the inverse CDF (PPF) for the truncated range
        # Floating-point inversion at the endpoints must respect the hard
        # bounds (in particular, eccentricity must remain strictly below 1).
        return np.clip(stats.norm.ppf(p_truncated, loc=loc, scale=scale), lower, upper)

    def truncated_trans_loguni(p, a, b, flat_lower, flat_upper):
        """
        Transforms a value `p` to a log-uniform distribution within bounds [a, b],
        with additional constraints from a flat prior [flat_lower, flat_upper].
        
        Parameters:
            p (float): Probability in [0, 1].
            a (float): Lower bound of the log-uniform distribution (must be positive).
            b (float): Upper bound of the log-uniform distribution (must be positive).
            flat_lower (float): Lower bound of the flat prior.
            flat_upper (float): Upper bound of the flat prior.
            
        Returns:
            float: Log-uniform quantile over the intersection of both intervals.

        Raises:
            ValueError: Invalid bounds, empty intersection, or invalid probability.
        """
        if not np.all(np.isfinite([a, b, flat_lower, flat_upper])):
            raise ValueError("Log-uniform prior bounds must be finite")
        if a <= 0 or b <= a or flat_upper <= flat_lower:
            raise ValueError("Prior bounds must be increasing and log-uniform bounds positive")
        lower, upper = max(a, flat_lower), min(b, flat_upper)
        if lower >= upper:
            raise ValueError("Log-uniform and flat prior intervals must overlap")
        if not np.isfinite(p) or p < 0 or p > 1:
            raise ValueError("Prior probability must be in [0, 1]")
        if p == 0:
            return lower
        if p == 1:
            return upper
        return np.exp((1.0 - p) * np.log(lower) + p * np.log(upper))

    def trans_norm(p ,mu,sig):
        return stats.norm.ppf(p,loc=mu,scale=sig)

    def trans_uni(p,a,b):
        return a + (b-a)*p

    def trans_loguni(p,a,b):
        return np.exp(np.log(a) + p*(np.log(b)-np.log(a)))

 

    def partial_func2(pp):
        loglik = model_loglik(pp, mod, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch, stmass, gps, tra_gps, rtg, mix_fit, opt)
        #loglik = lnprob_new(pp, mod, par, flags, npl, vel_files, tr_files, tr_params, epoch, stmass, bb, priors, gps, rtg, mix_fit)
    #    print(loglik)
        return loglik

    ################## TESTS ########################
    #partial_func = FunctionWrapper(lnprob_new,
   #                 (mod, par, flags, npl, vel_files, tr_files, tr_params, epoch, stmass, bb, priors, gps, rtg, mix_fit) )

    partial_func = FunctionWrapper(model_loglik, (mod, par, flags, npl, vel_files, tr_files, tr_model, tr_params, epoch, stmass, gps, tra_gps, rtg, mix_fit, opt) )

    #from multiprocessing import Pool, cpu_count
    from pathos.multiprocessing import ProcessingPool as Pool
    #from pathos.pools import ProcessPool as Pool
#    from multiprocessing import Pool
#    from contextlib import closing

    #import multiprocessing as mp
    #from multiprocessing import Pool
   # from pathos.pools import ThreadPool as Pool

    dynesty_samp = obj.ns_samp_method
    print_progress = obj.ns_progress #std_output
    threads = int(obj.ns_threads)
    stop_crit = obj.stop_crit
    Dynamic_nest = obj.Dynamic_nest
    ns_bound = obj.ns_samp_bound
    ns_pfrac = obj.ns_pfrac
    ns_use_stop = obj.ns_use_stop 
    


    if obj.ns_maxiter[0] == False:
         ns_maxiter = None
    else:
         ns_maxiter = obj.ns_maxiter[1]

    if obj.ns_maxcall[0] == False:
         ns_maxcall = None
    else:
         ns_maxcall = obj.ns_maxcall[1]
 
    #from multiprocessing import get_context
    #ctx = get_context("fork")

    if opt.get('native_joint_problem') is not None:
        from multiprocess import Pool as NativePool
        import native_sampling_worker as worker
        worker.initialize(partial_func.f,partial_func.args)
        pool=NativePool(processes=threads,initializer=worker.initialize,
                        initargs=(partial_func.f,partial_func.args))
        partial_func=worker.evaluate
    else:
        pool = Pool(ncpus=threads)#, context=ctx)
    #thread = Pool(threads)#, context=ctx)

    #pool = Pool(nodes=threads)

    if Dynamic_nest == False:
        print("'Static' Nest. Samp. is running, please wait...")

        if threads > 1:
 
            sampler = dynesty.NestedSampler(partial_func, prior_transform, ndim, nlive=nwalkers, pool = pool,
                                                queue_size=threads, sample = dynesty_samp, bound = ns_bound)
            sampler.run_nested(print_progress=print_progress,dlogz=stop_crit, 
            maxiter = ns_maxiter, maxcall = ns_maxcall ) #dlogz=stop_crit,
            #pool.close()
            #pool.join()
            #pool.clear()

        else:
             sampler = dynesty.NestedSampler(partial_func, prior_transform, ndim, nlive=nwalkers, sample = dynesty_samp, bound = ns_bound)
             sampler.run_nested(print_progress=print_progress,dlogz=stop_crit, 
             maxiter = ns_maxiter, maxcall = ns_maxcall )


        #obj.dyn_res = sampler.results
        sampler.results.summary()

    else:
        print("'Dynamic' Nest. Samp. is running, please wait...")

        if threads > 1:
 
 
            if obj.new_mp == True:
    
                import contextlib
                print("This is a test!!!!")
                with contextlib.closing(pool) as pool:
                    
                    sampler = dynesty.DynamicNestedSampler(partial_func, prior_transform, ndim, pool = pool,
                                                               queue_size=threads, sample = dynesty_samp, bound = ns_bound) # nlive=nwalkers,
            
                    sampler.run_nested(print_progress=print_progress,dlogz_init=stop_crit,nlive_init=nwalkers, 
                    maxiter = ns_maxiter, maxcall = ns_maxcall,use_stop = ns_use_stop, wt_kwargs={'pfrac': ns_pfrac})   #nlive_batch=1
                    #pool.close()
                    #pool.join()
                    #pool.clear()
                                
            else:
                
                sampler = dynesty.DynamicNestedSampler(partial_func, prior_transform, ndim, pool = pool,
                                                       queue_size=threads, sample = dynesty_samp, bound = ns_bound) # nlive=nwalkers,
    
                sampler.run_nested(print_progress=print_progress,dlogz_init=stop_crit,nlive_init=nwalkers, 
                maxiter = ns_maxiter, maxcall = ns_maxcall,use_stop = ns_use_stop, wt_kwargs={'pfrac': ns_pfrac})   #nlive_batch=1
                #pool.close()
                #pool.join()
                #pool.clear()
               
            

        else:
            sampler = dynesty.DynamicNestedSampler(partial_func, prior_transform, ndim, sample = dynesty_samp, bound = ns_bound)
            sampler.run_nested(print_progress=print_progress,dlogz_init=stop_crit,nlive_init=nwalkers,  
            maxiter = ns_maxiter, maxcall = ns_maxcall,use_stop = ns_use_stop, wt_kwargs={'pfrac': ns_pfrac} ) 



       # obj.dyn_res = sampler.results

        res = ("niter: {:d}\n"
               "ncall: {:d}\n"
               "eff(%): {:6.3f}\n"
               "logz: {:6.3f} +/- {:6.3f}".format(sampler.results.niter, sum(sampler.results.ncall),
                       sampler.results.eff, sampler.results.logz[-1], sampler.results.logzerr[-1]))

        print('Summary\n=======\n'+res)

 

   # print(f"--- Nested sampling: {time.perf_counter() - start_time:.5f} seconds ---")


    # Release the pool for both static and dynamic runs.
    pool.close()
    pool.join()
    if hasattr(pool, 'clear'): pool.clear()

    #  nested-sampling order, aligned with sampler.results.samples
    ln_ns = np.hstack(sampler.results.logl)
    add_ns_samples(obj,sampler)

    weighted = np.exp(sampler.results.logwt - sampler.results.logz[-1])
    weighted = weighted/np.sum(weighted)

    if opt["nest_weighted"] == True:

        stacked   = np.column_stack([np.asarray(sampler.results.samples, dtype=float), ln_ns])
        resampled = dynesty.utils.resample_equal(stacked, weighted)
        
        resampled = np.vstack([resampled,stacked[np.argmax(ln_ns)]])
        resampled = resampled[np.argsort(resampled[:,-1],kind='stable')]
        
        obj.ns_sampler.samples = dill.copy(np.ascontiguousarray(resampled[:, :-1]))
        ln                     = np.ascontiguousarray(resampled[:, -1])
 
        
    else:
        ln = ln_ns

    #  Keep the lnL stored on the object consistent with the samples it holds,
    #  so every downstream consumer (the ascii output below, cornerplot() and
    #  the derived-parameter code in functions.py, which read
    #  obj.ns_sampler.logl against obj.ns_sampler.samples) sees an aligned
    #  pair.  The raw nested-sampling arrays are kept under *_ns for evidence
    #  work and re-weighting.
    
    obj.ns_sampler.weights    = dill.copy(weighted)    
    obj.ns_sampler.logl       = dill.copy(ln)
    obj.ns_sampler.logl_ns    = dill.copy(ln_ns)
    obj.ns_sampler.samples_ns = dill.copy(np.asarray(sampler.results.samples, dtype=float))
    from stellar_parameters import stellar_posterior
    obj.ns_sampler.stellar_samples = stellar_posterior(
        obj, obj.ns_sampler.samples, flags, par)
    obj.ns_sampler.stellar_samples_ns = stellar_posterior(
        obj, obj.ns_sampler.samples_ns, flags, par)



    if obj.ns_fileoutput == True:
       # start_time = time.perf_counter()
       # print("Please wait... writing the ascii file")
        dirname, basename = os.path.split(obj.nest_sample_file)
        if os.path.exists(dirname):
            ns_file = obj.nest_sample_file
        else:
            print("%s does not exist! Sample file will be saved in %s/ns_sample_file"%(dirname,obj.cwd))
            ns_file = "%s/ns_sample_file"%obj.cwd

        samples = np.array(obj.ns_sampler.samples)
        outfile = open(str(ns_file), 'w') # file to save samples
        for j in range(len(samples)):
            outfile.write("%s  " %(ln[j]))
            for z in range(len(pp)):
                outfile.write("%s  " %(samples[j,z]))
            outfile.write("\n")
        outfile.close()

        samples = np.array(obj.ns_sampler.samples_ns)
        outfile = open(str(ns_file+'_org'), 'w') # file to save samples
        for j in range(len(samples)):
            outfile.write("%s  " %(ln_ns[j]))
            for z in range(len(pp)):
                outfile.write("%s  " %(samples[j,z]))
            outfile.write("\n")
        outfile.close()


    obj.nest_stat["mean"], obj.nest_stat["median"] = posterior_summary(
        obj.ns_sampler.samples, obj.f_for_mcmc, obj.ndset, obj.npl, obj.hkl, bounds=bb)
    #  The maximum-likelihood solution is taken from the FULL nested run, not
    #  from the resampled posterior:  the highest-lnL point occupies a tiny
    #  prior volume, so it carries almost no importance weight and is usually
    #  dropped by the weighted resampling altogether.
    samp_maxlnl, maxlnl = get_best_lnl_of_samples(np.asarray(sampler.results.samples, dtype=float), ln_ns, len(pp))
    obj.nest_stat["best"] = samp_maxlnl
    obj.nest_stat["mode"] = get_mode_of_samples(obj.ns_sampler.samples,len(pp))
    obj.nest_stat["MAD"]  = get_MAD_of_samples(
        centered_samples(obj.ns_sampler.samples, obj.f_for_mcmc,
                         obj.ndset, obj.npl, obj.hkl, bounds=bb), len(pp))


    if (obj.ns_save_means):
        obj.par_for_mcmc = obj.nest_stat["mean"]
        pp = obj.nest_stat["mean"]

    elif (obj.ns_save_median):
        obj.par_for_mcmc = obj.nest_stat["median"]
        pp =  obj.nest_stat["median"]

    elif (obj.ns_save_maxlnL):
        obj.par_for_mcmc = obj.nest_stat["best"]
        pp =  obj.nest_stat["best"]

    elif (obj.ns_save_mode):
        obj.par_for_mcmc = obj.nest_stat["mode"]
        pp =  obj.nest_stat["mode"]
    # else:
   #     pp = obj.par_for_mcmc

    #sampler.samples = obj.ns_sampler.samples


    if obj.nest_mad == False:
        new_par_errors = posterior_errors(obj.ns_sampler.samples, obj.par_for_mcmc, level,
                                          obj.f_for_mcmc, obj.ndset, obj.npl, obj.hkl, bounds=bb)
    else:
        new_par_errors = [[float(obj.nest_stat["MAD"][i]),float(obj.nest_stat["MAD"][i])] for i in range(len(obj.par_for_mcmc))]


#    newparams = obj.generate_newparams_for_mcmc(obj.par_for_mcmc)


    #obj.fitting(minimize_loglik=True, amoeba_starts=0, npoints=obj.model_npoints, outputfiles=[1,1,1]) # this will help update some things

    obj = return_results(obj, pp, ee, par, flags, npl,vel_files, tr_files,  tr_model, tr_params, epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit, new_par_errors,mod,opt)
    from stellar_parameters import publish_stellar_posterior
    publish_stellar_posterior(obj, obj.ns_sampler.stellar_samples, level, obj.nest_mad)


#    obj.update_with_mcmc_errors(new_par_errors)

#    obj.overwrite_params(newparams)

#    obj.hack_around_rv_params()


    # Keep the likelihood evaluated by return_results at the adopted point.
    # In particular, a posterior mean need not have the sample maximum lnL.


    bestfit_labels      = ["median","mean","mode","best_samp","best_gui","none","mass","semimajor","radius"]
    bestfit_labels_bool = [obj.ns_save_median,obj.ns_save_means,obj.ns_save_mode, obj.ns_save_maxlnL,False,False,False,False,False]

 
 
    if obj.ns_save_sampler != True:
        del obj.ns_sampler        
        obj.ns_sampler = []

    sampler.reset()

    # To avoid memory leak
    if (rtg[1]):
        obj.gps = []
        gps = []
       # del gps
       # del obj.gps
    if (rtg[3]):
       # del tra_gps
       # del obj.tra_gps
       obj.tra_gps = []
       tra_gps = []

    print(f"--- Nested sampling: {time.perf_counter() - start_time:.5f} seconds ---")

    return obj


def run_mcmc_bg(obj):
    start_time = time.perf_counter()

    target_name = 'mcmc_run'

    print("MCMC is running behind the GUI. For status, see the main terminal.")
    file_ses = open("%s.ses"%target_name, 'wb')
    dill.dump(obj, file_ses)
    file_ses.close()

   # if sys.version_info[0] == 2:
#        os.system("python2 ./lib/run_mcmc_from_ses.py -ses ./%s.ses %s"%(target_name,target_name))
#    elif sys.version_info[0] == 3:
  #      os.system("python3 ./lib/run_mcmc_from_ses.py -ses ./%s.ses %s"%(target_name,target_name))

    #if sys.version_info[0] == 2:
    os.system("python%s.%s ./lib/run_mcmc_from_ses.py -ses ./%s.ses %s"%(
        sys.version_info[0],sys.version_info[1],target_name,target_name))
 
    file_ses2 = open("%s_out.ses"%target_name, 'rb')
    obj = dill.load(file_ses2)
    file_ses2.close()

    print(f"--- MCMC (background): {time.perf_counter() - start_time:.5f} seconds ---")
    os.system("rm %s.ses"%target_name)
    os.system("rm %s_out.ses"%target_name)

    return obj


def run_mcmc(obj, **kwargs):

    '''Performs MCMC and saves results'''

    start_time = time.perf_counter()

    rtg = obj.rtg
    check_temp_RV_file(obj)

#    vel_files = []
#    for i in range(obj.ndset):
#        vel_files.append(obj.filelist.files[i].path)

    vel_files = [0]*obj.ndset

    N_transit_files = len([x for x in range(60) if len(obj.tra_data_sets[x]) != 0])

    tr_files = obj.tra_data_sets
    tr_mo    = obj.ld_m
    tr_ld    = obj.ld_u
    tr_gr    = obj.ld_gr
    tr_gr_ind= obj.ld_gr_ind
    
    tr_model = np.array([tr_mo,tr_ld,tr_gr,tr_gr_ind], dtype=object)
    tr_params = obj.tr_params

    final_array = []
    jd, rvs, sig, ids = [], [], [], []


    for z in range(len(obj.rv_data_sets)):
        if len(obj.rv_data_sets[z])==0:
            continue
 
        jd = np.append(jd, obj.rv_data_sets[z][0], axis = 0)
        rvs = np.append(rvs, obj.rv_data_sets[z][1], axis = 0)
        sig = np.append(sig, obj.rv_data_sets[z][2], axis = 0)
        ids = np.append(ids, np.asarray(obj.rv_data_sets[z][3], dtype=float)+1, axis = 0)
    final_array = np.array([jd, rvs, sig, ids]).T


    rvs_files  = final_array #np.array([obj.fit_results.jd,obj.fit_results.rvs,obj.fit_results.rv_err,obj.fit_results.idset +1]).T
    ttv_files  = obj.ttv_data_sets
    ast_files  = obj.ast_data_sets
    ast_files2 = obj.ast_data_sets_hipp
    ast_files3 = obj.ast_data_sets_gaia
        
    npl = obj.npl
    epoch = obj.epoch
    stmass = obj.stellar_mass
    stradi = obj.stellar_radius

    mix_fit = obj.mixed_fit

    if (obj.mod_dynamical):
        if bool(np.asarray(mix_fit[0]).item()):
            mod='%s/lib/fr/loglik_dyn+'%obj.cwd
            when_to_kill =  obj.dyn_model_to_kill
        else:
            mod='%s/lib/fr/loglik_dyn'%obj.cwd
            when_to_kill =  obj.dyn_model_to_kill

    else:
        mod='%s/lib/fr/loglik_kep'%obj.cwd
        when_to_kill =  obj.kep_model_to_kill

    obj.prepare_for_mcmc(rtg = rtg)
    pp = obj.par_for_mcmc 
    from sampling_counts import sampling_count, validate_sampling_count
    ndim = len(pp)
    nwalkers = sampling_count(obj, 'mcmc', ndim)
    validate_sampling_count(nwalkers, ndim, 'mcmc')
    ee = obj.e_for_mcmc 
    bb = np.asarray(obj.b_for_mcmc, dtype=float).reshape(-1, 2)

    pr_nr = np.array(obj.nr_pr_for_mcmc)
    jeff_nr = np.array(obj.jeff_pr_for_mcmc)

    flags = obj.f_for_mcmc
    par = np.array(obj.parameters)

    obj.bound_error = False
    obj.bound_error_msg = ""

    for l in range(len(pp)):
        if not bb[l,0] <= pp[l] <= bb[l,1]:
            obj.bound_error = True
            obj.bound_error_msg = "Parameter %s is initially out of bounds. Please set the initial parametrs within the parameter limits!"%ee[l]
            return obj


    from mix_priors import prior_bundle
    priors = prior_bundle(obj)
    level = (100.0- obj.percentile_level)/2.0


#    re = Rvfit()
    opt = {"eps":obj.dyn_model_accuracy*1e-13,
           "dt":obj.time_step_model*86400.0,
           "when_to_kill":when_to_kill,
           "copl_incl":obj.copl_incl,
           "jacobi_convention":session_jacobi_convention(obj),
           "coplanar_reference":reference_index(obj),
           "jit_flag":obj.jit_flag,
           "hkl":obj.hkl,
           "rho":obj.rho,  
           "tdv":obj.tdv,
           "ttvfast_transit_method":getattr(obj, "ttvfast_transit_method", "rsky_vsky"),           
           "St_radius":stradi,                                         
           "cwd":obj.cwd,
           "planet_slots":obj.mcmc_planet_slots,
           "dataset_slots":obj.mcmc_dataset_slots,
           "dilution_indices":getattr(obj, "tra_dil_parameter_indices", {}),
           "dilution_bounds":getattr(obj, "tra_dil_bounds", {}),
           "gr_flag":obj.gr_flag,
           "TTV":obj.type_fit["TTV"],
           "TTV_fit_components":getattr(obj,"ttv_fit_components",None),
           "AST":obj.type_fit["AST"],
           "RVS_files":rvs_files,
           "TTV_files":ttv_files,
           "AST_files":ast_files,
           "AST_files_hipp":ast_files2,     
           "AST_files_gaia":ast_files3,                                 
           "TTV_times":obj.ttv_times,
           "AST_times":obj.ast_times,
           "relative_astrometry_dynamic":obj.mod_dynamical,
           "use_ast_imaging":getattr(obj, "use_ast_imaging", False),
           "use_ast_hipp_gaia":getattr(obj, "use_ast_hipp_gaia", False),
           "astrometry_backend":getattr(obj, "astrometry_backend", "native"),
           "astrometric_extras":getattr(obj, "ast_extras", None),
           "astrometric_orbit_mask":orbit_mask(obj, obj.mcmc_planet_slots),
           "astrometric_node_convention":ensure_orbit_convention(obj),
           "relative_astrometry_parallax":getattr(obj, "relative_astrometry_parallax", 0.),
           "astrometric_cartesian":getattr(obj, "astrometric_cartesian", False),
           "ast_radial_velocity":getattr(obj, "ast_radial_velocity", 0.0),
           "ast_radial_velocity_index":getattr(obj, "ast_radial_velocity_index", None),
           "AMD_stab":obj.mcmc_AMD_stab, 
           "Nbody_stab":obj.mcmc_Nbody_stab,
           "get_TTVs":obj.get_TTVs,
           "link_RV_GP":obj.link_RV_GP,
           "tra_GP_kernel":obj.tra_gp_kernel,
           "RV_GP_kernel":obj.gp_kernel}
#            "re":re}

    from native_inference import configure as configure_native_inference
    from mass_parameterization import configure_mass_options
    configure_mass_options(obj, opt)
    configure_native_inference(obj, opt)

    gps = []
    if (rtg[1]):
        initiate_RV_gps(obj)
        gps = obj.gps
#        rv_gp_npar = len(gps.get_parameter_vector())
#    else:
#        rv_gp_npar = 0
        
    tra_gps = []
    if (rtg[3]) and N_transit_files != 0:
        initiate_tansit_gps(obj)
        tra_gps = obj.tra_gps

    from pathos.multiprocessing import ProcessingPool as Pool
    #from pathos.pools import ProcessPool as Pool
    #from pathos.threading import ThreadPool as Pool
    native_worker = opt.get('native_joint_problem') is not None
    sampling_args=(mod, par, flags, npl, vel_files, tr_files, tr_model, tr_params,
                   epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit,opt)
    if native_worker:
        from multiprocess import Pool as NativePool
        import native_sampling_worker as worker
        worker.initialize(lnprob_new,sampling_args)
        pool=NativePool(processes=obj.mcmc_threads,initializer=worker.initialize,
                        initargs=(lnprob_new,sampling_args))
    else:
        pool=Pool(ncpus=obj.mcmc_threads)
    #pool=Pool(processes=threads-1)
    #from pathos.threading import ThreadPool
    #import mkl
   # mkl.set_num_threads(1)
    #from multiprocessing import Pool
    #pool=Pool(threads)

    #from schwimmbad import MPIPool

   # with MPIPool() as pool:

  #      if not pool.is_master():
   #         pool.wait()
   #         sys.exit(0)




    from .mcmc_initialization import initialize_walkers
    
    sampler = CustomSampler(nwalkers, ndim, worker.evaluate if native_worker else lnprob_new,
                            args=() if native_worker else sampling_args, pool=pool)

    #sampler = CustomSampler(nwalkers, ndim, lnprob_new, args=(mod, par, flags, npl, vel_files, tr_files,  tr_model, tr_params, epoch, stmass, bb, priors, gps, tra_gps, rtg, mix_fit,opt), threads = threads)

    try:
        from angular_priors import full_circle
        periodic = full_circle(bb, obj.angular_pr_for_mcmc)
        periodic &= ~np.asarray(priors[1][:, 2], bool)
        coords, log_prob = initialize_walkers(
            pp, bb, nwalkers, obj.gaussian_ball,
            lambda points: sampler.compute_log_prob(points)[0], labels=ee, periodic=periodic)
        pos = emcee.State(coords, log_prob=log_prob)
    except Exception:
        pool.close()
        pool.join()
        if hasattr(pool, 'clear'): pool.clear()
        raise

    emcee_version = emcee.__version__
    
    if int(emcee_version[0]) == 3:
        # burning phase
        if obj.mcmc_burning_ph > 0:
            pos, prob, state  = sampler.run_mcmc(pos,int(obj.mcmc_burning_ph), progress= obj.mcmc_progress)
            sampler.reset()
        # now perform the MCMC
        pos, prob, state  = sampler.run_mcmc(pos,int(obj.mcmc_ph), progress= obj.mcmc_progress)
        
    else:
        print("Please upgrade 'emcee' to Ver. 3! E.g. 'sudo pip install emcee -U'")
        # burning phase
        if obj.mcmc_burning_ph > 0:
            pos, prob, state  = sampler.run_mcmc(pos,int(obj.mcmc_burning_ph))
            sampler.reset()
        # now perform the MCMC
        pos, prob, state  = sampler.run_mcmc(pos,int(obj.mcmc_ph))
        
        
    ln = np.hstack(sampler.lnprobability)
   # sampler.save_samples(obj.f_for_mcmc,obj.ndset,obj.npl)
    sampler.save_samples(obj.f_for_mcmc,obj.ndset,obj.npl,obj.hkl)
    from stellar_parameters import stellar_posterior
    sampler.stellar_samples = stellar_posterior(obj, sampler.samples, flags, par)


    pool.close()
    pool.join()
    if hasattr(pool, 'clear'): pool.clear()

 #  print(f"--- MCMC: {time.perf_counter() - start_time:.5f} seconds ---")


    fileoutput = obj.mcmc_fileoutput
    if (fileoutput):
     #   start_time = time.perf_counter()
    #    print("Please wait... writing the ascii file")
        dirname, basename = os.path.split(obj.mcmc_sample_file)
        if os.path.exists(dirname):
            mcmc_file = obj.mcmc_sample_file
        else:
            print("%s does not exist! Sample file will be saved in %s/mcmc_sample_file"%(dirname,obj.cwd))
            mcmc_file = "%s/mcmc_sample_file"%obj.cwd

        outfile = open(str(mcmc_file), 'w') # file to save samples
        for j in range(len(sampler.samples)):
            outfile.write("%s  " %(sampler.lnL[j]))        #BUG here!!!!!
            for z in range(len(pp)):
                outfile.write("%s  " %(sampler.samples[j,z]))
            outfile.write("\n")
        outfile.close()
   #     print("--- Done for ---")
   #     print(f"--- MCMC: {time.perf_counter() - start_time:.5f} seconds ---")

   # start_time = time.perf_counter()

    obj.mcmc_stat["mean"], obj.mcmc_stat["median"] = posterior_summary(
        sampler.samples, obj.f_for_mcmc, obj.ndset, obj.npl, obj.hkl, bounds=bb)
    #samp_maxlnl, maxlnl = get_best_lnl_of_samples(samples.samples,ln, len(pp))
    #obj.mcmc_stat["best"] = samp_maxlnl
    #obj.nest_stat["mode"] = get_mode_of_samples(obj.ns_sampler.samples,len(pp))
    #obj.nest_stat["MAD"]  = get_MAD_of_samples(obj.ns_sampler.samples,len(pp))



   # obj.mcmc_stat["mean"] = sampler.means
    #obj.mcmc_stat["median"] = sampler.median
    obj.mcmc_stat["best"] = sampler.maxlnL
    obj.mcmc_stat["mode"] = get_mode_of_samples(sampler.samples,len(pp))
    obj.mcmc_stat["MAD"]  = get_MAD_of_samples(
        centered_samples(sampler.samples, obj.f_for_mcmc,
                         obj.ndset, obj.npl, obj.hkl, bounds=bb), len(pp))


    # Now we will save new parameters and their errors (different + and - errors in this case). Flag save_means determines if we want to take means as new best fit parameters or stick to old ones and calculate errors with respect to that
    if (obj.mcmc_save_means):
        obj.par_for_mcmc = obj.mcmc_stat["mean"] # we will not need to keep the old parameters in this attribbute, so let's store the means now
        pp = obj.mcmc_stat["mean"]
        
    elif (obj.mcmc_save_median):
        obj.par_for_mcmc = obj.mcmc_stat["median"] #
        pp =  obj.mcmc_stat["median"]

    elif (obj.mcmc_save_maxlnL):
        obj.par_for_mcmc = obj.mcmc_stat["best"] # we will not need to keep the old parameters in this attribbute, so let's store the means now
        pp =  obj.mcmc_stat["best"]

    elif (obj.mcmc_save_mode):
        obj.par_for_mcmc = obj.mcmc_stat["mode"] # we will not need to keep the old parameters in this attribbute, so let's store the means now
        pp =  obj.mcmc_stat["mode"]
    # else:
   #     pp = obj.par_for_mcmc

    if obj.mcmc_mad == False:
        new_par_errors = posterior_errors(sampler.samples, obj.par_for_mcmc, level,
                                          obj.f_for_mcmc, obj.ndset, obj.npl, obj.hkl, bounds=bb)
    else:
        new_par_errors = [[float(obj.mcmc_stat["MAD"][i]),float(obj.mcmc_stat["MAD"][i])] for i in range(len(obj.par_for_mcmc))]

   # newparams = obj.generate_newparams_for_mcmc(obj.par_for_mcmc)

    #obj.fitting(minimize_loglik=True, amoeba_starts=0, npoints=obj.model_npoints, outputfiles=[1,1,1]) # this will help update some things


#    if obj.copl_incl == True:
#        incl_c = par[len(vel_files)*2 +7*0+5]
#        for i in range(npl):
#            par[len(vel_files)*2 +7*i+5] = incl_c 
#            obj.i[i] = incl_c

    obj = return_results(obj, pp, ee, par, flags, npl,vel_files, tr_files, tr_model, tr_params, epoch, stmass, bb, priors, gps,tra_gps, rtg, mix_fit, new_par_errors,mod,opt)
    from stellar_parameters import publish_stellar_posterior
    publish_stellar_posterior(obj, sampler.stellar_samples, level, obj.mcmc_mad)


 
    if opt.get("native_context") is None and not opt.get('activity_gp') and not opt.get('magnetic_cycle') and (obj.mcmc_save_means or obj.mcmc_save_maxlnL):
        obj.loglik = sampler.lnL_max

 

    if(obj.mcmc_save_sampler):     
        add_mcmc_samples(obj,sampler)       
    else:
        sampler.reset()

#    obj.gps = []
    # To avoid memory leak
    if (rtg[1]):
        obj.gps = []
        gps = []
       # del gps
       # del obj.gps
    if (rtg[3]):
       # del tra_gps
       # del obj.tra_gps
       obj.tra_gps = []
       tra_gps = []


    print(f"--- MCMC: {time.perf_counter() - start_time:.5f} seconds ---")

    return obj


 
class FunctionWrapper(object):
    """
    This is a hack to make the likelihood function pickleable when ``args``
    or ``kwargs`` are also included.
    (from emcee?)
    """
    def __init__(self, f, args, kwargs=None):
        self.f = f
        self.args = [] if args is None else args
        self.kwargs = {} if kwargs is None else kwargs

    def __call__(self, x):
        try:
            result = self.f(x, *self.args, **self.kwargs)
            return result
        except:  # pragma: no cover
            import traceback
            print("emcee: Exception while calling your likelihood function:")
            print("  params:", x)
            print("  args:", self.args)
            print("  kwargs:", self.kwargs)
            print("  exception:")
            traceback.print_exc()
            raise

class AttrDict(dict):
    """
    Dictionary with attribute-style access helper for n-nody options.

    Example:
        x = AttrDict(integrator="whfast")
        x.integrator
        x["integrator"]

    Both forms work.
    """

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError:
            raise AttributeError(name)

    def __setattr__(self, name, value):
        self[name] = value

    def __delattr__(self, name):
        try:
            del self[name]
        except KeyError:
            raise AttributeError(name) 

class signal_fit(object):

    @property
    def nwalkers_fact(self):
        """Legacy dimension multiplier retained for saved sessions and scripts."""
        return self.__dict__.get('nwalkers_fact', 10)

    @nwalkers_fact.setter
    def nwalkers_fact(self, value):
        self.__dict__['nwalkers_fact'] = value
        self.mcmc_nwalkers = None

    @property
    def live_points_fact(self):
        """Legacy live-point multiplier; assigning it opts into factor mode."""
        return self.__dict__.get('live_points_fact', 4)

    @live_points_fact.setter
    def live_points_fact(self, value):
        self.__dict__['live_points_fact'] = value
        self.ns_nlive = None

    def __init__(self, inputfile='init.init', name='session'):

        #### Old stuff; some these must be replaced! ####
        self.rvmod = dill.copy(Rvfit())

        # saving the name for the inputfile and the information that it has not yet been processed
        self.name = name # for example the name of a host star of the planetary system
        self.input_processed = False

        self.stellar_mass_known=False
        self.filelist=rvfile_list(0,[],[])
        self.mod_dynamical=False
        self.epoch=0.0
        self.npl=0
        self.use=use_flags([False]*60,[False]*60,[False]*70,False,False)
        self.params=PlanetParamsWrap([0.0]*60,[0.0]*60,[0.0]*70,0.0,1.0)
        self.param_errors=PlanetParamsErrorsWrap(self.rvmod.offset_errors, self.rvmod.jitter_errors, self.rvmod.planet_params_errors,
                                                 [0.0, 0.0], 0.0)
        self.bounds = parameter_bounds([0.0,0.0]*60,[0.0,0.0]*60,[0.0,0.0]*70,[0.0,0.0],[0.0,0.0]*4,[0.0,0.0])
        
        self.use_planet = [0,0,0,0,0,0,0,0,0]

        self.ses_notes = ''

        self.ndset = 0

        #del re

        ########## new stuff ##########
        self.init_pl_params()
        self.init_mcmc_par()
        self.init_nest_par()

        self.fit_performed = False
        self.init_fit = False
        self.model_saved=False
        self.stat_saved=False
 
        self.f_for_mcmc=[]
        self.par_for_mcmc=[]
        self.e_for_mcmc=[]
        self.b_for_mcmc=[]

        self.init_St_params()
        
        self.init_stellar_mass()
        self.init_stellar_radius()        
        self.init_stellar_rho()

        self.init_mass_a()
        
        self.init_GP()
        self.init_transit_GP()

        self.init_hkl()
        self.init_omega_dot()

        self.init_RV_jitter()
        self.init_RV_offset()
        self.init_RV_lintr()
        self.init_RV_quadtr()

        self.init_tra_jitter()
        self.init_tra_offset()
        self.init_tra_dilution()
        self.init_tra_lintr()
        self.init_tra_quadtr()
        
        self.cwd = os.getcwd()

        self.init_pl_arb()
        self.init_orb_evol_arb()

        self.type_fit = {"RV": True,"Transit": False,"TTV":False , "AST":False}

        self.nbody_swift = AttrDict(
            integrator="symba",
            timestep=None,
            tmax=None,
            output_step=None,
            timeout_sec=None,
        )

        self.nbody_rebound = AttrDict(
            integrator="whfast",
            timestep=None,
            tmax=None,
            output_step=None,
            timeout_sec=None,

            # WHFast options
            corrector=None,
            safe_mode=None,
            keep_unsynchronized=None,

            # IAS15 options
            epsilon=None,

            # MERCURIUS options
            hillfac=None,
        )


        self.gr_flag = False
        self.mass_parameterization = False
        self.hkl = False
        self.rho = False 
        self.tdv = False      
        self.copl_incl = False
        self.jit_flag = False
        self.rtg = [True,False,False,False]
        self.link_RV_GP = [False,False,False,False,False,False]                     
                           
        self.ttv_data_sets = {k: [] for k in range(10)}
        self.ast_data_sets = {k: [] for k in range(10)}
        self.act_data_sets = {k: [] for k in range(60)}
        self.tra_data_sets = {k: [] for k in range(60)}
        self.rv_data_sets  = {k: [] for k in range(60)}
        self.ast_data_sets_hipp = {k: [] for k in range(10)}  
        self.ast_data_sets_gaia = {k: [] for k in range(10)}                       
        self.act_data_sets_init = {k: [] for k in range(60)}
        self.tra_data_sets_init = {k: [] for k in range(60)}
        self.rv_data_sets_init  = {k: [] for k in range(60)}
        
        # in this case we need to create a new kernel, but we will only give it this information which is needed for plotting

        self.fit_results = dill.copy(Rvfit())
        self.loglik=0.0
        self.rms=0.0
        self.chi2=0.0
        self.reduced_chi2=0.0
        self.sampler=None
        self.sampler_saved=False

        self.init_auto_fit()


        self.calculate_transit_model = True
        self.calculate_transit_events = False
        self.native_jacobi_convention = "standard"
        self.coplanar_reference_planet = None
        self.orbital_conventions_version = 1
        self.native_joint_propagation = "shared"
        self.transit_likelihood_backend = "auto"
        self.likelihood_backend_used = None
        self.likelihood_backend_reason = ""
        self.ttv_model_backend = "legacy"
        self.ttv_fit_components = dict(timing=True,duration=True,depth=True)
        self.native_ttv_tolerance = 1.e-14
        self.ttvfast_transit_method = "rsky_vsky"
        self.model_npoints = 2000
        self.model_max = 5
        self.model_min =0


        self.init_orb_evol()
        self.nbody_plot_options = {}

        self.tls = []
        self.tls_o_c = []

        self.gls = []
        self.gls_o_c =[]

        self.mlp = []

        self.optim_AMD_stab   = False
        self.optim_Nbody_stab = False
        self.init_dynfit_settings()


        self.ph_data = {k: [] for k in range(9)}
        self.ph_model = {k: [] for k in range(9)}

        self.ph_data_tra = {k: [] for k in range(9)}
        self.ph_model_tra = {k: [] for k in range(9)}

        self.parameters = []

        self.pyqt_symbols_rvs = {k: 'o' for k in range(60)} # ['o','t','t1','t2','t3','s','p','h','star','+','d']
        self.pyqt_symbols_act = {k: 'o' for k in range(60)} # ['o','t','t1','t2','t3','s','p','h','star','+','d']
        self.pyqt_symbols_tra = {k: 'o' for k in range(60)} # ['o','t','t1','t2','t3','s','p','h','star','+','d']
        self.pyqt_symbols_ttv = {k: 'o' for k in range(60)} # ['o','t','t1','t2','t3','s','p','h','star','+','d']
        self.pyqt_symbols_ast = {k: 'o' for k in range(60)} # ['o','t','t1','t2','t3','s','p','h','star','+','d']

        self.pyqt_symbols_size_rvs = {k: 6 for k in range(60)} #[6,6,6,6,6,6,6,6,6,6] #
        self.pyqt_symbols_size_act = {k: 4 for k in range(60)} #[4,4,4,4,4,4,4,4,4,4] #
        self.pyqt_symbols_size_tra = {k: 2 for k in range(60)} #[2,2,2,2,2,2,2,2,2,2] #
        self.pyqt_symbols_size_ttv = {k: 4 for k in range(60)} #[2,2,2,2,2,2,2,2,2,2] #
        self.pyqt_symbols_size_ast = {k: 4 for k in range(60)} #[2,2,2,2,2,2,2,2,2,2] #

        self.pyqt_color_alpha_rvs = {k: 255 for k in range(60)} #[6,6,6,6,6,6,6,6,6,6] #
        self.pyqt_color_alpha_act = {k: 255 for k in range(60)} #[4,4,4,4,4,4,4,4,4,4] #
        self.pyqt_color_alpha_tra = {k: 255 for k in range(60)} #[2,2,2,2,2,2,2,2,2,2] #
        self.pyqt_color_alpha_ttv = {k: 255 for k in range(60)} #[2,2,2,2,2,2,2,2,2,2] #        
        self.pyqt_color_alpha_ast = {k: 255 for k in range(60)} #[2,2,2,2,2,2,2,2,2,2] #        


        self.colors = ['#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#808080']

        self.activity_jitter_color = '#000000'
        self.act_colors = ['#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#0066ff', '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000']
        self.tra_colors = ['#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#0066ff', '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000','#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#0066ff', '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000','#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#0066ff', '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000']
        self.rvs_colors = ['#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#666699', '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000']

        self.gls_colors = ['#ff0000',  '#ff0000','#ff0000','#ff0000','#ff0000','#ff0000','#ff0000','#ff0000','#ff0000','#ff0000','#000000']
        self.ttv_colors = ['#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000']
        self.ast_colors = ['#0066ff',  '#ff0000','#00aa00','#00ffff','#cc33ff','#ff9900','#cccc00','#3399ff','#990033','#339933','#000000']

        self.init_sciPy_minimizer()
        self.init_ld_model()
        
        self.init_TTVs()
        self.get_TTVs = [False,{k: [] for k in range(10)}]

        self.init_xyz()

        ############################################
        try:
           self.init_transit_params()
        except:
            if batman_not_found == True:
                print("You dont have the 'batman' package")
            else:
                print("Most likely you have the wrong 'batman' package")
            self.tr_params = []



        self.new_mp = False
        from mass_parameterization import ensure_mass_settings
        ensure_mass_settings(self)

#######################################
 

    def init_ld_model(self):


        self.ld_models = ["uniform", "linear", "quadratic", "nonlinear"]
        self.ld_m = ["quadratic"]*60    #limb darkening model

        self.ld_u = {k: [0.12, 0.35 ] for k in range(60)}

        self.ld_u_lin    = {k: [0.35] for k in range(60)}
        self.ld_u_quad = {k: [0.12, 0.35 ] for k in range(60)}
        self.ld_u_nonlin = {k: [0.55,0.12, 0.35,-0.11] for k in range(60)}

        self.ld_u_lin_use    = {k: [False] for k in range(60)}
        self.ld_u_quad_use   = {k: [False, False] for k in range(60)}
        self.ld_u_nonlin_use = {k: [False, False,False, False] for k in range(60)}

        self.ld_u_lin_err    = {k: [[0.0,0.0]] for k in range(60)}
        self.ld_u_quad_err   = {k: [[0.0,0.0], [0.0,0.0]] for k in range(60)}
        self.ld_u_nonlin_err = {k: [[0.0,0.0], [0.0,0.0],[0.0,0.0], [0.0,0.0]] for k in range(60)}

        self.ld_u_lin_bound       = {k: np.array([[-1.0,1.0]]) for k in range(60)}
        self.ld_u_quad_bound      = {k: np.array([[-1.0,1.0],[-1.0,1.0]]) for k in range(60)}
        self.ld_u_nonlin_bound    = {k: np.array([[-1.0,1.0],[-1.0,1.0],[-1.0,1.0],[-1.0,1.0]]) for k in range(60)}

        self.ld_u_lin_norm_pr     = {k: np.array([[0.1,0.05, False]]) for k in range(60)}
        self.ld_u_quad_norm_pr    = {k: np.array([[0.0,1.0, False],[0.0,1.0, False]]) for k in range(60)}
        self.ld_u_nonlin_norm_pr  = {k: np.array([[0.0,1.0, False],[0.0,1.0, False],[0.0,1.0, False],[0.0,1.0, False]]) for k in range(60)}

        self.ld_u_lin_jeff_pr     = {k: np.array([[0.1,0.05, False]]) for k in range(60)}
        self.ld_u_quad_jeff_pr    = {k: np.array([[0.0,1.0, False],[0.0,1.0, False]]) for k in range(60)}
        self.ld_u_nonlin_jeff_pr  = {k: np.array([[0.0,1.0, False],[0.0,1.0, False],[0.0,1.0, False],[0.0,1.0, False]]) for k in range(60)}

        self.ld_u_lin_str         = {k: [r'ld-quad-1$_%s$'%str(k+1)] for k in range(60)}
        self.ld_u_quad_str        = {k: [r'ld-quad-1$_%s$'%str(k+1),r'ld-quad-2$_%s$'%str(k+1)] for k in range(60)}
        self.ld_u_nonlin_str      = {k: [r'ld-quad-1$_%s$'%str(k+1),r'ld-quad-2$_%s$'%str(k+1),r'ld-quad-3$_%s$'%str(k+1),r'ld-quad-4$_%s$'%str(k+1)] for k in range(60)}

        self.ld_gr     = list(range(60))
        self.ld_gr_ind = [0]* len(self.ld_gr)

        ############################################


#    def constants(self):
#        self.AU


    def init_auto_fit(self):
        self.auto_fit_max_pl = 2
        self.auto_fit_allow_ecc = True
        self.auto_fit_FAP_level = 0.001

    def init_xyz(self):
        self.xyz_mass = {k: [] for k in range(10)}
        self.xzy    = {k: [] for k in range(10)}
        self.uvw    = {k: [] for k in range(10)}
        self.rpl    = {k: [] for k in range(10)}
        self.rhill  = {k: [] for k in range(10)}


    def init_mass_a(self):
        update_jacobi_masses(self)

            
    def init_pl_params(self):

        #### RV #####
        self.K    = {k: 60.0 for k in range(9)}
        self.P    = {k: 100.0 + 150.0*k for k in range(9)}
        self.e    = {k: 0.0  for k in range(9)}
        self.w    = {k: 0.0 for k in range(9)}
        self.M0   = {k: 0.0 for k in range(9)}
        self.i    = {k: 90.0 for k in range(9)}
        self.Node = {k: 0.0 for k in range(9)}
        self.w_dot= {k: 0.0 for k in range(9)}

        self.K_err    = {k: np.array([0.0,0.0]) for k in range(9)}
        self.P_err    = {k: np.array([0.0,0.0]) for k in range(9)}
        self.e_err    = {k: np.array([0.0,0.0]) for k in range(9)}
        self.w_err    = {k: np.array([0.0,0.0]) for k in range(9)}
        self.M0_err   = {k: np.array([0.0,0.0]) for k in range(9)}
        self.i_err    = {k: np.array([0.0,0.0]) for k in range(9)}
        self.Node_err = {k: np.array([0.0,0.0]) for k in range(9)}
        self.w_dot_err= {k: np.array([0.0,0.0]) for k in range(9)}

        self.K_use    = {k: False for k in range(9)}
        self.P_use    = {k: False for k in range(9)}
        self.e_use    = {k: False for k in range(9)}
        self.w_use    = {k: False for k in range(9)}
        self.M0_use   = {k: False for k in range(9)}
        self.i_use    = {k: False for k in range(9)}
        self.Node_use = {k: False for k in range(9)}
        self.w_dot_use= {k: False for k in range(9)}

        self.K_bound    = {k: np.array([0.0,100000.0]) for k in range(9)}
        self.P_bound    = {k: np.array([0.0,100000.0]) for k in range(9)}
        self.e_bound    = {k: np.array([0.0,0.999]) for k in range(9)}
        self.w_bound    = {k: np.array([0.0, 360.0]) for k in range(9)}
        self.M0_bound   = {k: np.array([0.0, 360.0]) for k in range(9)}
        self.i_bound    = {k: np.array([0.0, 180.0]) for k in range(9)}
        self.Node_bound = {k: np.array([0.0, 360.0]) for k in range(9)}
        self.w_dot_bound= {k: np.array([0.0, 360.0]) for k in range(9)}

        self.K_norm_pr    = {k: np.array([50.0,100.0, False]) for k in range(9)}
        self.P_norm_pr    = {k: np.array([150.0,30.0, False]) for k in range(9)}
        self.e_norm_pr    = {k: np.array([0.0,0.1, False]) for k in range(9)}
        self.w_norm_pr    = {k: np.array([0.0, 90.0, False]) for k in range(9)}
        self.M0_norm_pr   = {k: np.array([0.0, 90.0, False]) for k in range(9)}
        self.i_norm_pr    = {k: np.array([90.0, 90.0, False]) for k in range(9)}
        self.Node_norm_pr = {k: np.array([0.0, 360.0, False]) for k in range(9)}
        self.w_dot_norm_pr= {k: np.array([0.0, 360.0, False]) for k in range(9)}

        self.K_jeff_pr    = {k: np.array([50.0,100.0, False]) for k in range(9)}
        self.P_jeff_pr    = {k: np.array([150.0,30.0, False]) for k in range(9)}
        self.e_jeff_pr    = {k: np.array([0.0,0.1, False]) for k in range(9)}
        self.w_jeff_pr    = {k: np.array([0.0, 90.0, False]) for k in range(9)}
        self.M0_jeff_pr   = {k: np.array([0.0, 90.0, False]) for k in range(9)}
        self.i_jeff_pr    = {k: np.array([90.0, 90.0, False]) for k in range(9)}
        from mix_priors import ensure_settings as ensure_mix_priors
        ensure_mix_priors(self)
        self.Node_jeff_pr = {k: np.array([0.0, 360.0, False]) for k in range(9)}
        self.w_dot_jeff_pr= {k: np.array([0.0, 360.0, False]) for k in range(9)}

        self.K_str    = {k: r'K$_%s$ [m/s]'%chr(98+k)  for k in range(9)}
        self.P_str    = {k: r'P$_%s$ [d]'%chr(98+k)  for k in range(9)}
        self.e_str    = {k: r'e$_%s$'%chr(98+k)  for k in range(9)}
        self.w_str    = {k: r'$\omega_%s$ [deg]'%chr(98+k)  for k in range(9)}
        self.M0_str   = {k: r'MA$_%s$ [deg]'%chr(98+k)  for k in range(9)}
        self.i_str    = {k: r'i$_%s$ [deg]'%chr(98+k)  for k in range(9)}
        self.Node_str = {k: r'$\Omega_%s$ [deg]'%chr(98+k)  for k in range(9)}
        self.w_dot_str= {k: r'$\dot{\omega_%s}$ [deg/yr]'%chr(98+k)  for k in range(9)}


        #### transit #####
        self.t0      = {k: 2458357.39 for k in range(9)}
        self.pl_a    = {k: 11.0 for k in range(9)}
        self.pl_rad  = {k: 0.145 for k in range(9)}

        self.t0_use      = {k: False for k in range(9)}
        self.pl_a_use    = {k: False for k in range(9)}
        self.pl_rad_use  = {k: False for k in range(9)}

        self.t0_err      = {k: np.array([0.0,0.0])  for k in range(9)}
        self.pl_a_err    = {k: np.array([0.0,0.0])  for k in range(9)}
        self.pl_rad_err  = {k: np.array([0.0,0.0])  for k in range(9)}

        self.t0_bound      = {k: np.array([-10000.0,2600000.0]) for k in range(9)}
        self.pl_a_bound    = {k: np.array([0.0,100.0]) for k in range(9)}
        self.pl_rad_bound  = {k: np.array([0.0,10000.0]) for k in range(9)}

        self.t0_norm_pr      = {k: np.array([0.0,1.0, False]) for k in range(9)}
        self.pl_a_norm_pr     = {k: np.array([10.0,10.0, False]) for k in range(9)}
        self.pl_rad_norm_pr   = {k: np.array([0.1,0.05, False]) for k in range(9)}

        self.t0_jeff_pr      = {k: np.array([0.0,1.0, False]) for k in range(9)}
        self.pl_a_jeff_pr     = {k: np.array([10.0,10.0, False]) for k in range(9)}
        self.pl_rad_jeff_pr   = {k: np.array([0.1,0.05, False]) for k in range(9)}

        self.t0_str      = {k: r't0 $%s$ [d]'%chr(98+k) for k in range(9)}
        self.pl_a_str    = {k: r'a/$R_\star$ $%s$'%chr(98+k) for k in range(9)}
        self.pl_rad_str  = {k: r'R/$R_\star$ $%s$'%chr(98+k) for k in range(9)}


        #### Astrometric #####
        
        self._absolute_astrometry_selection_version = 1
        self.astrometric_node_convention = 'legacy_stellar'
        self.absolute_astrometry_planets = None
        self.use_ast_hipp_gaia = False
        self.astrometry_backend = "native"
        self.ast_extras = None
        self.relative_astrometry_parallax = 0.
        self.use_ast_imaging   = False 
        
 
        self.ast_radial_velocity = 0.0
        self.ast_alpha     = {k: 0.0 for k in range(1)}
        self.ast_delta      = {k: 0.0 for k in range(1)}
        self.ast_pi        = {k: 0.0 for k in range(1)}
        self.ast_mu_alpha  = {k: 0.0 for k in range(1)}        
        self.ast_mu_delta  = {k: 0.0 for k in range(1)}   
        self.ast_mu_alpha_dot  = {k: 0.0 for k in range(1)}        
        self.ast_mu_alpha_ddot  = {k: 0.0 for k in range(1)}        
        self.ast_mu_delta_dot  = {k: 0.0 for k in range(1)}   
        self.ast_mu_delta_ddot  = {k: 0.0 for k in range(1)}   
         
        self.ast_alpha_use     = {k: False for k in range(1)}
        self.ast_delta_use      = {k: False for k in range(1)}
        self.ast_pi_use        = {k: False for k in range(1)}
        self.ast_mu_alpha_use  = {k: False for k in range(1)}        
        self.ast_mu_delta_use  = {k: False for k in range(1)}          
        self.ast_mu_alpha_dot_use  = {k: False for k in range(1)}        
        self.ast_mu_alpha_ddot_use  = {k: False for k in range(1)}        
        self.ast_mu_delta_dot_use  = {k: False for k in range(1)}         
        self.ast_mu_delta_ddot_use  = {k: False for k in range(1)}         
        
        self.ast_alpha_err     = {k: np.array([0.0,0.0])  for k in range(1)}
        self.ast_delta_err      = {k: np.array([0.0,0.0])  for k in range(1)}
        self.ast_pi_err        = {k: np.array([0.0,0.0])  for k in range(1)}
        self.ast_mu_alpha_err  = {k: np.array([0.0,0.0])  for k in range(1)}        
        self.ast_mu_delta_err  = {k: np.array([0.0,0.0])  for k in range(1)}          
        self.ast_mu_alpha_dot_err  = {k: np.array([0.0,0.0])  for k in range(1)}        
        self.ast_mu_alpha_ddot_err  = {k: np.array([0.0,0.0])  for k in range(1)}        
        self.ast_mu_delta_dot_err  = {k: np.array([0.0,0.0])  for k in range(1)}  
        self.ast_mu_delta_ddot_err  = {k: np.array([0.0,0.0])  for k in range(1)}  
                  
        self.ast_alpha_bound      = {k: np.array([-50000.0,50000.0])  for k in range(1)}
        self.ast_delta_bound       = {k: np.array([-50000.0,50000.0])  for k in range(1)}
        self.ast_pi_bound         = {k: np.array([-50000.0,50000.0])  for k in range(1)}
        self.ast_mu_alpha_bound   = {k: np.array([-50000.0,50000.0])  for k in range(1)}        
        self.ast_mu_delta_bound   = {k: np.array([-50000.0,50000.0])  for k in range(1)}          
        self.ast_mu_alpha_dot_bound   = {k: np.array([-50000.0,50000.0])  for k in range(1)}        
        self.ast_mu_alpha_ddot_bound   = {k: np.array([-50000.0,50000.0])  for k in range(1)}        
        self.ast_mu_delta_dot_bound   = {k: np.array([-50000.0,50000.0])  for k in range(1)}                                  
        self.ast_mu_delta_ddot_bound   = {k: np.array([-50000.0,50000.0])  for k in range(1)}                                  
                             
        self.ast_alpha_norm_pr     = {k: np.array([0.0,10.0, False])  for k in range(1)}
        self.ast_delta_norm_pr      = {k: np.array([0.0,10.0, False])  for k in range(1)}
        self.ast_pi_norm_pr        = {k: np.array([0.0,100.0, False])  for k in range(1)}
        self.ast_mu_alpha_norm_pr  = {k: np.array([0.0,100.0, False])  for k in range(1)}        
        self.ast_mu_delta_norm_pr  = {k: np.array([0.0,100.0, False])  for k in range(1)}      
        self.ast_mu_alpha_dot_norm_pr  = {k: np.array([0.0,100.0, False])  for k in range(1)}        
        self.ast_mu_alpha_ddot_norm_pr  = {k: np.array([0.0,100.0, False])  for k in range(1)}        
        self.ast_mu_delta_dot_norm_pr  = {k: np.array([0.0,100.0, False])  for k in range(1)}  
        self.ast_mu_delta_ddot_norm_pr  = {k: np.array([0.0,100.0, False])  for k in range(1)}  

        self.ast_alpha_jeff_pr     = {k: np.array([-10.0,10.0, False])  for k in range(1)}
        self.ast_delta_jeff_pr      = {k: np.array([-10.0,10.0, False])  for k in range(1)}
        self.ast_pi_jeff_pr        = {k: np.array([-100.0,100.0, False])  for k in range(1)}
        self.ast_mu_alpha_jeff_pr  = {k: np.array([-100.0,100.0, False])  for k in range(1)}        
        self.ast_mu_delta_jeff_pr  = {k: np.array([-100.0,100.0, False])  for k in range(1)}    
        self.ast_mu_alpha_dot_jeff_pr  = {k: np.array([-100.0,100.0, False])  for k in range(1)}        
        self.ast_mu_alpha_ddot_jeff_pr  = {k: np.array([-100.0,100.0, False])  for k in range(1)}        
        self.ast_mu_delta_dot_jeff_pr  = {k: np.array([-100.0,100.0, False])  for k in range(1)}   
        self.ast_mu_delta_ddot_jeff_pr  = {k: np.array([-100.0,100.0, False])  for k in range(1)}   
          
        self.ast_alpha_str           = {k: r'$\alpha$ [mas]' for k in range(1)}
        self.ast_delta_str           = {k: r'$\delta$ [mas]' for k in range(1)}
        self.ast_pi_str              = {k: r'$\pi$ [mas]' for k in range(1)}
        self.ast_mu_alpha_str        = {k: r'$\mu\alpha$ [mas/yr]' for k in range(1)}       
        self.ast_mu_delta_str        = {k: r'$\mu\delta$ [mas/yr]' for k in range(1)}   
        self.ast_mu_alpha_dot_str        = {k: r'$\mu\alpha dot$ [mas/yr]' for k in range(1)}       
        self.ast_mu_alpha_ddot_str        = {k: r'$\mu\alpha ddot$ [mas/yr³]' for k in range(1)}       
        self.ast_mu_delta_dot_str        = {k: r'$\mu\delta dot$ [mas/yr]' for k in range(1)}   
        self.ast_mu_delta_ddot_str        = {k: r'$\mu\delta ddot$ [mas/yr³]' for k in range(1)}   
        

    def init_hkl(self) :

        #### h,k,l #####
        self.e_sinw        = {k: 0.0 for k in range(9)}
        self.e_cosw        = {k: 0.0 for k in range(9)}
        self.lamb          = {k: 0.0 for k in range(9)}

        self.e_sinw_use    = {k: False for k in range(9)}
        self.e_cosw_use    = {k: False for k in range(9)}
        self.lamb_use    = {k: False for k in range(9)}

        self.e_sinw_err    = {k: np.array([0.0,0.0])  for k in range(9)}
        self.e_cosw_err    = {k: np.array([0.0,0.0])  for k in range(9)}
        self.lamb_err      = {k: np.array([0.0,0.0])  for k in range(9)}

        self.e_sinw_bound  = {k: np.array([-1.0,1.0]) for k in range(9)}
        self.e_cosw_bound  = {k: np.array([-1.0,1.0]) for k in range(9)}
        self.lamb_bound    = {k: np.array([0.0,360.0]) for k in range(9)}

        self.e_sinw_norm_pr = {k: np.array([0.0,0.1, False]) for k in range(9)}
        self.e_cosw_norm_pr = {k: np.array([0.0,0.1, False]) for k in range(9)}
        self.lamb_norm_pr   = {k: np.array([0.0,30.0, False]) for k in range(9)}

        self.e_sinw_jeff_pr = {k: np.array([-1.0,1.0, False]) for k in range(9)}
        self.e_cosw_jeff_pr = {k: np.array([-1.0,1.0, False]) for k in range(9)}
        self.lamb_jeff_pr   = {k: np.array([0.0,360.0, False]) for k in range(9)}

        self.e_sinw_str     = {k: r'$e sin(\omega_%s)$'%chr(98+k) for k in range(9)}
        self.e_cosw_str     = {k: r'$e cos(\omega_%s)$'%chr(98+k) for k in range(9)}
        self.lamb_str       = {k: r'$\lambda_%s [deg]$'%chr(98+k) for k in range(9)}

        ######## derived #####################
        self.t_peri = {k: 0.0 for k in range(9)} 
        
    def init_stellar_mass(self) :

        self.stellar_mass      = 1.0
        self.stellar_mass_err  = [0.0,0.0]
        self.stellar_mass_use  = False 
        self.stellar_mass_str  = r'Stellar mass'
        self.stellar_mass_bounds  = [0.01,100.0]
        self.stellar_mass_norm_pr = [1.0,0.2, False]
        self.stellar_mass_jeff_pr = [0.01,100.0, False]

    def init_stellar_radius(self) :

        self.stellar_mass_radius = False
        self.stellar_radius_parameter_index = None
        self.stellar_radius      = 1.0
        self.stellar_radius_err  = [0.0,0.0]
        self.stellar_radius_use  = False
        self.stellar_radius_str  = r'Stellar radius'
        self.stellar_radius_bounds  = [0.01,100.0]
        self.stellar_radius_norm_pr = [1.0,0.2, False]
        self.stellar_radius_jeff_pr = [0.01,100.0, False]       
        
    def init_stellar_rho(self) :

        self.stellar_rho = 1000.0
        self.stellar_rho_err  = [0.0,0.0]
        self.stellar_rho_use  = False
        self.stellar_rho_str  = r'$\rho_{\rm \star}$ [kg/m^3]'
        self.stellar_rho_bounds  = [100.0,5000.0]
        self.stellar_rho_norm_pr = [1000.0,100.0, False]
        self.stellar_rho_jeff_pr = [100.0,5000.0, False]      

    def init_omega_dot(self) :

        self.omega_dot       = {k: 0.0 for k in range(9)}
        self.omega_dot_err   = {k: np.array([0.0,0.0]) for k in range(9)}
        self.omega_dot_use   = {k: False for k in range(9)}
        self.omega_dot_str   = {k: r'$\omega_%s dot$ [deg/yr]'%k for k in range(9)}
        # Signed apsidal rates use the same default bounds as Qt Designer.
        self.omega_dot_bounds = {k: np.array([-90.0, 90.0]) for k in range(9)}
        self.omega_dot_norm_pr = {k: np.array([0.0,50.0, False] )for k in range(9)}
        self.omega_dot_jeff_pr = {k: np.array([0.0,360.0, False] )for k in range(9)}


    def init_RV_jitter(self) :

        self.jitt      = {k: 0.0 for k in range(60)}
        self.jitt_err  = {k: np.array([0.0,0.0]) for k in range(60)}
        self.jitt_use  = {k: False for k in range(60)}
        self.jitt_str  = {k: r'RV jitt$_%s$ [m/s]'%str(k+1) for k in range(60)}
        self.jitt_bounds  = {k: np.array([0.0,10000.0] )for k in range(60)}
        self.jitt_norm_pr = {k: np.array([1.0,5.0, False] )for k in range(60)}
        self.jitt_jeff_pr = {k: np.array([1.0,5.0, False] )for k in range(60)}


    def init_RV_offset(self) :

        self.rvoff      = {k: 0.0 for k in range(60)}
        self.rvoff_err  = {k: np.array([0.0,0.0])  for k in range(60)}
        self.rvoff_use  = {k: False for k in range(60)}
        self.rvoff_str  = {k: r'RV off$_%s$ [m/s]'%str(k+1) for k in range(60)}
        self.rvoff_bounds  = {k: np.array([-1000000.0,1000000.0] )for k in range(60)}
        self.rvoff_norm_pr = {k: np.array([0.0,100.0, False] )for k in range(60)}
        self.rvoff_jeff_pr = {k: np.array([0.0,100.0, False] )for k in range(60)}

        self.n_rvdata = 0


    def init_tra_jitter(self) :

        self.tra_jitt      = {k: 0.0 for k in range(60)}
        self.tra_jitt_err  = {k: np.array([0.0,0.0]) for k in range(60)}
        self.tra_jitt_use  = {k: False for k in range(60)}
        self.tra_jitt_str  = {k: r'transit jitt$_%s$'%str(k+1) for k in range(60)}
        self.tra_jitt_bounds  = {k: np.array([0.0,0.003] )for k in range(60)}
        self.tra_jitt_norm_pr = {k: np.array([0.0,0.1, False] )for k in range(60)}
        self.tra_jitt_jeff_pr = {k: np.array([0.0,0.1, False] )for k in range(60)}


    def init_tra_offset(self) :

        self.tra_off      = {k: 0.0 for k in range(60)}
        self.tra_off_err  = {k: np.array([0.0,0.0])  for k in range(60)}
        self.tra_off_use  = {k: False for k in range(60)}
        self.tra_off_str  = {k: r'transit off$_%s$'%str(k+1) for k in range(60)}
        self.tra_off_bounds  = {k: np.array([-0.001,0.001] )for k in range(60)}
        self.tra_off_norm_pr = {k: np.array([1.0,0.1, False] )for k in range(60)}
        self.tra_off_jeff_pr = {k: np.array([1.0,0.1, False] )for k in range(60)}

    def init_tra_dilution(self) :

        self._dilution_parameter_version = 1

        self.tra_dil     = {k: 1.0 for k in range(60)}
        self.tra_dil_err  = {k: np.array([0.0,0.0])  for k in range(60)}
        self.tra_dil_use  = {k: False for k in range(60)}
        self.tra_dil_str  = {k: r'tr. data dilution$_%s$'%str(k+1) for k in range(60)}
        self.tra_dil_bounds  = {k: np.array([0.0,1.0] )for k in range(60)}
        self.tra_dil_norm_pr = {k: np.array([1.0,0.1, False] )for k in range(60)}
        self.tra_dil_jeff_pr = {k: np.array([0.01,1.0, False] )for k in range(60)}

    def init_RV_lintr(self) :

        self.rv_lintr      = 0.0
        self.rv_lintr_err  = [0.0,0.0]
        self.rv_lintr_use  = False
        self.rv_lintr_str  = {k: r'RV lin.tr [m/s/yr]' for k in range(1)}
        self.rv_lintr_bounds  = {k: np.array([-1.0,1.0]) for k in range(1)}
        self.rv_lintr_norm_pr = {k: np.array([0,0.001, False]) for k in range(1)}
        self.rv_lintr_jeff_pr = {k: np.array([0,0.001, False]) for k in range(1)}


    def init_RV_quadtr(self) :

        self.rv_quadtr      = 0.0
        self.rv_quadtr_err  = [0.0,0.0]
        self.rv_quadtr_use  = False
        self.rv_quadtr_str  = {k: r'RV quad.tr [m/s/yr]' for k in range(1)}
        self.rv_quadtr_bounds  = {k: np.array([-1.0,1.0]) for k in range(1)}
        self.rv_quadtr_norm_pr = {k: np.array([0,0.001, False]) for k in range(1)}
        self.rv_quadtr_jeff_pr = {k: np.array([0,0.001, False]) for k in range(1)}


    def init_tra_lintr(self) :

        self.tra_lintr      = {k: 0.0 for k in range(60)}
        self.tra_lintr_err  = {k: np.array([0.0,0.0])  for k in range(60)}
        self.tra_lintr_use  = {k: False for k in range(60)}
        self.tra_lintr_str  = {k: r'tra lin.tr$_%s$'%str(k+1) for k in range(60)}
        self.tra_lintr_bounds  = {k: np.array([-1.0,1.0]) for k in range(60)}
        self.tra_lintr_norm_pr = {k: np.array([0,0.001, False]) for k in range(60)}
        self.tra_lintr_jeff_pr = {k: np.array([-0.001,0.001, False]) for k in range(60)}


    def init_tra_quadtr(self) :

        self.tra_quadtr      = {k: 0.0 for k in range(60)}
        self.tra_quadtr_err  = {k: np.array([0.0,0.0])  for k in range(60)}
        self.tra_quadtr_use  = {k: False for k in range(60)}
        self.tra_quadtr_str  = {k: r'tra quad.tr$_%s$'%str(k+1) for k in range(60)}
        self.tra_quadtr_bounds  = {k: np.array([-1.0,1.0]) for k in range(60)}
        self.tra_quadtr_norm_pr = {k: np.array([0,0.001, False]) for k in range(60)}
        self.tra_quadtr_jeff_pr = {k: np.array([-0.001,0.001, False]) for k in range(60)}

 
    def init_TTVs(self):

        # Static

        self.tra_ttv      = {k: [] for k in range(10)}
        self.tra_ttv_err  = {k: [] for k in range(10)}
        self.tra_ttv_use  = {k: [] for k in range(10)}
        self.tra_ttv_str  = {k: [] for k in range(10)}
        self.tra_ttv_bounds  = {k: [] for k in range(10)}
        self.tra_ttv_norm_pr = {k: [] for k in range(10)}
        self.tra_ttv_jeff_pr = {k: [] for k in range(10)}

        # Dynamic
        
        self.epoch_ttv = 2458000.0
        self.epoch_ttv_end = 2459000.0
        self.ttv_dt = 0.02
        self.ttv_times = [self.epoch_ttv,self.ttv_dt,self.epoch_ttv_end] 

        self.epoch_ast = 2458000.0
        self.epoch_ast_end = 2459000.0
        self.ast_dt = 0.02
        self.ast_times = [self.epoch_ttv,self.ttv_dt,self.epoch_ttv_end] 
    
    def init_TTV_set(self):
        
        if len(self.transit_results) <=1:
            print("No transit results stored!")
            return
        
       # for i in range(self.npl):

        for i in range(9):
            if not bool(self.use_planet[i]):
                continue

            tran_times = get_transit_times(self.transit_results, self.P[i], self.t0[i], precise = True)
            
            self.tra_ttv[i] = tran_times[1]
            self.tra_ttv_err[i]  = {k: np.array([0.0,0.0])  for k in range(len(tran_times[1]))}            
            self.tra_ttv_use[i]  = {k: True for k in range(len(tran_times[1]))} 
            self.tra_ttv_str[i]  = {k: r't$_%s$ [bjd]'%str(tran_times[0][k])  for k in range(len(tran_times[1]))}
            self.tra_ttv_bounds[i]  = {k: np.array([tran_times[1][k]-0.2,tran_times[1][k]+0.2])  for k in range(len(tran_times[1]))} 
            self.tra_ttv_norm_pr[i] = {k: np.array([tran_times[1][k],0.1, False])  for k in range(len(tran_times[1]))} 
            self.tra_ttv_jeff_pr[i] = {k: np.array([tran_times[1][k]-0.1,tran_times[1][k]+0.1, False])  for k in range(len(tran_times[1]))}        

        self.get_TTVs[0] = True


                
 
    def init_St_params(self):


        self.st_mass = 1.0        
        self.st_mass_err = 0.0

        self.st_radius = 1.0
        self.st_radius_err = 0.0



        self.stellar_luminosity = 1.0
        self.stellar_luminosity_err = 0.0

        self.stellar_Teff = 5777.0
        self.stellar_Teff_err = 0.0

        self.stellar_vsini = 2.0
        self.stellar_vsini_err = 0.0

        self.stellar_rotation = 25.0
        self.stellar_rotation_err = 0.0


    def init_GP(self):

        self.doGP = False
        self.get_GP_lnl = True
        self.gps=[]

        self.GP_rot_params = [1.0,10.0,15.0,1.0]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_rot_err = [0.0,0.0,0.0,0.0]
        self.GP_rot_use = [False,False,False,False]
        self.GP_rot_str = [r'RV GP$_{\rm Rot.}$ Amp.', r'RV GP$_{\rm Rot.}$ timescale', r'RV GP$_{\rm Rot.}$ Period', r'RV GP$_{\rm Rot.}$ fact.']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_rot_bounds  = {k: np.array([0.0,100000.0]) for k in range(len(self.GP_rot_params))}
        self.GP_rot_norm_pr = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_rot_params))}
        self.GP_rot_jeff_pr = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_rot_params))}

        self.GP_sho_params     = [100.0,1.0,0.05]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_sho_err = [0.0,0.0,0.0]
        self.GP_sho_use = [False,False,False]
        self.GP_sho_str = [r'RV GP$_{\rm SHO}$ $S$', r'RV GP$_{\rm SHO}$ $Q$', r'RV GP$_{\rm SHO}$ $\omega$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_sho_bounds     = {k: np.array([0.0,100000.0]) for k in range(len(self.GP_sho_params))}
        self.GP_sho_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_sho_params))}
        self.GP_sho_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_sho_params))}

        self.GP_mat_params     = [1.0,1.0,0.001]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_mat_err = [0.0,0.0,0.0]
        self.GP_mat_use = [False,False,False]
        self.GP_mat_str = [r'RV GP$_{\rm mat 3/2}$ $\sigma$', r'RV GP$_{\rm mat 3/2}$ $\rho$', r'RV GP$_{\rm mat 3/2}$ $eps$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_mat_bounds     = {k: np.array([0.0,10.0]) for k in range(len(self.GP_mat_params))}
        self.GP_mat_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_mat_params))}
        self.GP_mat_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_mat_params))}

        self.GP_drw_params     = [1.0,1.0]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_drw_err = [0.0,0.0]
        self.GP_drw_use = [False,False]
        self.GP_drw_str = [r'RV GP$_{\rm DRW}$ $a$', r'RV GP$_{\rm DRW}$ $c$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_drw_bounds     = {k: np.array([0.0,10.0]) for k in range(len(self.GP_drw_params))}
        self.GP_drw_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_drw_params))}
        self.GP_drw_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_drw_params))}

        self.GP_double_sho_params     = [1.5,3.45,1.3,1.05,0.5, 999]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_double_sho_err = [0.0,0.0,0.0,0.0,0.0,0.0]
        self.GP_double_sho_use = [False,False,False,False,False,False]
        self.GP_double_sho_str = [r'RV GP$_{\rm dSHO}$ $\sigma$', r'RV GP$_{\rm dSHO}$ $P$', r'RV GP$_{\rm dSHO}$ $Q0$', r'RV GP$_{\rm dSHO}$ $dQ$', r'RV GP$_{\rm dSHO}$ $f$', r'RV GP$_{\rm dSHO}$ $dummy$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_double_sho_bounds     = {k: np.array([0.0,100000.0]) for k in range(len(self.GP_double_sho_params))}
        self.GP_double_sho_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_double_sho_params))}
        self.GP_double_sho_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.GP_double_sho_params))}

        self.gp_model_curve = {k: 0.0 for k in range(60)}
        self.gp_model_data  = {k: 0.0 for k in range(60)}

        self.gp_kernels = ['SHOKernel','RotKernel','Matern32','dSHOKernel','RealTerm']
        self.gp_kernel = self.gp_kernels[0]


    def init_transit_GP(self):

        self.tra_doGP = False
        self.tra_gps=[]
        self.tra_GP_rot_params = [1.0,10.0,15.0,1.0]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_rot_err = [0.0,0.0,0.0,0.0]
        self.tra_GP_rot_use = [False,False,False,False]
        self.tra_GP_rot_str = [r'Transit GP$_{\rm Rot.}$ Amp.', r'Transit GP$_{\rm Rot.}$ timescale', r'Transit GP$_{\rm Rot.}$ Period', r'Transit GP$_{\rm Rot.}$ fact.']#we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_rot_bounds  = {k: np.array([0.0,100000.0]) for k in range(len(self.tra_GP_rot_params))}
        self.tra_GP_rot_norm_pr = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_rot_params))}
        self.tra_GP_rot_jeff_pr = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_rot_params))}

        self.tra_GP_sho_params     = [100.0,1.0,0.05]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_sho_err = [0.0,0.0,0.0]
        self.tra_GP_sho_use = [False,False,False]
        self.tra_GP_sho_str = [r'Transit GP$_{\rm SHO}$ $S$', r'Transit GP$_{\rm SHO}$ $Q$', r'Transit GP$_{\rm SHO}$ $\omega$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_sho_bounds     = {k: np.array([0.0,100000.0]) for k in range(len(self.tra_GP_sho_params))}
        self.tra_GP_sho_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_sho_params))}
        self.tra_GP_sho_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_sho_params))}

        self.tra_GP_mat_params     = [1.0,1.0,0.001]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_mat_err = [0.0,0.0,0.0]
        self.tra_GP_mat_use = [False,False,False]
        self.tra_GP_mat_str = [r'Transit GP$_{\rm mat 3/2}$ $\sigma$', r'Transit GP$_{\rm mat 3/2}$ $\rho$', r'Transit GP$_{\rm mat 3/2}$ $eps$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_mat_bounds     = {k: np.array([0.0,10.0]) for k in range(len(self.tra_GP_mat_params))}
        self.tra_GP_mat_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_mat_params))}
        self.tra_GP_mat_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_mat_params))}

        self.tra_GP_drw_params     = [1.0,1.0]# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.GP_drw_err = [0.0,0.0]
        self.tra_GP_drw_use = [False,False]
        self.tra_GP_drw_str = [r'Transit GP$_{\rm DRW}$ $a$', r'Transit GP$_{\rm DRW}$ $c$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_drw_bounds     = {k: np.array([0.0,10.0]) for k in range(len(self.tra_GP_drw_params))}
        self.tra_GP_drw_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_drw_params))}
        self.tra_GP_drw_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_drw_params))}

        self.tra_GP_double_sho_params     = [1.5,3.45,1.3,1.05,0.5, 999]#  we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_double_sho_err = [0.0,0.0,0.0,0.0,0.0,0.0]
        self.tra_GP_double_sho_use = [False,False,False,False,False,False]
        self.tra_GP_double_sho_str = [r'Transit GP$_{\rm dSHO}$ $\sigma$', r'Transit GP$_{\rm dSHO}$ $P$', r'Transit GP$_{\rm dSHO}$ $Q0$', r'Transit GP$_{\rm dSHO}$ $dQ$', r'Transit GP$_{\rm dSHO}$ $f$', r'Transit GP$_{\rm dSHO}$ $dummy$']# we always want to have this attribute, but we only use it if we call GP, and then we update it anyway
        self.tra_GP_double_sho_bounds     = {k: np.array([0.0,100000.0]) for k in range(len(self.tra_GP_double_sho_params))}
        self.tra_GP_double_sho_norm_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_double_sho_params))}
        self.tra_GP_double_sho_jeff_pr    = {k: np.array([0.0,10.0, False]) for k in range(len(self.tra_GP_double_sho_params))}

        self.tra_gp_model_curve = {k: 0.0 for k in range(60)}
        self.tra_gp_model_data  = {k: 0.0 for k in range(60)}

        self.tra_gp_kernels = ['SHOKernel','RotKernel','Matern32','dSHOKernel','RealTerm']
        self.tra_gp_kernel = self.gp_kernels[0]


    def init_transit_params(self):
 

        self.tr_params = batman.TransitParams()       #object to store transit parameters

        # WASP 6
        self.tr_params.t0  = 0.0  #time of inferior conjunction
        self.tr_params.per = 3.36    #orbital period
        self.tr_params.ecc = 0.0
        self.tr_params.w   = 90.0   #longitude of periastron (in degrees)
        self.tr_params.rp  = 0.15   #planet radius (in units of stellar radii)
        self.tr_params.inc = 90. #orbital inclination (in degrees)
        self.tr_params.a   = 15.0  #semi-major axis (in units of stellar radii)
 
        self.tr_params.limb_dark = "quadratic"      #limb darkening model
        self.tr_params.u =  [0.1, 0.3 ]

        # ld_options = ["uniform", "linear", "quadratic", "nonlinear"]
        #ld_coefficients = [[], [0.3], [0.1, 0.3], [0.5, 0.1, 0.1, -0.1]]

        self.tr_params_use = [False, False,False,False,False,False,False]

        self.transit_results = [0.0,0.0,0.0]
        self.tra_model_fact = 10

    def init_sciPy_minimizer(self):

       # self.SciPy_min = ['Nelder-Mead','Powell','CG','BFGS','Newton-CG','L-BFGS-B', 'TNC','COBYLA','SLSQP','dogleg','trust-ncg']
        self.SciPy_min = ['Nelder-Mead','Powell','CG','BFGS','Newton-CG','L-BFGS-B', 'TNC','SLSQP']

        from fortran_optimizer_options import ensure_options
        ensure_options(self)
        self.Fortran_min_use_1 = 'LM'
        self.Fortran_min_N_use_1 = 1
        self.Fortran_min_use_2 = 'Nelder-Mead'
        self.Fortran_min_N_use_2 = 1

        self.SciPy_min_use_1 = self.SciPy_min[6]
        self.SciPy_auto_scale = False
        self.SciPy_estimate_errors = False
        self.Simplex_auto = False
        self.TNC_relative_eps = True
        self.TNC_eps_percent = .01
        self.SciPy_min_N_use_1 = 1

        self.SciPy_min_use_2 = self.SciPy_min[0]
        self.SciPy_min_N_use_2 = 1


        self.Simplex_opt    = {'disp': True, 'maxiter': None, 'return_all': False, 'maxfev': None, 'xatol': 0.0001, 'fatol': 0.0001,'adaptive':True}
        self.Powell_opt     = {'disp': True, 'return_all': False, 'maxiter': None, 'direc': None,  'maxfev': None, 'xtol': 0.0001, 'ftol': 0.0001}
        self.CG_opt         = {'disp': True, 'gtol': 1e-05, 'eps': 1.4901161193847656e-08, 'return_all': False, 'maxiter': None, 'norm': np.inf}
        self.BFGS_opt       = {'disp': True, 'gtol': 1e-05, 'eps': 1.4901161193847656e-08, 'return_all': False, 'maxiter': None, 'norm': np.inf}
        self.Newton_cg_opt  = {'disp': True, 'xtol': 1e-05, 'eps': 1.4901161193847656e-08, 'return_all': False, 'maxiter': None}
        self.L_BFGS_B_opt   = {'disp': True,  'maxcor': 10, 'ftol': 2.220446049250313e-09, 'gtol': 1e-05, 'eps': 1e-08, 'maxfun': 15000, 'maxiter': 15000, 'iprint': -1, 'maxls': 20}
        self.TNC_opt        = {'disp': True, 'eps': 1e-08, 'scale': None, 'offset': None, 'mesg_num': None, 'maxCGit': -1, 'maxfun': None, 'eta': -1, 'stepmx': 0, 'accuracy': 0, 'minfev': 0, 'ftol': -1, 'xtol': -1, 'gtol': -1, 'rescale': -1 }
        #self.COBYLA_opt     = {'disp': True, 'rhobeg': 1.0, 'maxiter': 1000, 'catol': 0.0002 }
        self.SLSQP_opt      = {'disp': True, 'maxiter': 100,  'eps': 1.4901161193847656e-08, 'ftol': 1e-06, 'iprint': 1}
       # self.dogleg_opt    = {'disp': True, 'max_trust_radius': 100,  'eta': 1.4901161193847656e-08, 'gtol': 1e-06 }


   # def init_GLS(self):

   #     self.RV_gls_power        = {'power': [], 'base': [] }
   #     self.RV_gls_o_c_power    = {'power': [], 'base': [] }

    def init_pl_arb(self):

        self.arb_st_mass = 1.0
        self.npl_arb = 0
        self.pl_arb_use    = {k: False for k in range(9)}

        #### RV #####
        self.K_arb    = {k: 50.0 for k in range(9)}
        self.P_arb    = {k: 300.0 + 50*k for k in range(9)}
        self.e_arb    = {k: 0.0  for k in range(9)}
        self.w_arb    = {k: 0.0 for k in range(9)}
        self.M0_arb   = {k: 0.0 for k in range(9)}
        self.i_arb    = {k: 90.0 for k in range(9)}
        self.Node_arb = {k: 0.0 for k in range(9)}
        self.mass_arb    = {k: 50.0 for k in range(9)}
        self.a_arb    = {k: 300.0 + 50*k for k in range(9)}
        self.pl_arb_use    = {k: False for k in range(9)}
        self.pl_arb_test = False


    def init_orb_evol_arb(self):

        self.evol_T_arb = {k: [] for k in range(9)}
        self.evol_a_arb = {k: [] for k in range(9)}
        self.evol_e_arb = {k: [] for k in range(9)}
        self.evol_p_arb = {k: [] for k in range(9)}
        self.evol_M_arb = {k: [] for k in range(9)}
        self.evol_Per_arb = {k: [] for k in range(9)}
        self.evol_T_energy_arb   = 0
        self.evol_energy_arb   = 0
        #self.evol_momentum_arb = 0
        self.evol_momentum_arb = {'lx': [], 'ly': [], 'lz': []}

    def init_orb_evol(self):

        self.evol_T  = {k: [] for k in range(9)}
        self.evol_a  = {k: [] for k in range(9)}
        self.evol_e  = {k: [] for k in range(9)}
        self.evol_p  = {k: [] for k in range(9)}
        self.evol_M  = {k: [] for k in range(9)}
        self.evol_i  = {k: [] for k in range(9)}
        self.evol_Om = {k: [] for k in range(9)}
        self.evol_Per = {k: [] for k in range(9)}
        self.evol_T_energy   = 0
        self.evol_energy   = 0
        #self.evol_momentum = 0
        self.evol_momentum = {'lx': [], 'ly': [], 'lz': []}
        self.GR_step = 1000


    def init_mcmc_par(self):
        self.gaussian_ball = 0.0001
        self.nwalkers_fact = 10
        self.mcmc_nwalkers = 100

        self.percentile_level = 68.3

        self.mcmc_burning_ph = 100
        self.mcmc_ph = 1000
        self.mcmc_threads= 1
        self.mcmc_fileoutput=False
        self.mcmc_save_means=False
        self.mcmc_save_median=False
        self.mcmc_save_mode=False
        self.mcmc_save_maxlnL=False
        self.mcmc_save_sampler=True
        self.mcmc_sampler=[]


        self.mcmc_mad = False
        self.mcmc_AMD_stab   = False
        self.mcmc_Nbody_stab = False

        self.mcmc_sample_file = 'mcmc_samples'
        self.mcmc_corner_plot_file = 'cornerplot.pdf'
        self.mcmc_stat = {"mean": [],"median": [],"mode": [],"best": [],"MAD":[]}


    def init_nest_par(self):
        #self.gaussian_ball = 0.0001
        self.live_points_fact = 4
        self.ns_nlive = 1000
        self.nest_percentile_level = 68.3

        self.ns_samp_method_opt = ['rwalk','slice','unif','rstagger','rslice','hslice']
        self.ns_samp_method = self.ns_samp_method_opt[0]
        
        self.ns_samp_bound_opt = ['multi','single','balls','rslice','cubes','none']
        self.ns_samp_bound = self.ns_samp_bound_opt[0]
        self.ns_pfrac = 1.0

        self.ns_threads=1
        self.Dynamic_nest = False
        self.std_output=False
        self.stop_crit = 0.1
        self.ns_fileoutput=False
        self.ns_save_means=False
        self.ns_save_median=False
        self.ns_save_mode=False
        self.ns_save_maxlnL=False
        self.ns_save_sampler=True
        self.ns_sampler=[]
        
        self.ns_use_stop = True
        self.ns_maxiter = {0:False, 1:10000000}
        self.ns_maxcall = {0:False, 1:10000000}

        self.nest_mad = False
        self.NS_AMD_stab   = False
        self.NS_Nbody_stab = False
        self.nest_weighted = True

        self.nest_sample_file = 'nest_samp_samples'
        self.nest_corner_plot_file = 'nest_samp_cornerplot.pdf'
        self.nest_stat = {"mean": [],"median": [],"mode": [],"best": [],"MAD":[]}


    def init_dynfit_settings(self):
        self.mixed_fit = {0: [False], 1:[1,1,1,1,1,1,1,1,1]}
        self.fitting_method = 'None'
        self.time_step_model = 10.0
        self.dyn_model_accuracy = 1000.0
        self.dyn_model_to_kill = 20.0
        self.kep_model_to_kill = 10.0
        self.master_timeout = 20.0 #86400.0
        self.use_evolution_timeout = True
        self.evolution_timeout = 1000.0


    def update_epoch(self,epoch):
        self.epoch=epoch
        return


    def calc_hkl(self):

        for i in range(9):
            self.e_sinw[i] = self.e[i]*np.sin(np.radians(self.w[i]))
            self.e_cosw[i] = self.e[i]*np.cos(np.radians(self.w[i]))
            self.lamb[i]   = (self.w[i] + self.M0[i])%360.0


    def calc_ewm(self):

        for i in range(9):
            self.e[i]   = np.sqrt(self.e_sinw[i]**2 + self.e_cosw[i]**2)
            self.w[i]   = np.degrees(np.arctan2(np.radians(self.e_sinw[i]),np.radians(self.e_cosw[i])))
            self.M0[i]  = (self.lamb[i] - self.w[i])%360.0

 
 

############################ RV datasets ##########################################
    def add_rv_dataset(self, name, path, rv_idset = 0):
 
 
        rv_JD, rv_data, rv_data_sig = np.genfromtxt(
            str(path), unpack=True, usecols=(0, 1, 2), ndmin=2)

        rv_data_set = np.array([rv_JD,rv_data,rv_data_sig,np.array([rv_idset]*len(rv_JD)),name,path],dtype=object)
 
        ####### for now ###########
        self.rv_data_sets[rv_idset] =  rv_data_set
        self.rv_data_sets_init[rv_idset] = dill.copy(self.rv_data_sets[rv_idset])


        self.ndset = len([x for x in range(60) if len(self.rv_data_sets[x]) != 0])

        self.n_rvdata = sum([len(self.rv_data_sets[x][0]) for x in range(60) if len(self.rv_data_sets[x]) != 0])

        from model_epoch import initialize_import_epoch
        initialize_import_epoch(self)

        return


    def _clear_rv_results(self):
        """Clear cached RV outputs for a session with no RV observations."""
        self.flag = 0
        self.model_saved = False
        self.fit_performed = False
        self.stat_saved = False
        self.fitting_method = 'None'
        self.loglik = -np.inf
        self.rms = self.chi2 = self.reduced_chi2 = np.nan
        for result in (self.rvmod, self.fit_results):
            for name in ('jd', 'rvs', 'rv_err', 'o_c', 'model_rvs', 'model_jd', 'model'):
                setattr(result, name, np.array([], dtype=float))
            from native_model_results import clear_transit_models
            clear_transit_models(result)
            result.idset = np.array([], dtype=int)
            result.rv_model = RvModelWrap(result.jd, result.rvs, result.rv_err, result.o_c)
            result.fit = np.empty((0, 2 + self.npl))
            result.model_data = np.empty((6 + self.npl, 0))
            result.res = None
            result.res_dict.clear()
            result.arguments = None
            result.ndset = result.ndata = result.Ndata = result.mfit = result.dof = 0
            result.stat_array_saved = None
            result.loglik = -np.inf
            result.rms = result.wrms = result.chi2 = result.reduced_chi2 = np.nan
        self.ph_data = {k: [] for k in range(9)}
        self.ph_model = {k: [] for k in range(9)}
        self.gp_model_data = [np.array([]) for _ in range(3)]
        self.gp_model_curve = [np.array([]) for _ in range(3)]

    def remove_rv_dataset(self, rv_idset):

        self.rv_data_sets[rv_idset]      = []
        self.rv_data_sets_init[rv_idset] = []
        for prefix, bounds, normal in (('rvoff',[-1e6,1e6],[0.,100.,False]),
                                       ('jitt',[0.,10000.],[1.,5.,False])):
            getattr(self,prefix)[rv_idset]=0.
            getattr(self,prefix+'_use')[rv_idset]=False
            getattr(self,prefix+'_err')[rv_idset]=np.zeros(2)
            getattr(self,prefix+'_bounds')[rv_idset]=np.array(bounds)
            getattr(self,prefix+'_norm_pr')[rv_idset]=np.array(normal)
            getattr(self,prefix+'_jeff_pr')[rv_idset]=np.array(normal)

        self.ndset = len([x for x in range(60) if len(self.rv_data_sets[x]) != 0])
        self.n_rvdata = sum([len(self.rv_data_sets[x][0]) for x in range(60) if len(self.rv_data_sets[x]) != 0])

        self.model_saved = False
        if self.n_rvdata == 0:
            self._clear_rv_results()
        return

############################ activity datasets ##########################################
    def add_act_dataset(self, name, path, act_idset = 0):


        try:
 
            act_JD_, act_data_, act_data_sig_ = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(0, 1, 2))
 
            if len(act_JD_) != len(act_data_) != len(act_data_sig_):
                print("Something is wrong with your activity data file! Please provide a valid activity data file that contains: BJD  y  sigma_y")
                return
            act_JD        = act_JD_[      np.isfinite(act_JD_) & np.isfinite(act_data_) & np.isfinite(act_data_sig_)]
            act_data      = act_data_[    np.isfinite(act_JD_) & np.isfinite(act_data_) & np.isfinite(act_data_sig_)]
            act_data_sig  = act_data_sig_[np.isfinite(act_JD_) & np.isfinite(act_data_) & np.isfinite(act_data_sig_)]

            if len(act_JD) == 0:
                print("Something is wrong with your activity data file! Perhaps some not all entries are numeric? Please provide a valid activity data file that contains: BJD  y  sigma_y")
                return
        except:
            print("Something is wrong with your activity data file! Please provide a valid activity data file that contains: BJD  y  sigma_y")
            return

        act_data_o_c = act_data            
        act_file_name = file_from_path(path)

        act_data_set = np.array([act_JD,act_data,act_data_sig,act_data_o_c,act_data_o_c,act_data,act_data_sig,act_data_o_c, 1.0, act_file_name],dtype=object)
 
        self.act_data_sets[act_idset]      = act_data_set
        self.act_data_sets_init[act_idset] = dill.copy(self.act_data_sets[act_idset])
 
        return


    def remove_act_dataset(self, act_idset):

        if hasattr(self, "activity_gp"):
            self.activity_gp.pop(act_idset, None)
        if hasattr(self, 'magnetic_cycle'):
            self.magnetic_cycle['indicators'].pop(act_idset, None)
        self.act_data_sets[act_idset] = []
        self.act_data_sets_init[act_idset] = []

        return


    ############################ TTV datasets ##########################################
    def add_ttv_dataset(self, name, path, ttv_idset=0, planet=0, use=False, stellar_density=None, Rpl_Rst=None):

        try:
            # Read the mandatory columns:
            #
            # col 0: transit number N
            # col 1: mid-transit time t0 [BJD]
            # col 2: uncertainty on t0 [d]
            #
            ttv_N_, ttv_data_, ttv_data_sig_ = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(0, 1, 2))

            # Force scalar inputs to arrays. This prevents problems when the file
            # contains only one transit.
            ttv_N_        = np.atleast_1d(ttv_N_)
            ttv_data_     = np.atleast_1d(ttv_data_)
            ttv_data_sig_ = np.atleast_1d(ttv_data_sig_)

            if not (len(ttv_N_) == len(ttv_data_) == len(ttv_data_sig_)):
                print("Something is wrong with your ttv data file! Please provide a ttv data file that contains: N  t_N  sigma_t_N")
                return

            finite_mask = (np.isfinite(ttv_N_) &
                           np.isfinite(ttv_data_) &
                           np.isfinite(ttv_data_sig_))

            ttv_N        = ttv_N_[finite_mask]
            ttv_data     = ttv_data_[finite_mask]
            ttv_data_sig = ttv_data_sig_[finite_mask]

            if len(ttv_N) == 0:
                print("Something is wrong with your ttv data file! Perhaps not all entries are numeric? Please provide a ttv data file that contains: N  t_N  sigma_t_N")
                return

            # Default TDV/depth arrays for the old 3-column format.
            # These are filtered with the same finite_mask as the TTV data.
            tdv_depth_     = np.ones(len(ttv_N_))
            tdv_depth_sig_ = np.zeros(len(ttv_N_))
            tdv_dur_       = np.zeros(len(ttv_N_))
            tdv_dur_sig_   = np.zeros(len(ttv_N_))

            has_tdv_depth = False
            has_tdv_dur   = False

            # Try to read optional columns:
            #
            # col 3: transit depth
            # col 4: uncertainty on transit depth
            # col 5: transit duration [d]
            # col 6: uncertainty on transit duration [d]
            #
            # If these columns are absent, keep zeros and flags False.
            try:
                tdv_depth_tmp, tdv_depth_sig_tmp = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(3, 4))

                tdv_depth_tmp     = np.atleast_1d(tdv_depth_tmp)
                tdv_depth_sig_tmp = np.atleast_1d(tdv_depth_sig_tmp)

                if len(tdv_depth_tmp) == len(ttv_N_) and len(tdv_depth_sig_tmp) == len(ttv_N_):
                    depth_mask = np.isfinite(tdv_depth_tmp) & np.isfinite(tdv_depth_sig_tmp)

                    if np.any(depth_mask & finite_mask):
                        tdv_depth_     = tdv_depth_tmp
                        tdv_depth_sig_ = tdv_depth_sig_tmp
                        has_tdv_depth  = True

            except:
                pass

            try:
                tdv_dur_tmp, tdv_dur_sig_tmp = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(5, 6))

                tdv_dur_tmp     = np.atleast_1d(tdv_dur_tmp)
                tdv_dur_sig_tmp = np.atleast_1d(tdv_dur_sig_tmp)

                if len(tdv_dur_tmp) == len(ttv_N_) and len(tdv_dur_sig_tmp) == len(ttv_N_):
                    dur_mask = np.isfinite(tdv_dur_tmp) & np.isfinite(tdv_dur_sig_tmp)

                    if np.any(dur_mask & finite_mask):
                        tdv_dur_     = tdv_dur_tmp
                        tdv_dur_sig_ = tdv_dur_sig_tmp
                        has_tdv_dur  = True

            except:
                pass

            # Apply the same finite TTV mask to the optional arrays.
            tdv_depth     = tdv_depth_[finite_mask]
            tdv_depth_sig = tdv_depth_sig_[finite_mask]
            tdv_dur       = tdv_dur_[finite_mask]
            tdv_dur_sig   = tdv_dur_sig_[finite_mask]

            # Keep partially missing optional columns; likelihoods mask each
            # observable independently without discarding valid transit times.
            if has_tdv_depth:
                good_depth = np.isfinite(tdv_depth) & np.isfinite(tdv_depth_sig) & (tdv_depth_sig > 0.)
                if not np.any(good_depth):
                    has_tdv_depth = False
                    tdv_depth[:] = 1.0
                    tdv_depth_sig[:] = 0.1

            if has_tdv_dur:
                good_dur = np.isfinite(tdv_dur) & np.isfinite(tdv_dur_sig) & (tdv_dur_sig > 0.)
                if not np.any(good_dur):
                    has_tdv_dur = False
                    tdv_dur[:] = 0.0
                    tdv_dur_sig[:] = 0.1

        except:
            print("Something is wrong with your ttv data file! Please provide a ttv data file that contains: N  t_N  sigma_t_N")
            return

        ttv_file_name = file_from_path(path)

        if stellar_density is None:
            stellar_density = np.nan
        else:
            stellar_density = float(stellar_density)

        if Rpl_Rst is None:
            Rpl_Rst = np.nan
        else:
            Rpl_Rst = float(Rpl_Rst)

        ttv_file_name = file_from_path(path)

        # Backward-compatible structure:
        #
        # Old entries are preserved:
        #   [0] = ttv_N
        #   [1] = ttv_data
        #   [2] = ttv_data_sig
        #   [3] = planet
        #   [4] = use
        #   [5] = ttv_file_name
        #
        # TDV/depth entries:
        #   [6]  = transit depth
        #   [7]  = sigma transit depth
        #   [8]  = transit duration
        #   [9]  = sigma transit duration
        #   [10] = has_tdv_depth
        #   [11] = has_tdv_dur
        #
        # New system/planet metadata:
        #   [12] = stellar_density
        #   [13] = aR
        #
        ttv_data_set = np.array([ttv_N, ttv_data, ttv_data_sig,
                                 planet, use, ttv_file_name,
                                 tdv_depth, tdv_depth_sig,
                                 tdv_dur, tdv_dur_sig,
                                 stellar_density, Rpl_Rst, 
                                 has_tdv_depth, has_tdv_dur], dtype=object)

        self.ttv_data_sets[ttv_idset] = ttv_data_set

        return

############################ TTV datasets ##########################################
    def add_ttv_dataset2(self, name, path, ttv_idset = 0, planet = 0, use = False):


        try:
            ttv_N_, ttv_data_, ttv_data_sig_ = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(0, 1, 2))

            if len(ttv_N_) != len(ttv_data_) != len(ttv_data_sig_):
                print("Something is wrong with your ttv data file! Please provide a ttv data file that contains: N  t_N  sigma_t_N")
                return

            ttv_N         = ttv_N_[       np.isfinite(ttv_N_) & np.isfinite(ttv_data_) & np.isfinite(ttv_data_sig_)]
            ttv_data      = ttv_data_[    np.isfinite(ttv_N_) & np.isfinite(ttv_data_) & np.isfinite(ttv_data_sig_)]
            ttv_data_sig  = ttv_data_sig_[np.isfinite(ttv_N_) & np.isfinite(ttv_data_) & np.isfinite(ttv_data_sig_)]

            if len(ttv_N) == 0:
                print("Something is wrong with your ttv data file! Perhaps some not all entries are numeric? Please provide a ttv data file that contains: N  t_N  sigma_t_N")
                return
        except:
            print("Something is wrong with your ttv data file! Please provide a ttv data file that contains: N  t_N  sigma_t_N")
            return

        ttv_file_name = file_from_path(path)
        ttv_data_set = np.array([ttv_N,ttv_data,ttv_data_sig,planet,use,ttv_file_name],dtype=object)

        self.ttv_data_sets[ttv_idset] = ttv_data_set
        return


    def remove_ttv_dataset(self, ttv_idset):
        self.ttv_data_sets[ttv_idset] = []
        return

############################ Ast datasets ##########################################
    def add_ast_dataset(self, name, path, ast_idset=0, planet=1, use=False):
        """Import relative companion positions while preserving legacy slot fields."""
        from relative_astrometry import load_dataset, metadata
        try:
            dataset = load_dataset(path, planet=planet, use=use)
        except (OSError, ValueError) as error:
            print('Invalid relative astrometry data: %s' % error)
            return
        if not 0 <= ast_idset < 10:
            raise ValueError('Relative astrometry dataset slot must be 0 through 9.')
        self.ast_data_sets[ast_idset] = dataset
        parallax = metadata(dataset).get('parallax_mas')
        if parallax is not None:
            self.relative_astrometry_parallax = parallax


    def remove_ast_dataset(self, ast_idset):
        self.ast_data_sets[ast_idset] = []
        return




############################ Ast datasets Hipp ##########################################
    def add_ast_dataset_hipp(self, name, path, ast_idset = 0, planet = 0, use = True):
 
# [np.arange(0,len(A8)),frac,A5,A3,A4,A8,A9])

        def read_header_lines(file_path):
            """
            Extract all lines starting with '#' from a file.

            Args:
                file_path (str): Path to the file.

            Returns:
                list: A list of strings containing the header lines.
            """
            header_lines = []
            with open(file_path, 'r') as file:
                for line in file:
                    if line.strip().startswith("#"):
                        header_lines.append(line.strip("#").strip())  # Remove '#' and extra whitespace
            return header_lines



        def parse_hipparcos_data(lines):
            """
            Parses the Hipparcos data lines and returns a structured dictionary
            containing all relevant blocks of headers and values.

            Args:
                lines (list): List of strings containing headers and data rows.

            Returns:
                dict: Dictionary mapping all headers to their corresponding values.
            """
            combined_data = {}  # Final dictionary to store all parsed data
            headers = []
            values = []

            for line in lines:
                if line.strip() == '':
                    # End of a block, process it
                    if headers and values:
                        block_dict = dict(zip(headers, values))
                        combined_data.update(block_dict)
                    headers, values = [], []  # Reset for the next block
                    continue

                # Split the line into parts
                parts = line.split()
                
                # Check if the line is data (numeric or "---") or headers
                if all(x.replace('.', '', 1).replace('-', '', 1).isdigit() or x == "---" for x in parts):
                    values = [float(x) if x.replace('.', '', 1).replace('-', '', 1).isdigit() else x for x in parts]
                else:
                    headers = parts

            # Process the last block if not empty
            if headers and values:
                block_dict = dict(zip(headers, values))
                combined_data.update(block_dict)

            return combined_data

                    
        header = read_header_lines(path)
        
        #print(header)
        hipp_header = parse_hipparcos_data(header)

        #self.header = hipp_header


        try:
        
            OrbNum_, HipEpoch_, A5_, A3_, A4_, A8_, A9_ = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(0, 1, 2, 3, 4, 5, 6))

            if len(OrbNum_) != len(HipEpoch_) != len(A5_) != len(A3_) != len(A4_):
                print("1Something is wrong with your Astromtry data file! Please provide an Astromtry data file that contains the ")
                return

            OrbNum         = OrbNum_[     np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]
            HipEpoch       = HipEpoch_[   np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]
            A5             = A5_[         np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]
            A3             = A3_[         np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]
            A4             = A4_[         np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]
            A8             = A8_[         np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]
            A9             = A9_[         np.isfinite(OrbNum_) & np.isfinite(HipEpoch_) & np.isfinite(A3_) & np.isfinite(A5_) & np.isfinite(A4_)]

            if len(HipEpoch) == 0:
                print("2Something is wrong with your Astromtry data file! Perhaps some not all entries are numeric? Please provide a Astromtry data file that contains the standard Hipparcos data input")
                return
        except:
            print("3Something is wrong with your Astromtry data file! Please provide a Astromtry data file that contains the standard Hipparcos data input")
            return



        # Hipparcos Java-tool SRES <= 0 flags rejected transits. Exclude
        # those observations, rather than treating their errors as positive.
        # Non-finite residuals/errors still reach the strict validation below.
        rejected = np.isfinite(A9) & (A9 <= 0.)
        rejected_count = int(np.count_nonzero(rejected))
        if rejected_count:
            accepted = ~rejected
            OrbNum = OrbNum[accepted]
            HipEpoch = HipEpoch[accepted]
            A5 = A5[accepted]
            A3 = A3[accepted]
            A4 = A4[accepted]
            A8 = A8[accepted]
            A9 = A9[accepted]
            print('Hipparcos: excluded %d rejected observation(s) with SRES <= 0; '
                  '%d observation(s) remain.' % (rejected_count, len(HipEpoch)))
            if len(HipEpoch) == 0:
                raise ValueError('Hipparcos file has no accepted observations after SRES rejection')

        A6=A3*HipEpoch
        A7=A4*HipEpoch

        #hip_ad=np.array([A_3,A_4,A_5,A_6,A_7,A_8,A_9])
        hipp = np.array([A3,A4,A5,A6,A7,A8,A9])
        

        ast_file_name = file_from_path(path)
        ast_data_set = np.array([hipp, planet, use, hipp_header, ast_file_name],dtype=object)
        prepare_hipparcos_dataset(ast_data_set)
        
        print(planet, use, hipp_header, ast_file_name)
        
        print(ast_data_set[1],ast_data_set[2],ast_data_set[3])

        self.ast_data_sets_hipp[ast_idset] = ast_data_set
        return


    def remove_ast_dataset_hipp(self, ast_idset):
        self.ast_data_sets_hipp[ast_idset] = []
        return






############################ Ast datasets Gaia ##########################################
    def add_ast_dataset_gaia(self, name, path, ast_idset = 0, planet = 0, use = True):

  
 
# [np.arange(0,len(A8)),frac,A5,A3,A4,A8,A9])

        def read_standard_solution(file_path):
            """Read Gaia offsets and comparison coordinates, or a legacy solution."""
            solution = {}
            with open(file_path, 'r') as file:
                for line in file:
                    if not line.lstrip().startswith("#"):
                        continue
                    headers = line.lstrip()[1:].split()
                    if headers[:1] == ["ALModelRemoved"]:
                        solution["ALModelRemoved"] = float(headers[1])
                        continue
                    # DR4 comparison coordinates may include offset uncertainties.
                    is_reference = headers[:2] == ["RAdeg", "DEdeg"]
                    is_solution = headers[:3] in (
                        ["RAdeg", "DEdeg", "Plx"],
                        ["delta_RA", "deltaDE", "Plx"],
                    )
                    if not (is_reference or is_solution):
                        continue

                    value_line = next(file, "").strip()
                    if value_line.startswith("#"):
                        value_line = value_line[1:]
                    values = value_line.split()
                    if len(values) < len(headers):
                        raise ValueError("Gaia solution value row has fewer values than its header")
                    solution.update({
                        key: value if value == "---" else float(value)
                        for key, value in zip(headers, values)
                    })
            required = ("RAdeg", "DEdeg", "Plx", "pm_RA", "pm_DE")
            # Partial legacy headers are also used by older export tools.
            if "RAdeg" not in solution or "Plx" not in solution:
                raise ValueError("Gaia solution and comparison coordinates were not found")
            if "delta_RA" in solution and not all(key in solution for key in (*required, "deltaDE")):
                raise ValueError("Incomplete Gaia solution or comparison coordinates")
            return solution

        gaia_header = read_standard_solution(path)

        #self.header = hipp_header


        try:
        
            ast_BJD_, ast_CentPosal_, ast_e_CentPosal_, ast_plxFactal_, ast_ScanPA_, ast_outFlag_ = np.genfromtxt('%s' % path, skip_header=0, unpack=True, ndmin=2, skip_footer=0, usecols=(2, 3, 4, 5, 6, 7))
            

            if len(ast_BJD_) != len(ast_CentPosal_) != len(ast_e_CentPosal_) != len(ast_plxFactal_) != len(ast_ScanPA_):
                print("1Something is wrong with your Astromtry data file! Please provide an Astromtry data file that contains the ")
                return

            ast_BJD         = ast_BJD_[       np.isfinite(ast_BJD_) & np.isfinite(ast_CentPosal_) & np.isfinite(ast_plxFactal_) & np.isfinite(ast_e_CentPosal_) & np.isfinite(ast_ScanPA_)]
            ast_CentPosal   = ast_CentPosal_[ np.isfinite(ast_BJD_) & np.isfinite(ast_CentPosal_) & np.isfinite(ast_plxFactal_) & np.isfinite(ast_e_CentPosal_) & np.isfinite(ast_ScanPA_)]
            ast_e_CentPosal = ast_e_CentPosal_[np.isfinite(ast_BJD_) & np.isfinite(ast_CentPosal_) & np.isfinite(ast_plxFactal_) & np.isfinite(ast_e_CentPosal_) & np.isfinite(ast_ScanPA_)]
            ast_plxFactal   = ast_plxFactal_[  np.isfinite(ast_BJD_) & np.isfinite(ast_CentPosal_) & np.isfinite(ast_plxFactal_) & np.isfinite(ast_e_CentPosal_) & np.isfinite(ast_ScanPA_)]
            ast_ScanPA      = ast_ScanPA_[     np.isfinite(ast_BJD_) & np.isfinite(ast_CentPosal_) & np.isfinite(ast_plxFactal_) & np.isfinite(ast_e_CentPosal_) & np.isfinite(ast_ScanPA_)]
            ast_outFlag      = ast_outFlag_[   np.isfinite(ast_BJD_) & np.isfinite(ast_CentPosal_) & np.isfinite(ast_plxFactal_) & np.isfinite(ast_e_CentPosal_) & np.isfinite(ast_ScanPA_)]
 
            if len(ast_BJD) == 0:
                print("2Something is wrong with your Astromtry data file! Perhaps some not all entries are numeric? Please provide a Astromtry data file that contains the standard Hipparcos data input")
                return
        except:
            print("3Something is wrong with your Astromtry data file! Please provide a Astromtry data file that contains the standard Hipparcos data input")
            return

        gaia,t_gaia=ex.gaia_init(np.array([
          ast_BJD,
          ast_CentPosal,
          ast_e_CentPosal,
          ast_plxFactal,
          ast_ScanPA,
          ast_outFlag]))


        ast_file_name = file_from_path(path)
        ast_data_set = np.array([gaia, planet, use, gaia_header, ast_file_name],dtype=object)

        # Keep original centroids: rigorous ExTRA subtracts the propagated solution.
        try:
            prepare_gaia_dataset(ast_data_set, allow_residuals=True)
        except ValueError as exc:
            print("Invalid Gaia astrometry data: %s" % exc)
            return
        self.ast_data_sets_gaia[ast_idset] = ast_data_set
        return


    def remove_ast_dataset_gaia(self, ast_idset):
        self.ast_data_sets_gaia[ast_idset] = []
        return


############################ transit datasets ##########################################
    def add_transit_dataset(self, name, path, tra_idset = 0, PDC = False):
     
  
        if path.endswith(".fits"):

            if pyfits_not_found == True:
                print("""

'astropy.io.fits' not found! Please install 'astropy', and try again with a new start of the 'Exo-Striker'.

""")
                return
            try:
                sc = pyfits.open(path) 
                dd =  sc[1].data
                
                if sc[1].header['TELESCOP'] == 'TESS':
 
                
                    if PDC == True:
                        tra_JD        = dd['TIME'][np.isfinite(dd['TIME']) & np.isfinite(dd['PDCSAP_FLUX']) & np.isfinite(dd['PDCSAP_FLUX_ERR'])]
                        tra_data      = dd['PDCSAP_FLUX'][np.isfinite(dd['TIME']) & np.isfinite(dd['PDCSAP_FLUX']) & np.isfinite(dd['PDCSAP_FLUX_ERR'])]
                        tra_data_sig  = dd['PDCSAP_FLUX_ERR'][np.isfinite(dd['TIME']) & np.isfinite(dd['PDCSAP_FLUX']) & np.isfinite(dd['PDCSAP_FLUX_ERR'])]
                    else:
                        tra_JD        = dd['TIME'][np.isfinite(dd['TIME']) & np.isfinite(dd['SAP_FLUX']) & np.isfinite(dd['SAP_FLUX_ERR'])]
                        tra_data      = dd['SAP_FLUX'][np.isfinite(dd['TIME']) & np.isfinite(dd['SAP_FLUX']) & np.isfinite(dd['SAP_FLUX_ERR'])]
                        tra_data_sig  = dd['SAP_FLUX_ERR'][np.isfinite(dd['TIME']) & np.isfinite(dd['SAP_FLUX']) & np.isfinite(dd['SAP_FLUX_ERR'])]
    
                        print("TESS light curve detected. Automatically adding 2457000.0 to BJD_TBD")
                    
                    tra_JD = tra_JD + 2457000.0
                    tra_airmass_ = np.zeros(len(tra_JD))

                elif sc[1].header['TELESCOP'] == 'CHEOPS':
 
                    tra_JD        = dd['BJD_TIME'][np.isfinite(dd['BJD_TIME']) & np.isfinite(dd['FLUX']) & np.isfinite(dd['FLUXERR'])]
                    tra_data      = dd['FLUX'][np.isfinite(dd['BJD_TIME']) & np.isfinite(dd['FLUX']) & np.isfinite(dd['FLUXERR'])]
                    tra_data_sig  = dd['FLUXERR'][np.isfinite(dd['BJD_TIME']) & np.isfinite(dd['FLUX']) & np.isfinite(dd['FLUXERR'])]

                    print("CHEOPS light curve detected.")
                    tra_airmass_ = np.zeros(len(tra_JD))

                else:
  
                    if PDC == True:
                        tra_JD        = dd['TIME'][np.isfinite(dd['TIME']) & np.isfinite(dd['PDCSAP_FLUX']) & np.isfinite(dd['PDCSAP_FLUX_ERR'])]
                        tra_data      = dd['PDCSAP_FLUX'][np.isfinite(dd['TIME']) & np.isfinite(dd['PDCSAP_FLUX']) & np.isfinite(dd['PDCSAP_FLUX_ERR'])]
                        tra_data_sig  = dd['PDCSAP_FLUX_ERR'][np.isfinite(dd['TIME']) & np.isfinite(dd['PDCSAP_FLUX']) & np.isfinite(dd['PDCSAP_FLUX_ERR'])]
                    else:
                        tra_JD        = dd['TIME'][np.isfinite(dd['TIME']) & np.isfinite(dd['SAP_FLUX']) & np.isfinite(dd['SAP_FLUX_ERR'])]
                        tra_data      = dd['SAP_FLUX'][np.isfinite(dd['TIME']) & np.isfinite(dd['SAP_FLUX']) & np.isfinite(dd['SAP_FLUX_ERR'])]
                        tra_data_sig  = dd['SAP_FLUX_ERR'][np.isfinite(dd['TIME']) & np.isfinite(dd['SAP_FLUX']) & np.isfinite(dd['SAP_FLUX_ERR'])]
    
                    print("Kepler/K2 or other telescope light curve detected.")

                    # Kepler/K2 TIME is BKJD; honor custom FITS reference epochs.
                    reference = float(sc[1].header.get('BJDREFI', 2454833))
                    reference += float(sc[1].header.get('BJDREFF', 0.0))
                    tra_JD = tra_JD + reference
                    tra_airmass_ = np.zeros(len(tra_JD))


            except:
                print("Unknown type of .fits file! Please provide a TESS *lc.fits, or a CHEOPS *SCI_COR*.fits file")
                return            

        else:
            try:
                columns = np.genfromtxt(str(path), ndmin=2)
                if columns.shape[1] < 3:
                    raise ValueError("Expected time, flux, and flux uncertainty columns")
                finite = np.all(np.isfinite(columns[:, :3]), axis=1)
                if columns.shape[1] >= 4:
                    finite &= np.isfinite(columns[:, 3])
                valid = columns[finite]
                if len(valid) == 0:
                    raise ValueError("No finite transit observations")
                tra_JD, tra_data, tra_data_sig = valid[:, :3].T
                tra_airmass_ = valid[:, 3] if columns.shape[1] >= 4 else np.zeros(len(valid))
            except (ValueError, OSError) as exc:
                print(f"Cannot load transit data (BJD flux sigma_flux [airmass]): {exc}")
                return

        tra_airmass = tra_airmass_
        tra_data_o_c = tra_data
        tra_file_name = file_from_path(path)
        tra_data_set = np.array([tra_JD,tra_data,tra_data_sig,tra_airmass,tra_data_o_c,tra_data,tra_data_sig,tra_data_o_c, 1.0, True, False, tra_file_name],dtype=object)
        self.tra_off_use[tra_idset] = True
        self.tra_jitt_use[tra_idset] = True
        self.tra_data_sets[tra_idset] = tra_data_set
        self.tra_data_sets_init[tra_idset] = dill.copy(tra_data_set)
        from model_epoch import initialize_import_epoch
        initialize_import_epoch(self)
        return


    def remove_transit_dataset(self, tra_idset):

        self.tra_data_sets[tra_idset] = []
        self.tra_data_sets_init[tra_idset] = []

        for prefix,value in (('tra_off',0.),('tra_jitt',0.),('tra_lintr',0.),
                             ('tra_quadtr',0.),('tra_dil',1.)):
            getattr(self,prefix)[tra_idset]=value
            getattr(self,prefix+'_use')[tra_idset]=False
            getattr(self,prefix+'_err')[tra_idset]=np.zeros(2)
            for family in ('_norm_pr','_jeff_pr'):
                getattr(self,prefix+family)[tra_idset][2]=False
        self.model_saved=False


        return


################ Legacy Code!!! TB removed/updated/replaced ######################


    def add_planet(self,K=50,P=100,e=0,w=0,M0=180,i=90,cap=0,useK=True,useP=True,usee=False,usew=False,useM0=True,usei=False, usecap=False, index = None):

        if index is None:
            ind = next((slot for slot in range(9) if not self.use_planet[slot]), None)
            if ind is None:
                raise ValueError("All nine planet slots are occupied")
        else:
            if isinstance(index, (bool, np.bool_)) or not isinstance(index, (int, np.integer)) or not 0 <= index < 9:
                raise ValueError("Planet index must be an integer from 0 to 8")
            ind = int(index)

        self.P[ind] = P
        self.K[ind] = K
        self.e[ind] = e
        self.w[ind] = w
        self.M0[ind] = M0
        self.i[ind] = i
        self.Node[ind] = cap

        self.P_use[ind] = useP
        self.K_use[ind] = useK
        self.e_use[ind] = usee
        self.w_use[ind] = usew
        self.M0_use[ind] = useM0
        self.i_use[ind] = usei
        self.Node_use[ind] = usecap

        self.use_planet[ind] = 1

        self.npl = sum(bool(active) for active in self.use_planet)
        if getattr(self, 'mass_parameterization', False):
            from mass_parameterization import ensure_mass_settings, session_rows, physical_mass_mode
            ensure_mass_settings(self)
            slots = list(np.flatnonzero(self.use_planet))
            rows = session_rows(self, slots)
            if not physical_mass_mode(self):
                rows[:, 5] = 90.
            masses, _ = mass_a_from_jacobi_el(rows, len(slots), self.params.stellar_mass)
            self.mp[ind] = masses[slots.index(ind)]
            self.mp_use[ind] = useK
        return



    def add_dataset(self,name,path,offset,jitter,useoffset=True,usejitter=True, index =None):



        if index is None:
            index = next((slot for slot in range(60) if len(self.rv_data_sets[slot]) == 0), None)
            if index is None:
                raise ValueError("All 60 RV dataset slots are occupied")
        if isinstance(index, (bool, np.bool_)) or not isinstance(index, (int, np.integer)) or not 0 <= index < 60:
            raise ValueError("Dataset index must be an integer from 0 to 59")
        index = int(index)

        self.add_rv_dataset(name, path, rv_idset=index)
        self.rvoff[index] = offset
        self.jitt[index] = jitter
        self.rvoff_use[index] = useoffset
        self.jitt_use[index] = usejitter

        from model_epoch import initialize_import_epoch
        initialize_import_epoch(self)

        return


    def remove_planet_old(self, planet):
        return self.remove_planet(planet)


    def remove_planet(self,planet):
        if isinstance(planet, (bool, np.bool_)) or not isinstance(planet, (int, np.integer)) or not 0 <= planet < 9:
            raise ValueError("Planet index must be an integer from 0 to 8")
        planet = int(planet)

        self.P_use[planet] = False
        self.K_use[planet] = False
        self.e_use[planet] = False
        self.w_use[planet] = False
        self.M0_use[planet] = False
        self.i_use[planet] = False
        self.Node_use[planet] = False

        self.use_planet[planet] = 0
        self.npl = sum(bool(active) for active in self.use_planet)
        return



    def remove_dataset(self,number):
 
        #### new stuff, TB fixed!             
        self.remove_rv_dataset(number)
        self.rvoff[number] = 0.0
        self.rvoff_use[number] = False
        self.rvoff_err[number] = np.array([0.0,0.0])
        self.rvoff_str[number] = r'RV off$_%s$ [m/s]'%str(number+1)
        self.rvoff_bounds[number] = np.array([-1000000.0,1000000.0] )
        self.rvoff_norm_pr[number] = np.array([0.0,100.0, False])
        self.rvoff_jeff_pr[number] = np.array([0.0,100.0, False] ) 

        self.jitt[number] = 0.0
        self.jitt_use[number] = False
        self.jitt_err[number] = np.array([0.0,0.0])
        self.jitt_str[number] = r'RV jitt$_%s$'%str(number+1)
        self.jitt_bounds[number] = np.array([0.0,10000.0] )
        self.jitt_norm_pr[number] = np.array([1.0,5.0, False])
        self.jitt_jeff_pr[number] = np.array([1.0,5.0, False] ) 
 
#        for i in range(number,9):
#            self.rv_data_sets[i] = self.rv_data_sets[i+1]        
        return


    def update_mod_dynamical(self, mod_dynamical):
        self.mod_dynamical=mod_dynamical
        return


    def add_MAROONX_dataset(self, name, path, offset=0, jitter= 0, split = False):

       dirname, basename = os.path.split(path)

#       MAROONX_data = np.genfromtxt("%s"%(path),skip_header=0, unpack=True,skip_footer=0 )
#       num_cols,num_rows = MAROONX_data.shape 
      # print(num_rows, num_cols)
    #   return
#       if num_cols !=50:
#           print("Not a MAROON-X file!") 
#           return                   

       BJD = np.genfromtxt("%s"%(path), skip_header=0, unpack=True, ndmin=1, skip_footer=0, usecols = [0])
      # indices = np.where(BJD > 2457161.5)

       fo = open(path, "r")
       lines = fo.readlines()
       fo.close()


       seasons = [[2459358.5,2459368.5],[2459402.5,2459450.5],[2459514.5,2459541.5],[2459541.5001,2460442.5]]

       name_file = []
       path_file = []

       for z in range(len(seasons)):

           name_file.append('%s_S_%s.dat'%(basename[:-5],z+1))
           path_file.append('datafiles/%s'%name_file[z])


           out1 = open('%s'%path_file[z], 'w')

           for i in range(len(lines)):

               line = lines[i].split()
               if len(line) == 0:
                   continue
               if seasons[z][0] <= float(line[0]) <= seasons[z][1]:
                   out1.write(lines[i])
 

           out1.close()
 

           if split == True and os.stat(path_file[z]).st_size != 0:
               self.add_dataset(name_file[z],path_file[z],offset,jitter,useoffset=True,usejitter=True)
               self.rvoff_bounds[len(self.filelist.files)-1] = [-100.0,100.0]
               self.rvoff_norm_pr[len(self.filelist.files)-1] = [0.0,10.0,True]
               self.jitt_bounds[len(self.filelist.files)-1] = [0.0,10.0]
               #self.jitt_norm_pr[len(self.filelist.files)-1] = [0.0,10.0,True]

           elif split == False and z == 0:
               self.add_dataset(name,path,offset,jitter,useoffset=True,usejitter=True)
               self.rvoff_bounds[len(self.filelist.files)-1] = [-100.0,100.0]
               self.rvoff_norm_pr[len(self.filelist.files)-1] = [0.0,10.0,True]
               self.jitt_bounds[len(self.filelist.files)-1] = [0.0,10.0] 

    def add_RVbank_dataset(self, name, path, offset=0, jitter= 0, split = False):

       dirname, basename = os.path.split(path)

       HARPS_RVBank_data = np.genfromtxt("%s"%(path),skip_header=1, unpack=True, ndmin=2,skip_footer=0 )
       num_cols,num_rows = HARPS_RVBank_data.shape 
     #  print(num_rows, num_cols)
    #   return
       if num_cols !=57:
           print("Not a HARPS_RVBank ver02 file!") 
           return                   

       BJD = np.genfromtxt("%s"%(path), skip_header=1, unpack=True, ndmin=1, skip_footer=0, usecols = [3])
      # indices = np.where(BJD > 2457161.5)

       fo = open(path, "r")
       lines = fo.readlines()[1:]
       fo.close()

       name0 = '%s_all.dat'%basename[:-4]
       name1 = '%s_pre.dat'%basename[:-4]
       name2 = '%s_post.dat'%basename[:-4]
       path0 = 'datafiles/%s'%name0
       path1 = 'datafiles/%s'%name1
       path2 = 'datafiles/%s'%name2

       out0 = open('%s'%path0, 'w')
       out1 = open('%s'%path1, 'w')
       out2 = open('%s'%path2, 'w')


       for i in range(len(lines)):

           line = lines[i].split()
           if len(line) == 0:
               continue

           out0.write(" ".join(line[3:]) + "\n")

           if float(line[3]) <= 2457161.5:
               out1.write(" ".join(line[3:]) + "\n")
           elif float(line[3]) > 2457161.5:
               out2.write(" ".join(line[3:]) + "\n")

       out0.close()
       out1.close()
       out2.close()

       if split == True:
           if len(BJD[BJD <= 2457161.5]) !=0:
               self.add_dataset(name1,path1,offset,jitter,useoffset=True,usejitter=True)
           if len(BJD[BJD > 2457161.5]) !=0:
               self.add_dataset(name2,path2,offset,jitter,useoffset=True,usejitter=True)
       else:
           self.add_dataset(name0,path0,offset,jitter,useoffset=True,usejitter=True)
       
       data_set_name = ['CRX-%s'%basename[:-4],'dLW-%s'%basename[:-4],'Halpha-%s'%basename[:-4],'NaDI-%s'%basename[:-4],'NaDII-%s'%basename[:-4],'BIS-%s'%basename[:-4],'Contrast-%s'%basename[:-4],'FWHM-%s'%basename[:-4],"RHKp-%s"%basename[:-4]]


       for i in range(5):

           act_ind = 3+ 11 + (2*i)
           act_data     = np.genfromtxt("%s"%(path),skip_header=1, unpack=True, ndmin=1,skip_footer=0, usecols = [act_ind])
           act_data = act_data - np.mean(act_data)

           act_data_sig = np.genfromtxt("%s"%(path),skip_header=1, unpack=True, ndmin=1,skip_footer=0, usecols = [act_ind+1])
           #act_data_set = np.array([BJD,act_data,act_data_sig,data_set_name[i]])
           act_data_o_c = act_data                       
           act_data_set = np.array([BJD,act_data,act_data_sig,act_data_o_c,act_data_o_c,act_data,act_data_sig,act_data_o_c, 1.0, data_set_name[i]],dtype=object)


           self.act_data_sets[i] = act_data_set
           self.act_data_sets_init[i] = act_data_set

       #z = 0
       for ii in range(3):

           act_ind = 3+ 22 + ii
           act_data     = np.genfromtxt("%s"%(path),skip_header=1, unpack=True, ndmin=1,skip_footer=0, usecols = [act_ind])
           act_data = act_data - np.mean(act_data)
           if ii == 1:
               act_data = act_data * 1000.0
              # print(act_data[0:10])

           act_data_sig = act_data*0.01
           i = i +1
           #act_data_set = np.array([BJD,act_data,act_data_sig,data_set_name[i]])
           act_data_o_c = act_data                       
           act_data_set = np.array([BJD,act_data,act_data_sig,act_data_o_c,act_data_o_c,act_data,act_data_sig,act_data_o_c, 1.0, data_set_name[i]],dtype=object)

           self.act_data_sets[i] = act_data_set
           self.act_data_sets_init[i] = act_data_set

       for ii in range(1):

           act_ind = 53 + (2*ii)
           act_data     = np.genfromtxt("%s"%(path),skip_header=1, unpack=True, ndmin=1,skip_footer=0, usecols = [act_ind])
           act_data = act_data - np.mean(act_data)
           act_data_sig = np.genfromtxt("%s"%(path),skip_header=1, unpack=True, ndmin=1,skip_footer=0, usecols = [act_ind+1])

           i = i +1
           #act_data_set = np.array([BJD,act_data,act_data_sig,data_set_name[i]])
           act_data_o_c = act_data                       
           act_data_set = np.array([BJD,act_data,act_data_sig,act_data_o_c,act_data_o_c,act_data,act_data_sig,act_data_o_c, 1.0, data_set_name[i]],dtype=object)

           self.act_data_sets[i] = act_data_set


           self.act_data_sets[i] = act_data_set
           self.act_data_sets_init[i] = act_data_set    

    def BIC(self):
        return joint_information_criteria(self).get('BIC', np.nan)

    def AIC(self):
        return joint_information_criteria(self).get('AIC', np.nan)

    def wrms(self):
        if len(self.fit_results.o_c) != 0:
            wrms = np.sqrt(np.average(self.fit_results.o_c**2, weights=1/self.fit_results.rv_err**2))
        else:
            wrms = 0           
        return wrms



    def verify_gp_parameters_number(self):
        # Since parameters, use flags and errors are stored in separate objects, and the number of GP parameters can vary, it can lead to problems. To prevent them, verify things by running this function
        gpparamsnumwarnings=Warning_log([],'Verifying consistency with the number of GP parameters')
        npar=self.params.GP_params.npar
        if len(self.param_errors.GP_params_errors) == 0:
            self.param_errors.GP_params_errors = np.empty((0, 2))
        if(len(self.use.use_GP_params)>npar):
            gpparamsnumwarnings.update_warning_list('Too many use flags (%d flags while there are %d parameters)! Additional will be discarded.'%(len(self.use.use_GP_params),npar))
            self.use.use_GP_params=self.use.use_GP_params[:npar]
        if(len(self.use.use_GP_params)<npar):
            gpparamsnumwarnings.update_warning_list('Too few use flags (%d flags while there are %d parameters)! Will assume True for remaining parameters.'%(len(self.use.use_GP_params),npar))
            self.use.use_GP_params=np.concatenate((self.use.use_GP_params,[True]*(npar-len(self.use.use_GP_params))))
        if(len(self.param_errors.GP_params_errors)>npar):
            gpparamsnumwarnings.update_warning_list('Too many errors (%d errors while there are %d parameters)! Additional will be discarded.'%(len(self.param_errors.GP_params_errors),npar))
            self.param_errors.GP_params_errors=self.param_errors.GP_params_errors[:npar]
        if(len(self.param_errors.GP_params_errors)<npar):
            gpparamsnumwarnings.update_warning_list('Too few errors (%d errors while there are %d parameters)! Will assume [0.0,0.0] for remaining parameters.'%(len(self.param_errors.GP_params_errors),npar))
            self.param_errors.GP_params_errors=np.concatenate((self.param_errors.GP_params_errors,np.repeat([[0.0,0.0]],npar-len(self.param_errors.GP_params_errors),axis=0)))
        gpparamsnumwarnings.print_warning_log()
        return

    def overwrite_use(self,useflags, save=True): # overwrite use flags with new ones, but optionally save the old ones so we can return to the later
        oldflags=self.use
        self.use=useflags
        if (save): # save old flags, if requested
            return oldflags
        else:
            return

 
 
 


    def native_transit_model(self, times=None, *, dataset=0, radius_mode=None, model=None, phase='M0', **options):
        """Opt-in RV/transit prediction using current GUI parameters; no fitting.

        Dataset slots are 0..59. phase='t0' selects GUI t0 for Keplerian predictions.
        Omit times to evaluate only the selected transit dataset timestamps.
        Model defaults to the session setting; N-body derives physical a/Rstar.
        See docs/NATIVE_TRANSIT_MODEL.md for geometry and output conventions.
        """
        from native_transit_model import from_session
        return from_session(self, times, dataset=dataset, radius_mode=radius_mode, model=model, phase=phase, **options)

    def fit_native(self, method=None, **options):
        """Optimize selected RV/LC/TTV/TDV likelihood/posterior in Fortran.

        method='LM' or 'Simplex'; None uses the two Fortran stages in the GUI.
        Returns this session; diagnostics/covariance are on fit_results.
        Enabled Gaussian/Jeffreys priors are included unless use_priors=False.
        Active Mix inclination priors route to the configured SciPy optimizer.
        """
        from native_joint_fit import run
        return run(self, method=method, **options)

    def evaluate_native_ttv_likelihood(self, **options):
        """Timing-only native TTV models/lnL; no fitting or legacy replacement."""
        from native_ttv_likelihood import from_session_ttv_likelihood
        return from_session_ttv_likelihood(self, **options)

    def evaluate_ttv_model(self):
        """Return the legacy five-section TTV plotting structure from either backend.

        The native_joint backend follows native joint fitting, including TDV
        data. The native entry remains the separate timing-only evaluator.
        """
        backend = getattr(self, 'ttv_model_backend', 'legacy')
        if backend == 'native_joint':
            from native_joint_fit import prepare, timing_results
            problem=prepare(self,free_indices=[],bounds=[],phase=getattr(self,'native_joint_phase_used','auto'))
            result=problem.solve('evaluate')
            self.ttv_results=timing_results(self,problem,result)
            return self.ttv_results
        if backend == 'native':
            return self.evaluate_native_ttv_likelihood(publish=True).legacy_model
        if backend != 'legacy':
            raise ValueError('ttv_model_backend must be legacy or native.')
        migrate_ttv_datasets(self)
        self.prepare_for_mcmc()
        vel_files = [0]*sum(bool(len(data)) for data in self.rv_data_sets.values())
        model_parameters = self.parameters
        if getattr(self, 'mass_parameterization', False):
            from mass_parameterization import vector_to_k, physical_mass_mode
            model_parameters = vector_to_k(self.parameters, self.npl, len(vel_files),
                dict(hkl=self.hkl, copl_incl=self.copl_incl, mass_dynamical=physical_mass_mode(self),
                     coplanar_reference=reference_index(self)))
        result = ttvs_loglik(model_parameters, vel_files, self.ttv_data_sets,
                            self.npl, self.params.stellar_mass, self.ttv_times,
                            self.hkl, fit_results=self.fit_results if self.rtg[0] else False,
                            return_model=True,components=getattr(self,"ttv_fit_components",None), epoch=self.epoch,
                            jacobi_convention=session_jacobi_convention(self),
                            dynamic=self.mod_dynamical,
                            coplanar_reference=reference_index(self) if self.copl_incl else None)
        self.ttv_results = result
        return result

    def evaluate_native_likelihood(self, **options):
        """Reevaluate selected RV/transit data with one native Gaussian likelihood.

        Stores native_likelihood/native_loglik on fit_results by default.
        Existing scores, parameters and optimizer backend remain unchanged.
        GP, separate TTV/TDV and astrometric likelihoods are not included.
        """
        from native_likelihood import from_session_likelihood
        return from_session_likelihood(self, **options)

    def update_transit_events(self, **options):
        """Store optional per-planet transit times, contacts, durations and depths.

        Set calculate_transit_events=True first. No likelihood is changed.
        """
        from native_transit_events import update_transit_events
        return update_transit_events(self, **options)

    def update_transit_data_models(self, **options):
        """Store predictions only at loaded transit dataset times; no dense plot grid.

        For batman comparison use phase='t0', model='keplerian'. Existing dense
        RV/transit curves, likelihoods, and fitted parameters are preserved.
        """
        from native_model_results import update_transit_data_models
        return update_transit_data_models(self, **options)

    def update_model_curves(self, **options):
        """Store equal-length RV/transit curves on the common plotting time grid.

        Controlled by calculate_transit_model (default True). Result arrays are
        fit_results.model, transit_model and their common model_jd timestamps.
        """
        from native_model_results import update_model_curves
        return update_model_curves(self, **options)

    def mass_semimajor2(self, mass_type="J"):
        """Compatibility API for masses and axes of the enabled planets."""
        slots = list(np.flatnonzero(self.use_planet))
        elements = np.array([[getattr(self, name)[i]
                              for name in ('K', 'P', 'e', 'w', 'M0', 'i', 'Node')]
                             for i in slots], dtype=float).reshape(-1, 7)
        masses, axes = mass_a_from_jacobi_el(elements, len(slots), self.params.stellar_mass)
        if mass_type == "E":
            masses = masses * 317.82838
        elif mass_type != "J":
            masses = masses / 1047.5654817267318
        self.masses = masses
        self.semimajor = axes

    def mass_semimajor(self): # calculates planet masses (in Jupiter masses) and orbit semimajor axes (in astronomical units)
        # declaring some constants which will be useful here
        THIRD = 1.0/3.0
        GMSUN = 1.32712440018e20
        AU=1.49597892e11

        # arrays for storing mass and semimajor information
        mass  = np.zeros(self.npl+1)
        ap    = np.zeros(self.npl)
        mtotal = self.params.stellar_mass
        mass[0] = self.params.stellar_mass
        f = 5e-5 # iteration step
        for i in range(self.npl):
            T = self.P[i]*86400.0
            dm = 0
            # we need innitial guess for each planet mass
            mass[i+1] = abs(self.K[i])*(T*(self.params.stellar_mass)**2.0/(TAU*GMSUN))**THIRD * np.sqrt(1.0-self.e[i]**2.0)/abs(np.sin(np.radians(self.i[i])))
            # mtotal is the sum of the stellar mass and masses of all planets computed so far, plus the current estimate for the mass of the planet we want to compute, we increase it as we go along
            mtotal = mtotal + mass[i+1]
            mpold = mass[i+1] # we need to keep track of the current estimate for the planet mass, to check if the new one is higher or not

            # This is a simple iteration to solve for planet mass
            while (dm <= 0): # if the new estimate for planet mass is lower than the old one, we finish an iteration
                mass[i+1] = abs(self.K[i])*(T*mtotal**2.0/(TAU*GMSUN))**THIRD * np.sqrt(1.0-self.e[i]**2.0)/abs(np.sin(np.radians(self.params.planet_params[7*i+5]))) # this will become the planet mass at the last run of the loop,until then it is only used for comparison in the while condition, whereas mpold is the estimate for planet mass.
                dm = (mpold - mass[i+1])
                mpold =  mpold + f
                mtotal = mtotal + f

            mtotal = mtotal-dm # the last part of the sum was mpold, now we want mass[m+1]
            ap[i] = (GMSUN*mtotal*(T/TAU)**2)**THIRD
        # 1 047.92612 = solar mass / jupiter mass, to get output in correct units
        self.masses = mass[1:]*1047.5654817267318
        self.semimajor = ap/AU
        #print(mtotal,mpold,dm,THIRD,GMSUN,AU,self.npl)
        return
 
 
    def set_absolute_astrometry_planets(self, planets=None):
        """Select Hipparcos/Gaia orbital signals by one-based planet number.

        None includes all active companions; [] retains only the standard
        astrometric solution. RV, imaging and shared orbital parameters are
        unchanged. Set this before starting a new fit or sampling run.
        """
        from absolute_astrometry import normalize_planet_selection
        self.absolute_astrometry_planets = normalize_planet_selection(planets)
        return self.absolute_astrometry_planets

    def sort_planets_by_period(self):
        """Pack enabled planets by ascending period, carrying their full state.

        Returns the old zero-based slot at each new slot (all nine slots).
        Equal periods retain their previous order. Inactive slots follow the
        enabled planets. Dataset assignments follow planet identity. Saved
        sampling chains retain their own original labels; new sampler inputs
        are rebuilt after this operation.
        """
        active = [i for i in range(9) if self.use_planet[i]]
        if any(not np.isfinite(self.P[i]) or self.P[i] <= 0 for i in active):
            raise ValueError('Enabled planets must have finite, positive periods')
        ordered = sorted(active, key=lambda i: self.P[i])
        order = ordered + [i for i in range(9) if i not in active]
        if order == list(range(9)):
            return tuple(order)
        inverse = {old: new for new, old in enumerate(order)}

        def permute(value):
            result = list(value) if isinstance(value, tuple) else dill.copy(value)
            for new, old in enumerate(order):
                result[new] = dill.copy(value[old])
            return tuple(result) if isinstance(value, tuple) else result

        # Explicit planet fields: never permute a dataset/GP array merely
        # because it happens to have nine entries. Default labels stay positional.
        roots = ('mp', 'K', 'P', 'e', 'w', 'M0', 'i', 'Node', 'w_dot', 'omega_dot',
                 'e_sinw', 'e_cosw', 'lamb', 't0', 'pl_a', 'pl_rad')
        suffixes = ('', '_err', '_use', '_bound', '_bounds', '_norm_pr', '_jeff_pr')
        updates = {}
        for root in roots:
            for suffix in suffixes:
                name = root + suffix
                if hasattr(self, name):
                    updates[name] = permute(getattr(self, name))
        for name in ('use_planet', 't_peri', 'masses', 'semimajor',
                     'ph_data', 'ph_model', 'ph_data_tra', 'ph_model_tra',
                     'evol_T', 'evol_a', 'evol_e', 'evol_p', 'evol_M',
                     'evol_i', 'evol_Om', 'evol_Per'):
            if hasattr(self, name):
                updates[name] = permute(getattr(self, name))
        for suffix in ('', '_err', '_use', '_str', '_bounds', '_norm_pr', '_jeff_pr'):
            name = 'tra_ttv' + suffix
            if hasattr(self, name):
                updates[name] = permute(getattr(self, name))
        if hasattr(self, 'mixed_fit'):
            updates['mixed_fit'] = dill.copy(self.mixed_fit)
            updates['mixed_fit'][1] = permute(self.mixed_fit[1])
        if hasattr(self, 'get_TTVs'):
            updates['get_TTVs'] = dill.copy(self.get_TTVs)
            updates['get_TTVs'][1] = permute(self.get_TTVs[1])
        for name, column in (('ttv_data_sets', 3), ('ast_data_sets', 5),
                             ('ast_data_sets_hipp', 1), ('ast_data_sets_gaia', 1)):
            if not hasattr(self, name):
                continue
            datasets = dill.copy(getattr(self, name))
            for key in range(len(datasets)):
                if len(datasets[key]):
                    planet = datasets[key][column]
                    if planet in range(1, 10):
                        datasets[key][column] = inverse[planet - 1] + 1
            updates[name] = datasets

        # Native parameter vectors are packed by enabled slot, unlike the
        # public nine-slot dictionaries. Keep their spare capacity intact.
        packed_order = [active.index(old) for old in ordered]
        def packed(value):
            result = np.array(value, copy=True)
            original = np.array(value, copy=True)
            for new, old in enumerate(packed_order):
                result[7*new:7*new+7] = original[7*old:7*old+7]
            return result

        for owner_name, field in (('params', 'planet_params'),
                                  ('param_errors', 'planet_params_errors'),
                                  ('use', 'use_planet_params')):
            if hasattr(self, owner_name):
                owner = dill.copy(getattr(self, owner_name))
                values = packed(getattr(owner, field))
                names = ('K', 'P', 'e_sinw', 'e_cosw', 'lamb', 'i', 'Node') if getattr(self, 'hkl', False) else (
                    'K', 'P', 'e', 'w', 'M0', 'i', 'Node')
                suffix = '_err' if owner_name == 'param_errors' else '_use' if owner_name == 'use' else ''
                for new in range(len(active)):
                    for column, name in enumerate(names):
                        values[7*new+column] = updates[name+suffix][new]
                setattr(owner, field, values)
                updates[owner_name] = owner
        if hasattr(self, 'bounds'):
            owner = dill.copy(self.bounds)
            original = np.asarray(owner.planet_params_bounds)
            owner.planet_params_bounds = packed(original.reshape(-1, 2)).reshape(original.shape)
            updates['bounds'] = owner
        # Fitted vectors use public slots; model-data columns already use
        # ascending period order, so those columns must not be permuted again.
        for name in ('fit_results', 'rvmod'):
            if not hasattr(self, name):
                continue
            result = dill.copy(getattr(self, name))
            for field in ('K', 'P', 'e', 'w', 'M0', 'incl', 'cap0m', 'omega_dot',
                          'omega_dot_err', 't0', 'RR', 'aR', 'a_new', 'm', 'tw',
                          'h', 'k', 'lamb', 'mass', 'a'):
                value = getattr(result, field, None)
                if isinstance(value, (list, tuple, dict, np.ndarray)) and len(value) >= 9:
                    setattr(result, field, permute(value))
            for field in ('planet_params', 'planet_params_errors'):
                if hasattr(result, field):
                    setattr(result, field, packed(getattr(result, field)))
            if getattr(result, 'npl_pos', None) is not None:
                result.npl_pos = dill.copy(updates['use_planet'])
            # stat wrappers can share arrays with the native vector fields.
            if hasattr(result, 'stat'):
                if hasattr(result.stat, 'params'):
                    result.stat.params.planet_params = result.planet_params
                if hasattr(result.stat, 'param_errors'):
                    result.stat.param_errors.planet_params_errors = result.planet_params_errors
            updates[name] = result

        selection = getattr(self, 'absolute_astrometry_planets', None)
        if selection is not None:
            updates['absolute_astrometry_planets'] = tuple(
                inverse[number - 1] + 1 for number in selection)

        reference = getattr(self, 'coplanar_reference_planet', None)
        if reference in inverse:
            updates['coplanar_reference_planet'] = inverse[reference]
        # Commit only after constructing every reordered field successfully.
        self.__dict__.update(updates)
        self.npl = len(active)
        for name in ('parameters', 'f_for_mcmc', 'par_for_mcmc', 'e_for_mcmc',
                     'b_for_mcmc', 'j_for_mcmc'):
            if hasattr(self, name):
                setattr(self, name, [])
        self.mcmc_planet_slots = tuple(range(self.npl))
        return tuple(order)

    # sort planets by one of the parameters (K,P,e,w,M0)
    def sort_by_param(self,param,reverse=True):
          if (self.npl>0): # no point in sorting if there's no planets
            sort = convert_array_to_int(np.array(sorted(range(self.npl), key=lambda k: self.params.planet_params[7*k+param], reverse=reverse))) # find a permutation sorting planets by chosen parameter
            # permutate all parameters which refer to planets, according to the permutation found above
            planets_to_sort=np.array([self.params.planet_params[n:n+7] for n in range(0,7*self.npl,7)]) # group parameters for a single planet together for sorting
            planets_to_sort=planets_to_sort[sort] # sort grouped array according to the found permutation
            for i in range(10-self.npl):
                planets_to_sort = np.concatenate([planets_to_sort, [np.zeros(7)]], axis=0)
            self.params=PlanetParamsWrap(self.params.offsets,self.params.jitters,np.concatenate(planets_to_sort),self.params.linear_trend,self.params.stellar_mass) # now come back to 1d array
            # now do the same with use flags
            use_planets_to_sort=np.array([self.use.use_planet_params[n:n+7] for n in range(0,7*self.npl,7)]) # group parameters for a single planet together for sorting
            use_planets_to_sort=use_planets_to_sort[sort] # sort grouped array according to the found permutation
            self.use=use_flags(self.rvoff_use,self.jitt_use,np.concatenate(use_planets_to_sort),self.use.use_linear_trend,self.use.use_stellar_mass) # now come back to 1d array
            # now do the same with errors, only if they are established (fit performed)
 
            if (self.fit_performed):
                planet_errors_to_sort=np.array([self.param_errors.planet_params_errors[n:n+7] for n in range(0,7*self.npl,7)]) # group parameters for a single planet together for sorting
                planet_errors_to_sort=planet_errors_to_sort[sort] # sort grouped array according to the found permutation
                for i in range(10 - self.npl):
                    planet_errors_to_sort = np.concatenate([planet_errors_to_sort, [np.zeros([7, 2])]], axis=0)
                self.param_errors=PlanetParamsErrorsWrap(np.array([[i[0] for i in self.param_errors.offset_errors]]*2).T,
                                                         np.array([[i[0] for i in self.param_errors.jitter_errors]]*2).T,
                                                         np.array([[i[0] for i in np.concatenate(planet_errors_to_sort)]]*2).T,
                                                         np.array([self.param_errors.linear_trend_error[0]]*2).T,
                                                         self.param_errors.stellar_mass_error) # now come back to 1d array
          return

    def sort_by_semiamplitude(self,reverse=True):
        self.sort_by_param(0,reverse=reverse)
        return

    def sort_by_period(self,reverse=True):
        self.sort_by_param(1,reverse=reverse)
        return

    def sort_by_eccentricity(self,reverse=True):
        self.sort_by_param(2,reverse=reverse)
        return

    def sort_by_arg_of_periastron(self,reverse=True):
        self.sort_by_param(3,reverse=reverse)
        return

    def sort_by_mean_anomaly(self,reverse=True):
        self.sort_by_param(4,reverse=reverse)
        return

    # update planet parameters of signal_fit etc. with fit results.
    def update_with_fit_results(self):
        self.chi2=self.fit_results.chi2
        self.reduced_chi2=self.fit_results.reduced_chi2
        self.rms=self.fit_results.rms
        self.loglik=self.fit_results.loglik
        if not (self.fit_performed and self.stat_saved): # if we haven't run a fit or didn't save parameters, we can do no more
            pass
        else: # update parameters and their errors based on the recent fit
            self.params=self.fit_results.stat.params
            self.param_errors=self.fit_results.stat.param_errors

            self.omega_dot = self.fit_results.omega_dot
            self.omega_dot_err = self.fit_results.omega_dot_err


            
            self.rv_lintr = self.fit_results.rv_lintr 
            self.rv_lintr_err = self.fit_results.rv_lintr_err

            self.rv_quadtr = self.fit_results.rv_quadtr
            self.rv_quadtr_err = self.fit_results.rv_quadtr_err


            for i in range(9):
                if not bool(self.use_planet[i]):
                    continue

                self.P[i] = self.fit_results.P[i][0]
                self.K[i] = self.fit_results.K[i][0]
 

                if self.hkl == True:
                    self.e_sinw[i]  = self.fit_results.e[i][0]
                    self.e_cosw[i]  = self.fit_results.w[i][0]
                    self.lamb[i]    = self.fit_results.M0[i][0]

                    self.e[i]   = np.sqrt(self.e_sinw[i]**2 + self.e_cosw[i]**2)
                    self.w[i]   = np.degrees(np.arctan2(np.radians(self.e_sinw[i]),np.radians(self.e_cosw[i])))
                    self.M0[i]  = (self.lamb[i] - self.w[i])%360.0
                else:

                    self.e[i] = self.fit_results.e[i][0]
                    self.w[i] = self.fit_results.w[i][0]
                    self.M0[i] = self.fit_results.M0[i][0]

                    self.e_sinw[i] = self.e[i]*np.sin(np.radians(self.w[i]))
                    self.e_cosw[i] = self.e[i]*np.cos(np.radians(self.w[i]))
                    self.lamb[i]   = (self.w[i] + self.M0[i])%360.0


                self.i[i] = self.fit_results.incl[i][0]
                self.Node[i] = self.fit_results.cap0m[i][0]


                self.P_err[i] = np.array([self.fit_results.P[i][1],self.fit_results.P[i][1]])
                self.K_err[i] = np.array([self.fit_results.K[i][1],self.fit_results.K[i][1]])

                if self.hkl == True:
                    self.e_sinw_err[i] = np.array([self.fit_results.e[i][1],self.fit_results.e[i][1]])
                    self.e_cosw_err[i] = np.array([self.fit_results.w[i][1],self.fit_results.w[i][1]])
                    self.lamb_err[i] = np.array([self.fit_results.M0[i][1],self.fit_results.M0[i][1]])

                    self.e_err[i] = np.array([0,0]) # np.array([self.fit_results.e[i][1],self.fit_results.e[i][1]])
                    self.w_err[i] = np.array([0,0]) # np.array([self.fit_results.w[i][1],self.fit_results.w[i][1]])
                    self.M0_err[i] = np.array([0,0]) # np.array([self.fit_results.M0[i][1],self.fit_results.M0[i][1]])
                else:
                    self.e_err[i] = np.array([self.fit_results.e[i][1],self.fit_results.e[i][1]])
                    self.w_err[i] = np.array([self.fit_results.w[i][1],self.fit_results.w[i][1]])
                    self.M0_err[i] = np.array([self.fit_results.M0[i][1],self.fit_results.M0[i][1]])

                    self.e_sinw_err[i] = np.array([0,0]) # np.array([self.fit_results.e[i][1],self.fit_results.e[i][1]])
                    self.e_cosw_err[i] = np.array([0,0]) # np.array([self.fit_results.w[i][1],self.fit_results.w[i][1]])
                    self.lamb_err[i] = np.array([0,0]) # np.array([self.fit_results.M0[i][1],self.fit_results.M0[i][1]])

                self.i_err[i] = np.array([self.fit_results.incl[i][1],self.fit_results.incl[i][1]])
                self.Node_err[i] = np.array([self.fit_results.cap0m[i][1],self.fit_results.cap0m[i][1]])

                self.masses[i] =self.fit_results.mass[i]
                self.semimajor[i] =self.fit_results.a[i]


            datasets=self.rv_data_sets.items() if isinstance(self.rv_data_sets,dict) else enumerate(self.rv_data_sets)
            for i,dataset in datasets:
                if not len(dataset):
                    continue
                self.rvoff[i] = self.fit_results.offsets[i]  
                self.jitt[i] = abs(self.fit_results.jitters[i])  
 
                self.rvoff_err[i] = self.fit_results.offset_errors[i]    
                self.jitt_err[i] = self.fit_results.jitter_errors[i]    


        ##################### New stuff to be added here ######################
            for i in range(9):
                #self.t_peri[i] = (float(self.epoch) - (np.radians(self.M0[i])/(2*np.pi))*self.P[i] ) # epoch  - ((ma/TWOPI)*a[1])
                self.t_peri[i] = transit_tperi(self.P[i],self.e[i], self.w[i], self.M0[i] ,self.epoch)[0]

        from mass_parameterization import sync_amplitudes
        sync_amplitudes(self)

        return


    ################ Bounds and priors from fitted uncertainties ################

    def update_priors_from_fit(self, n_sigma=3, round_digits=None, sync_gui=True, gaussian=False):
        """Set RV/transit bounds from fitted values/errors; optionally enable Gaussians.

        By default, existing Gaussian/Jeffreys values and selections are untouched.
        Pass gaussian=True to update/enable Gaussians and disable Jeffreys priors.

        For asymmetric errors use the larger uncertainty. Zero or non-finite
        errors are skipped. Angles remain unwrapped about their fitted value.
        Physical bounds truncate the Gaussian: periods and amplitudes stay
        positive, jitters nonnegative, and eccentricities below one.
        """
        if isinstance(n_sigma, (bool, np.bool_)) or not np.isfinite(n_sigma) or n_sigma <= 0:
            raise ValueError('n_sigma must be a finite positive number')
        if round_digits is not None and (isinstance(round_digits, (bool, np.bool_)) or
                not isinstance(round_digits, (int, np.integer)) or not 0 <= round_digits <= 15):
            raise ValueError('round_digits must be None or an integer from 0 to 15')

        # Collect the parameter families that have fitted uncertainties.
        planets = list(np.flatnonzero(self.use_planet))
        fields = [(name, name + '_bound', planets, False) for name in
                  ('mp' if getattr(self, 'mass_parameterization', False) else 'K', 'P', 'e', 'w', 'M0', 'i', 'Node', 'e_sinw', 'e_cosw', 'lamb')]
        fields.append(('omega_dot', 'omega_dot_bounds', planets, False))
        fields.extend(((name, name + '_bound', planets, False) for name in ('t0', 'pl_a', 'pl_rad')))
        transit_data = getattr(self, 'tra_data_sets', {})
        transit_rows = transit_data.items() if hasattr(transit_data, 'items') else enumerate(transit_data)
        transit_slots = [i for (i, row) in transit_rows if len(row)]
        limb_darkening = getattr(self, 'ld_m', {})
        if not hasattr(limb_darkening, 'get'):
            limb_darkening = dict(enumerate(limb_darkening))
        fields.extend((name,name+'_bounds',transit_slots,False) for name in
                      ('tra_off','tra_jitt','tra_dil','tra_lintr','tra_quadtr'))
        for law,size in (('linear',1),('quadratic',2),('nonlinear',4)):
            name = {'linear': 'ld_u_lin', 'quadratic': 'ld_u_quad', 'nonlinear': 'ld_u_nonlin'}[law]
            entries = [(i, j) for i in transit_slots if limb_darkening.get(i) == law for j in range(size)]
            fields.append((name, name + '_bound', entries, False))
        datasets = [i for i in range(len(self.rv_data_sets)) if len(self.rv_data_sets[i])]
        fields.extend(((name, name + '_bounds', datasets, False) for name in ('rvoff', 'jitt')))
        fields.extend(((name, name + '_bounds', [0], True) for name in ('rv_lintr', 'rv_quadtr')))

        # Build each new interval, then apply its physical limits.
        changes = []
        for name, bounds_name, slots, scalar in fields:
            if not all(hasattr(self, attr) for attr in
                       (name, name + '_err', bounds_name) + ((name + '_norm_pr',) if gaussian else ())):
                continue
            for key in slots:
                slot, component = key if isinstance(key, tuple) else (key, None)
                def item(attribute):
                    """Read a scalar, dataset value or limb-darkening component."""
                    if scalar and attribute in (name, name + '_err'):
                        value = getattr(self, attribute)
                    else:
                        value = getattr(self, attribute)[slot]

                    if component is None:
                        return value

                    return value[component]
                value = float(item(name))
                error = np.asarray(item(name + '_err'), dtype=float)
                if not np.isfinite(value) or not np.isfinite(error).all() or np.any(error < 0):
                    continue
                uncertainty = float(np.max(error)) if error.size else 0.
                if uncertainty == 0:
                    continue
                width = float(n_sigma) * uncertainty
                bounds = np.array([value - width, value + width])
                if not np.isfinite(bounds).all() or width <= 0 or bounds[0] == bounds[1]:
                    continue
                mean = value
                if round_digits is not None:
                    bounds = np.round(bounds, round_digits)
                    mean = round(value, round_digits)
                    width = round(width, round_digits)
                    # Rounding must never create a zero-width Gaussian or box.
                    if width <= 0 or bounds[0] >= bounds[1]:
                        continue
                # Apply physical limits AFTER rounding so rounding cannot put
                # an eccentricity at one or a period at zero. Use limits that
                # remain representable at the requested GUI precision.
                margin = 10. ** (-max(1, round_digits)) if round_digits is not None else 1e-8
                if name in ('P', 'K', 'mp'):
                    bounds[0] = max(bounds[0], margin)
                elif name in ('jitt','tra_jitt','pl_a','pl_rad','tra_dil'):
                    bounds[0] = max(bounds[0], 0.)
                elif name == 'e':
                    bounds[0] = max(bounds[0], 0.)
                    bounds[1] = min(bounds[1], 1. - margin)
                elif name == 'i':
                    bounds[0] = max(bounds[0], 0.)
                    bounds[1] = min(bounds[1], 180.)
                if bounds[0] >= bounds[1]:
                    continue
                if component is None:
                    getattr(self, bounds_name)[slot] = bounds
                else:
                    getattr(self, bounds_name)[slot][component] = bounds
                if gaussian:
                    prior = item(name + '_norm_pr')
                    prior[:] = [mean, width, True]
                    if hasattr(self,name+'_jeff_pr'):
                        item(name + '_jeff_pr')[2] = False
                changes.append(dict(parameter=name, slot=int(slot), bounds=bounds.copy(),
                                    mean=mean, sigma=width, gaussian=bool(gaussian)))
                if component is not None:
                    changes[-1]['component'] = component

        # Publish once, after all bounds and selected priors are updated.
        if sync_gui:
            reference = globals().get('_fit_prior_gui_sync')
            callback = reference() if reference is not None else None
            if callback is not None:
                callback(self, changes, round_digits)
        return changes

    def suggest_simplex_settings(self, apply=False):
        self.prepare_for_mcmc(rtg=self.rtg)
        options = suggest_simplex_options(self, self.par_for_mcmc, self.b_for_mcmc)
        if apply:
            self.Simplex_opt = dict(self.Simplex_opt, **options)
            self.Simplex_auto = True
        return options

    def suggest_scipy_settings(self, apply=False):
        """Suggest TNC settings for the current free parameters and bounds.

        Applying also enables per-parameter TNC scaling on subsequent fits.
        GUI scalar controls remain under the user's control.
        """
        self.prepare_for_mcmc(rtg=self.rtg)
        suggested = suggest_tnc_options(self.par_for_mcmc, self.b_for_mcmc,
                                        self.mod_dynamical,
                                        reference_scales=tnc_parameter_scales(self, self.par_for_mcmc))
        if apply:
            self.TNC_opt = scipy_minimizer_options('TNC', self.TNC_opt)
            self.TNC_opt.update(suggested)
            self.SciPy_auto_scale = True
            self.TNC_relative_eps = True
            self.TNC_eps_percent = .01 if self.mod_dynamical else .0001
        return suggested

    def fitting_sequence(self, return_flag=False, **options):
        """Run the configured RV-only Fortran stages, passing fitted values on."""
        from magnetic_cycle import active as cycle_active
        from mix_priors import enabled as mix_priors_enabled
        if cycle_active(self) or mix_priors_enabled(self):
            options = dict(options, minimize_fortran=False)
            return self.fitting(return_flag=return_flag, **options)
        stages = []
        for stage, default in ((1, 'LM'), (2, 'Nelder-Mead')):
            method = getattr(self, f'Fortran_min_use_{stage}', default)
            count = getattr(self, f'Fortran_min_N_use_{stage}', 1)
            if method not in ('LM', 'Nelder-Mead'):
                raise ValueError(f'Unsupported Fortran minimizer: {method}')
            if isinstance(count, (bool, np.bool_)) or not isinstance(count, (int, np.integer)) or count < 0:
                raise ValueError('Fortran minimizer run counts must be nonnegative integers')
            stages.append((method, int(count)))
        if options.get('doGP', False) or not options.get('minimize_fortran', True):
            raise ValueError('Fortran minimizer stages require RV fitting without a GP')
        if not options.get('outputfiles', [1, 1, 1])[1]:
            raise ValueError('Fortran minimizer stages require fitted parameter output')
        shared_rv_convention = self.mod_dynamical and (
            self.copl_incl or session_jacobi_convention(self) == 'ttvfast')
        if (options.get('minimize_fortran', True) and shared_rv_convention
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)):
            from native_joint_fit import unsupported_reason
            if unsupported_reason(self) is None:
                self.fit_native(None)
                self.flag = 1
                return self.flag if return_flag else None
        if (self.type_fit.get('AST') and self.use_ast_hipp_gaia
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)):
            from native_absolute_astrometry import backend
            if backend(self) == 'native':
                from native_joint_fit import unsupported_reason
                if unsupported_reason(self) is None:
                    self.fit_native(None)
                    self.flag = 1
                    return self.flag if return_flag else None
            run_SciPyOp(self)
            self.flag = 0 if self.bound_error else 1
            return self.flag if return_flag else None

        from relative_astrometry import enabled as relative_enabled
        if relative_enabled(self) and not getattr(self, '_relative_model_refresh', False):
            if options.get('minimize_fortran', True):
                self.fit_native()
                self.flag = 1
                return 1 if return_flag else None
        from stellar_parameters import fitted_stellar
        if fitted_stellar(self):
            from native_joint_fit import unsupported_reason
            reason = unsupported_reason(self)
            if reason is None:
                self.fit_native()
                self.flag = 1
                return 1 if return_flag else None
            print(f'Native stellar fit does not support {reason}; using SciPy.', flush=True)
            return self.fitting(minimize_fortran=False, return_flag=return_flag,
                                **{k: v for k, v in options.items() if k != 'minimize_fortran'})
        if getattr(self, 'mass_parameterization', False):
            from native_model_results import rv_only_model
            if rv_only_model(self) and not self.type_fit.get('AST', False):
                return self.fitting(minimize_fortran=False, return_flag=return_flag,
                                    **{k: v for k, v in options.items() if k != 'minimize_fortran'})
            from native_joint_fit import unsupported_reason
            if unsupported_reason(self) is None:
                self.fit_native()
                self.flag = 1
                return 1 if return_flag else None
            return self.fitting(minimize_fortran=False, return_flag=return_flag, **{k: v for k, v in options.items() if k != 'minimize_fortran'})

        types = self.type_fit
        rv_only = types.get('RV', False) and not any(
            types.get(name, False) for name in ('Transit', 'TTV', 'AST')
        )
        from native_joint_fit import has_enabled_priors
        if not rv_only and has_enabled_priors(self):
            self.fit_native()
            self.flag = 1
            return self.flag if return_flag else None
        options = dict(options)
        options.pop('minimize_loglik', None)
        options.pop('amoeba_starts', None)
        start_time = time.perf_counter()
        if not any(count for _, count in stages):
            # Both stages disabled means evaluate the current model, never optimize.
            self.flag = self.fitting(minimize_loglik=True, amoeba_starts=0,
                                     return_flag=True, **options)
        else:
            for stage, (method, count) in enumerate(stages, start=1):
                for iteration in range(count):
                    print(f'Fortran stage {stage}: {method}, run {iteration + 1}/{count}')
                    # Restore the solver budget used before the GUI stages:
                    # Keplerian fits allow up to 20 internal restarts, stopping
                    # early at convergence; N-body simplex used one restart.
                    configured = getattr(self, 'fortran_optimizer_options', {})
                    starts = ((configured.get('lm', {}).get('maxiter', 0) or 200) if method == 'LM' else
                              configured.get('simplex', {}).get('restarts', 0) or
                              (1 if getattr(self, 'mod_dynamical', False) else 20))
                    self.flag = self.fitting(minimize_loglik=(method == 'Nelder-Mead'),
                                             amoeba_starts=starts, return_flag=True, **options)
                    if self.flag != 1:
                        print(f'--- Fortran sequence (failed): {time.perf_counter() - start_time:.5f} seconds ---')
                        return self.flag if return_flag else None
        print(f'--- Fortran sequence total: {time.perf_counter() - start_time:.5f} seconds ---')
        return self.flag if return_flag else None

    def fitting(self, minimize_fortran=True, minimize_loglik=False, fileinput=False, doGP=False, kernel_id=-1, filename='Kep_input', outputfiles=[1,1,1], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=None, model_max=None, model_min=None, calculate_transit_model=None, calculate_transit_events=None): # run the fit which will either minimize chi^2 or loglik.
        '''
         eps, dt - accuracy and step for the integration in dynamical case, in keplerian case ignored, just given for input consistency
         which value to minimize (used for calling an appropriate fortran program)
         amoeba_starts=0 evaluates the current model without optimization, including astrometry.
        '''

        # Omitted options retain the saved grid, including internal joint refreshes.
        if npoints is not None:
            self.model_npoints = npoints
        if model_max is not None:
            self.model_max = model_max
        if model_min is not None:
            self.model_min = model_min

        from mass_parameterization import sync_amplitudes
        sync_amplitudes(self)
        from mix_priors import enabled as mix_priors_enabled
        from stellar_parameters import fitted_stellar
        requires_joint_prior = any(self.type_fit.get(name, False) for name in ('Transit', 'TTV', 'AST'))
        requires_joint_prior = requires_joint_prior or fitted_stellar(self) or getattr(self, 'mass_parameterization', False)
        if (mix_priors_enabled(self) and (not minimize_fortran or doGP or requires_joint_prior)
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)):
            run_SciPyOp(self, kernel_id=kernel_id, evaluate_only=amoeba_starts == 0)
            self.flag = 0 if self.bound_error else 1
            return self.flag if return_flag else None
        shared_rv_convention = self.mod_dynamical and (
            self.copl_incl or session_jacobi_convention(self) == 'ttvfast')
        if (minimize_fortran and shared_rv_convention
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)):
            from native_joint_fit import unsupported_reason
            if unsupported_reason(self) is None:
                self.fit_native('evaluate' if amoeba_starts == 0 else ('Simplex' if minimize_loglik else 'LM'))
                self.flag = 1
                return self.flag if return_flag else None
        if (self.type_fit.get('AST') and self.use_ast_hipp_gaia
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)):
            from native_absolute_astrometry import backend
            if minimize_fortran and backend(self) == 'native':
                from native_joint_fit import unsupported_reason
                if unsupported_reason(self) is None:
                    self.fit_native('evaluate' if amoeba_starts == 0 else ('Simplex' if minimize_loglik else 'LM'))
                    self.flag = 1
                    return self.flag if return_flag else None
            run_SciPyOp(self, evaluate_only=amoeba_starts == 0)
            self.flag = 0 if self.bound_error else 1
            return self.flag if return_flag else None

        from relative_astrometry import enabled as relative_enabled
        if relative_enabled(self) and not getattr(self, '_relative_model_refresh', False):
            if minimize_fortran:
                self.fit_native('evaluate' if amoeba_starts == 0 else ('Simplex' if minimize_loglik else 'LM'))
                self.flag = 1
                return 1 if return_flag else None
        from stellar_parameters import fitted_stellar
        from native_model_results import rv_only_model
        if (rv_only_model(self) and not self.type_fit.get('AST', False)
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)
                and getattr(self, 'mass_parameterization', False)
                and not fitted_stellar(self)):
            minimize_fortran = False
        if (minimize_fortran and fitted_stellar(self)
                and not getattr(self, '_magnetic_cycle_orbital_refresh', False)):
            from native_joint_fit import unsupported_reason
            reason = unsupported_reason(self)
            if not doGP and reason is None:
                self.fit_native('evaluate' if amoeba_starts == 0 else ('Simplex' if minimize_loglik else 'LM'))
                self.flag = 1
                return 1 if return_flag else None
            print(f'Native stellar fit does not support {reason or "Gaussian processes"}; using SciPy.', flush=True)
            minimize_fortran = False
        if minimize_fortran and getattr(self, 'mass_parameterization', False) and amoeba_starts > 0:
            from native_joint_fit import unsupported_reason
            if unsupported_reason(self) is None:
                self.fit_native('Simplex' if minimize_loglik else 'LM')
                self.flag = 1
                return 1 if return_flag else None
            minimize_fortran = False

        from magnetic_cycle import active as cycle_active
        if cycle_active(self) and not getattr(self, '_magnetic_cycle_orbital_refresh', False):
            minimize_fortran = False

        if calculate_transit_events is not None:
            self.calculate_transit_events = bool(calculate_transit_events)
        if calculate_transit_model is not None:
            self.calculate_transit_model = bool(calculate_transit_model)
        if minimize_fortran and not any(len(data) for data in self.rv_data_sets.values()):
            self._clear_rv_results()
            has_transit_times = any(len(data) for data in getattr(self, 'tra_data_sets', {}).values())
            has_timing = any(len(data) and bool(data[4]) for data in getattr(self, 'ttv_data_sets', {}).values())
            if bool(outputfiles[2]) and (getattr(self, 'calculate_transit_model', True) or getattr(self, 'calculate_transit_events', False)) and (has_transit_times or has_timing):
                self.update_model_curves()
            return 0 if return_flag else None

        from native_model_results import shared_model_reason, clear_transit_models, rv_only_model
        reason = shared_model_reason(self)
        for result in (self.rvmod, self.fit_results):
            clear_transit_models(result, reason or 'not calculated')
        self._use_shared_plot_model = bool(outputfiles[2]) and reason is None

        eps = eps * 1e-13
        dt  = dt  * 86400.0

#        check_temp_RV_file(self)

        # bug fix. TBF
        self.bound_error = False
        self.bound_error_msg = ""
        #########################

        if (minimize_loglik):
            minimized_value = 'loglik'
        else:
            minimized_value = 'chi2'

        # which mode to use, analogously as above

        if(self.mod_dynamical):
            mod='dyn'
        else:
            mod='kep'

        mixed = getattr(self, 'mixed_fit', {0: [False]})
        mixed_enabled = self.mod_dynamical and bool(np.asarray(mixed[0]).item())
        dyn_planets = None
        if mixed_enabled:
            dyn_planets = np.asarray(mixed[1])[[i for i in range(9) if self.use_planet[i]]]
            if not np.all(np.isin(dyn_planets, [0, 1])):
                raise ValueError('Mixed RV planet flags must be 0 or 1')

        hkl = int(self.hkl)
#        from .rvmod import Rvfit
        #rvmod = Rvfit()
 
        def create_args():
            rv_off = []
            rv_jit = []

            for i in range(len(self.rv_data_sets)):
                if len(self.rv_data_sets[i]) == 0:
                    continue
                rv_off.append([self.rvoff[i], int(self.rvoff_use[i])])
                rv_jit.append([self.jitt[i], int(self.jitt_use[i])])

            array_npl = []

            #for i in range(self.npl): # K,P,e,w,M,i,cap0m for each planet, and information which ones we use
            for i in range(9):
                if not bool(self.use_planet[i]):
                    continue 
                array_npl.append([[self.K[i],    int(self.K_use[i])],
                                  [self.P[i],    int(self.P_use[i])],
                                  [self.e[i],    int(self.e_use[i])],
                                  [self.w[i],    int(self.w_use[i])],
                                  [self.M0[i],   int(self.M0_use[i])],
                                  [self.i[i],    int(self.i_use[i])],
                                  [self.Node[i],    int(self.Node_use[i])],
                           [self.omega_dot[i], int(self.omega_dot_use[i])],
                           [0, 0],
                           [0, 0],
                           [0, 0],
                           [0, 0],
                           [0, 0],
                           [0, 0],
                           [self.e_sinw[i], int(self.e_sinw_use[i])],
                           [self.e_cosw[i], int(self.e_cosw_use[i])],
                           [self.lamb[i], int(self.lamb_use[i])]])


            rvs_files = []
            jd, rvs, sig, ids = [], [], [], []
 
            for z in range(len(self.rv_data_sets)):
    
                if len(self.rv_data_sets[z]) == 0:
                    continue
                else:
                    jd = np.append(jd, self.rv_data_sets[z][0], axis = 0)
                    rvs = np.append(rvs, self.rv_data_sets[z][1], axis = 0)
                    sig = np.append(sig, self.rv_data_sets[z][2], axis = 0)
                    ids = np.append(ids, np.asarray(self.rv_data_sets[z][3], dtype=float)+1, axis = 0)
 
            rvs_files = np.array([jd, rvs, sig, ids]).T
 
            from fortran_optimizer_options import option_vector
            from rv_fit_constraints import session_constraints
            self.rvmod.init_args(rvs_files, array_npl, self.epoch, hkl,
                         get_RV=outputfiles[0], get_best_par=outputfiles[1],
                         get_fit_model=int(bool(outputfiles[2]) and not getattr(self, "_use_shared_plot_model", False)),
                         rv_jitt=rv_jit, rv_ofset=rv_off, npl_pos = self.use_planet,
                         lin_trend_in=[self.rv_lintr,int(self.rv_lintr_use)],
                         quad_trend_in=[self.rv_quadtr,int(self.rv_quadtr_use)],
                         dyn_eps=eps, dyn_dt=dt, amoeba_iter=amoeba_starts, timeout=fortran_kill,
                         rv_model_npoints=self.model_npoints, rv_model_max=self.model_max, rv_model_min=self.model_min,
                         rv_gr_flag=int(self.gr_flag), stellar_mass=self.params.stellar_mass,
                         ndset=self.ndset, ndata=None, nplanet=None,
                         dyn_planets=dyn_planets,coplar_inc=int(self.copl_incl),jit_flag = int(self.jit_flag),
                         coplanar_reference=reference_index(self) if self.mod_dynamical else None,
                         optimizer_options=option_vector(self, 'simplex' if minimize_loglik else 'lm'),
                         fit_constraints=session_constraints(self))

        program = '%s/lib/fr/%s_%s' % (self.cwd, minimized_value, mod + ('+' if mixed_enabled else ''))
        if minimize_fortran == True and doGP ==False:

            create_args()


            self = run_Fort(self,mod,minimize_loglik=minimize_loglik)

        else:
            self = run_SciPyOp(self, kernel_id=kernel_id, evaluate_only=amoeba_starts == 0)
            if self.bound_error:
                return 0 if return_flag else None
            # return_results already evaluated the final plotting models. A
            # second native refresh overwrites SciPy errors (and joint lnL).
            return self.flag if return_flag else None

 
        if self.flag==1: # or self.rtg[0] == True

            self.fit_results = dill.copy(self.rvmod)
            self.stat_saved=self.fit_results.stat_array_saved

            self.model_saved=bool(outputfiles[2])
            self.fit_performed=True
            if(self.fit_results.stat_array_saved):
                self.fitting_method=program
            self.update_with_fit_results()
            if self._use_shared_plot_model:
                # The legacy RV API resolves epoch=0 to its first observation.
                model_epoch = self.fit_results.epoch if self.epoch == 0 else self.epoch
                self.update_model_curves(epoch=model_epoch,
                                         step=dt/86400.0 if dt > 0 else None,
                                         tolerance=eps)
            elif (bool(outputfiles[2]) and getattr(self, 'calculate_transit_events', False)
                  and not rv_only_model(self)):
                model_epoch = self.fit_results.epoch if self.epoch == 0 else self.epoch
                self.update_transit_events(epoch=model_epoch,
                                          step=dt/86400.0 if dt > 0 else None,
                                          tolerance=eps)
#            self.correct_elements() #because amoeba might make things wrong here
 

#        del re, Rvfit
#        gc.collect()

        if (return_flag):
            return self.flag
        else:
            return


    # if you want to temporarily change use flags and run a new fit, use this wrapper
    def quick_overwrite_use_and_fit(self,useflags,minimize_loglik=False, fileinput=False, filename='Kep_input', outputfiles=[1,1,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 500, model_min=0):
        oldflags=self.overwrite_use(useflags,save=True)
        
        if self.type_fit["Transit"] == True or self.type_fit["TTV"] == True or self.type_fit["AST"] == True:
            minimize_fortran = False
        else:
            minimize_fortran = True
            
        
        self.fitting(minimize_loglik=minimize_loglik,fileinput=fileinput,filename=filename, minimize_fortran=minimize_fortran,
        amoeba_starts=amoeba_starts,outputfiles=outputfiles, eps=eps,dt=dt,timeout_sec=timeout_sec,print_stat=print_stat, fortran_kill=fortran_kill )
        self.overwrite_use(oldflags,save=False)
        return

    # if you want to temporarily change initial parameters and run a new fit, use this wrapper
    def quick_overwrite_params_and_fit(self,params,minimize_loglik=True, fileinput=False, filename='Kep_input',outputfiles=[1,1,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False):
        oldparams=self.overwrite_params(params,save=True)
        
        if self.type_fit["Transit"] == True or self.type_fit["TTV"] == True or self.type_fit["AST"] == True:
            minimize_fortran = False
        else:
            minimize_fortran = True        
        
        if (return_flag):
            flag=self.fitting(minimize_loglik=minimize_loglik,fileinput=fileinput,filename=filename, minimize_fortran=minimize_fortran,
            amoeba_starts=amoeba_starts,outputfiles=outputfiles,eps=eps,dt=dt,timeout_sec=timeout_sec,print_stat=print_stat, return_flag=True, fortran_kill=fortran_kill, npoints=self.model_npoints, model_max = self.model_max, model_min = self.model_min)
            self.overwrite_params(oldparams,save=False)
            return flag
        else:
            self.fitting(minimize_loglik=minimize_loglik,fileinput=fileinput,filename=filename,amoeba_starts=amoeba_starts,outputfiles=outputfiles,eps=eps,dt=dt,timeout_sec=timeout_sec,print_stat=print_stat, fortran_kill=fortran_kill, npoints=self.model_npoints, model_max = self.model_max, model_min = self.model_min)
            self.overwrite_params(oldparams,save=False)
            return

    def minimize_one_param_K(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_K(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_P(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_P(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_e(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_e(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_w(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_w(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_M0(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_M0(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_inclination(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_inclination(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_lineofnodes(self,planet,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_lineofnodes(planet,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_offset(self,dataset,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_offset(dataset,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_jitter(self,dataset,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_jitter(dataset,True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return

    def minimize_one_param_linear_trend(self,minimize_loglik=True, fileinput=False, filename='Kep_input', outputfiles=[1,0,0], amoeba_starts=1, eps=1, dt=1, fortran_kill=300, timeout_sec=600, print_stat=False, return_flag=False, npoints=1000, model_max = 600, model_min =0):
        useflags=use_flags([False]*60,[False]*60,[False]*70,False,False)
        useflags.update_use_linear_trend(True)
        self.quick_overwrite_use_and_fit(useflags,minimize_loglik=minimize_loglik, fileinput=fileinput, filename=filename, amoeba_starts=amoeba_starts, outputfiles=outputfiles, eps=eps, dt=dt, timeout_sec=timeout_sec, print_stat=print_stat, fortran_kill=fortran_kill)
        return


#### prep. #########
    def __setstate__(self, state):
        """Restore saved conventions before template defaults are applied."""
        self.__dict__.update(state)
        from orbital_conventions import migrate_loaded
        migrate_loaded(self)

    def prepare_for_mcmc(self, rtg=[True,False,False,False], customdatasetlabels=[]):
        '''Prepare bounds and par array needed for the MCMC'''
        from orbital_conventions import ensure_settings
        ensure_settings(self)
        from absolute_astrometry import ensure_dataset_selection
        ensure_dataset_selection(self)
        ensure_orbit_convention(self)

        ensure_dilution_parameters(self)
        from stellar_density import ensure_density_settings, density_limits
        ensure_density_settings(self)
        if self.rho:
            density_limits(self)
        prepare_transit_limb_darkening(self)
        preparingwarnings=Warning_log([],'Preparing for MCMC')
        # put together bounds for K,P,e,w,M0, so they are in an order we are used to

        rtg=self.rtg

        # Snapshot the packing order; posterior results must return to these slots.
        self.mcmc_dataset_slots = tuple(
            i for i in range(len(self.rv_data_sets)) if len(self.rv_data_sets[i]))
        self.mcmc_planet_slots = tuple(np.flatnonzero(self.use_planet))

        par = []
        flag = []
        par_str = []
        bounds = []
        prior_nr = []
        prior_jeff = []

        for i in self.mcmc_dataset_slots:
            par.append(self.rvoff[i]) #
            par_str.append(self.rvoff_str[i])
            bounds.append(self.rvoff_bounds[i])
            prior_nr.append(self.rvoff_norm_pr[i])
            prior_jeff.append(self.rvoff_jeff_pr[i])

            if rtg == [False,False,True,True]:
                flag.append(False) #
            elif rtg == [False,False,True,False]:
                flag.append(False) #
            elif rtg == [False,False,False,False]:
                flag.append(False) #
            else:
                flag.append(self.rvoff_use[i]) #


        for i in self.mcmc_dataset_slots:
            par.append(self.jitt[i]) #
            par_str.append(self.jitt_str[i]) #
            bounds.append(self.jitt_bounds[i])
            prior_nr.append(self.jitt_norm_pr[i])
            prior_jeff.append(self.jitt_jeff_pr[i])

            if rtg == [False,False,True,True]:
                flag.append(False) #
            elif rtg == [False,False,True,False]:
                flag.append(False) #
            elif rtg == [False,False,False,False]:
                flag.append(False) #
            else:
                flag.append(self.jitt_use[i])


       # for i  in range(self.npl):
        from mass_parameterization import ensure_mass_settings, amplitude_root
        ensure_mass_settings(self)
        amplitude = amplitude_root(self)
        for i in self.mcmc_planet_slots:

            par.append(getattr(self, amplitude)[i]) #
            par.append(self.P[i]) #

            if self.hkl == True:
                par.append(self.e_sinw[i]) #
                par.append(self.e_cosw[i]) #
                par.append(self.lamb[i]) #
            else:
                par.append(self.e[i]) #
                par.append(self.w[i]) #
                par.append(self.M0[i]) #

            par.append(self.i[i]) #
            par.append(self.Node[i]) #

            if rtg == [False,False,True,True] and not (getattr(self, 'mass_parameterization', False) and self.mod_dynamical):
                flag.append(False) #
            elif rtg == [False,False,True,False] and not (getattr(self, 'mass_parameterization', False) and self.mod_dynamical):
                flag.append(False) #
            else:
                flag.append(getattr(self, amplitude + '_use')[i])                

            flag.append(self.P_use[i]) #

            if self.hkl == True:
                flag.append(self.e_sinw_use[i]) #
                flag.append(self.e_cosw_use[i]) #
            else:
                flag.append(self.e_use[i]) #
                flag.append(self.w_use[i]) #

            if rtg == [False,False,True,True] and not (getattr(self, 'mass_parameterization', False) and self.mod_dynamical):
                flag.append(False) #
            elif rtg == [False,False,True,False] and not (getattr(self, 'mass_parameterization', False) and self.mod_dynamical):
                flag.append(False) #
            else:
                if self.hkl == True:
                    flag.append(self.lamb_use[i])
                else:
                    flag.append(self.M0_use[i])

            flag.append(self.i_use[i] and (not (self.mod_dynamical and self.copl_incl)
                                         or i == reference_slot(self)))

            if rtg == [False,False,True,True] and not (getattr(self, 'mass_parameterization', False) and self.mod_dynamical):
                flag.append(False) #
            elif rtg == [False,False,True,False] and not (getattr(self, 'mass_parameterization', False) and self.mod_dynamical):
                flag.append(False) #
            else:
                flag.append(self.Node_use[i])

            par_str.append(getattr(self, amplitude + '_str')[i])
            par_str.append(self.P_str[i])

            bounds.append(getattr(self, amplitude + '_bound')[i])
            bounds.append(self.P_bound[i])

            prior_nr.append(getattr(self, amplitude + '_norm_pr')[i])
            prior_nr.append(self.P_norm_pr[i])

            prior_jeff.append(getattr(self, amplitude + '_jeff_pr')[i])
            prior_jeff.append(self.P_jeff_pr[i])


            if self.hkl == True:

                par_str.append(self.e_sinw_str[i])
                par_str.append(self.e_cosw_str[i])
                par_str.append(self.lamb_str[i])

                bounds.append(self.e_sinw_bound[i])
                bounds.append(self.e_cosw_bound[i])
                bounds.append(self.lamb_bound[i])

                prior_nr.append(self.e_sinw_norm_pr[i])
                prior_nr.append(self.e_cosw_norm_pr[i])
                prior_nr.append(self.lamb_norm_pr[i])

                prior_jeff.append(self.e_sinw_jeff_pr[i])
                prior_jeff.append(self.e_cosw_jeff_pr[i])
                prior_jeff.append(self.lamb_jeff_pr[i])

            else:
                par_str.append(self.e_str[i])
                par_str.append(self.w_str[i])
                par_str.append(self.M0_str[i])

                bounds.append(self.e_bound[i])
                bounds.append(self.w_bound[i])
                bounds.append(self.M0_bound[i])

                prior_nr.append(self.e_norm_pr[i])
                prior_nr.append(self.w_norm_pr[i])
                prior_nr.append(self.M0_norm_pr[i])

                prior_jeff.append(self.e_jeff_pr[i])
                prior_jeff.append(self.w_jeff_pr[i])
                prior_jeff.append(self.M0_jeff_pr[i])

            par_str.append(self.i_str[i])
            par_str.append(self.Node_str[i] )

            bounds.append(self.i_bound[i])
            bounds.append(self.Node_bound[i])

            prior_nr.append(self.i_norm_pr[i])
            prior_nr.append(self.Node_norm_pr[i])

            prior_jeff.append(self.i_jeff_pr[i])
            prior_jeff.append(self.Node_jeff_pr[i])



        par.append(self.rv_lintr)
        #flag.append(self.rv_lintr_use)
        par_str.append(self.rv_lintr_str[0])
        bounds.append(self.rv_lintr_bounds[0])
        prior_nr.append(self.rv_lintr_norm_pr[0])
        prior_jeff.append(self.rv_lintr_jeff_pr[0])


        par.append(self.rv_quadtr)
        #flag.append(self.rv_quadtr_use)
        par_str.append(self.rv_quadtr_str[0])
        bounds.append(self.rv_quadtr_bounds[0])
        prior_nr.append(self.rv_quadtr_norm_pr[0])
        prior_jeff.append(self.rv_quadtr_jeff_pr[0])

        if rtg == [False,False,True,True]:
            flag.append(False) #
            flag.append(False) #
        elif rtg == [False,False,True,False]:
            flag.append(False) #
            flag.append(False) #
        else:
            flag.append(self.rv_lintr_use) #
            flag.append(self.rv_quadtr_use)


        if rtg[1] == True:# and self.type_fit['RV'] == True:
            if self.gp_kernel == 'RotKernel':
                for i in range(4):
                    par.append(self.GP_rot_params[i])
                    flag.append(self.GP_rot_use[i])
                    par_str.append(self.GP_rot_str[i])
                    bounds.append(self.GP_rot_bounds[i])
                    prior_nr.append(self.GP_rot_norm_pr[i])
                    prior_jeff.append(self.GP_rot_jeff_pr[i])

            elif self.gp_kernel == 'SHOKernel':
                for i in range(3):
                    par.append(self.GP_sho_params[i])
                    flag.append(self.GP_sho_use[i])
                    par_str.append(self.GP_sho_str[i])
                    bounds.append(self.GP_sho_bounds[i])
                    prior_nr.append(self.GP_sho_norm_pr[i])
                    prior_jeff.append(self.GP_sho_jeff_pr[i])

            elif self.gp_kernel == 'Matern32':
                for i in range(3):
                    par.append(self.GP_mat_params[i])
                    flag.append(self.GP_mat_use[i])
                    par_str.append(self.GP_mat_str[i])
                    bounds.append(self.GP_mat_bounds[i])
                    prior_nr.append(self.GP_mat_norm_pr[i])
                    prior_jeff.append(self.GP_mat_jeff_pr[i])
                    
            elif self.gp_kernel == 'RealTerm':
                for i in range(2):
                    par.append(self.GP_drw_params[i])
                    flag.append(self.GP_drw_use[i])
                    par_str.append(self.GP_drw_str[i])
                    bounds.append(self.GP_drw_bounds[i])
                    prior_nr.append(self.GP_drw_norm_pr[i])
                    prior_jeff.append(self.GP_drw_jeff_pr[i])
 

            elif self.gp_kernel == 'dSHOKernel':
                for i in range(6):
                    par.append(self.GP_double_sho_params[i])
                    flag.append(self.GP_double_sho_use[i])
                    par_str.append(self.GP_double_sho_str[i])
                    bounds.append(self.GP_double_sho_bounds[i])
                    prior_nr.append(self.GP_double_sho_norm_pr[i])
                    prior_jeff.append(self.GP_double_sho_jeff_pr[i])



        #for i  in range(self.npl):

        for i in self.mcmc_planet_slots:

            par.append(self.t0[i])
            par.append(self.pl_a[i])
            par.append(self.pl_rad[i])

            par_str.append(self.t0_str[i])
            par_str.append(self.stellar_rho_str if self.rho else self.pl_a_str[i])
            par_str.append(self.pl_rad_str[i])

            bounds.append(self.t0_bound[i])
            bounds.append(self.stellar_rho_bounds if self.rho else self.pl_a_bound[i])
            bounds.append(self.pl_rad_bound[i])

            prior_nr.append(self.t0_norm_pr[i])
            prior_nr.append(self.stellar_rho_norm_pr if self.rho else self.pl_a_norm_pr[i])
            prior_nr.append(self.pl_rad_norm_pr[i])

            prior_jeff.append(self.t0_jeff_pr[i])
            prior_jeff.append(self.stellar_rho_jeff_pr if self.rho else self.pl_a_jeff_pr[i])
            prior_jeff.append(self.pl_rad_jeff_pr[i])

            if rtg[2] == False:
                flag.append(False) #
                flag.append(False) #
                flag.append(False)
            else:
                flag.append(self.t0_use[i])
                flag.append(self.pl_a_use[i] and not getattr(self, 'stellar_mass_radius', False) and (not self.rho or i == self.mcmc_planet_slots[0]))
                flag.append(self.pl_rad_use[i])


       # if rtg[3] == True: # and self.type_fit['Transit'] == True:


        for i in range(len(self.tra_data_sets)):
            if len(self.tra_data_sets[i]) != 0:

                par.append(self.tra_off[i]) #
                par_str.append(self.tra_off_str[i])
                bounds.append(self.tra_off_bounds[i])
                prior_nr.append(self.tra_off_norm_pr[i])
                prior_jeff.append(self.tra_off_jeff_pr[i])

                if rtg[2] == True:
                    flag.append(self.tra_off_use[i]) #
                else:
                    flag.append(False) #                    



        for i in range(len(self.tra_data_sets)):
            if len(self.tra_data_sets[i]) != 0:
                par.append(self.tra_jitt[i]) #
                par_str.append(self.tra_jitt_str[i]) #
                bounds.append(self.tra_jitt_bounds[i])
                prior_nr.append(self.tra_jitt_norm_pr[i])
                prior_jeff.append(self.tra_jitt_jeff_pr[i])


                if rtg[2] == True:
                    flag.append(self.tra_jitt_use[i])
                else:
                    flag.append(False) #



        if rtg[3] == True:
            if self.tra_gp_kernel == 'RotKernel':
                for i in range(4):
                    par.append(self.tra_GP_rot_params[i])
                    par_str.append(self.tra_GP_rot_str[i])
                    bounds.append(self.tra_GP_rot_bounds[i])
                    prior_nr.append(self.tra_GP_rot_norm_pr[i])
                    prior_jeff.append(self.tra_GP_rot_jeff_pr[i])
                    
                    if self.type_fit['Transit'] == True:
                        flag.append(self.tra_GP_rot_use[i])  
                    else:
                        flag.append(False)                  

            elif self.tra_gp_kernel == 'SHOKernel':
                for i in range(3):
                    par.append(self.tra_GP_sho_params[i])
                    par_str.append(self.tra_GP_sho_str[i])
                    bounds.append(self.tra_GP_sho_bounds[i])
                    prior_nr.append(self.tra_GP_sho_norm_pr[i])
                    prior_jeff.append(self.tra_GP_sho_jeff_pr[i])
                    
                    if self.type_fit['Transit'] == True:
                        flag.append(self.tra_GP_sho_use[i])
                    else:
                        flag.append(False)     

            elif self.tra_gp_kernel == 'Matern32':
                for i in range(3):
                    par.append(self.tra_GP_mat_params[i])
                    par_str.append(self.tra_GP_mat_str[i])
                    bounds.append(self.tra_GP_mat_bounds[i])
                    prior_nr.append(self.tra_GP_mat_norm_pr[i])
                    prior_jeff.append(self.tra_GP_mat_jeff_pr[i])

                    if self.type_fit['Transit'] == True:
                        flag.append(self.tra_GP_mat_use[i])
                    else:
                        flag.append(False)   


            elif self.tra_gp_kernel == 'RealTerm':
                for i in range(2):
                    par.append(self.tra_GP_drw_params[i])
                    par_str.append(self.tra_GP_drw_str[i])
                    bounds.append(self.tra_GP_drw_bounds[i])
                    prior_nr.append(self.tra_GP_drw_norm_pr[i])
                    prior_jeff.append(self.tra_GP_drw_jeff_pr[i])

                    if self.type_fit['Transit'] == True:
                        flag.append(self.tra_GP_drw_use[i])
                    else:
                        flag.append(False) 

            elif self.tra_gp_kernel == 'dSHOKernel':
                for i in range(6):
                    par.append(self.tra_GP_double_sho_params[i])
                    par_str.append(self.tra_GP_double_sho_str[i])
                    bounds.append(self.tra_GP_double_sho_bounds[i])
                    prior_nr.append(self.tra_GP_double_sho_norm_pr[i])
                    prior_jeff.append(self.tra_GP_double_sho_jeff_pr[i])

                    if self.type_fit['Transit'] == True:
                        flag.append(self.tra_GP_double_sho_use[i])
                    else:
                        flag.append(False) 


        for i in range(len(self.tra_data_sets)):
            if len(self.tra_data_sets[i]) != 0:
                par.append(self.tra_lintr[i]) #
                par_str.append(self.tra_lintr_str[i]) #
                bounds.append(self.tra_lintr_bounds[i])
                prior_nr.append(self.tra_lintr_norm_pr[i])
                prior_jeff.append(self.tra_lintr_jeff_pr[i])


                if rtg[2] == True:
                    flag.append(self.tra_lintr_use[i])
                else:
                    flag.append(False) #


        for i in range(len(self.tra_data_sets)):
            if len(self.tra_data_sets[i]) != 0:
                par.append(self.tra_quadtr[i]) #
                par_str.append(self.tra_quadtr_str[i]) #
                bounds.append(self.tra_quadtr_bounds[i])
                prior_nr.append(self.tra_quadtr_norm_pr[i])
                prior_jeff.append(self.tra_quadtr_jeff_pr[i])

 
                if rtg[2] == True:
                    flag.append(self.tra_quadtr_use[i])
                else:
                    flag.append(False) #

        for i in self.mcmc_planet_slots:

            par.append(self.omega_dot[i]) #
            flag.append(self.omega_dot_use[i])
            par_str.append(self.omega_dot_str[i]) #
            bounds.append(self.omega_dot_bounds[i])
            prior_nr.append(self.omega_dot_norm_pr[i])
            prior_jeff.append(self.omega_dot_jeff_pr[i])


        #print(len(self.ld_gr))
        for i in range(len(self.tra_data_sets)):
            if len(self.tra_data_sets[i]) == 0 or self.ld_gr[i] != i:
                continue
          #  elif self.npl==0:
          #      continue
            else:
                if self.ld_m[i] == "linear":
                    par.append(self.ld_u_lin[i][0])
                    par_str.append(self.ld_u_lin_str[i][0])
                    bounds.append(self.ld_u_lin_bound[i][0])
                    prior_nr.append(self.ld_u_lin_norm_pr[i][0])
                    prior_jeff.append(self.ld_u_lin_jeff_pr[i][0])
                    
                    if rtg[2] == False:
                        flag.append(False) #
                    else:
                        flag.append(self.ld_u_lin_use[i][0])

                    
                elif self.ld_m[i] ==  "quadratic":
                    for x in range(2):
                        par.append(self.ld_u_quad[i][x])
                        par_str.append(self.ld_u_quad_str[i][x])
                        bounds.append(self.ld_u_quad_bound[i][x])
                        prior_nr.append(self.ld_u_quad_norm_pr[i][x])
                        prior_jeff.append(self.ld_u_quad_jeff_pr[i][x])

                        if rtg[2] == False:
                            flag.append(False) #
                        else:
                            flag.append(self.ld_u_quad_use[i][x])

                elif self.ld_m[i] ==  "nonlinear":
                    for x in range(4):
                        par.append(self.ld_u_nonlin[i][x])
                        par_str.append(self.ld_u_nonlin_str[i][x])
                        bounds.append(self.ld_u_nonlin_bound[i][x])
                        prior_nr.append(self.ld_u_nonlin_norm_pr[i][x])
                        prior_jeff.append(self.ld_u_nonlin_jeff_pr[i][x])

                        if rtg[2] == False:
                            flag.append(False) #
                        else:
                            flag.append(self.ld_u_nonlin_use[i][x])
                            
                            


        if self.get_TTVs[0] == True:
           # for i in range(self.npl):

            for i in range(9):
                if not bool(self.use_planet[i]):
                    continue
                self.get_TTVs[1][i] = [len(par),len(par)+len(self.tra_ttv[i])]                         

                for z in range(len(self.tra_ttv[i])):
                
                    par.append(self.tra_ttv[i][z]) #
                    flag.append(self.tra_ttv_use[i][z])
                    par_str.append(self.tra_ttv_str[i][z]) #
                    bounds.append(self.tra_ttv_bounds[i][z])
                    prior_nr.append(self.tra_ttv_norm_pr[i][z])
                    prior_jeff.append(self.tra_ttv_jeff_pr[i][z])   
               
        # Append dilution after all existing transit/TTV blocks; retain the
        # astrometry and stellar-mass tail offsets used by existing likelihoods.
        self.tra_dil_parameter_indices = {}
        for i in range(len(self.tra_data_sets)):
            if not len(self.tra_data_sets[i]):
                continue
            if rtg[2]:
                validate_dilution(self, i)
            self.tra_dil_parameter_indices[i] = len(par)
            par.append(self.tra_dil[i])
            flag.append(bool(rtg[2] and self.tra_dil_use[i]))
            par_str.append(self.tra_dil_str[i])
            limits = np.array(self.tra_dil_bounds[i], dtype=float)
            if self.tra_dil_jeff_pr[i][2]:
                limits = [max(limits[0], self.tra_dil_jeff_pr[i][0]),
                          min(limits[1], self.tra_dil_jeff_pr[i][1])]
            bounds.append(limits)
            prior_nr.append(self.tra_dil_norm_pr[i])
            prior_jeff.append(self.tra_dil_jeff_pr[i])

        from activity_gp import pack as pack_activity_gp
        pack_activity_gp(self, par, flag, par_str, bounds, prior_nr, prior_jeff)
        from magnetic_cycle import pack as pack_cycle
        pack_cycle(self, par, flag, par_str, bounds, prior_nr, prior_jeff)

        from stellar_parameters import ensure_stellar_settings, radius_mode, validate_stellar_prior
        ensure_stellar_settings(self)
        self.stellar_radius_parameter_index = None
        if radius_mode(self):
            self.stellar_radius_parameter_index = len(par)
            par.append(self.stellar_radius)
            flag.append(self.stellar_radius_use)
            par_str.append(self.stellar_radius_str)
            bounds.append(validate_stellar_prior(self, 'stellar_radius'))
            prior_nr.append(self.stellar_radius_norm_pr)
            prior_jeff.append(self.stellar_radius_jeff_pr)

        pack_velocity(self, par, flag, par_str, bounds, prior_nr, prior_jeff)

       #### Astr. & Stellar parameters #####
       

        par.append(self.ast_alpha[0])
        par_str.append(self.ast_alpha_str[0])
        bounds.append(self.ast_alpha_bound[0])
        prior_nr.append(self.ast_alpha_norm_pr[0])
        prior_jeff.append(self.ast_alpha_jeff_pr[0])
        
        par.append(self.ast_delta[0])
        par_str.append(self.ast_delta_str[0])
        bounds.append(self.ast_delta_bound[0])
        prior_nr.append(self.ast_delta_norm_pr[0])
        prior_jeff.append(self.ast_delta_jeff_pr[0])
        
        
        par.append(self.ast_pi[0])
        par_str.append(self.ast_pi_str[0])
        bounds.append(self.ast_pi_bound[0])
        prior_nr.append(self.ast_pi_norm_pr[0])
        prior_jeff.append(self.ast_pi_jeff_pr[0])        

        par.append(self.ast_mu_alpha[0])
        par_str.append(self.ast_mu_alpha_str[0])
        bounds.append(self.ast_mu_alpha_bound[0])
        prior_nr.append(self.ast_mu_alpha_norm_pr[0])
        prior_jeff.append(self.ast_mu_alpha_jeff_pr[0])
        
        par.append(self.ast_mu_delta[0])
        par_str.append(self.ast_mu_delta_str[0])
        bounds.append(self.ast_mu_delta_bound[0])
        prior_nr.append(self.ast_mu_delta_norm_pr[0])
        prior_jeff.append(self.ast_mu_delta_jeff_pr[0])
        
                      

        if self.type_fit["AST"] and self.use_ast_hipp_gaia == True: 
     
            flag.append(self.ast_alpha_use[0])   
            flag.append(self.ast_delta_use[0])
            flag.append(self.ast_pi_use[0])        
            flag.append(self.ast_mu_alpha_use[0])        
            flag.append(self.ast_mu_delta_use[0])
        else:
            #flag.append(False)   
            [flag.append(False) for _ in range(5)]        
         
         
         
                
        par.append(self.params.stellar_mass)
        flag.append(self.stellar_mass_use or self.use.use_stellar_mass)
        par_str.append(self.stellar_mass_str)
        bounds.append(validate_stellar_prior(self, 'stellar_mass'))
        prior_nr.append(self.stellar_mass_norm_pr)
        prior_jeff.append(self.stellar_mass_jeff_pr)
        
#        print(par)
#        print(flag)
#        print(par_str)
#        print(bounds)


        self.f_for_mcmc = [idx for idx in range(len(flag)) if flag[idx] ==1 ] # indices for fitted parameters

        self.par_for_mcmc = []  # self par_for_mcmc are the fitted parameters
        self.e_for_mcmc = [] # labels for fitted parameters only
        self.b_for_mcmc = [] # labels for fitted parameters only
        self.nr_pr_for_mcmc = [] # labels for fitted parameters only
        self.jeff_pr_for_mcmc = [] # labels for fitted parameters only

        self.parameters = par

       # print(el_str)

        for j in range(len(par)):
            #print(flag[j])
            if flag[j] > 0:
                self.par_for_mcmc.append(float(par[j]))
                self.e_for_mcmc.append(par_str[j])
                self.b_for_mcmc.append(bounds[j])
                self.nr_pr_for_mcmc.append(prior_nr[j])
                self.jeff_pr_for_mcmc.append(prior_jeff[j])



        #np.asarray(self.par_for_mcmc)
        #np.asarray(self.f_for_mcmc)
        #np.asarray(self.e_for_mcmc)
        #np.asarray(self.b_for_mcmc)
        #np.asarray(self.nr_pr_for_mcmc)
        #np.asarray(self.jeff_pr_for_mcmc)
        # self.par_for_mcmc = np.array(self.par_for_mcmc )
      #  self.f_for_mcmc = np.array(self.f_for_mcmc )
       # #print(self.b_for_mcmc)
        self.par_for_mcmc = np.array(self.par_for_mcmc)
        self.f_for_mcmc = np.array(self.f_for_mcmc)
        self.e_for_mcmc = np.array(self.e_for_mcmc)
        self.b_for_mcmc = np.array(self.b_for_mcmc)
        self.nr_pr_for_mcmc = np.asarray(self.nr_pr_for_mcmc, dtype=float).reshape(-1, 3)
        self.jeff_pr_for_mcmc = np.asarray(self.jeff_pr_for_mcmc, dtype=float).reshape(-1, 3)

        from mix_priors import prepare as prepare_mix_priors
        prepare_mix_priors(self)
        from angular_priors import prepare as prepare_angular_priors
        prepare_angular_priors(self)

        # Validate prior-family conflicts before narrowing the free bounds.
        from rv_fit_constraints import jeffreys_bounds
        for index, prior in enumerate(self.jeff_pr_for_mcmc):
            self.b_for_mcmc[index] = jeffreys_bounds(
                self.b_for_mcmc[index], prior, self.e_for_mcmc[index])

        preparingwarnings.print_warning_log()
        return




    def generate_newparams_for_mcmc(self,p):
        newparams=self.params # we will now modify this object to represent values of new parameters
        # now update these parameters which should be updated (use flag True, their indices are indicated by f_for_mcmc array)
        i=0
        for idx in self.f_for_mcmc:
            if (idx<self.ndset):
                newparams.update_offset(idx,p[i])
                i=i+1
            elif (idx<2*self.ndset):
                newparams.update_jitter(idx-self.ndset,p[i])
                i=i+1
            elif (idx<2*self.ndset+7*self.npl):
                nr=idx-2*self.ndset
                x=int(nr/7)
                if (np.mod(nr,7)==0):
                    newparams.update_K(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==1):
                    newparams.update_P(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==2):
                    newparams.update_e(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==3):
                    newparams.update_w(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==4):
                    newparams.update_M0(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==5):
                    newparams.update_inclination(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==6):
                    newparams.update_lineofnodes(x,p[i])
                    i=i+1
            elif (idx<2*self.ndset+7*self.npl+1):
                newparams.update_linear_trend(p[i])
                i=i+1
            elif (idx<2*self.ndset+7*self.npl+1+self.params.GP_params.npar):
                newparams.update_GP_param_value(idx-2*self.ndset-7*self.npl-1,p[i])
                i=i+1


            #else:
            #    newparams.update_stellar_mass(p[i])
        return newparams



    def update_with_mcmc_errors(self,p):

        '''Substitute normal errors with mcmc errors, where + and - errors can be different'''

 
       # print(p)
        i=0
        for idx in self.f_for_mcmc:
            if (idx<self.ndset):
                self.param_errors.update_offset_error(idx,p[i])
                i=i+1
            elif (idx<2*self.ndset):
                self.param_errors.update_jitter_error(idx-self.ndset,p[i])
                i=i+1
            elif (idx<2*self.ndset+7*self.npl):
                nr=idx-2*self.ndset
                x=int(nr/7)
                if (np.mod(nr,7)==0):
                    self.param_errors.update_Kerror(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==1):
                    self.param_errors.update_Perror(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==2):
                    self.param_errors.update_eerror(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==3):
                    self.param_errors.update_werror(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==4):
                    self.param_errors.update_M0error(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==5):
                    self.param_errors.update_inclination_error(x,p[i])
                    i=i+1
                elif (np.mod(nr,7)==6):
                    self.param_errors.update_lineofnodes_error(x,p[i])
                    i=i+1
            elif (idx<2*self.ndset+7*self.npl+1):
                self.param_errors.update_linear_trend_error(p[i])
                i=i+1
            elif (idx<2*self.ndset+7*self.npl+2+self.params.GP_params.npar):
                self.param_errors.update_GP_param_errors(idx-2*self.ndset-7*self.npl-2,p[i])
                #print(idx-2*self.filelist.ndset-7*self.npl-2,p[i])  #TBD!!!

                i=i+1
            else:
                self.param_errors.update_stellar_mass_error(p[i])
        return


 

 



def mcmc_stab(obj,samp_i):

    fit2 = dill.copy(obj)

    ncpus = 40
    random_dir_str = 6
    
    timemax=10000 
    timestep=10
    timeout_sec=10.0
    integrator='mvs'
    
    
    a_threshold = 0.2 # i.e. 10 % in semi-major axis
    e_threshold = 0.95 # i.e. above e>0.95 the system is defined as unstable
    
    
    rand_samp = 1000 # if None then all the samples are integrated
    
    cwd = os.getcwd()
    
    pl1_ind = 0
    pl2_ind = 1
    Per_2 = 0
    Per_1 = 5
    
    newparams = fit2.generate_newparams_for_mcmc(samp_i)
    #fit2.overwrite_params(newparams)
 
    random_dir = randomString(random_dir_str)

  
    run_stability(fit2, timemax=timemax, timestep=timestep, timeout_sec=timeout_sec,  integrator=integrator,stab_save_dir=random_dir)
 

    last_stab = []
    if np.argwhere(np.isnan(fit2.evol_M[pl1_ind])).size > 0:
        last_stab.append(min(min(np.argwhere(np.isnan(fit2.evol_M[pl1_ind])))))
    if np.argwhere(np.isnan(fit2.evol_M[pl2_ind])).size > 0:
        last_stab.append(min(min(np.argwhere(np.isnan(fit2.evol_M[pl2_ind])))))
 
    
    last_stab.append(min(np.argwhere( fit2.evol_a[pl1_ind] > fit2.evol_a[pl1_ind] +fit2.evol_a[pl1_ind]*a_threshold ),default=len(fit2.evol_a[pl1_ind])))            
    last_stab.append(min(np.argwhere( fit2.evol_a[pl2_ind] > fit2.evol_a[pl2_ind] +fit2.evol_a[pl2_ind]*a_threshold ),default=len(fit2.evol_a[pl2_ind])) )    
    last_stab.append(min(np.argwhere( fit2.evol_a[pl1_ind] < fit2.evol_a[pl1_ind] -fit2.evol_a[pl1_ind]*a_threshold ),default=len(fit2.evol_a[pl1_ind])) )           
    last_stab.append(min(np.argwhere( fit2.evol_a[pl2_ind] < fit2.evol_a[pl2_ind] -fit2.evol_a[pl2_ind]*a_threshold ),default=len(fit2.evol_a[pl2_ind])) )  
    
    last_stab.append(min(np.argwhere( fit2.evol_e[pl1_ind] > e_threshold ),default=len(fit2.evol_e[pl1_ind])) )
    last_stab.append(min(np.argwhere( fit2.evol_e[pl2_ind] > e_threshold ),default=len(fit2.evol_e[pl2_ind])) )
 

    last_stable = int(min(last_stab)-1)


    stable = fit2.evol_T[pl1_ind][last_stable]
 

    
    Prat = fit2.evol_Per[pl2_ind][0:last_stable] / fit2.evol_Per[pl1_ind][0:last_stable]        

    lambda1  = (fit2.evol_M[pl1_ind][0:last_stable]    + fit2.evol_p[pl1_ind][0:last_stable]   + 0)%360
    lambda2  = (fit2.evol_M[pl2_ind][0:last_stable]    + fit2.evol_p[pl2_ind][0:last_stable]   + 0)%360

 
 
    mean_e1 = np.mean(fit2.evol_e[pl1_ind][0:last_stable])
    min_e1 = min(fit2.evol_e[pl1_ind][0:last_stable], default=0)
    max_e1 = max(fit2.evol_e[pl1_ind][0:last_stable], default=0.99)
    ampl_e1 = (max_e1 - min_e1) / 2.0

    mean_e2 = np.mean(fit2.evol_e[pl2_ind][0:last_stable])
    min_e2 = min(fit2.evol_e[pl2_ind][0:last_stable], default=0)
    max_e2 = max(fit2.evol_e[pl2_ind][0:last_stable], default=0.9)
    ampl_e2 = (max_e2 - min_e2) / 2.0
    
    theta      = {k: [ ] for k in range(10)}  
    theta_ampl = {k: [ ] for k in range(10)}  
    theta_mean = {k: [ ] for k in range(10)}  
    
    
    coef1 = Per_2 +1
    coef2 = Per_1 +1
    order = abs(coef2 - coef1)
 
    for i in range(order+1):
 
        theta[i] = (coef1*lambda1%360 - coef2*lambda2%360 )%360 + (((coef2 -coef1) -i)*fit2.evol_p[pl1_ind][0:last_stable] + i*fit2.evol_p[pl2_ind][0:last_stable])%360 
        theta[i] = theta[i]%360

        if 90 > circ_mean_np(theta[i] ,azimuth=True) or circ_mean_np(theta[i] ,azimuth=True) > 270:
            theta[i][theta[i] >=180.0] -= 360.0
            theta_mean[i] = circ_mean_np(theta[i],azimuth=False)
        else:
            theta_mean[i] = circ_mean_np(theta[i],azimuth=True)        

        print(max(theta[i]),min(theta[i]))
        theta_ampl[i] = (max(theta[i], default=360) - min(theta[i], default=0))/2.0
#        theta_circ_mean = circ_mean_np(theta[i])


    dom  = (fit2.evol_p[pl2_ind][0:last_stable] - fit2.evol_p[pl1_ind][0:last_stable])%360
    
    
    print(circ_mean_np(dom,azimuth=True))
    if 90 > circ_mean_np(dom,azimuth=True) or circ_mean_np(dom,azimuth=True) > 270:
        dom[dom>=180.0] -= 360.0
        mean_dom = circ_mean_np(dom,azimuth=False)
    else:
        mean_dom = circ_mean_np(dom,azimuth=True)
        
 

    dom_amp = (max(dom, default=360) - min(dom, default=0))/2.0


 
    
    del fit2 
 



    return [
    np.mean(np.array(Prat)), 
    mean_e1, ampl_e1,
    mean_e2, ampl_e2,
    mean_dom,
    dom_amp, 
    theta_mean[0],
    theta_ampl[0],
    theta_mean[1],
    theta_ampl[1],
    stable]


#################### Junk here ##################################
  
