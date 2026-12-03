import math
import numpy as np
import pandas as pd
import pymc as pm
import arviz as az
from qpym2.utils import hists as hist_tools
from qpym2.utils.logging import debug
from qpym2.models import m2

comp_cfg = [{ 'name': 'co60', 'filter_regex': '60Co'},
            { 'name': 'u238', 'filter_regex': '238U|210Pb'},
            { 'name': 'th232', 'filter_regex': '232Th|208Pb'},
            { 'name': 'others', 'filter_regex_inverse': '60Co|238U|210Pb|232Th|208Pb'}]

def setup_fit_new(mctable, data, signal_df, hm, smooth=None,
              comp_cfg=comp_cfg,  eff_blinding=0, model_name='m2'):    # Create configuration for components,
    #efficiency_blinding = 175.0/2574857. 

    comps = m2.get_comps(mctable, signal_df, comp_cfg, smooth=smooth, eff_blinding=eff_blinding)

    _, xe, ye = hist_tools.get_empty_hist(hm, return_numpy=True)
    fik = m2.make_fik(comps, data, xe, ye)

    if model_name == 'm2':
        model = m2.m2_model(comps, fik)
    elif model_name == 'm2_binned':
        model = m2.m2_binned(comps, fik)

    return model, comps

def setup_fit(mctable, data, signal_df, hm, smooth=None,
              comp_cfg=comp_cfg, eff_blinding=0, model_name='m2', edges=None,
              prior_overrides=None):
    # comp_cfg['std'] is passed for prior generation
    # Create configuration for components,
    #efficiency_blinding = 175.0/2574857. 

    # return None, None
    mctable = mctable.copy()

    # TODO: remove smooth from args and read from the hist model.
    if smooth is not None:
        assert smooth == hm.smooth, "Smooth must match histogram smooth"
    
    comps = m2.get_comps(mctable, signal_df, comp_cfg, smooth=hm.smooth, eff_blinding=eff_blinding)
    if prior_overrides is not None:
        missing_priors = comps.index.difference(prior_overrides.index)
        if len(missing_priors):
            raise ValueError(f"Missing prior overrides for components: {list(missing_priors)}")
        comps['prior'] = prior_overrides.reindex(comps.index)

    if edges is not None:
        xe, ye = edges
    else:
        _, xe, ye = hist_tools.get_empty_hist(hm, return_numpy=True)
    fik = m2.make_fik(comps, data, xe, ye)

    if model_name == 'm2':
        model = m2.m2_model(comps, fik)
    elif model_name == 'm2_binned':
        model = m2.m2_binned(comps, fik)

    return model, comps

def run_fit(model, single_core=False, **kwargs):
    args_ = dict(draws=5000, chains=4, tune=1000, return_inferencedata=True, target_accept=0.9,
                                idata_kwargs={"log_likelihood": True}, progressbar=False)
    args_.update(kwargs)
    if single_core:
        args_['cores'] = 1
        
    with model:
        trace = pm.sample(**args_)    
        # az.plot_trace(trace)
        
    return trace


def sample_m2(pymc_model, run, *, seed=None, **extra_kwargs):
    """Run ``pm.sample`` on a compiled PyMC model using a typed ``Run`` profile."""
    kwargs = {
        "draws": int(run.draws),
        "chains": int(run.chains),
        "tune": int(run.tune),
        "target_accept": float(run.target_accept),
        "return_inferencedata": True,
        "idata_kwargs": {"log_likelihood": True},
        "progressbar": False,
    }
    if run.single_core:
        kwargs["cores"] = 1
    if seed is not None:
        kwargs["random_seed"] = int(seed)
    kwargs.update(extra_kwargs)

    with pymc_model:
        return pm.sample(**kwargs)
