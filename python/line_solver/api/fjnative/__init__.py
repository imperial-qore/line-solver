"""
Native fork-join support for SolverCTMC/SolverSSA (python native).

Port of matlab/src/api/fj/. The tag-augmentation adapter (fjtag) lives in
io/model_adapter.py; this package holds the validation and metric-foldback
helpers used by the CTMC/SSA fork-join path, together with the analytical
fork-join API of A. Thomasian, "Analysis of Fork/Join and Related Queueing
Systems", ACM Computing Surveys 47(2), Article 17, 2014.

The analytical functions live here rather than under api/fj because that name is
already bound, for backward compatibility, to the third-party fork-join codes in
lib/thirdparty/fj.
"""

import importlib as _importlib

# EAGER, not lazy: each of these functions shares its name with its submodule, and importing the submodule anywhere
# (`from .sn_fj_validate import ...`, `import ...fjnative.sn_fj_validate`) binds the package attribute to the MODULE.
# A PEP 562 __getattr__ is never consulted for an attribute that exists, so a lazy export would then hand callers a
# module ("'module' object is not callable"). This package is not imported by `import line_solver`, so this is free.
from .sn_fj_validate import sn_fj_validate, sn_fj_supports
from .fj_ordstat_exp import fj_ordstat_exp
from .sn_join_quorum import sn_join_quorum
from .sn_join_siblings import sn_join_siblings
from .sn_join_droprate import sn_join_droprate
from .sn_fj_foldback import sn_fj_foldback
from .fj_tail_forktail import fj_tail_forktail, fj_mg1_respt_moments, ge_fit, forktail_percentiles
from .fj_tail_ordstat import fj_tail_ordstat

_LAZY_SUBMODULES = {
    'fj_harmonic': '.thomasian',
    'fj_qgb': '.thomasian',
    'fj_amva': '.thomasian',
    'fj_respt_closed': '.thomasian',
    'fj_xmax_het': '.thomasian',
    'fj_lst_max_het': '.thomasian',
    'fj_xmax_moments_het': '.thomasian',
    'fj_xmax_hz': '.thomasian',
    'fj_xmax_hz_het': '.thomasian',
    'fj_char_max_discrete': '.thomasian',
    'fj_char_max_blom': '.thomasian',
    'fj_cox_fit': '.thomasian',
    'fj_xmax_coxian': '.thomasian',
    'fj_dispersion': '.thomasian',
    'fj_delay_opt': '.thomasian',
    'fj_respt_nosplit': '.thomasian',
    'fj_respt_bulk': '.thomasian',
    'fj_ism_green': '.thomasian',
    'fj_simplex': '.thomasian',
    'fj_tsm_capacity': '.thomasian',
    'fj_serialization': '.thomasian',
    'fj_dag_makespan': '.thomasian',
}


def __getattr__(name):
    submod_name = _LAZY_SUBMODULES.get(name)
    if submod_name is not None:
        mod = _importlib.import_module(submod_name, __name__)
        val = getattr(mod, name)
        globals()[name] = val
        return val
    raise AttributeError(f"module '{__name__}' has no attribute '{name}'")


__all__ = ['sn_fj_validate', 'sn_fj_supports', 'sn_fj_foldback', 'fj_ordstat_exp', 'sn_join_quorum',
           'sn_join_siblings', 'sn_join_droprate',
           'fj_tail_forktail', 'fj_tail_ordstat', 'fj_mg1_respt_moments', 'ge_fit',
           'forktail_percentiles',
           'fj_harmonic', 'fj_qgb', 'fj_amva', 'fj_respt_closed',
           'fj_xmax_het', 'fj_lst_max_het', 'fj_xmax_moments_het',
           'fj_xmax_hz', 'fj_xmax_hz_het',
           'fj_char_max_discrete', 'fj_char_max_blom',
           'fj_cox_fit', 'fj_xmax_coxian',
           'fj_dispersion', 'fj_delay_opt',
           'fj_respt_nosplit', 'fj_respt_bulk', 'fj_ism_green',
           'fj_simplex', 'fj_tsm_capacity', 'fj_serialization', 'fj_dag_makespan']
