"""The p-norm smoothing exponent in force for a matrix-family fluid drift.

Port of ``matlab/src/solvers/FLD/fluid_pstar.m``. Ruuskanen et al., PEVA 151 (2021),
eq. (26)-(27) replace the hard min(n,c) of the matrix drift by
ghat = (1 + (n/c)^p)^(-1/p), so p selects WHICH DRIFT is integrated.

Two ways in: ``options.pstar`` or ``options.config['pstar']`` switch the smoothing on
under any matrix-family method. Failing that the method 'pnorm' supplies its own
default of 20, as MATLAB, ``SolverFluid.java`` and the C++ fluid export do. Without
it the name 'pnorm' integrated the unsmoothed matrix drift.

One rule, two callers: ``SolverFLD._solve_matrix`` integrates the drift this
selects and ``symodes.solver_fluid_symodes`` exports it.
"""

import numpy as np

PNORM_DEFAULT_PSTAR = 20.0


def fluid_pstar(method, options, M):
    """Return ``(use_pnorm, pstar)``; ``pstar`` is a length-M float array, or None when off."""
    val = getattr(options, 'pstar', None)
    if val is None:
        cfg = getattr(options, 'config', None)
        if isinstance(cfg, dict):
            val = cfg.get('pstar')
        elif cfg is not None:
            val = getattr(cfg, 'pstar', None)
    if val is None and isinstance(method, str) and method.replace('fld.', '', 1) == 'pnorm':
        val = PNORM_DEFAULT_PSTAR
    if val is None:
        return False, None
    arr = np.asarray(val, dtype=float).ravel()
    if arr.size == 1:
        arr = np.full(int(M), float(arr[0]))
    return True, arr
