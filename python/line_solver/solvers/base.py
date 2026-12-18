"""
Base class for native LINE solvers.

Provides common functionality shared across all native solver implementations.
The class hierarchy mirrors the JAR implementation:
- Solver: Base class for all solvers
- NetworkSolver(Solver): For single-network solvers (MVA, NC, CTMC, SSA, etc.)
- EnsembleSolver(Solver): For multi-model solvers (LN, UQ, ENV)
"""

import functools
import inspect
import re
from typing import Dict, List, Optional

import numpy as np

from ..api.io.logging import line_warning
from ..api.io.errors import (
    LineError, LineInputError, LineInternalError, LineNumericalError, LineNumericalValueError,
    LineUnsupportedError, LineUnsupportedValueError, make_line_error,
)


def method_label(requested, resolved):
    """Banner label for the solution method, harmonized across codebases.

    When method 'default' resolves at runtime to a concrete algorithm, the
    label is 'default/<resolved>' (e.g. 'default/mm1'), matching the MATLAB
    and JAR banner convention. Otherwise the resolved name is returned.
    """
    if requested == 'default' and resolved and resolved != 'default' \
            and not str(resolved).startswith('default/'):
        return 'default/' + str(resolved)
    return resolved if resolved else requested


# The columns every average table carries, in the reference's own order.
AVG_TABLE_METRICS = ('QLen', 'Util', 'RespT', 'ResidT', 'ArvR', 'Tput')
_AVG_TABLE_METRIC_SET = frozenset(AVG_TABLE_METRICS)

# A metric sum at or below this is numerical noise, not a visit.
AVG_TABLE_ROW_TOL = 1e-14

_FAST_DF_INIT = False
_FAST_DF_OK = False
_FAST_BP0 = None
_FAST_BP1 = None
_FAST_BP_NUM = None
_FAST_SDTYPE = None
_FAST_USE_STRING_ARRAY = False
_FAST_NEW_BLOCK_2D = None
_FAST_BLOCK_MGR = None
_FAST_STRING_ARRAY = None
_FAST_COL_INDEX_CACHE = {}


def _init_fast_df():
    global _FAST_DF_INIT, _FAST_DF_OK, _FAST_BP0, _FAST_BP1, _FAST_BP_NUM
    global _FAST_SDTYPE, _FAST_USE_STRING_ARRAY, _FAST_NEW_BLOCK_2D, _FAST_BLOCK_MGR, _FAST_STRING_ARRAY
    _FAST_DF_INIT = True
    try:
        import pandas as pd
        from pandas._libs.internals import BlockPlacement
        from pandas.core.internals.blocks import new_block_2d
        from pandas.core.internals.managers import BlockManager
        from pandas.core.arrays.string_ import StringArray, StringDtype
        _FAST_BP0 = BlockPlacement(slice(0, 1))
        _FAST_BP1 = BlockPlacement(slice(1, 2))
        _FAST_BP_NUM = BlockPlacement(slice(2, 8))
        _FAST_SDTYPE = pd.Series(['a']).dtype
        _FAST_USE_STRING_ARRAY = (
            isinstance(_FAST_SDTYPE, StringDtype)
            and getattr(_FAST_SDTYPE, 'storage', None) == 'python'
        )
        _FAST_NEW_BLOCK_2D = new_block_2d
        _FAST_BLOCK_MGR = BlockManager
        _FAST_STRING_ARRAY = StringArray
        _FAST_DF_OK = True
    except (ImportError, AttributeError, TypeError):  # pandas internals moved or changed
        _FAST_DF_OK = False


def _fast_two_str_six_float_df(col0_name, st_col, col1_name, cl_col, q, u, r, w, a, t):
    import pandas as pd
    if not _FAST_DF_INIT:
        _init_fast_df()
    if _FAST_DF_OK:
        try:
            key = (col0_name, col1_name)
            cols = _FAST_COL_INDEX_CACHE.get(key)
            if cols is None:
                cols = pd.Index([col0_name, col1_name, 'QLen', 'Util', 'RespT', 'ResidT', 'ArvR', 'Tput'])
                _FAST_COL_INDEX_CACHE[key] = cols
            n = len(q)
            idx = pd.RangeIndex(0, n, 1)
            a0 = np.empty(n, dtype=object)
            a0[:] = st_col
            a1 = np.empty(n, dtype=object)
            a1[:] = cl_col
            if _FAST_USE_STRING_ARRAY:
                s0 = _FAST_STRING_ARRAY._simple_new(a0, _FAST_SDTYPE)
                s1 = _FAST_STRING_ARRAY._simple_new(a1, _FAST_SDTYPE)
            else:
                s0 = a0.reshape(1, n)
                s1 = a1.reshape(1, n)
            b0 = _FAST_NEW_BLOCK_2D(s0, placement=_FAST_BP0)
            b1 = _FAST_NEW_BLOCK_2D(s1, placement=_FAST_BP1)
            num_2d = np.vstack((
                np.asarray(q, dtype=np.float64),
                np.asarray(u, dtype=np.float64),
                np.asarray(r, dtype=np.float64),
                np.asarray(w, dtype=np.float64),
                np.asarray(a, dtype=np.float64),
                np.asarray(t, dtype=np.float64),
            ))
            b_num = _FAST_NEW_BLOCK_2D(num_2d, placement=_FAST_BP_NUM)
            mgr = _FAST_BLOCK_MGR((b0, b1, b_num), [cols, idx])
            return pd.DataFrame._from_mgr(mgr, axes=[cols, idx])
        except (AttributeError, TypeError, ValueError, AssertionError):
            pass  # pandas internals rejected the blocks: build through the public constructor
    return pd.DataFrame({
        col0_name: st_col,
        col1_name: cl_col,
        'QLen': np.asarray(q, dtype=np.float64),
        'Util': np.asarray(u, dtype=np.float64),
        'RespT': np.asarray(r, dtype=np.float64),
        'ResidT': np.asarray(w, dtype=np.float64),
        'ArvR': np.asarray(a, dtype=np.float64),
        'Tput': np.asarray(t, dtype=np.float64),
    })


def build_avg_table(col0_vals, col1_vals, qlen, util, respt, residt, arvr, tput,
                    col0_name='Station', col1_name='JobClass',
                    drop_empty=True, tol=AVG_TABLE_ROW_TOL, expand_grid=True):
    """Build an 8-column average metrics DataFrame directly from NumPy arrays."""
    import pandas as pd
    q = np.asarray(qlen, dtype=np.float64).ravel()
    u = np.asarray(util, dtype=np.float64).ravel()
    r = np.asarray(respt, dtype=np.float64).ravel()
    w = np.asarray(residt, dtype=np.float64).ravel()
    a = np.asarray(arvr, dtype=np.float64).ravel()
    t = np.asarray(tput, dtype=np.float64).ravel()

    if expand_grid:
        M = len(col0_vals)
        K = len(col1_vals)
        if M == 0 or K == 0 or q.size == 0:
            return pd.DataFrame()
        col0_list = [str(s) for s in col0_vals]
        col1_list = [str(c) for c in col1_vals]
        if drop_empty:
            row_sum = np.abs(q) + np.abs(u) + np.abs(r) + np.abs(w) + np.abs(a) + np.abs(t)
            if np.isnan(row_sum).any():
                row_sum = (np.nan_to_num(np.abs(q), nan=0.0) +
                           np.nan_to_num(np.abs(u), nan=0.0) +
                           np.nan_to_num(np.abs(r), nan=0.0) +
                           np.nan_to_num(np.abs(w), nan=0.0) +
                           np.nan_to_num(np.abs(a), nan=0.0) +
                           np.nan_to_num(np.abs(t), nan=0.0))
            keep = row_sum > tol
            if keep.all():
                st_col = [s for s in col0_list for _ in range(K)]
                cl_col = col1_list * M
            else:
                idx = np.flatnonzero(keep)
                st_col = [col0_list[k // K] for k in idx]
                cl_col = [col1_list[k % K] for k in idx]
                q, u, r, w, a, t = q[idx], u[idx], r[idx], w[idx], a[idx], t[idx]
        else:
            st_col = [s for s in col0_list for _ in range(K)]
            cl_col = col1_list * M
    else:
        if len(col0_vals) == 0:
            return pd.DataFrame()
        st_col = [str(s) for s in col0_vals]
        cl_col = [str(c) for c in col1_vals]
        if drop_empty:
            row_sum = np.abs(q) + np.abs(u) + np.abs(r) + np.abs(w) + np.abs(a) + np.abs(t)
            if np.isnan(row_sum).any():
                row_sum = (np.nan_to_num(np.abs(q), nan=0.0) +
                           np.nan_to_num(np.abs(u), nan=0.0) +
                           np.nan_to_num(np.abs(r), nan=0.0) +
                           np.nan_to_num(np.abs(w), nan=0.0) +
                           np.nan_to_num(np.abs(a), nan=0.0) +
                           np.nan_to_num(np.abs(t), nan=0.0))
            keep = row_sum > tol
            if not keep.all():
                idx = np.flatnonzero(keep)
                st_col = [st_col[k] for k in idx]
                cl_col = [cl_col[k] for k in idx]
                q, u, r, w, a, t = q[idx], u[idx], r[idx], w[idx], a[idx], t[idx]

    return _fast_two_str_six_float_df(col0_name, st_col, col1_name, cl_col, q, u, r, w, a, t)


def build_node_avg_table(sn, class_names, QNn, UNn, RNn, WNn, ANn, TNn, hidden=None):
    """Build node-level average metrics DataFrame with zero/hidden row filtering."""
    import pandas as pd
    nnodes = int(sn.nnodes)
    nclasses = int(sn.nclasses)
    if nnodes == 0 or nclasses == 0:
        return pd.DataFrame()
    nodenames = list(sn.nodenames) if hasattr(sn, 'nodenames') and sn.nodenames else []
    node_labels = [str(nodenames[i]) if i < len(nodenames) else f'Node{i}' for i in range(nnodes)]
    class_labels = [str(class_names[r]) if r < len(class_names) else f'Class{r}' for r in range(nclasses)]

    Q = np.asarray(QNn, dtype=np.float64)[:nnodes, :nclasses]
    U = np.asarray(UNn, dtype=np.float64)[:nnodes, :nclasses]
    R = np.asarray(RNn, dtype=np.float64)[:nnodes, :nclasses]
    W = np.asarray(WNn, dtype=np.float64)[:nnodes, :nclasses]
    A = np.asarray(ANn, dtype=np.float64)[:nnodes, :nclasses]
    T = np.asarray(TNn, dtype=np.float64)[:nnodes, :nclasses]

    keep = ~((np.abs(Q) < 1e-10) & (np.abs(U) < 1e-10) &
             (np.abs(R) < 1e-10) & (np.abs(A) < 1e-10) & (np.abs(T) < 1e-10))
    if hidden:
        for r in hidden:
            if 0 <= r < nclasses:
                keep[:, r] = False

    if not keep.any():
        return pd.DataFrame()

    if keep.all():
        st_col = [s for s in node_labels for _ in range(nclasses)]
        cl_col = class_labels * nnodes
        q, u, r, w, a, t = Q.ravel(), U.ravel(), R.ravel(), W.ravel(), A.ravel(), T.ravel()
    else:
        idx_i, idx_r = np.nonzero(keep)
        st_col = [node_labels[i] for i in idx_i]
        cl_col = [class_labels[k] for k in idx_r]
        q, u, r, w, a, t = Q[idx_i, idx_r], U[idx_i, idx_r], R[idx_i, idx_r], W[idx_i, idx_r], A[idx_i, idx_r], T[idx_i, idx_r]

    return _fast_two_str_six_float_df('Node', st_col, 'JobClass', cl_col, q, u, r, w, a, t)


def avg_table_drop_empty_rows(df, tol=AVG_TABLE_ROW_TOL):
    """Drop the (station, class) rows that carry no metric at all.

    The reference keeps a row when any of QLen, Util, RespT, ResidT, ArvR or
    Tput is nonzero (`any(sum([QN,UN,RN,TN,AN,WN]))>0` in
    `@NetworkSolver/getAvgTable.m`), so a class that never visits a station is
    absent from the table rather than present as zeros.

    MATLAB, the JAR and C++ each apply that rule ONCE, in a table layer every
    solver shares; python builds its table per solver, so the rule has to be
    called rather than respelled. Respelling it is what let SolverFLD report
    all-zero rows that SolverMVA dropped on the same model.

    Args:
        df: the assembled table; the metric columns it lacks are ignored.
        tol: the noise floor on the sum of the absolute metrics.

    Returns:
        The table with the empty rows removed and the index renumbered.
    """
    if df is None or len(df) == 0:
        return df
    import pandas as pd
    df_cols = df.columns
    get_arr = getattr(df, '_get_column_array', None)
    arrs = []
    if get_arr is not None:
        for i, c in enumerate(df_cols):
            if c in _AVG_TABLE_METRIC_SET:
                arrs.append(np.asarray(get_arr(i), dtype=float))
    else:
        for c in AVG_TABLE_METRICS:
            if c in df_cols:
                arrs.append(np.asarray(df[c], dtype=float))
    if not arrs:
        return df
    row_sum = np.abs(arrs[0])
    for a in arrs[1:]:
        row_sum = row_sum + np.abs(a)
    if np.isnan(row_sum).any():
        row_sum = np.nan_to_num(np.abs(arrs[0]), nan=0.0)
        for a in arrs[1:]:
            row_sum = row_sum + np.nan_to_num(np.abs(a), nan=0.0)
    keep = row_sum > tol
    if keep.all():
        idx = df.index
        if isinstance(idx, pd.RangeIndex) and idx.start == 0 and idx.step == 1:
            return df
        return df.reset_index(drop=True)
    return df.iloc[keep].reset_index(drop=True)


# Method classification printed in the banner as '<accuracy>, <randomness>'.
# Conventions (identical in line_method_type.m, MethodType.java, method_type.h):
# exact means the algorithm targets the metric with no modeling approximation,
# so numerical truncation and round-off do not make a method approximate and an
# integral representation is exact while an asymptotic expansion is not;
# approximate covers heuristics, expansions, decompositions and statistical
# estimates; bound is a formal one-sided bound, guaranteed to lie on the stated
# side of the exact value rather than to estimate it, printed with that side
# ('gb.upper' -> 'upper bound'); randomized means the
# algorithm consumes pseudo-random numbers. Perfect sampling (cftp) is
# classified by the law it samples from, the stationary one, hence exact,
# whereas an ordinary simulator is approximate because a finite horizon leaves
# warm-up bias on top of the sampling error.
_EXACT_DET = ('exact', 'deterministic')
_EXACT_RND = ('exact', 'randomized')
_APPROX_DET = ('approximate', 'deterministic')
_APPROX_RND = ('approximate', 'randomized')
_BOUND_DET = ('bound', 'deterministic')

_METHOD_TYPES = {}


def _register(tokens, kind):
    for tok in tokens:
        _METHOD_TYPES[tok] = kind


# product-form evaluation and the exact single-queue closed forms
_register(('exact', 'mva', 'mvac', 'recal', 'conv', 'ca', 'comom', 'comomld',
           'gld', 'clw', 'gleint', 'mmint2', 'lcfsqn.ca',
           'rgf', 'dnc', 'ger', 'nintmva', 'nc.oi.exact', 'divdiff',
           'sdr', 'sdr.mva'), _EXACT_DET)
# mixed open/closed limited load dependence: the Bruell-Balbo-Afshari
# effective-capacity MVA evaluates the product form itself, no expansion
_register(('ncldmx',), _EXACT_DET)
# direct summation of the product form: exact on a closed model; an open chain
# is truncated at options.cutoff, which the caller sets
_register(('enum',), _EXACT_DET)
_register(('mm1', 'mmk', 'mxm1', 'mxg1', 'mm1k', 'mg1', 'gm1', 'mapm1ps', 'pas'), _EXACT_DET)
_register(('gimc', 'mg1kk', 'ddckk', 'mmckk', 'mg1.prio.pr', 'mmc.prio', 'mg1.sjf'), _EXACT_DET)
# the isolated order-independent loss queue: the OI law renormalized over a
# finite admissible set (qsys_oi_loss), summed exactly
_register(('oi.loss',), _EXACT_DET)
_register(('mg1.sjf.fit',), _APPROX_DET)
# FCFM matching node product form over independent sets (qsys_match_fcfm)
_register(('matching',), _EXACT_DET)
_register(('mg1.prio', 'mg1.breakdown', 'mg1.fb', 'mg1.srpt', 'mg1.psjf', 'mg1.setf',
           'mg1.lrpt', 'mm1.dps'), _EXACT_DET)
# state-space enumeration: every CTMC path
_register(('ctmc', 'sync', 'flat', 'fd', 'uniformization'), _EXACT_DET)
_register(('exact.mapmap1',), _EXACT_DET)
_register(('ispn',), _EXACT_DET)
_register(('censor',), _EXACT_DET)  # exact on SolverCTMC's (truncated) chain
_register(('jmva', 'jmva.mva', 'jmva.recal', 'jmva.comom'), _EXACT_DET)
_register(('lossn.exact', 'lossn.ms', 'lossn.manjunath'), _EXACT_DET)
# MDD-rec: the normalising constant of a product form, summed EXACTLY over the
# reachable set by one memoised walk of the decision diagram that holds it. On a
# Petri net (solver_nc_spn_analyzer) and on a loss network (lossn_rec) alike.
_register(('rec', 'lossn.rec', 'mdd.rec'), _EXACT_DET)
# discrete-time (slotted) product form: the Bernoulli server of chapter 2 and
# the closed cycle of chapter 3 in Daduna (2001), both closed form
_register(('dt.bernoulli1', 'dt.cycle', 'dt.cycleld'), _EXACT_DET)

# coupling from the past samples the stationary law itself
_register(('cftp', 'nc.cftp'), _EXACT_RND)

# approximate MVA and its variants
_register(('amva', 'bs', 'aql', 'qsa', 'lin', 'gflin', 'egflin', 'dmlin', 'qd',
           'qdlin', 'qdaql', 'qli', 'fli', 'ab', 'schmidt', 'schmidt-ext',
           'schmidtext', 'sqni', 'sum', 'esum', 'cl', 'chandy-lakshmi',
           'shadow', 'seidmann', 'linearizerms', 'conway', 'rolia', 'zhou',
           'suri', 'reiser.ms', 'chow', 'marie', 'sqd', 'mvablo', 'debemva', 'interp', 'oqnrc', 'highvar',
           'lcp', 'pamb', 'pami', 'pamt', 'clust',
           'balanced', 'tay', 'scat'), _APPROX_DET)
# open-network decomposition and general-service closed forms
_register(('qna', 'rqna', 'gig1', 'gigk', 'klb', 'kraemer', 'mg1k',
           'mm1k.approx'), _APPROX_DET)
# asymptotic expansions, entropy and fixed-point methods
# nrl/nrp (Laplace), nre (Edgeworth) and the RD heuristic approximate the integral
_register(('rd', 'nrp', 'nrl', 'nre', 'le', 'ble', 'aghq', 'cub', 'kt', 'bkt', 'lekt', 'nc.pana', 'panald', 'mem', 'mem.blocking',
           'gm', 'erlangfp', 'lossn.erlangfp', 'nc.asy', 'lossn.asy', 'propfair', 'fpi', 'spm', 'spm.size',
           'ttl'),
          _APPROX_DET)
# balanced fairness aggregation is not closed under composition
_register(('oi', 'balancedfairness', 'stationtime'), _APPROX_DET)
# an open OI rate that never saturates: the saturation recursion on a rate
# frozen at a doubling cutoff, stopped at a relative tolerance
_register(('oi.trunc',), _APPROX_DET)
# mean-field, diffusion and ODE methods
_register(('fld', 'fluid', 'matrix', 'closing', 'statedep', 'softmin',
           'pnorm', 'mfq', 'rmf', 'tbi', 'kp'), _APPROX_DET)
# phase-type network decomposition
_register(('mam', 'dec', 'mna', 'inap', 'inaprc', 'inapinf', 'ldqbd', 'qbd',
           'qiu', 'cdf', 'reneging', 'retrial'), _APPROX_DET)
# LAL compositions: rcat returns only an exactly certified product form;
# meanfield and grouped decouple agents or agent groups
_register(('ag.rcat',), _EXACT_DET)
_register(('ag.meanfield', 'ag.grouped'), _APPROX_DET)
# synchronous approximation: one-sided by construction, but proven only without
# losses, so it is not labelled a formal bound
_register(('sync',), _APPROX_DET)
# layered and environment decomposition
_register(('ln', 'ln.mva', 'layers', 'ln.dec', 'enhanced', 'ln.fld', 'moment3',
           'lqns', 'srvn', 'lqns.default', 'exactmva', 'srvn.exactmva', 'qns',
           'env', 'env.blend', 'blend', 'blending', 'mean', 'meancov', 'env.meancov',
           'smp', 'env.smp', 'occupation', 'env.occupation',
           'dec.avg'), _APPROX_DET)
_register(('jmva.amva', 'jmva.chow', 'jmva.bs', 'jmva.aql', 'jmva.lin',
           'jmva.dmlin'), _APPROX_DET)
# solver selection is a meta-method; the selected solver's banner carries the
# real classification
_register(('auto',), _APPROX_DET)

# formal one-sided bounds; 'cub.upper', 'qrf.mem' and 'qrf.bas.mem' are spelt
# out because their tails 'cub' and 'mem' are NC method names
_register(('ba', 'aba', 'bjb', 'mbjb', 'gb', 'pb', 'sb', 'mw', 'pbh', 'bjbh',
           'cbh', 'ssd', 'sib', 'scb', 'ldac', 'kriz', 'ibjb', 'ldsy', 'qr', 'lr', 'qrf', 'harel',
           'cub.upper', 'qrf.mem', 'qrf.bas.mem', 'looping', 'bpt', 'bgt',
           'auto.upper', 'auto.lower', 'spnlp1', 'spnlp2'), _BOUND_DET)

# discrete-event simulation
_register(('ssa', 'ldes', 'serial', 'para', 'pana', 'parallel', 'nrm', 'jsim',
           'jmt', 'lqsim', 'sim', 'uq'), _APPROX_RND)
# fixed-increment time-stepped simulation (SSA 'tstep', WanSH23): biased in h
_register(('tstep',), _APPROX_RND)
# Monte Carlo and sampling-based normalizing constants
_register(('mci', 'imci', 'amci', 'lhsmci', 'ls', 'is', 'sampling',
           'lossn.mci'), _APPROX_RND)
# Markov chain Monte Carlo on the regularized network (Chen-O'Cinneide)
_register(('mcmc', 'nc.mcmc'), _APPROX_RND)
# Euler-Maruyama diffusion draws a seeded Gaussian stream
_register(('diffusion',), _APPROX_RND)
# the approximate sampler stops before coalescence
_register(('cftp.approx',), _APPROX_RND)

# methods that had only the per-solver default (in step with line_method_type.m):
# M/GI/1 and GI/M/1 under their GI spellings, Erlang-A as its exact chain, the
# exact Mt/G/Inf mean, the loss-network residue transform 'ms' and the MDD CTMC
_register(('mgi1', 'gim1', 'erlanga', 'mtginf', 'nc.ms', 'mdd'), _EXACT_DET)
# robust queueing, priority AMVA, QED limit, M/GI/s/r+GI; Birman-Kogan saddle
# point, uniform expansion and load concealment; cache ray/WKB expansion;
# Morrison's DPS expansion; many-server fluid limits with abandonment, modified
# offered load, 'aoi' (the 'mfq' alias); the environment's mean-field,
# state-vector and fast-switching analyzers; the UQ quadrature design ('dd')
_register(('rqt', 'priomva', 'qed', 'mgisrgi', 'bk', 'bkue', 'lc', 'rayint',
           'morrison', 'ggisgi', 'ggingi', 'tvms', 'mol', 'aoi', 'env.meanfield',
           'statevec', 'env.avg', 'uq.dd', 'uq.quad'), _APPROX_DET)
_register(('snc', 'mapamva'), _BOUND_DET)
# multilevel Monte Carlo (SSA 'mlmc') and the sampled UQ design
_register(('mlmc', 'uq.mc'), _APPROX_RND)

# per-solver default for a method with no entry of its own; '#' keeps the
# solver name out of the method namespace, since 'mva' is also a method
_register(('#ctmc',), _EXACT_DET)
_register(('#ssa', '#ldes', '#jmt'), _APPROX_RND)
_register(('#ba',), _BOUND_DET)
_register(('#mva', '#nc', '#fld', '#mam', '#ln', '#env', '#lqns',
           '#auto', '#uq'), _APPROX_DET)


def method_type(solvername, method):
    """Banner classification '<accuracy>, <randomness>' of a solution method.

    Accuracy is one of exact, approximate, bound; randomness is deterministic
    or randomized.

    Lookup order: '<solver>.<method>', '<method>', the tail after each dot of
    the method (longest suffix first), the head before its first dot,
    '#<solver>', then 'approximate, deterministic'. The unknown-method default
    is the conservative one: claiming exactness a method does not have is the
    costlier error. Keep in step with the MATLAB, JAR and C++ twins.
    """
    solver = str(solvername or '').strip().lower()
    if solver.startswith('solver'):
        solver = solver[len('solver'):]
    m = str(method or '').strip().lower()
    # the banner label is 'default/<resolved>' once a default has been resolved
    if '/' in m:
        m = m.rsplit('/', 1)[1]

    cand = []
    if solver and m:
        cand.append(solver + '.' + m)
    if m:
        cand.append(m)
        parts = m.split('.')
        for i in range(1, len(parts)):    # 'a.b.c' -> 'b.c', 'c'
            cand.append('.'.join(parts[i:]))
        if len(parts) > 1:
            cand.append(parts[0])
    if solver:
        cand.append('#' + solver)

    for tok in cand:
        kind = _METHOD_TYPES.get(tok)
        if kind is not None:
            return '%s, %s' % (_bound_side(kind[0], m), kind[1])
    return 'approximate, deterministic'


def _bound_side(accuracy, method):
    """A bound is reported with the side it lies on, which the method label
    carries as its last component ('gb.upper' -> 'upper bound'). A family with
    no sided variant (the qrf reductions) stays the unqualified 'bound'.
    """
    if accuracy == 'bound':
        if method.endswith('.upper'):
            return 'upper bound'
        if method.endswith('.lower'):
            return 'lower bound'
    return accuracy


# Banner name each solver prints natively. A solver absent from this map prints
# no banner natively either (SolverBA), so the delegated paths stay silent too.
_DELEGATED_BANNER_NAME = {
    'SolverMVA': 'MVA',
    'SolverNC': 'NC',
    'SolverCTMC': 'CTMC',
    'SolverMAM': 'MAM',
    'SolverFluid': 'Fluid',
    'SolverFLD': 'Fluid',
    'SolverSSA': 'SSA',
}


def print_solver_banner(text):
    """Print a solver's completion banner.

    With the console narrating the banner is held until the closing DONE line
    has gone out, so it reads where it would with the console off. Every native
    banner goes through here; see line_solver/api/io/console.py.
    """
    from line_solver.api.io import console as _console
    _console.defer_print(text)


def print_delegated_banner(solver, lang, resolved_method, runtime):
    """Print the analysis banner for a solve delegated to the JAR or to line-cli.

    The native paths print `<NAME> analysis [method: ...; lang: python; ...]`;
    without the same line under lang='java'/'cpp' the delegated run is silent,
    which both hides the engine that ran and leaves the result table with no
    solver header for any consumer that reads the printed output. MATLAB's own
    lang='java'/'cpp' dispatch prints it, with `env` naming the HOST runtime and
    not the delegated engine, so this is the parity behaviour.
    """
    import sys
    name = _DELEGATED_BANNER_NAME.get(type(solver).__name__)
    if name is None:
        return
    options = getattr(solver, 'options', None)
    if options is None or not getattr(options, 'verbose', False):
        return
    requested = getattr(options, 'method', 'default')
    label = method_label(requested, resolved_method or requested)
    env = '%d.%d.%d' % sys.version_info[:3]
    print_solver_banner("%s analysis [method: %s; type: %s; lang: %s; env: %s] completed in %fs."
                        % (name, label, method_type(name, label), lang, env, runtime))


class SolverFeatureSet:
    """
    A class to specify and check features supported by a solver.

    Mirrors MATLAB's SolverFeatureSet class. Used to track which model features
    are supported by each solver and to check compatibility.

    Attributes:
        list: Dict mapping feature names to boolean support status.
    """

    # Canonical feature-name registry; must stay identical to
    # jar FeatureSet.java and MATLAB SolverFeatureSet.fields
    FIELDS = [
        'ClassSwitch',
        'Cache',
        'Delay',
        'DelayStation',
        'Fork',
        'Join',
        'Logger',
        'Place',
        'QueueingPlace',
        'Queue',
        'JobSink',
        'Sink',
        'Source',
        'Router',
        'Transition',
        'Coxian',
        'Cox2',
        'APH',
        'Det',
        'Disabled',
        'Erlang',
        'Exp',
        'Gamma',
        'HyperExp',
        'Immediate',
        'Lognormal',
        'MAP',
        'DMAP',
        'MMAP',
        'BMAP',
        'MMPP2',
        'NHPP',
        # Nonstationary non-Poisson arrivals (thinning / SCIATA); LDES only.
        'NNPP',
        'MAPt',
        'PHt',
        # The marked families; see ProcessType.isMarked.
        'MPH',
        'MMAPt',
        'MPHt',
        # Marked + scheduled + BATCHED; see ProcessType.isBatch.
        'BMMAPt',
        'EmpiricalCdf',
        'Expolynomial',
        'Normal',
        'Pareto',
        'PH',
        'ME',
        'RAP',
        'Replayer',
        'Trace',
        'Uniform',
        'Weibull',
        'LogLogistic',
        'MassAtOrigin',
        'Bernoulli',
        'Binomial',
        'Geometric',
        'Poisson',
        # Distributions that no solver supports as a service or arrival
        # process, but whose name get_used_lang_features can still emit. They
        # must be registered: an unregistered name is dropped by set_true, so
        # the model would pass the support gate as if the distribution were
        # absent. No solver declares them, so a model using one is rejected.
        'Defective',
        'DiscreteSampler',
        'DiscreteUniform',
        'Empirical',
        'GMM',
        'MMDP',
        'MMDP2',
        'MMPP',
        'MultivariateNormal',
        'NegBinomial',
        'Prior',
        'Zipf',
        'StatelessClassSwitcher',
        'CacheClassSwitcher',
        'CacheRetrieval',
        'CacheItemSize',
        'InfiniteServer',
        'Forker',
        'Joiner',
        'JoinPartial',  # quorum join: k of n siblings, k < n
        'LogTunnel',
        'SharedServer',
        'Buffer',
        'Region',
        'Linkage',
        'Enabling',
        'Inhibiting',
        'FluidPlace',
        'Timing',
        'Firing',
        'Storage',
        'RandomSource',
        'Dispatcher',
        'Server',
        'ServiceTunnel',
        'RoutingStrategy_PROB',
        'RoutingStrategy_RAND',
        'RoutingStrategy_RROBIN',
        'RoutingStrategy_WRROBIN',
        'RoutingStrategy_JSQ',
        'RoutingStrategy_SQ',
        'RoutingStrategy_SDR',
        'SchedStrategy_INF',
        'SchedStrategy_FCFS',
        'SchedStrategy_FCFSPR',
        'SchedStrategy_FCFSPI',
        'SchedStrategy_FCFSPRIO',
        'SchedStrategy_FCFSPRPRIO',
        'SchedStrategy_FCFSPIPRIO',
        'SchedStrategy_LCFS',
        'SchedStrategy_LCFSPR',
        'SchedStrategy_LCFSPI',
        'SchedStrategy_LCFSPRIO',
        'SchedStrategy_LCFSPRPRIO',
        'SchedStrategy_LCFSPIPRIO',
        'SchedStrategy_SEPT',
        'SchedStrategy_LEPT',
        'SchedStrategy_SJF',
        'SchedStrategy_LJF',
        'SchedStrategy_SRPT',
        'SchedStrategy_SRPTPRIO',
        'SchedStrategy_PSJF',
        'SchedStrategy_FB',
        'SchedStrategy_LRPT',
        'SchedStrategy_SETF',
        'SchedStrategy_FSP',
        'SchedStrategy_PAS',
        'SchedStrategy_OI',
        'SchedStrategy_PS',
        'SchedStrategy_DPS',
        'SchedStrategy_GPS',
        'SchedStrategy_PSPRIO',
        'SchedStrategy_DPSPRIO',
        'SchedStrategy_GPSPRIO',
        'SchedStrategy_SIRO',
        'SchedStrategy_HOL',
        'SchedStrategy_EXT',
        'SchedStrategy_POLLING',
        'SchedStrategy_EDD',
        'SchedStrategy_EDF',
        'SchedStrategy_LPS',
        'ReplacementStrategy_RR',
        'ReplacementStrategy_FIFO',
        'ReplacementStrategy_SFIFO',
        'ReplacementStrategy_LRU',
        'ReplacementStrategy_HLRU',
        'ReplacementStrategy_CLIMB',
        'ReplacementStrategy_QLRU',
        'ClosedClass',
        'OpenClass',
        'SelfLoopingClass',
        'OpenSignal',
        'ClosedSignal',
        'SignalType_NEGATIVE',
        'SignalType_REPLY',
        'SignalType_CATASTROPHE',
        'SignalBatchRemoval',
        'SignalRemovalPolicy',
        'BatchArrival',
        'LoadDependence',
        'ClassDependence',
        'JointDependence',
        'GlobalDependence',
        'SetupDelayOff',
        'ServerParallelism',
        'Retrial',
        'RetrialNonPersistent',
        'OrbitalSearch',
        'Balking',
        'Reneging',
        'Breakdown',
        'Host',
        'Processor',
        'Task',
        'Entry',
        'Activity',
        'SyncCall',
        'AsyncCall',
        'ActivityPrecedence_PRE_SEQ',
        'ActivityPrecedence_POST_SEQ',
        'ActivityPrecedence_PRE_AND',
        'ActivityPrecedence_POST_AND',
        'ActivityPrecedence_PRE_OR',
        'ActivityPrecedence_POST_OR',
        'SchedStrategy_REF',
        # Layered cache-queueing models: a CacheTask holds a segmented cache
        # whose items are ItemEntry entries, and a read is a call to one of them
        # whose bound activity branches on a POST_CACHE precedence into hit and
        # miss. Registered in all four codebases because the JAR
        # SolverLDES.getLNFeatureSet DECLARES all three, and there an
        # unregistered name is a hard error, so that whole feature set threw
        # before it could compare anything.
        'CacheTask',
        'ItemEntry',
        'ActivityPrecedence_POST_CACHE',
        # Variable forking levels. A Fork emits tasksPerLink jobs on every
        # outgoing link; these three name the ways that degree stops being one
        # number. ForkFanoutVector: the count differs by destination or by class
        # (sn.nodeparam[f]['fanOutLink']). ForkFanoutRandom: the count is a draw
        # from a DiscreteSampler, redrawn per link and per forked job
        # (sn.nodeparam[f]['fanOutDist']). ForkBranchProbability: a branch fires
        # only with probability p, so the SIBLING COUNT is random even when each
        # link carries a fixed number (sn.nodeparam[f]['fanOutProb']). Appended
        # at the tail so every earlier index is unchanged.
        'ForkFanoutVector',
        'ForkFanoutRandom',
        'ForkBranchProbability',
        # Two names the C++ port carried alone until 2026-08-22, for
        # capabilities this codebase can express but no gate could see.
        # HeteroServers: Queue.addServerType gives a station several server
        # POOLS with their own counts, class compatibilities and per-(type,
        # class) rates. Only SolverJMT and the LDES engine honour them; every
        # other solver reads sn.nservers and answers for a homogeneous station,
        # which is a different system. DepartureDiscipline:
        # Place.setDepartureDiscipline(cls, FIFO) makes the depository release a
        # served token only after the earlier ones, which changes which
        # transitions are enabled. NO solver implements it in any codebase, so
        # declaring it nowhere is the point -- the model is refused instead of
        # being solved as if it were NORMAL.
        'HeteroServers',
        'DepartureDiscipline',
        # Ported from MATLAB SolverFeatureSet.m (2026-09-05), in this order, so
        # that every earlier index is unchanged. Both are "having something"
        # properties the registry could not name, so every rule about them lived
        # only in structural predicates and was invisible to the gate.
        # MultiServer: a finite-server station serving more than one job at
        # once, i.e. a Queue whose number_of_servers is finite and > 1 (a Delay
        # / INF station is not one). FiniteCapacity: a station or per-class
        # buffer that can BIND, exactly the condition
        # Network.find_binding_capacity tests (node-level capacity / class
        # capacity below the population that can reach it; an open class always
        # binds; a Cache model is exempt), which is also what
        # NetworkSolver.checkBindingCapacity refuses on.
        'MultiServer',
        'FiniteCapacity',
        # Polling extensions (Queue.set_polling_table / set_polling_order /
        # set_polling_timer): a solver that reads only pollingType would answer
        # the plain cyclic system, so each one has its own registry name.
        # Appended at the tail so every earlier index is unchanged.
        'PollingTable',
        'PollingOrder',
        'PollingTimer',
        # Round robin with a finite quantum (Haverkort 1998, Sect. 6.4),
        # appended at the tail in all four codebases.
        'SchedStrategy_RR',
        # First-come-first-matched stochastic matching node (Matching),
        # appended at the tail in all four codebases.
        'SchedStrategy_FCFM',
    ]

    # The registry name a specialization falls back to when it is not declared.
    #
    # A few entries name a SPECIAL CASE of another entry rather than a capability
    # of their own: 'Cox2' is a Coxian restricted to two phases and 'Trace' is a
    # Replayer under another class name. Marking a model with only the general
    # name left the specific entry unreachable, which is dead registry surface;
    # marking it with the specific name alone would instead REJECT the model at
    # every solver declaring only the general one, i.e. at every solver that
    # accepts it today -- which is exactly what SolverMVA did to a Cox2 model
    # before this table existed. So get_used_lang_features marks the most
    # specific name and the gate falls back here. The fallback runs one way
    # only: a solver supporting just the special case declares 'Cox2' alone and
    # keeps refusing a five-phase Coxian.
    GENERALIZATION_OF = {
        'Cox2': 'Coxian',
        'Trace': 'Replayer',
    }

    def __init__(self):
        """Initialize with all features set to False."""
        self.list: Dict[str, bool] = {f: False for f in self.FIELDS}

    def set_true(self, features):
        """
        Set one or more features to True.

        Args:
            features: A single feature name (str) or list of feature names.

        Raises:
            ValueError: if a name is absent from FIELDS. Silently dropping it
                would make the model pass the solver support gate as if the
                feature were not used, so an unregistered name is a registry
                bug and must fail loudly, as it does in jar FeatureSet.setTrue.
        """
        if isinstance(features, str):
            features = [features]
        for feat in features:
            if feat not in self.list:
                raise ValueError(
                    "Unrecognized feature to set to true in the feature set: %s" % feat)
            self.list[feat] = True

    def set_false(self, features):
        """
        Set one or more features to False.

        Args:
            features: A single feature name (str) or list of feature names.

        Raises:
            ValueError: if a name is absent from FIELDS (see set_true).
        """
        if isinstance(features, str):
            features = [features]
        for feat in features:
            if feat not in self.list:
                raise ValueError(
                    "Unrecognized feature to set to false in the feature set: %s" % feat)
            self.list[feat] = False

    @staticmethod
    def unsupported_features(feat_supported: 'SolverFeatureSet',
                             feat_used: 'SolverFeatureSet'):
        """Names of the used features the given feature set does not cover.

        Dispatch decisions that depend on WHICH features are missing (e.g. the
        MAP/MMPP random-environment fallback, which fires only when the missing
        features are all non-renewal processes) read this instead of parsing the
        reason string of supports_with_reason.
        """
        unsupported = []
        for field in SolverFeatureSet.FIELDS:
            if not feat_used.list.get(field, False) or feat_supported.list.get(field, False):
                continue
            # A specialization the solver did not name is covered by the general
            # capability when that one IS declared; see GENERALIZATION_OF.
            general = SolverFeatureSet.GENERALIZATION_OF.get(field)
            if general is not None and feat_supported.list.get(general, False):
                continue
            unsupported.append(field)
        return unsupported

    @staticmethod
    def supports_with_reason(feat_supported: 'SolverFeatureSet',
                             feat_used: 'SolverFeatureSet'):
        """
        Check if supported features cover all used features, returning a reason.

        Args:
            feat_supported: FeatureSet of features the solver supports.
            feat_used: FeatureSet of features the model uses.

        Returns:
            (bool, reason): bool is True when every used feature is supported;
            reason is a human-readable list of the offending feature names
            (empty string when bool is True). Unlike supports(), this does not
            emit a side-effect warning, so it is safe for method-aware gating
            and feature-driven method selection (which probe multiple methods).
        """
        unsupported = SolverFeatureSet.unsupported_features(feat_supported, feat_used)
        if unsupported:
            feat_str = ', '.join(unsupported)
            reason = f'Some features are not supported by the chosen solver (feature: {feat_str}).'
            return False, reason
        return True, ''

    @staticmethod
    def supports(feat_supported: 'SolverFeatureSet', feat_used: 'SolverFeatureSet') -> bool:
        """
        Check if supported features cover all used features.

        Prints a warning if any used features are not supported.

        Args:
            feat_supported: FeatureSet of features the solver supports.
            feat_used: FeatureSet of features the model uses.

        Returns:
            True if all used features are supported, False otherwise.
        """
        ok, reason = SolverFeatureSet.supports_with_reason(feat_supported, feat_used)
        if not ok:
            line_warning('SolverFeatureSet', reason)
        return ok

    # MATLAB-compatible aliases
    setTrue = set_true
    setFalse = set_false


_FEATURE_REASON = re.compile(r'\(feature: ([A-Za-z][A-Za-z0-9_]*)')


class ResponseTimeCurves(list):
    """Station-by-class quantile curves and the distribution used for each cell."""

    def __init__(self, nstations, nclasses):
        super().__init__([[None] * nclasses for _ in range(nstations)])
        self.methods = [[None] * nclasses for _ in range(nstations)]


def cdf_cell(rd, nstations, nclasses):
    """The ONE return shape of every CDF getter, MATLAB's: ``RD[i][r]`` is an
    (n, 2) array whose columns are [F, t], or None where no law is defined.

    It accepts that shape unchanged, and converts the flat list of
    {'station', 'class' (both 1-based), 't', 'p'} records the analytical
    producers and the JAR/C++ bridges build internally.
    """
    if isinstance(rd, list) and rd and not isinstance(rd[0], dict):
        return rd
    if not rd:
        return []  # no law at all (e.g. a topology the analysis does not cover)
    RD = ResponseTimeCurves(nstations, nclasses)
    for e in rd or []:
        i, r = int(e['station']) - 1, int(e['class']) - 1
        if 0 <= i < nstations and 0 <= r < nclasses:
            RD.methods[i][r] = e.get('method')
            RD[i][r] = np.column_stack([np.ravel(np.asarray(e['p'], dtype=float)),
                                        np.ravel(np.asarray(e['t'], dtype=float))])
    return RD


def solver_cdf_cell(solver, rd):
    """``cdf_cell`` sized by the solver's model (stations x classes)."""
    sn = getattr(solver, '_sn', None) or getattr(solver, 'sn', None)
    if sn is None:
        sn = solver.model.get_struct()
    return cdf_cell(rd, int(sn.nstations), int(sn.nclasses))


def cdf_cells(RD):
    """Yield (i, r, F, t) (0-based indices) for every defined entry of a CDF cell."""
    for i, row in enumerate(RD or []):
        for r, cell in enumerate(row or []):
            if cell is None:
                continue
            arr = np.asarray(cell, dtype=float)
            if arr.ndim != 2 or arr.shape[0] == 0:
                continue
            yield i, r, arr[:, 0], arr[:, 1]


def feature_refusal_id(reason) -> str:
    """The vocabulary id of a FeatureSet-gate refusal.

    ``LINE:unsupported:<first unsupported feature>`` when the reason is the one
    :meth:`SolverFeatureSet.supports_with_reason` writes, whose list follows FIELDS
    order; a structural reason from a ``supportsModelMethod`` override names no
    feature and gets ``LINE:unsupported:Structure``.
    """
    m = _FEATURE_REASON.search(str(reason or ''))
    return 'LINE:unsupported:%s' % (m.group(1) if m else 'Structure')


def supports_via_featureset(solver_cls, model) -> bool:
    """Gate a model's used language features against a solver's feature set.

    The shared implementation of MATLAB's Solver*.supports. Several Python
    solvers instead returned True unconditionally, or checked only the station
    and class counts, so they silently accepted every model regardless of the
    features it used; JMT even carried a "for now return True" placeholder.

    Struct-like inputs carrying no feature registry (a NetworkStruct rather than
    a Network) fall back to a structural sanity check, since there is nothing to
    gate against.

    Args:
        solver_cls: the solver class, which must expose getFeatureSet()
        model: the model to check

    Returns:
        True when every feature the model uses is supported by solver_cls.
    """
    get_used = (getattr(model, 'get_used_lang_features', None)
                or getattr(model, 'getUsedLangFeatures', None))
    if get_used is not None:
        feat_used = get_used()
        feat_supported = SolverFeatureSet()
        feat_supported.set_true(list(solver_cls.getFeatureSet()))
        return SolverFeatureSet.supports(feat_supported, feat_used)
    try:
        nstations = getattr(model, 'nstations', None)
        if nstations is None and hasattr(model, 'getNumberOfStations'):
            nstations = model.getNumberOfStations()
        nclasses = getattr(model, 'nclasses', None)
        if nclasses is None and hasattr(model, 'getNumberOfClasses'):
            nclasses = model.getNumberOfClasses()
        if nstations is None or nclasses is None:
            return False
        return nstations > 0 and nclasses > 0
    except (TypeError, ValueError):  # counts not comparable numbers
        return False


from .._aliasing import alias_getattr as _snake_camel_getattr  # noqa: E402
from collections import namedtuple as _namedtuple  # noqa: E402

# What avg()/get_avg() return: a tuple, so `Q, U, R, T, A, W = solver.avg()` keeps working, whose fields are also
# readable by name as in the JAR's SolverResult (`solver.avg().QN`).
AvgResult = _namedtuple('AvgResult', ['QN', 'UN', 'RN', 'TN', 'AN', 'WN'])


class MomentResult(tuple):
    """What the get_moment*_table methods return: the pair (table, mom), unpacked as ``T, mom = ...``.

    It prints as the table alone; ``mom`` holds the raw pfqn_sens_* objects (full covariance matrices) and used to be
    dumped as ``<PfqnSensMva object at 0x...>`` whenever the result was echoed.
    """

    def __new__(cls, table, mom):
        return super().__new__(cls, (table, mom))

    @property
    def table(self):
        return self[0]

    @property
    def mom(self):
        return self[1]

    def __repr__(self):
        return repr(self[0])

    def __str__(self):
        return str(self[0])

    def _repr_html_(self):
        h = getattr(self[0], '_repr_html_', None)
        return h() if callable(h) else None


def parse_confint(confint):
    """(enabled, level) for options.confint, as MATLAB Solver.parseConfInt: False/0 disables, True means 95%,
    and a number in (0, 1) is the confidence level."""
    if confint is None or confint is False:
        return False, 0.95
    if confint is True:
        return True, 0.95
    try:
        v = float(confint)
    except (TypeError, ValueError):
        raise LineInputError("options.confint must be a boolean or a confidence level in (0, 1), got %r"
                             % (confint,), error_id='LINE:input:Option')
    if v == 0:
        return False, 0.95
    if not 0 < v < 1:
        raise LineInputError("options.confint must be a boolean or a confidence level in (0, 1), got %r"
                             % (confint,), error_id='LINE:input:Option')
    return True, v


def append_ci_columns(df, station_names, class_names, ci):
    """Append the CI half-width columns (QLenCI, UtilCI, RespTCI, ResidTCI, ArvRCI, TputCI) to an avg table.

    ``ci`` maps 'Q','U','R','W','A','T' to (station x class) half-width arrays; a missing metric or entry is NaN.
    Rows are matched by their Station and JobClass names, so a table that dropped rows still lines up.
    """
    import numpy as np
    cols = (('Q', 'QLenCI'), ('U', 'UtilCI'), ('R', 'RespTCI'), ('W', 'ResidTCI'), ('A', 'ArvRCI'), ('T', 'TputCI'))
    if df is None or len(df) == 0:
        return df
    sidx = {n: i for i, n in enumerate(station_names)}
    cidx = {n: r for r, n in enumerate(class_names)}
    for key, col in cols:
        arr = ci.get(key)
        vals = []
        for st, jc in zip(df['Station'], df['JobClass']):
            i, r = sidx.get(str(st)), cidx.get(str(jc))
            v = np.nan
            if arr is not None and i is not None and r is not None:
                a = np.atleast_2d(np.asarray(arr, dtype=float))
                if i < a.shape[0] and r < a.shape[1]:
                    v = float(a[i, r])
            vals.append(v)
        df[col] = vals
    return df


def _as_avg_result(r):
    return AvgResult(*r) if isinstance(r, tuple) and not isinstance(r, AvgResult) and len(r) == 6 else r


def _timeout_mark_result(store):
    """Set the per-result ``timedOut`` attribute(s) of a result store to True."""
    if store is None:
        return
    if isinstance(store, dict):
        store['timedOut'] = True
        avg = store.get('Avg')
        if isinstance(avg, dict):
            avg['timedOut'] = True
        return
    try:
        setattr(store, 'timedOut', True)
    except (AttributeError, TypeError):
        pass


def _timeout_result_flag(store):
    """The per-result ``timedOut`` an engine set on a result store, False when absent."""
    if store is None:
        return False
    if isinstance(store, dict):
        avg = store.get('Avg')
        return bool(store.get('timedOut', False)) or (isinstance(avg, dict) and bool(avg.get('timedOut', False)))
    return bool(getattr(store, 'timedOut', False))


def _timeout_warn(solver, budget):
    """Warn once that ``solver`` returned the interim solution of a run stopped on its budget."""
    name = getattr(solver, '_name', None) or type(solver).__name__
    try:
        gn = type(solver).__dict__.get('getName') or getattr(type(solver), 'getName', None)
        if callable(gn):
            name = gn(solver) or name
    except (AttributeError, TypeError):
        pass  # a getName that cannot answer leaves the class name
    line_warning(str(name), '%s stopped early on the wall-clock time budget (options.timeout=%gs); '
                 'the returned metrics are the interim solution.' % (name, budget))


def timed_run(fn):
    """Wrap a runAnalyzer: arm options.timeout, reset ``timed_out``, set it from the tripped latch.

    The common runAnalyzer entry of every native solver (MATLAB runAnalyzerPreamble plus
    flagTimeout). A frame is armed on the deadline stack of ``line_solver._timeutil``, so a
    solver nested in another one (AUTO candidates, LN layers, ENV stages, transforms) draws on
    the outer budget instead of restarting it. The flag is read from the frame's tripped
    latch, never from the elapsed time, and is kept coherent with the per-result ``timedOut``
    attributes: a tripped run marks the result store, and a store an engine marked (a
    subprocess that reported it stopped on the budget) sets the flag.
    """
    if getattr(fn, '_line_timed_run', False):
        return fn

    @functools.wraps(fn)
    def wrapper(self, *args, **kwargs):
        if self.__dict__.get('_timeout_depth', 0) > 0:
            return fn(self, *args, **kwargs)
        from .. import _timeutil
        opts = getattr(self, 'options', None)
        budget = _timeutil.budget_of(opts)
        self.__dict__['_timeout_depth'] = 1
        self.__dict__['_timed_out'] = False
        try:
            with _timeutil.arm(budget) as scope:
                out = fn(self, *args, **kwargs)
        finally:
            self.__dict__['_timeout_depth'] = 0
        store = None
        try:
            store = self._resultStore() if hasattr(type(self), '_resultStore') else \
                (self.__dict__.get('_result') or self.__dict__.get('result'))
        except AttributeError:  # no result store attribute yet
            store = self.__dict__.get('_result') or self.__dict__.get('result')
        flagged = scope.tripped
        if flagged:
            _timeout_mark_result(store)
        elif _timeout_result_flag(store):
            flagged = True
        if flagged:
            self.__dict__['_timed_out'] = True
            _timeout_warn(self, scope.budget)
        return out

    wrapper._line_timed_run = True
    return wrapper


class Solver:
    """Base class for all LINE solvers.

    Provides common attributes and default behaviors for all solvers.

    Attributes:
        _table_silent (bool): If True, suppress automatic table printing in
            getAvgTable() and similar methods. Defaults to True so that
            tables are only printed when explicitly requested by the user.
    """

    # Suppress automatic table printing by default
    _table_silent = True

    # Resolve documented snake_case method names (get_tran_avg, sample_aggr,
    # list_valid_methods, get_prob_marg, ...) to their camelCase implementations.
    __getattr__ = _snake_camel_getattr

    #: Set by the last run when it stopped on options.timeout (see ``timed_out``).
    _timed_out = False

    @property
    def timed_out(self):
        """True when the last run stopped early on the wall-clock budget options.timeout.

        Reset to False at the start of every run and set from the deadline's tripped latch
        (see ``line_solver._timeutil``); the returned metrics are then the interim solution.
        Read by the MATLAB lang='python' bridge (``+pybridge/Result.m``).
        """
        return bool(self.__dict__.get('_timed_out', False))

    @timed_out.setter
    def timed_out(self, value):
        self.__dict__['_timed_out'] = bool(value)

    timedOut = timed_out

    def __init_subclass__(cls, **kwargs):
        """Make inherited aliases follow overrides of their target.

        Also wraps a runAnalyzer the subclass declares in ``timed_run``, the common entry
        that arms options.timeout and sets ``timed_out`` for every native solver.

        `init_from_solver = initFromSolver` in a base class binds the BASE function, so a subclass that overrides
        initFromSolver but not the alias was silently bypassed (SolverLDES's warm start never set init_sol). Each alias
        X of a function T, declared in an ancestor A, is rebound here to cls's T whenever T is overridden deeper than
        the deepest declaration of X.
        """
        super().__init_subclass__(**kwargs)
        _ra = cls.__dict__.get('runAnalyzer')
        if inspect.isfunction(_ra) and not getattr(_ra, '_line_timed_run', False):
            _wrapped = timed_run(_ra)
            for _alias, _f in list(cls.__dict__.items()):
                if _f is _ra:
                    setattr(cls, _alias, _wrapped)
        mro = cls.__mro__

        def owner(name):
            for i, k in enumerate(mro):
                if name in k.__dict__:
                    return i
            return -1

        for i_a, a in enumerate(mro):
            for x, f in list(a.__dict__.items()):
                if not inspect.isfunction(f) or f.__name__ == x or a.__dict__.get(f.__name__) is not f:
                    continue
                if owner(x) != i_a:
                    continue
                i_t = owner(f.__name__)
                if 0 <= i_t < i_a:
                    setattr(cls, x, mro[i_t].__dict__[f.__name__])

    def isStochastic(self):
        """True if the solver, with its currently configured method, returns
        stochastic estimates, i.e. results that depend on the random seed, as
        in simulation or Monte Carlo integration.

        A solver run with method 'default' may resolve the actual method only
        at runtime; once results are available the classification therefore
        uses the method recorded in the result (e.g. 'default/imci' when the
        NC default path resolved to Monte Carlo integration).
        """
        options = getattr(self, 'options', None)
        method = getattr(options, 'method', None) if options is not None else None
        if method is None:
            method = self.__dict__.get('method')
        result = getattr(self, '_result', None)
        if result is not None:
            if isinstance(result, dict):
                resolved = result.get('method')
            else:
                resolved = getattr(result, 'method', None)
            if resolved:
                method = resolved
        return self.isStochasticMethod(method)

    def isStochasticMethod(self, method):
        """Classify a (possibly runtime-resolved) method name of this solver
        as stochastic. Deterministic by default; subclasses with
        simulation-based or sampling-based methods override this.
        """
        return False

    is_stochastic = isStochastic
    is_stochastic_method = isStochasticMethod


def _lattice_points(Np):
    """Population points the exact moment recursion would visit, prod(N+1)."""
    import numpy as np
    n = np.asarray(Np, dtype=float).ravel()
    n = n[np.isfinite(n) & (n > 0)]
    return float(np.prod(n + 1.0)) if n.size else 1.0


def _use_momlin_branch(mom_method, Np):
    """Whether the approximate queue-length branch is taken.

    The exact recursion is exponential in the number of CLASSES, not in the
    population, which is what the lattice gate guards against.
    """
    if mom_method == 'momlin':
        return True
    if mom_method == 'exact':
        return False
    return _lattice_points(Np) > 1e6


def _pack_momlin(res):
    """Reshape pfqn_momlin's (M,R,M,R) covariance tensor into the (M,R,R)
    per-station layout pfqn_sens_mva returns, so both branches fill mom['qlen']
    identically. QCovFull keeps the cross-station block the exact branch lacks.
    """
    import numpy as np
    from ..api.pfqn.sens_mva import PfqnSensMva
    Q = np.asarray(res.Q, dtype=float)
    M, R = Q.shape
    QCov = np.zeros((M, R, R))
    for i in range(M):
        for r in range(R):
            for s in range(R):
                QCov[i, r, s] = res.QCov[i, r, i, s]
    QCov = (QCov + np.transpose(QCov, (0, 2, 1))) / 2.0
    QTotVar = QCov.sum(axis=(1, 2))
    out = PfqnSensMva(np.asarray(res.X, dtype=float).reshape(1, R), Q,
                      np.asarray(res.U, dtype=float), np.asarray(res.R, dtype=float),
                      QCov, np.asarray(res.QVar, dtype=float), QTotVar, 0.0)
    out.QCovFull = res.QCov
    out.method = 'momlin'
    return out


def _validate_moment_order(order, maxorder=3):
    """Normalize a moment-order SET, mirroring MATLAB's validateMomentOrder.

    ``order`` is a set of moment orders. A scalar ``k`` is shorthand for
    ``1:k``, so that ``getMomentTable(2)`` means "up to the second moment" and
    not "the second moment alone"; a vector of two or more entries is taken
    literally.

    Returns a sorted tuple of ints. Raises ValueError outside 1..maxorder.

    Consequence of MATLAB's ``isscalar``: a one-element vector IS a scalar, so
    ``[2]`` takes the ``1:k`` path and yields ``(1, 2)``. "The second moment
    alone" is therefore not expressible, which is deliberate: a variance with no
    mean beside it is not a useful table, and ``[2, 3]`` remains available for
    the higher orders.

    Non-integers are rejected on BOTH paths. Rounding them silently would accept
    ``[1, 2.5]`` as ``[1, 3]``, i.e. answer a question that was not asked.
    """
    import numpy as np
    msg = ("order must be an integer in 1..%d, or a vector of such integers."
           % maxorder)
    try:
        arr = np.asarray(order, dtype=float).ravel()
    except (TypeError, ValueError):
        raise ValueError(msg)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError(msg)
    if (np.any(arr != np.round(arr)) or np.any(arr < 1)
            or np.any(arr > maxorder)):
        raise ValueError(msg)
    if arr.size == 1:
        return tuple(range(1, int(arr[0]) + 1))
    return tuple(sorted(set(int(v) for v in arr)))


def _is_linearizer_method(method):
    """True for the Linearizer family of solver methods, mirroring MATLAB's
    isLinearizerMethod.

    Everything else maps to the exact recursion: the moment analysis has only
    these two algorithms, and the exact one is the right default for a method
    with no approximate counterpart. The solver has already rejected methods it
    does not support, so no further validation belongs here.

    ``options.method`` is a plain string method name in the native Python solvers
    ('default' when unset), so the comparison is a case-insensitive string
    match; there is no enum here to compare across classes.
    """
    return str(method).lower() in ('lin', 'amva.lin', 'egflin', 'gflin')


def _is_exact_mva_method(method):
    """Methods whose means are the exact MVA recursion, so pfqn_sens_mom's
    analytic derivatives apply directly. Mirrors MATLAB's isExactMvaMethod."""
    return str(method).lower() in ('default', 'mva', 'exact')


def _not_product_form_error(caller):
    """The message both moment tables raise on a non-product-form model.

    The moments rest on the product-form identity Cov = L dQ/dL, which is a
    theorem ABOUT the product form: it follows from a d/da log G = E[n], which
    needs the state distribution to be exponential-family in the demands.
    Outside product form, L dQ/dL remains computable and is simply NOT a
    covariance, so differentiating a non-product-form solver would return a
    confident wrong number. Refuse rather than do that; exact moments of such a
    model come from SolverCTMC's stationary distribution, or from LDES via
    setReward.
    """
    return ValueError(
        "%s requires a product-form model: the moment identity "
        "Cov[n,n] = L dQ/dL holds only under product form, so no correct value "
        "exists here. Use SolverCTMC (exact distribution) or SolverLDES with "
        "setReward for the moments of a non-product-form model." % (caller,))


class _FiniteDifferenceMom:
    """The moment struct produced by the numerical-derivative path.

    Mirrors the fields of MATLAB's packFiniteDifference / packChainFiniteDifference
    return struct: m, dm, d2m, Cov, CovAsym, Var, M2, M3, Skew. It deliberately
    does NOT carry pfqn_sens_mom's X/Q/U/R, which the finite-difference path never
    computes; a field present but meaningless would be worse than absent.
    """

    def __init__(self, m, dm, d2m, Var, Cov, M2, M3, Skew, CovAsym):
        self.m = m
        self.dm = dm
        self.d2m = d2m
        self.Var = Var
        self.Cov = Cov
        self.M2 = M2
        self.M3 = M3
        self.Skew = Skew
        self.CovAsym = CovAsym


def _scale_demand_column(sn, station, factor):
    """Scale one station's whole demand column by FACTOR, via its service rates.

    Because D(i,r) = visits(i,r)/rate(i,r), dividing station i's rates by FACTOR
    multiplies its whole demand column by FACTOR.

    Unlike MATLAB, where NetworkStruct is a plain struct and assignment copies,
    the native ``NetworkStruct`` is a mutable object whose numpy fields are held
    BY REFERENCE. The struct is therefore deep-copied before the rates are
    touched: perturbing the caller's sn in place would silently corrupt every
    later solve off the same model, whose getStruct() hands back a cached struct.
    """
    sn2 = sn.copy()
    sn2.rates[station, :] = sn.rates[station, :] / factor
    return sn2


def _scale_group_demands(sn, station, groups, g, factor):
    """Scale the demands of group ``g``'s classes at one station by FACTOR, via
    the rates. See _scale_demand_column on the deep copy."""
    import numpy as np
    sn2 = sn.copy()
    cls = np.nonzero(groups == g)[0]
    sn2.rates[station, cls] = sn.rates[station, cls] / factor
    return sn2


def _solve_totals(self, sn, qst):
    """Station totals under the solver's OWN method, whatever that is."""
    QN = self.solveMeansForStruct(sn)
    return QN[qst, :].sum(axis=1)


def _solve_group_totals(self, sn, qst, groups, Cg):
    """Per-(station,group) mean queue lengths under the solver's own method."""
    import numpy as np
    QN = self.solveMeansForStruct(sn)
    M = len(qst)
    mg = np.zeros((M, Cg))
    for i in range(M):
        for g in range(Cg):
            mg[i, g] = QN[qst[i], groups == g + 1].sum()
    return mg


def _moments_by_finite_difference(self, sn, queue_nodes):
    """Moments of the per-station totals from ANY solver and method, by central
    differences of that method's OWN mean queue lengths. Mirrors MATLAB's
    momentsByFiniteDifference.

    The identity does not care HOW the mean queue lengths were obtained, so the
    solver itself is used as a mean-value oracle and differentiated numerically.
    This is exactly the move the Linearizer makes analytically (Strelen Sec. 5:
    differentiate the approximate fixed point, then apply the exact identity),
    generalized to any product-form method. The parameter is y_i, a scaling of
    station i's whole demand column, which is Strelen's x_i; at y = 1 the
    y-derivatives are the scaled x-derivatives that (3.2) asks for.

    The oracle re-runs THIS solver (see solveMeansForStruct), so every method of
    every product-form solver is covered, including the normalizing-constant
    methods of SolverNC (comom, ca, le, ...) and the summation methods of
    SolverMVA (sum, esum), which no hand-differentiated implementation reaches.

    Cost: 2*M extra solves. Accuracy: the moments inherit the accuracy of the
    method's means, and the second derivative inherits the usual h^2 truncation.
    """
    import numpy as np
    M = len(queue_nodes)
    h = 1e-4
    qst = np.asarray(sn.nodeToStation, dtype=int).flatten()[queue_nodes]
    m0 = _solve_totals(self, sn, qst)
    dm = np.zeros((M, M))
    d2m = np.zeros(M)
    for hcol in range(M):
        mp = _solve_totals(self, _scale_demand_column(sn, qst[hcol], 1 + h), qst)
        mm = _solve_totals(self, _scale_demand_column(sn, qst[hcol], 1 - h), qst)
        dm[:, hcol] = (mp - mm) / (2 * h)
        d2m[hcol] = (mp[hcol] - 2 * m0[hcol] + mm[hcol]) / h ** 2
    return _pack_finite_difference(m0, dm, d2m)


def _pack_finite_difference(m, dm, d2m):
    """(3.2), applied to numerically obtained derivatives. Mirrors MATLAB's
    packFiniteDifference."""
    import numpy as np
    M = len(m)
    CovAsym = float(np.max(np.abs(dm - dm.T))) if M > 0 else 0.0
    Cov = (dm + dm.T) / 2
    Var = np.zeros(M)
    M2 = np.zeros(M)
    M3 = np.zeros(M)
    Skew = np.zeros(M)
    for i in range(M):
        Var[i] = dm[i, i]
        M2[i] = dm[i, i] + m[i] ** 2
        M3[i] = d2m[i] + (1 + 3 * m[i]) * dm[i, i] + m[i] ** 3
        mu3 = M3[i] - 3 * m[i] * M2[i] + 2 * m[i] ** 3
        Skew[i] = mu3 / Var[i] ** 1.5 if Var[i] > 0 else float('nan')
    return _FiniteDifferenceMom(m, dm, d2m, Var, Cov, M2, M3, Skew, CovAsym)


def _chain_moments_by_finite_difference(self, sn, queue_nodes, groups, Cg):
    """Per-chain moments from ANY solver and method, by central differences.
    Mirrors MATLAB's chainMomentsByFiniteDifference.

    The parameter y_(i,g) scales the demands of group g's classes at station i,
    which is the class-subset parameter T of Akyildiz-Strelen Theorem 1; the
    moments it generates are those of Q_(i,g) = sum_(r in g) n(i,r). Since
    D(i,r) = visits(i,r)/rate(i,r), the perturbation is applied to the rates of
    that group's classes at that station alone, leaving the other classes'
    demands at the same station untouched. That per-class granularity is what
    separates this from the station table, which scales a whole column.

    Cost: 2*M*Cg extra solves.
    """
    import numpy as np
    M = len(queue_nodes)
    h = 1e-4
    qst = np.asarray(sn.nodeToStation, dtype=int).flatten()[queue_nodes]
    m0 = _solve_group_totals(self, sn, qst, groups, Cg)
    dm = np.zeros((M, Cg, M, Cg))
    d2m = np.zeros((M, Cg))
    for hi in range(M):
        for hg in range(Cg):
            snp = _scale_group_demands(sn, qst[hi], groups, hg + 1, 1 + h)
            snm = _scale_group_demands(sn, qst[hi], groups, hg + 1, 1 - h)
            mp = _solve_group_totals(self, snp, qst, groups, Cg)
            mm = _solve_group_totals(self, snm, qst, groups, Cg)
            dm[:, :, hi, hg] = (mp - mm) / (2 * h)
            d2m[hi, hg] = (mp[hi, hg] - 2 * m0[hi, hg] + mm[hi, hg]) / h ** 2
    return _pack_chain_finite_difference(m0, dm, d2m, Cg)


def _pack_chain_finite_difference(m, dm, d2m, Cg):
    """(3.2), applied to numerically obtained derivatives, per (station,group).
    Mirrors MATLAB's packChainFiniteDifference."""
    import numpy as np
    M = m.shape[0]
    flat = dm.reshape(M * Cg, M * Cg)
    CovAsym = float(np.max(np.abs(flat - flat.T))) if flat.size else 0.0
    flat = (flat + flat.T) / 2
    # a single group carries no group index, so collapse it, exactly as
    # pfqn_sens_mom does in the same case
    if Cg == 1:
        Cov = flat.reshape(M, M)
        dm_out = dm.reshape(M, M)
    else:
        Cov = flat.reshape(M, Cg, M, Cg)
        dm_out = dm
    Var = np.zeros((M, Cg))
    M2 = np.zeros((M, Cg))
    M3 = np.zeros((M, Cg))
    Skew = np.zeros((M, Cg))
    for i in range(M):
        for g in range(Cg):
            d1 = dm[i, g, i, g]
            Var[i, g] = d1
            M2[i, g] = d1 + m[i, g] ** 2
            M3[i, g] = d2m[i, g] + (1 + 3 * m[i, g]) * d1 + m[i, g] ** 3
            mu3 = M3[i, g] - 3 * m[i, g] * M2[i, g] + 2 * m[i, g] ** 3
            Skew[i, g] = mu3 / Var[i, g] ** 1.5 if Var[i, g] > 0 \
                else float('nan')
    return _FiniteDifferenceMom(m, dm_out, d2m, Var, Cov, M2, M3, Skew, CovAsym)


def _moment_scv(variance, meanv):
    """Squared coefficient of variation. NaN when the mean is zero, since the
    SCV is then undefined rather than infinite in any useful sense."""
    import numpy as np
    if np.isnan(variance) or meanv <= 0:
        return float('nan')
    return float(variance / meanv ** 2)


def _sched_name_of(sn, s_idx):
    """Scheduling strategy of station ``s_idx``, as an upper-case name.

    ``sn.sched`` may be populated with ``line_solver.lang.base.SchedStrategy``,
    ``line_solver.constants.SchedStrategy`` or a bare int depending on the path
    that built the struct. Those enums carry identical numeric values but are
    distinct classes, and ``constants.SchedStrategy`` is a plain ``Enum`` rather
    than an ``IntEnum``, so ``==`` across them is silently False. Compare by NAME
    (see CLAUDE.md, the ProcessType/DropStrategy note).
    """
    sc = sn.sched.get(s_idx) if isinstance(sn.sched, dict) else None
    if sc is None:
        return ''
    name = getattr(sc, 'name', None)
    if name is None:
        from ..constants import SchedStrategy
        try:
            name = SchedStrategy(int(sc)).name
        except (ValueError, TypeError):
            return ''
    return str(name).upper()


def _sched_is_fcfs(sn, s_idx):
    """True when station ``s_idx`` is scheduled FCFS."""
    return _sched_name_of(sn, s_idx) == 'FCFS'


def _sched_is_ps(sn, s_idx):
    """True when station ``s_idx`` is scheduled PS."""
    return _sched_name_of(sn, s_idx) == 'PS'


def _rates_are_exponential(sn, s_idx, classes):
    """True when every class in ``classes`` has exponential service at station
    ``s_idx``. The PS sojourn-time moments of Mitra and Morrison assume it; a
    phase-type service leaves the mean intact but not the moments. ProcessType
    is compared by NAME because its numeric values differ across codebases.
    """
    import numpy as np
    procid = getattr(sn, 'procid', None)
    if procid is None:
        return False
    for r in classes:
        pt = np.asarray(procid, dtype=object)[s_idx, r]
        name = getattr(pt, 'name', None)
        if name is None:
            from ..constants import ProcessType
            try:
                name = ProcessType(int(pt)).name
            except (ValueError, TypeError):
                return False
        if str(name).upper() != 'EXP':
            return False
    return True


def _station_is_feedback_free(sn, s_idx, R):
    """True when no job can return to station ``s_idx``.

    An open PS station sees Poisson arrivals only under this condition, which is
    Melamed's: the station must lie on no routing cycle. The test aggregates the
    classes, so a cycle closed through a class switch also disqualifies the
    station. The source and the sink emit no edges here: jobs never leave a
    sink, and the rt arc that leads back to the source is bookkeeping.
    """
    import numpy as np
    from ..api.sn.network_struct import NodeType
    M = int(sn.nstations)
    rt = np.asarray(sn.rt, dtype=float)
    station_to_node = np.asarray(sn.stationToNode).flatten()
    adj = np.zeros((M, M), dtype=bool)
    for i in range(M):
        nt = sn.nodetype[int(station_to_node[i])]
        if nt in (NodeType.SOURCE, NodeType.SINK):
            continue
        for j in range(M):
            blk = rt[i * R:(i + 1) * R, j * R:(j + 1) * R]
            adj[i, j] = bool(np.any(blk > 0))
    reach = adj[s_idx, :].copy()
    frontier = np.flatnonzero(reach)
    while frontier.size > 0:
        nxt = np.any(adj[frontier, :], axis=0) & ~reach
        reach = reach | nxt
        frontier = np.flatnonzero(nxt)
    return not bool(reach[s_idx])


def _fcfs_rates_are_class_independent(sn, queue_nodes, R, node_to_station,
                                      rates):
    """An FCFS station in a BCMP network must serve every class at the same
    exponential rate; that is the precondition for reading a per-visit rate off
    it. Non-FCFS stations are unconstrained here, see the caller."""
    import numpy as np
    from ..constants import GlobalConstants
    for node in queue_nodes:
        s_idx = int(node_to_station[node])
        if not _sched_is_fcfs(sn, s_idx):
            continue
        ref = -1.0
        for r in range(R):
            rate = rates[s_idx, r]
            if not np.isfinite(rate) or rate <= 0:
                continue
            if ref < 0:
                ref = float(rate)
            elif abs(rate - ref) > GlobalConstants.FineTol * max(1.0, ref):
                return False
    return True


def _service_time_of(rates, s_idx, R):
    """The common service time of a station, i.e. the reciprocal of the
    class-independent rate. Zero if no class is served here."""
    import numpy as np
    for r in range(R):
        rate = rates[s_idx, r]
        if np.isfinite(rate) and rate > 0:
            return 1.0 / float(rate)
    return 0.0



class MapEnvResult(dict):
    """Analyzer result of the MAP/MMPP random-environment fallback.

    The native solvers store their averages under two different conventions --
    dict entries ('QN', 'UN', ...) in MVA and the fluid solvers, attributes
    ('.Q', '.U', ...) in NC and the dataclass results -- and each solver's own
    getAvg reads its own. The fallback is shared by all of them, so its result
    answers to both: the mapping is the same one _AVG_FIELDS records.
    """

    _ALIASES = {'Q': 'QN', 'U': 'UN', 'R': 'RN', 'T': 'TN', 'A': 'AN', 'W': 'WN',
                'X': 'XN', 'C': 'CN'}

    def __getattr__(self, name):
        key = self._ALIASES.get(name, name)
        if key in self:
            return self[key]
        if name in self:
            return self[name]
        raise AttributeError(name)

    def __setattr__(self, name, value):
        self[self._ALIASES.get(name, name)] = value


class NetworkSolver(Solver):
    """Base class for single-network LINE solvers.

    Used by: SolverMVA, SolverNC, SolverCTMC, SolverSSA, SolverMAM, SolverJMT,
             SolverLDES, SolverLQNS, SolverAUTO, SolverFLD
    """

    # Result field aliases per average metric, in lookup order. Solvers store
    # their averages either as Q/U/R/T/A (dataclass results) or as QN/UN/RN/TN/AN
    # (dict results and the wrapper solvers).
    _AVG_FIELDS = {
        'R': ('R', 'RN'),
        'Q': ('Q', 'QN'),
        'U': ('U', 'UN'),
        'T': ('T', 'TN'),
        'A': ('A', 'AN'),
        'W': ('W', 'WN'),
    }

    # Permanent engine of the last getProbSysMarg call, read by citations().
    lastPermEngine = ''

    def getProbSysMarg(self, nvec, engine: str = 'exact'):
        """Joint probability of the per-station TOTAL queue lengths.

        Declared here so that a solver without the metric refuses by name
        rather than by AttributeError. Only SolverNC implements it, through
        the permanent identity of the closed product-form joint law.
        """
        raise LineUnsupportedError(
            "getProbSysMarg is not supported by %s" % type(self).__name__, error_id='LINE:unsupported:Analysis')

    @property
    def _result(self):
        """Analyzer result, with the average-metric mask already applied."""
        return self.__dict__.get('_result_store')

    @_result.setter
    def _result(self, value):
        self.__dict__['_result_store'] = self._maskAvgResult(value)

    @property
    def result(self):
        """The analyzer result.

        MATLAB's `solver.result` is always the analyzer's own return, and a
        caller reads `result.method` off it to check WHICH method answered --
        the one assertion that catches a silent fallback. Only FLD and MAM
        published it here, so every other solver answered None and that check
        could not be written; the private `_result` every solver does set is the
        fallback, which makes the two agree.
        """
        published = self.__dict__.get('result_store')
        if published is not None:
            return published
        return self.__dict__.get('_result_store')

    @result.setter
    def result(self, value):
        self.__dict__['result_store'] = self._maskAvgResult(value)

    def _maskAvgResult(self, result):
        """Applies the near-zero mask of MATLAB @NetworkSolver/getAvg.m.

        A metric below GlobalConstants.FineTol is numerical noise and is reported
        as zero; queue length and utilization are additionally zeroed wherever the
        response time is below 10*FineTol, which is what makes an Immediate service
        (rate 1/FineTol) contribute no residence. Arrival rate is zeroed at Source
        stations. The response-time mask is disabled on stochastic Petri nets,
        where a Place holds tokens without having a response time. Mirrors
        filterMetric in getAvg.m and NetworkSolver.filterMetric in the JAR.

        Args:
            result: analyzer result object or dict, possibly None

        Returns:
            the same result, with its average matrices masked in place
        """
        if result is None:
            return result
        import numpy as np
        from ..constants import GlobalConstants

        def _get(name):
            for field in self._AVG_FIELDS[name]:
                value = result.get(field) if isinstance(result, dict) \
                    else getattr(result, field, None)
                if value is not None:
                    return field, np.asarray(value, dtype=float)
            return None, None

        def _put(field, value):
            if isinstance(result, dict):
                result[field] = value
            else:
                setattr(result, field, value)

        tol = GlobalConstants.FineTol
        rfield, RN = _get('R')
        if RN is not None and RN.ndim == 2:
            RN = np.where(RN < tol, 0.0, RN)
            # getAvgHandles.m disables the Source's response-time handle, so
            # filterMetric reports 0 there whatever the analyzer computed.
            for ist in self._maskAvgStationSpaceSources(RN):
                RN[ist, :] = 0.0
            _put(rfield, RN)
        mask = None
        if RN is not None and RN.ndim == 2 and not self._maskAvgIsSPN():
            mask = RN < 10 * tol
        for name in ('Q', 'U'):
            field, value = _get(name)
            if value is None or value.ndim != 2:
                continue
            if mask is not None and mask.shape == value.shape:
                value = np.where(mask, 0.0, value)
            value = np.where(value < tol, 0.0, value)
            # A Source holds no jobs and occupies no server, so both are zero BY
            # DISCIPLINE, not by sign. The masks above are threshold tests on a
            # DIFFERENT quantity (response time) and only ever suppressed this row
            # incidentally: measured on an open M/M/1, MATLAB left NC U=1, MAM Q=1
            # and CTMC Q=Inf here. See _kb/07-cross-language-parity.md.
            #
            # Guarded on the row count: a station index is only meaningful when
            # the matrix IS in station space. SolverFLD's mfq method returns a
            # single-queue (1, K) result whose row 0 is the QUEUE, so applying a
            # station index there zeroed the queue and reported U = 0 for an
            # M/M/c that is 75% utilized.
            for ist in self._maskAvgStationSpaceSources(value):
                value[ist, :] = 0.0
            _put(field, value)
        for name in ('T', 'W'):
            field, value = _get(name)
            if value is None or value.ndim != 2:
                continue
            value = np.where(value < tol, 0.0, value)
            # residence time: disabled at the Source like R (getAvgHandles.m)
            if name == 'W':
                for ist in self._maskAvgStationSpaceSources(value):
                    value[ist, :] = 0.0
            _put(field, value)
        field, AN = _get('A')
        if AN is not None and AN.ndim == 2:
            AN = np.where(AN < tol, 0.0, AN)
            # Same station-index-space guard as Q/U above: a bounds check alone
            # accepts a row that exists but means something else.
            for ist in self._maskAvgStationSpaceSources(AN):
                AN[ist, :] = 0.0
            _put(field, AN)
        return result

    def _maskAvgSn(self):
        """Network structure backing the mask, or None when unavailable."""
        sn = getattr(self, '_sn', None)
        if sn is not None:
            return sn
        model = getattr(self, 'model', None)
        if model is None or not hasattr(model, 'getStruct'):
            return None
        return model.getStruct()

    def _maskAvgIsSPN(self):
        """True when the model has Places or Transitions (no response time)."""
        sn = self._maskAvgSn()
        if sn is None:
            return False
        from ..lang.base import NodeType
        nodetype = getattr(sn, 'nodetype', None)
        if nodetype is None:
            return False
        return any(nt in (NodeType.PLACE, NodeType.TRANSITION) for nt in nodetype)

    def _maskAvgStationSpaceSources(self, value):
        """Source station indices valid for `value`, empty when it is not in
        station index space.

        A solver may return a metric whose rows are not stations: SolverFLD's
        mfq method returns a single-queue (1, K) matrix. Indexing that with a
        station index silently addresses the wrong row, so the row count must
        agree with sn.nstations before any station index is used at all.
        """
        sn = self._maskAvgSn()
        nstations = getattr(sn, 'nstations', None) if sn is not None else None
        if nstations is None or int(nstations) != int(value.shape[0]):
            return []
        return [ist for ist in self._maskAvgSourceStations() if 0 <= ist < value.shape[0]]

    def _maskAvgSourceStations(self):
        """Station indices of the Source nodes, empty when unavailable."""
        sn = self._maskAvgSn()
        if sn is None:
            return []
        from ..lang.base import NodeType
        nodetype = getattr(sn, 'nodetype', None)
        node_to_station = getattr(sn, 'nodeToStation', None)
        if nodetype is None or node_to_station is None:
            return []
        out = []
        for ind, nt in enumerate(nodetype):
            if nt == NodeType.SOURCE and ind < len(node_to_station):
                out.append(int(node_to_station[ind]))
        return out

    def libraries(self):
        """Third-party libraries this solver will use, without printing.

        Attribution in LINE is pull-based, as in Sage: nothing is written to
        the console during a solve. Mirrors MATLAB @NetworkSolver/libraries.m.

        Returns:
            list of library names, possibly empty
        """
        from ..api.io.attribution import solver_libraries
        return solver_libraries(self)

    def citations(self, display=False):
        """Bibliographic references for the algorithms this solver used.

        The references follow what the run actually did: the method the
        analyzer resolved to (not merely the one requested), the fork-join
        transformation if the model has forks, and the percentile method of the
        last getPerctRespT call. Mirrors MATLAB @NetworkSolver/citations.m.

        Args:
            display: print the list instead of only returning it

        Returns:
            list of dicts with keys 'key' (internal bibliography key, never
            displayed), 'ref' and 'covers'
        """
        from ..api.io.citations import citations_for

        family = {
            'SolverCTMC': 'ctmc', 'SolverSSA': 'ssa', 'SolverFLD': 'fld',
            'SolverFluid': 'fld', 'SolverLN': 'ln', 'SolverJMT': 'jmt',
            'SolverLQNS': 'lqns', 'SolverENV': 'env', 'SolverMVA': 'mva',
            'SolverNC': 'nc', 'SolverMAM': 'mam', 'SolverBA': 'ba',
        }.get(type(self).__name__, '')

        tokens = []
        if family in ('ctmc', 'ssa', 'fld', 'ln', 'jmt', 'lqns', 'env'):
            tokens.append(family)

        def add_method(m):
            m = str(m or '').strip().lower()
            if not m or m == 'default':
                return
            tokens.append('%s.%s' % (family, m) if family else m)

        add_method(getattr(getattr(self, 'options', None), 'method', ''))
        # SolverMVA stores `_result` as a plain dict where the other solvers store
        # a return object, so reading only the attribute made citations() report
        # NOTHING for every MVA run -- the dispatch-resolved name is where the
        # paper is. The same both-shapes read is already used further down for the
        # env prefix and by isStochasticRun.
        _res = getattr(self, '_result', None)
        # SolverFLD keeps its run in `result`, not `_result`, so without this
        # read its resolved name (refined -> ddpp, default -> minnormal, ...)
        # never reached the registry and only the requested alias was cited.
        if _res is None:
            _res = getattr(self, 'result', None)
        if isinstance(_res, dict):
            reported = _res.get('method')
        else:
            reported = getattr(_res, 'method', None)
        if reported:
            # the reported name is 'default/<actual>' when dispatch chose
            for part in str(reported).split('/'):
                add_method(part)

        model = getattr(self, 'model', None)
        if model is not None and getattr(model, 'has_fork', None) is not None:
            has_fork = model.has_fork() if callable(model.has_fork) else bool(model.has_fork)
            if has_fork:
                fjm = str(getattr(getattr(self.options, 'config', None), 'fork_join', '') or 'mmt').lower()
                if fjm in ('default', 'fjt', ''):
                    fjm = 'mmt'
                elif fjm == 'heidelberger-trivedi':
                    fjm = 'ht'
                tokens.append(fjm)
                # a quorum join is a second method on top of the transformation: the
                # synchronisation delay it charges is an order statistic, not a maximum
                from ..api.sn import sn_has_quorum_join
                if sn_has_quorum_join(model.get_struct()):
                    tokens.append('quorum')

        # ROUND-ROBIN with a finite quantum (Haverkort 1998, Sect. 6.4), when the model has an RR station:
        # the time-slice discipline the run encoded.
        if model is not None and hasattr(model, 'get_struct'):
            try:
                _sched = getattr(model.get_struct(), 'sched', None) or {}
                _vals = _sched.values() if isinstance(_sched, dict) else list(_sched)
                if any(getattr(v, 'name', None) == 'RR' for v in _vals):
                    tokens.append('rr')
            except (LineError, TypeError):
                pass  # a model that cannot report its struct contributes no token

        # AN NNPP ARRIVAL STREAM is generated by thinning (Lewis-Shedler), and by SCIATA (Liu, Kuhl, Liu,
        # Wilson) when its dispersion ratio, entry 3 of sn.proc[i][r], is not 1. A dispersion that cannot be
        # read is attributed to both.
        if model is not None and hasattr(model, 'get_struct'):
            try:
                _snn = model.get_struct()
                _pid = np.asarray(getattr(_snn, 'procid', None), dtype=object)
                _nnpp = [(i, r) for (i, r), v in np.ndenumerate(_pid) if getattr(v, 'name', None) == 'NNPP'] \
                    if _pid.ndim == 2 else []
                if _nnpp:
                    tokens.append('nnpp')
                    for i, r in _nnpp:
                        try:
                            _disp = float(np.asarray(_snn.proc[i][r][3]).ravel()[0])
                        except (IndexError, KeyError, TypeError, ValueError):
                            _disp = float('nan')
                        if _disp != 1.0:
                            tokens.append('sciata')
                            break
            except (LineError, TypeError):
                pass  # a model that cannot report its struct contributes no token

        # A DELAYED-HIT (RETRIEVAL) CACHE is solved by its own analyzer whatever the method name says: SolverMVA
        # runs the fixed-point heuristic (open and closed models alike), SolverNC the exact normalizing constant.
        if model is not None and family in ('mva', 'nc'):
            from ..api.retrieval.analyzers import has_retrieval_cache
            if has_retrieval_cache(model.get_struct()):
                tokens.append('retrieval.fpi' if family == 'mva' else 'retrieval.exact')

        # THE DAE ROUTE CARRIES THREE METHODS BESIDE ITS CLOSURE, and a user
        # writing the run up needs all three: the Rosenbrock integrator that takes
        # the singular mass matrix, the active set that decides which capacity
        # limits bind, and -- when a finite horizon was asked for with a cap
        # present -- the event location that cuts the trajectory into segments.
        # THE RCAT ROUTE CARRIES ITS QBD, and a user writing the run up needs
        # it: every isolated component is a quasi-birth-death process over
        # (queue length, phase), and its open tail is Neuts' rate matrix R
        # rather than a scalar ratio.
        if any(t in ('inap', 'inaprc', 'inapinf',
                     'ag.inap', 'ag.inaprc', 'ag.inapinf',
                     'mam.inap', 'mam.inaprc', 'mam.inapinf') for t in tokens):
            tokens.append('rcat.qbd')

        # THE BETHE ARM CARRIES ITS OBJECTIVE. The polytope, the quadratic
        # reduction and the metric readout of 'qrf.bethe' are the QRF paper's;
        # the functional minimised over them is the tree-reweighted free
        # entropy, and the weight lambda = 1/M is chosen by the spanning-tree
        # polytope condition of Wainwright, Jaakkola and Willsky. Both papers
        # are needed to write the run up.
        if any(t in ('qrf.bethe', 'ba.qrf.bethe',
                     'qrf.bas.bethe', 'ba.qrf.bas.bethe') for t in tokens):
            tokens.append('qrf.trw')

        # THE OPEN FORMS OF ABA AND BJB. On a single-class open network 'aba.*'
        # and 'bjb.*' run the transaction-workload bounds of Lazowska et al.
        # (1984), Tables 5.1-5.2, which the closed-network references do not
        # state. Mirrors MATLAB @NetworkSolver/citations.m.
        if family == 'ba' and model is not None and type(model).__name__ == 'Network':
            snb = model.get_struct()
            njobs_b = np.asarray(snb.njobs, dtype=float).ravel()
            if int(snb.nclasses) == 1 and np.all(np.isinf(njobs_b)):
                from .solver_ba.solver_ba_analyzer import ba_resolve_method
                mb = str(ba_resolve_method(str(getattr(self.options, 'method', '') or '')))
                if mb.startswith('aba.'):
                    tokens.append('aba.open')
                elif mb.startswith('bjb.') and not mb.startswith('bjbh'):
                    tokens.append('bjb.open')

        # AN LCFS-PR STATION UNDER SOLVERMAM is solved by Takine's matrix product
        # form (solver_mam_basic), whichever method name reached it. Mirrors
        # MATLAB @NetworkSolver/citations.m.
        if family == 'mam' and model is not None and type(model).__name__ == 'Network':
            from ..constants import SchedStrategy as _SS
            snl = model.get_struct()
            sched_l = snl.sched
            sched_vals = list(sched_l.values()) if isinstance(sched_l, dict) else list(np.ravel(sched_l))
            if any(v == _SS.LCFSPR for v in sched_vals):
                tokens.append('mam.lcfspr')

        # A FLOW-EQUIVALENT SERVER WHOSE RATES ARE NOT PRODUCT-FORM.
        # options.config['fes_solver'] solves the collapsed subsystem as built
        # rather than by MVA; the decomposition is then the approximation of
        # Lazowska et al. (1984), 8.5.
        if family == 'ctmc':
            cfg = getattr(getattr(self, 'options', None), 'config', None)
            if isinstance(cfg, dict):
                fes_solver_c, fes_stations_c = cfg.get('fes_solver'), cfg.get('fes_stations')
            else:
                fes_solver_c = getattr(cfg, 'fes_solver', None)
                fes_stations_c = getattr(cfg, 'fes_stations', None)
            if fes_solver_c and str(fes_solver_c).lower() != 'mva' \
                    and fes_stations_c is not None and len(fes_stations_c) > 0:
                tokens.append('ctmc.fes.nonpf')

        # THE LOAD-DEPENDENT DIVDIFF ROUTE CARRIES TWO PAPERS. The outer
        # divided difference over the class populations is Casale (SIGMETRICS
        # 2017); only the single-class kernel it substitutes is the limited
        # load-dependent closed form of Casale, Harrison and Ong. A run
        # write-up needs both.
        if any(t in ('divdiff.ld', 'nc.divdiff.ld') for t in tokens):
            tokens.append('divdiff')

        if any(t == 'dae' or t.endswith('.dae') for t in tokens):
            tokens.append('dae.integrator')
            snc = model.get_struct() if model is not None else None
            if snc is not None:
                import numpy as _np
                cap = _np.asarray(getattr(snc, 'cap', []), dtype=float).ravel()
                ccap = _np.atleast_2d(_np.asarray(getattr(snc, 'classcap', []), dtype=float))
                njobs = _np.asarray(getattr(snc, 'njobs', []), dtype=float).ravel()
                total = float(_np.sum(njobs)) if njobs.size else _np.inf
                # a cap that the population cannot reach is not a cap: the struct
                # refresh derives a FINITE classcap at every station of every closed
                # model, so finiteness alone would report the active set for models
                # that have no constraint at all
                binds = int(getattr(snc, 'nregions', 0) or 0) > 0 \
                    or bool(_np.any(_np.isfinite(cap) & (cap < total)))
                for r in range(min(ccap.shape[1] if ccap.ndim == 2 else 0, njobs.size)):
                    col = ccap[:, r]
                    binds = binds or bool(_np.any(_np.isfinite(col) & (col < njobs[r])))
                has_cap = binds
                if has_cap:
                    tokens.append('dae.activeset')
                    ts = getattr(getattr(self, 'options', None), 'timespan', None)
                    if ts is not None and len(ts) > 1 and _np.isfinite(ts[1]):
                        tokens.append('dae.events')

        # THE LDQBD METHOD CARRIES A SECOND CONSTRUCTION when the queue is a
        # multiserver with phase-type service: the level's inner coordinate is then
        # the MULTISET of the phases the busy servers sit in, which is Asmussen and
        # Moller's state space rather than Phung-Duc's recursion. Only that shape
        # uses it -- exponential service, or a single server, needs no
        # configuration coordinate at all.
        if any(t == 'ldqbd' or t.endswith('.ldqbd') for t in tokens):
            snq = model.get_struct() if model is not None else None
            if snq is not None:
                import numpy as _np
                from ..constants import ProcessType as _ProcessType
                nsrv = _np.asarray(getattr(snq, 'nservers', []), dtype=float).ravel()
                # a Delay carries nservers = inf and the open Source is exponential
                # by the method's own guard, so a finite c > 1 with a non-EXP
                # process is the queue
                is_multiserver = bool(_np.any(_np.isfinite(nsrv) & (nsrv > 1)))
                procid = _np.atleast_2d(_np.asarray(getattr(snq, 'procid', []), dtype=object))
                rates = _np.atleast_2d(_np.asarray(getattr(snq, 'rates', []), dtype=float))
                is_ph = False
                if procid.size and procid.shape == rates.shape:
                    for _i in range(procid.shape[0]):
                        for _r in range(procid.shape[1]):
                            pt = procid[_i, _r]
                            # sn.procid holds ProcessType members natively and raw
                            # ids elsewhere; compare by NAME, never by integer, per
                            # the cross-codebase enum convention
                            name = getattr(pt, 'name', None)
                            if name is None:
                                try:
                                    name = _ProcessType(int(pt)).name
                                except (TypeError, ValueError):  # not a ProcessType id
                                    continue
                            if (name != 'EXP' and _np.isfinite(rates[_i, _r])
                                    and rates[_i, _r] > 0):
                                is_ph = True
                if is_multiserver and is_ph:
                    tokens.append('ldqbd_mphc')

        # EXACT MVA IS TWO PAPERS, and which one runs is a property of the MODEL,
        # not of the method name the user asked for. pfqn_mvams sends a model that
        # has an open class AND a multiserver station to pfqn_mvaldms, i.e. to
        # Bruell-Balbo-Afshari's effective-capacity recursion; everything else
        # reaches Reiser-Lavenberg.
        if family == 'mva' and any(t in ('exact', 'mva.exact') for t in tokens):
            snq = model.get_struct() if model is not None else None
            if snq is not None:
                import numpy as _np
                njobs = _np.asarray(snq.njobs, dtype=float).ravel()
                nservers = _np.asarray(snq.nservers, dtype=float).ravel()
                if (_np.any(_np.isinf(njobs))
                        and _np.any(_np.isfinite(nservers) & (nservers > 1))):
                    tokens.append('mvaldmx')

        # THE TBI ROUTE CARRIES ITS RELAXATION SCHEME: the cell decomposition is
        # one method and the sweep that reconciles the cells is another, so a user
        # writing the run up needs Lelarasmee's waveform relaxation beside the TBI
        # paper.
        if any(t == 'tbi' or t.endswith('.tbi') for t in tokens):
            tokens.append('tbi.relaxation')

        # THE COUPLED LAYERED TRANSIENT IS THE SAME RELAXATION over the LQN
        # ensemble. It only runs when a finite horizon was asked for: without one
        # get_tran_avg falls back to the decoupled, frozen-demand transient and no
        # sweep happens.
        if family == 'ln':
            import numpy as _np
            ts = getattr(getattr(self, 'options', None), 'timespan', None)
            if ts is not None and len(ts) > 1 and bool(_np.all(_np.isfinite(_np.asarray(ts, dtype=float)))):
                cfg = getattr(getattr(self, 'options', None), 'config', None)
                mode = (cfg.get('ln_transient') if isinstance(cfg, dict)
                        else getattr(cfg, 'ln_transient', None)) or 'coupled'
                if str(mode).lower() == 'coupled':
                    tokens.append('ln.transient.coupled')

        # the random-environment image of the MAP/MMPP processes, when the run
        # was dispatched through it rather than solving the model natively
        reported_method = ''
        res = getattr(self, '_result', None)
        if isinstance(res, dict):
            reported_method = str(res.get('method', '') or '')
        elif res is not None:
            reported_method = str(getattr(res, 'method', '') or '')
        # The MVA polling analyzer reports 'stationtime' for every polling type;
        # a polling table or a k-limited station with K>1 is answered by its own
        # formula, so the model says which one ran (MATLAB citations.m).
        if family == 'mva' and 'stationtime' in reported_method and model is not None:
            snp = model.get_struct()
            from ..constants import PollingType as _PT
            scheds = snp.sched.items() if isinstance(snp.sched, dict) else enumerate(snp.sched)
            for _ist, _s in scheds:
                if getattr(_s, 'name', None) != 'POLLING':
                    continue
                npc = snp.nodeparam.get(int(snp.stationToNode[_ist]), {}) if isinstance(snp.nodeparam, dict) else {}
                for _r in sorted(npc.keys()) if isinstance(npc, dict) else []:
                    par = npc[_r]
                    if not isinstance(par, dict) or par.get('pollingType') is None:
                        continue
                    ptab = par.get('pollingTable')
                    ppar = par.get('pollingPar')
                    pt = par['pollingType']
                    pt = pt if isinstance(pt, _PT) else _PT.fromString(pt)
                    if ptab is not None and len(ptab) > 0:
                        tokens.append('polling.table')
                    elif pt == _PT.KLIMITED and ppar is not None and float(np.ravel(ppar)[0]) > 1:
                        tokens.append('polling.klimited')
                    break

        if 'env.' in reported_method:
            tokens.append('env')
            tokens.append('map2renv')
            tokens.append('env.dec' if 'env.dec' in reported_method else 'env.avg')

        # the exact class-deadline tardiness of the MVA priority M/M/c arm (getAvgTard)
        _res = getattr(self, '_result', None)
        if family == 'mva' and isinstance(_res, dict) and _res.get('SysTardN') is not None:
            tokens.append('mmc.prio.tard')

        last_perct = getattr(self, '_last_perct_method', '')
        if last_perct:
            tokens.append(last_perct)

        # the permanent engine of the last getProbSysMarg call, if any. The
        # identity behind the metric is Ryser's expansion in every case, so
        # 'perm' is reported alongside the estimator that evaluated it.
        last_perm = str(getattr(self, 'lastPermEngine', '') or '').lower()
        if last_perm:
            tokens.append('perm')
            if last_perm != 'exact':
                tokens.append('perm.%s' % last_perm)

        entries = citations_for(tokens)
        if display:
            if not entries:
                print('No algorithm references recorded for this run.')
            for e in entries:
                print('%s\n    covers: %s' % (e['ref'], e['covers']))
        return entries

    def getAvg(self):
        """Average station metrics (Q, U, R, T, A, W) as station x class matrices.

        Single analyzer funnel of the native solvers, mirroring MATLAB
        @NetworkSolver/getAvg.m and JAR NetworkSolver.getAvg(): it runs the
        analyzer if there is no cached result, then reads the averages from
        whichever result store the solver uses. Every solver used to carry its
        own copy of this body, differing only in that store ('_result' vs
        'result') and in the field naming ('QN' vs 'Q'), which _AVG_FIELDS
        already reconciles; the duplication also meant there was no single place
        to intercept a solve, as the other two codebases have.

        Returns:
            (Q, U, R, T, A, W): queue lengths, utilizations, response times,
            throughputs, arrival rates and residence times.
        """
        self._ensureAvgResults()
        cap = getattr(self, '_cap_unstable_open_util', None)
        if callable(cap):
            cap()
        return self._avgTupleFromResult()

    def _avgTupleFromResult(self):
        """(Q, U, R, T, A, W) read off the stored result AS IT STANDS.

        getAvg applies the saturated open-station rule first; a caller that
        needs the analyzer's own iterate (the fork-join fixed point, whose MATLAB
        twin fjFixedPoint.m calls the raw solveFcn and never getAvg.m) calls
        _ensureAvgResults and then this, so the rule is never applied mid
        iteration. Since 2026-11-29 that rule zeroes a closed chain behind a
        saturated station, and a transient saturation inside the loop then fed
        TN = 0 back into the fork rates and diverged (lqn_bpmn).
        """
        Q = self._avgMetric('Q')
        U = self._avgMetric('U')
        R = self._avgMetric('R')
        T = self._avgMetric('T')
        if Q is None or T is None:
            return (np.array([]),) * 6
        if T.ndim == 1:
            T = np.tile(T, (Q.shape[0], 1))
        # ARRIVAL RATE IS THE OFFERED FLOW, NOT THE CARRIED ONE. The analyzers
        # store AN from sn_get_arvr_from_tput, which propagates throughput
        # through the routing matrix, so it differs from T wherever a station
        # loses or synchronises work, and is 0 at a Source by discipline.
        # Substituting T here reported ArvR = lambda at the Source, which is
        # what getAvgTable, MATLAB getAvg.m and the JAR all report as 0. T is
        # the fallback only for a solver that stores no A at all.
        A = self._avgMetric('A')
        if A is None or A.shape != T.shape:
            A = T.copy()
            for ist in self._maskAvgStationSpaceSources(A):
                A[ist, :] = 0.0
        W = self._avgMetric('W')
        if W is None:
            # off the PRE-SATURATION response times, as getAvg.m computes
            # WNclass before overwriting RNclass with Inf
            W = self._avgResidT(self._avgRespTUncapped())
        return Q, U, R, T, A, W

    def get_avg(self, *args):
        """getAvg as an AvgResult, read on the instance so a solver's own getAvg is the one called."""
        return _as_avg_result(self.getAvg(*args))

    def _ensureAvgResults(self):
        """Run the analyzer once, through the MAP/MMPP environment gate.

        This is the interception point the other two codebases have inside
        getAvg: a model whose only unsupported feature is a non-renewal process
        is solved through its random-environment image rather than rejected.
        Every accessor that needs averages calls this instead of runAnalyzer.

        A DELEGATED solve keeps its own gate. The JAR owns the same fallback
        (jline.solvers.NetworkSolver.mapEnvApprox, driven by --map-env and
        --map-env-method, which jar_dispatch forwards), so under lang='java' the
        model is handed over whole and the JAR decides: intercepting here instead
        would run a python-side ensemble under a lang that names the JAR, and the
        stage solvers of that ensemble are the calling solver, which SolverENV
        refuses to delegate. line-cli carries no such gate, so lang='cpp' is
        approximated here, with the recombination pinned native by mapEnvApprox.
        """
        if self._resultStore() is not None:
            return
        options = getattr(self, 'options', None)
        lang = str(getattr(options, 'lang', 'python') or 'python') if options is not None else 'python'
        # Solver console: this is the one interception point every accessor
        # goes through, so the narrated run is opened and closed here. It
        # closes on an exception too, so a failed analysis still reports what
        # it had reached. See line_solver/api/io/console.py.
        from line_solver.api.io import console as _console
        _console.begin_run(self, options)
        try:
            # A closed chain visiting a station with zero servers is trapped
            # there; see sn_zero_capacity
            sn = self._zeroCapacityStruct()
            deadstat = None
            if sn is not None:
                from ..api.sn.zero_capacity import sn_zero_capacity
                deadstat, deadwhy = sn_zero_capacity(sn)
                if deadwhy:
                    raise LineUnsupportedError(deadwhy, error_id='LINE:unsupported:Structure')
            # ONE budget for every path (MATLAB mapEnvApprox arms its own frame):
            # the environment approximation and the zero-capacity reduction run
            # further solves, which draw on it instead of restarting the clock.
            from .. import _timeutil
            self.__dict__['_timed_out'] = False
            with _timeutil.arm(_timeutil.budget_of(options)) as _tscope:
                if deadstat is not None and np.any(deadstat >= 0):
                    self._getAvgZeroCapacity(sn, deadstat, options, lang)
                elif options is not None and lang != 'java' and self.needsMapEnv(options):
                    self.mapEnvApprox(options)
                else:
                    self.runAnalyzer()
            if _tscope.tripped and not self.__dict__.get('_timed_out', False):
                # flagged here only when runAnalyzer itself did not (it warns)
                _timeout_mark_result(self._resultStore())
                self.__dict__['_timed_out'] = True
                _timeout_warn(self, _tscope.budget)
        except LineUnsupportedError as refusal:
            # Keep a deliberate refusal concise. An explicit cause and its
            # traceback still belong to the caller, including in debug output.
            raise refusal.with_traceback(None) from refusal.__cause__
        finally:
            _console.close_run(self)

    def _zeroCapacityStruct(self):
        """The struct sn_zero_capacity reads: that of the solver's Network, or None for any other model."""
        model = getattr(self, 'model', None)
        if model is None or not hasattr(model, 'getStruct') or not hasattr(model, 'get_classes') \
                or type(model).__name__ == 'LayeredNetwork':
            return None
        return model.getStruct()

    def _getAvgZeroCapacity(self, sn, deadstat, options, lang):
        """Solve the model without the chains trapped at a zero-capacity station, whose jobs hold no other
        resource, then park each trapped population there (MATLAB @NetworkSolver/getAvg.m getAvgZeroCapacity).

        The reduced model is solved by a fresh instance of this solver, since the native solvers read the model
        struct at construction; its results are adopted here, against the restored model."""
        import copy as _copy
        model = self.model
        K = int(sn.nclasses)
        chains = np.asarray(sn.chains, dtype=bool).reshape(int(sn.nchains), K)
        nservers = np.asarray(sn.nservers, dtype=float).ravel()
        njobs = np.asarray(sn.njobs, dtype=float).ravel()
        trapped = np.flatnonzero(deadstat >= 0)
        trappedCls = np.flatnonzero(np.any(chains[trapped, :], axis=0))
        deadSt = np.unique(deadstat[trapped])
        deadSt = deadSt[nservers[deadSt] == 0]  # a rate-zero station keeps its servers
        if trappedCls.size == K:
            M = int(sn.nstations)
            Z = np.zeros((M, K))
            res = MapEnvResult(QN=Z.copy(), UN=Z.copy(), RN=Z.copy(), TN=Z.copy(), AN=Z.copy(), WN=Z.copy(),
                               XN=np.zeros(K), CN=np.zeros(K), lG=0, runtime=0.0, lastiter=0,
                               method=str(getattr(options, 'method', 'default') or 'default'))
            self._result = res
            self.result = res
        else:
            classes = model.get_classes()
            stations = model.get_stations()
            pop = [classes[r].getNumberOfJobs() for r in trappedCls]
            try:
                for r in trappedCls:
                    classes[r].setNumberOfJobs(0)
                for i in deadSt:
                    stations[i].set_number_of_servers(1)  # no remaining chain visits it
                model.reset_struct()
                # SolverMAM and SolverAG take the METHOD second and the options object by keyword
                params = list(inspect.signature(type(self).__init__).parameters)
                if len(params) > 2 and params[2] == 'method' and 'options' in params:
                    inner = type(self)(model, options=_copy.copy(options))
                else:
                    inner = type(self)(model, _copy.copy(options))
                if options is not None and lang != 'java' and inner.needsMapEnv(options):
                    inner.mapEnvApprox(options)
                else:
                    inner.runAnalyzer()
                self.__dict__['_result_store'] = inner.__dict__.get('_result_store')
                self.__dict__['result_store'] = inner.__dict__.get('result_store')
            finally:
                for k, r in enumerate(trappedCls):
                    classes[r].setNumberOfJobs(pop[k])
                for i in deadSt:
                    stations[i].set_number_of_servers(0)
                model.reset_struct()
        # the table builders read the names a normal runAnalyzer would have extracted on this instance
        extract = getattr(self, '_extract_names', None)
        if extract is not None:
            extract()
        res = self._resultStore()

        def _get(names):
            for field in names:
                value = res.get(field) if isinstance(res, dict) else getattr(res, field, None)
                if value is not None:
                    return field, np.array(value, dtype=float)
            return None, None

        def _put(field, value):
            if isinstance(res, dict):
                res[field] = value
            else:
                setattr(res, field, value)

        st2sf = np.asarray(sn.stationToStateful, dtype=int).ravel()
        avg = {f: _get(self._AVG_FIELDS[f]) for f in ('Q', 'U', 'T', 'A', 'R', 'W')}
        xf, X = _get(('X', 'XN'))
        cf, C = _get(('C', 'CN'))
        for c in trapped:
            i = deadstat[c]
            inchain = np.flatnonzero(chains[c, :])
            v = np.asarray(sn.visits[c], dtype=float)[st2sf[i], inchain]
            for f, (field, value) in avg.items():
                if value is not None and value.ndim == 2:
                    value[:, inchain] = 0.0
            avg['Q'][1][i, inchain] = float(np.sum(njobs[inchain])) * v / float(np.sum(v))
            avg['R'][1][i, inchain[v > 0]] = np.inf
            if avg['W'][1] is not None and avg['W'][1].ndim == 2:
                avg['W'][1][i, inchain[v > 0]] = np.inf
            if X is not None:
                flat = X.reshape(-1)
                if flat.size == K:
                    flat[inchain] = 0.0
                    if C is not None:
                        C.reshape(-1)[inchain] = np.inf
                elif flat.size == int(sn.nchains):
                    flat[c] = 0.0
                    if C is not None:
                        C.reshape(-1)[c] = np.inf
        for f, (field, value) in avg.items():
            if field is not None:
                _put(field, value)
        if xf is not None:
            _put(xf, X)
        if cf is not None:
            _put(cf, C)
        self.__dict__['_unstable_util_capped'] = False
        self.__dict__.pop('_RN_uncapped', None)

    def _resultStore(self):
        """The populated analyzer result, from either store, or None."""
        res = self._result
        if res is None:
            res = self.result
        return res

    def _snStore(self):
        """The network struct, from either store, or None."""
        sn = getattr(self, '_sn', None)
        if sn is None:
            sn = getattr(self, 'sn', None)
        return sn

    def _avgStationClass(self, name):
        """A mean measure as the (nstations, nclasses) matrix every accessor owes.

        MATLAB @NetworkSolver/getAvg and the JAR both hand back one row per
        station and one column per class, and SolverMVA, SolverNC, SolverCTMC,
        SolverSSA and SolverLDES all do the same. A solver that collapsed the
        class axis here would contradict its OWN getAvgTable, which reads the
        result container directly and reports per station-class: the table and
        the accessor would then disagree about the same solve, and a multiclass
        caller would silently read a class-summed number as a per-class one.

        Throughput is the one measure an analyzer may leave per-class -- shape
        (K,) or (1,K) rather than (M,K) -- so a single row is broadcast down the
        stations exactly as getAvgTable broadcasts it, and for no other reason.
        """
        result = self._resultStore()
        if result is None:
            raise RuntimeError("runAnalyzer() must complete before accessing results")

        def _read(key):
            for field in self._AVG_FIELDS[key]:
                value = result.get(field) if isinstance(result, dict) \
                    else getattr(result, field, None)
                if value is not None:
                    return np.asarray(value, dtype=float)
            return None

        value = _read(name)
        if value is None:
            raise RuntimeError(
                "the analyzer produced no '%s' measure for this model." % name)
        if value.ndim == 2 and value.shape[0] > 1:
            return value.copy()

        Q = _read('Q')
        M = Q.shape[0] if Q is not None and Q.ndim == 2 else value.shape[0]
        row = value.reshape(1, -1) if value.ndim == 1 else value
        if row.shape[0] == M:
            return row.copy()
        return np.repeat(row, M, axis=0)

    def _avgWaitTFromRespT(self, RN):
        """Waiting time as the reference defines it: W = R - S, clamped at zero.

        S is the per station-class mean service time 1/rate, so a pair the model
        disables (rate 0 or NaN) contributes no service and leaves W = R. The
        same rule SolverMVA and SolverNC apply, kept here so a solver cannot
        invent one of its own.
        """
        RN = np.asarray(RN, dtype=float)
        sn = self._snStore()
        rates = getattr(sn, 'rates', None) if sn is not None else None
        if rates is None:
            return RN.copy()
        rates = np.asarray(rates, dtype=float)
        if rates.shape != RN.shape:
            # A (M,1) rates against an (M,K) RN would BROADCAST rather than
            # fail, charging class 0's service time to every class. Refuse the
            # subtraction instead of reporting a number built from the wrong one.
            return RN.copy()
        S = np.zeros_like(rates)
        nonzero = rates > 0
        S[nonzero] = 1.0 / rates[nonzero]
        return np.maximum(RN - S, 0.0)

    def _clearResultStores(self):
        """Empty BOTH result stores.

        The delegating backends write `_result` and `result` together and
        `_resultStore()` reads both, so clearing one leaves the other answering
        for the previous solve: `reset()` then looks like a no-op to
        `_ensureAvgResults` while `getAvgTable` still reads the emptied store.
        """
        self._result = None
        self.result = None
        self.__dict__['_unstable_util_capped'] = False
        self.__dict__.pop('_RN_uncapped', None)

    _clear_result_stores = _clearResultStores

    def _cap_unstable_open_util(self):
        """The saturated open-station rule of MATLAB @NetworkSolver/getAvg.m.

        A finite-server queueing station whose open classes offer
        ``rho = sum_r T/(c*lldpeak*rate) >= 1`` is saturated: its utilization is
        reported as 1.0, split across classes by offered load, and the open
        classes' queue length and response time as Inf. Throughput is left as the
        analyzer computed it, i.e. the offered rate, which is what getAvg.m and
        the JAR both report.

        IT LIVES ON THE BASE BECAUSE THE REFERENCE APPLIES IT TO EVERY SOLVER.
        getAvg.m runs it once for the whole NetworkSolver hierarchy and
        NetworkSolver.java does the same; carrying it inside SolverMVA alone left
        SolverNC reporting the raw mean and SolverMAM the 1/FineTol value of its
        own capped denominator (9.99999995e7) where the reference says Inf.

        THE RESIDENCE TIME IS TAKEN OFF THE PRE-SATURATION RESPONSE TIMES, which
        getAvg.m computes before the Inf overwrite; they are kept beside the
        capped ones and read back by _avgRespTUncapped. The saturated cells
        themselves are Inf in that copy too (2026-11-29), as getAvg.m sets the
        open classes' ResidT Inf there. Idempotent.
        """
        if self.__dict__.get('_unstable_util_capped', False):
            return
        self.__dict__['_unstable_util_capped'] = True
        result = self._resultStore()
        sn = getattr(self, '_sn', None)
        if sn is None:
            sn = getattr(self, 'sn', None)
        if result is None or sn is None:
            return
        from ..api.sn.transforms import (cap_unstable_open_util,
                                         saturate_unstable_open_metrics,
                                         saturate_closed_chains,
                                         _unstable_open_stations)

        def _get(name):
            for field in self._AVG_FIELDS[name]:
                value = result.get(field) if isinstance(result, dict) \
                    else getattr(result, field, None)
                if value is not None:
                    return field, np.asarray(value, dtype=float)
            return None, None

        def _put(field, value):
            if isinstance(result, dict):
                result[field] = value
            else:
                setattr(result, field, value)

        ufield, UN = _get('U')
        tfield, TN = _get('T')
        if UN is None or TN is None or UN.ndim != 2 or UN.shape != TN.shape:
            return
        sat = [i for i, _, _, _ in _unstable_open_stations(TN, sn)]
        UNcap, any_unstable = cap_unstable_open_util(UN, TN, sn)
        if not any_unstable:
            return
        _put(ufield, UNcap)
        qfield, QN = _get('Q')
        rfield, RN = _get('R')
        if QN is not None and RN is not None and QN.shape == UN.shape:
            RNunc = RN.copy()
            QN, RN, TN, _ = saturate_unstable_open_metrics(QN, RN, TN, sn)
            # An open class's residence time at a station it saturates is Inf
            # like its response time (2026-11-29): the pre-saturation RN*V was
            # whatever iterate the analyzer stopped on. Both the uncapped copy
            # and a stored W take the cells the open rule made Inf.
            sat_open = np.isinf(RN) & ~np.isinf(RNunc)
            RNunc[sat_open] = np.inf
            if 'W' in self._AVG_FIELDS:
                wfield, WN = _get('W')
                if WN is not None and WN.shape == RN.shape:
                    WN = WN.copy()
                    WN[sat_open] = np.inf
                    _put(wfield, WN)
            # A closed chain stuck behind a saturated station (chaos I21/I22).
            # Its residence time is Inf there too, so the uncapped copy the
            # residence times are read from takes the same cells.
            QN, UNcap, RN, TN, stuck = saturate_closed_chains(
                QN, UNcap, RN, TN, sn, sat)
            if stuck.any():
                cols = stuck.any(axis=0)
                RNunc[:, cols] = RN[:, cols]
                # A stored residence or arrival rate of such a chain follows:
                # residence Inf where it is stuck, 0 elsewhere, no arrivals.
                for name, value in (('W', RN), ('A', np.zeros_like(RN))):
                    if name not in self._AVG_FIELDS:
                        continue
                    xfield, X = _get(name)
                    if X is not None and X.shape == RN.shape:
                        X = X.copy()
                        X[:, cols] = value[:, cols]
                        _put(xfield, X)
            self.__dict__['_RN_uncapped'] = RNunc
            _put(ufield, UNcap)
            _put(qfield, QN)
            _put(rfield, RN)
            _put(tfield, TN)
        line_warning(type(self).__name__,
                     "The model has unstable queues (utilization >= 1); station "
                     "utilization is reported capped at 1.0, queue length and "
                     "response time as Inf.")

    def _avgRespTUncapped(self):
        """Response times as the analyzer produced them, before the saturated-station
        Inf overwrite. getAvg.m derives the residence times from these."""
        unc = self.__dict__.get('_RN_uncapped')
        return unc if unc is not None else self._avgMetric('R')

    def _avgMetric(self, name):
        """One average matrix from the result, under either field convention."""
        res = self._resultStore()
        if res is None:
            return None
        for field in self._AVG_FIELDS[name]:
            value = res.get(field) if isinstance(res, dict) else getattr(res, field, None)
            if value is not None:
                return np.asarray(value, dtype=float)
        return None

    def _avgResidT(self, R):
        """Residence times when the result carries none: visit-scaled response
        times, or the response times themselves when there are no visit ratios."""
        from ..api.sn import sn_get_residt_from_respt
        sn = getattr(self, '_sn', None)
        if sn is None:
            sn = getattr(self, 'sn', None)
        if sn is not None and getattr(sn, 'visits', None):
            return sn_get_residt_from_respt(sn, R, None)
        return R.copy()

    def supportsTransientAnalysis(self):
        """Does this solver produce transient averages, i.e. does getTranAvg
        return trajectories on a finite options.timespan?

        Declared False here and overridden by the solvers that populate
        transient results (FLD, CTMC, LDES, JMT). It is a capability claim, not
        a state test: it must answer before any run has taken place, because
        mapEnvApprox uses it to decide whether the environment stages can be
        coupled by the mean-field analyzer (which needs getTranAvg) or only by
        the two steady-state limits.
        """
        return False

    def supportsTransientVariance(self):
        """Does this solver produce a transient COVARIANCE alongside the
        transient means, i.e. does getTranAvgVar return one?

        Declared False here and overridden by SolverFLD, the only family that
        integrates a second moment along the trajectory, and there only for the
        methods that do ('kp', 'dae'). Like supportsTransientAnalysis it is a
        capability claim that must answer before any run: SolverENV's 'meancov'
        coupling reads it to decide whether a stage contributes a within-stage
        covariance or only the timing variance of its sojourn.
        """
        return False

    @staticmethod
    def _mapEnvConfig(options, key, default=None):
        """Read a config entry of the MAP/MMPP environment fallback."""
        cfg = getattr(options, 'config', None)
        if isinstance(options, dict) and cfg is None:
            cfg = options.get('config')
        if isinstance(cfg, dict):
            return cfg.get(key, default)
        if cfg is not None and hasattr(cfg, key):
            return getattr(cfg, key)
        return default

    def needsMapEnv(self, options):
        """Should this model be solved through the random-environment image of
        its MAP/MMPP processes instead of natively?

        True when the ONLY features the resolved method cannot consume are
        non-renewal processes, i.e. the model becomes supported once each
        modulated process is frozen into an exponential stage. A model that also
        uses some other unsupported feature keeps its original rejection, since
        the environment image would not make it solvable.

        Mirrors matlab @NetworkSolver/NetworkSolver.m needsMapEnv.
        """
        map_tokens = ('MAP', 'MMPP2', 'MMAP', 'MPH')
        model = getattr(self, 'model', None)
        if model is None or type(model).__name__ != 'Network':
            return False
        if str(self._mapEnvConfig(options, 'map_env', 'auto')).lower() == 'off':
            return False
        if type(self).__name__ in ('SolverBA', 'BA'):
            # A bound request must be answered with a bound: the environment
            # image is an approximation of the model, so its bounds do not
            # bracket the original one.
            return False
        feat_names = self.getMethodFeatureSet(self.resolveMethod(options))
        if feat_names is None:
            getter = getattr(type(self), 'getFeatureSet', None)
            if getter is None:
                return False   # no feature envelope to reason about (AUTO, LN)
            try:
                feat_names = getter()
            except TypeError:  # an instance-method getFeatureSet cannot be read off the class
                return False
        if feat_names is None:
            return False
        if isinstance(feat_names, SolverFeatureSet):
            # getFeatureSet returns the envelope object, getMethodFeatureSet the
            # bare names; accept either.
            feat_supported = feat_names
        else:
            feat_supported = SolverFeatureSet()
            feat_supported.set_true(list(feat_names))
        if hasattr(model, 'get_used_lang_features'):
            feat_used = model.get_used_lang_features()
        else:
            feat_used = model.getUsedLangFeatures()
        unsupported = SolverFeatureSet.unsupported_features(feat_supported, feat_used)
        if not unsupported:
            return False
        return all(feat in map_tokens for feat in unsupported)

    def _apply_cache_results(self, cache_rec):
        """Write an environment-solved cache surface back onto THIS model's nodes.

        A Cache does not carry its result in Q/U/R/T/A/W/C/X; it carries it on
        the NODE, and the nodes SolverENV wrote are the environment image's, not
        ours. Match by NAME, never by index, and let ABSENT CLEAR rather than
        keep: a field the recombination did not produce must not be left holding
        the previous solver's value, or the probabilities stop summing to 1.
        Finish with refreshStruct(True), because the visits carrying the hit and
        miss classes are derived from the split.

        Mirrors matlab @NetworkSolver/applyCacheResults.m.
        """
        if not cache_rec:
            return False
        model = self.model
        nodes = model.get_nodes() if hasattr(model, 'get_nodes') else model.getNodes()
        by_name = {}
        for nd in nodes:
            if type(nd).__name__ == 'Cache' or hasattr(nd, 'set_result_hit_prob'):
                by_name[getattr(nd, 'name', None)] = nd
        applied = False
        for rec in cache_rec:
            node = by_name.get(rec.get('name'))
            if node is None:
                raise LineInternalError(
                    'applyCacheResults: the environment image carries a Cache named %s that '
                    'this model does not have, so its hit ratios cannot be handed back.'
                    % str(rec.get('name')), error_id='LINE:internal:Invariant')
            for field, setter in (('hitprob', 'set_result_hit_prob'),
                                  ('missprob', 'set_result_miss_prob'),
                                  ('delayedhitprob', 'set_result_delayed_hit_prob'),
                                  ('hitproblist', 'set_result_hit_prob_list')):
                fn = getattr(node, setter, None)
                if fn is not None:
                    fn(rec.get(field))
            applied = True
        if applied:
            model.refresh_struct()
        return applied

    def mapEnvApprox(self, options):
        """Solver-agnostic random-environment approximation of a network with
        MAP/MMPP/MMAP arrival or service processes, for solvers that cannot
        consume a non-renewal process natively.

        map2renv turns each modulated process into a set of environment stages in
        which that process is exponential with the phase-conditional intensity,
        and SolverENV recombines the stages with the calling solver as the stage
        solver. Which recombination is reachable is decided by the solver's
        transient capability: 'meanfield' carries the queue state across a phase
        switch but needs getTranAvg on the stage solver, while 'dec'
        (quasi-stationary limit) and 'avg' (rate-averaged limit) use steady state
        alone. options.config['map_env_method'] selects one; 'auto' takes
        'meanfield' whenever the solver supports transient analysis and otherwise
        compares the mean stage holding time with the model relaxation time.

        Mirrors matlab @NetworkSolver/mapEnvApprox.m.
        """
        import time as _time
        import copy as _copy
        from ..api.io.converters import map2renv
        from ..api.sn import sn_get_arvr_from_tput, sn_get_residt_from_respt
        from ..environment import SolverENV

        t0 = _time.time()
        env_model, info = map2renv(self.model, options)

        env_method = str(self._mapEnvConfig(options, 'map_env_method', 'auto') or 'auto').lower()
        if env_method == 'auto':
            env_method = 'meanfield' if self.supportsTransientAnalysis() \
                else self._selectEnvLimit(info)
        if env_method not in ('dec', 'avg', 'meanfield'):
            raise LineInputError(
                "options.config['map_env_method']='%s' is not a supported environment recombination. "
                "Use 'meanfield', 'dec', 'avg' or 'auto'." % env_method, error_id='LINE:input:Option')
        if env_method == 'meanfield' and not self.supportsTransientAnalysis():
            raise LineUnsupportedError(
                'The mean-field environment coupling integrates each stage over its sojourn, so it needs '
                'transient averages from the stage solver, which %s does not produce. Use '
                "options.config['map_env_method']='dec' or 'avg'." % type(self).__name__, error_id='LINE:unsupported:Analysis')

        # Stage solvers are instances of the calling solver. The recursion guard
        # is redundant on a correct transformation (no stage model carries a MAP)
        # but keeps a mis-detected process from re-entering this driver.
        inner_options = _copy.copy(options)
        inner_cfg = dict(getattr(options, 'config', None) or {}) if not isinstance(options, dict) \
            else dict(options.get('config') or {})
        inner_cfg['map_env'] = 'off'
        try:
            inner_options.config = inner_cfg
        except AttributeError:  # options without attribute assignment
            inner_options = options
        if env_method == 'meanfield':
            # The stage transients are weighted by the sojourn density over the
            # integration grid, so the horizon must cover the sojourn
            # distribution; beyond it the weights vanish and the span is inert.
            try:
                inner_options.timespan = [0.0, 20.0 * info['max_hold_time']]
            except AttributeError:  # options without attribute assignment
                pass

        stage_solvers = [type(self)(m, inner_options) for m in env_model.ensemble]
        # The RECOMBINATION is native whatever the caller's lang: the delegating
        # ENV engines solve every stage by the fluid transient and name no other
        # stage solver, so a delegated ensemble whose stages are this solver
        # would answer about a different computation (SolverENV refuses it
        # outright). The stage solvers keep the caller's lang, so a lang='cpp'
        # run still solves each stage through line-cli.
        env_options = {'method': 'default' if env_method == 'meanfield' else env_method,
                       'verbose': getattr(options, 'verbose', False),
                       'iter_max': getattr(options, 'iter_max', 100),
                       'iter_tol': getattr(options, 'iter_tol', 1e-4),
                       'lang': 'python'}
        env_solver = SolverENV(env_model, stage_solvers, env_options)
        QN, UN, TN = env_solver.avg()

        # A Cache reports on the NODE, and the nodes SolverENV wrote are the
        # image's, not ours. Hand the surface back before the struct is read
        # below, so the hit/miss routing this model reconstructs is the solved
        # split rather than the 0.5/0.5 offer link() laid down.
        self._apply_cache_results(env_solver.get_avg_cache_results())

        sn = self.model.getStruct()
        self._sn = sn
        # The table builders read the station and class names a normal
        # runAnalyzer would have extracted; this driver replaces runAnalyzer, so
        # without this every *Table() call on a map_env model raises instead of
        # printing the averages the driver just computed.
        extract = getattr(self, '_extract_names', None)
        if extract is not None:
            extract()
        QN = np.atleast_2d(np.asarray(QN, dtype=float))
        UN = np.atleast_2d(np.asarray(UN, dtype=float))
        TN = np.atleast_2d(np.asarray(TN, dtype=float))
        M, K = QN.shape
        RN = np.zeros((M, K))
        nz = TN > 0
        RN[nz] = QN[nz] / TN[nz]
        XN = np.zeros(K)
        CN = np.zeros(K)
        refstat = np.asarray(sn.refstat).astype(int).ravel()
        for k in range(K):
            XN[k] = TN[refstat[k], k]
            if XN[k] > 0:
                CN[k] = float(np.sum(QN[:, k])) / XN[k]
        WN = sn_get_residt_from_respt(sn, RN, None)
        AN = sn_get_arvr_from_tput(sn, TN, None)

        # The system metrics read the reference station, which for an open class
        # is the Source. A stage solver whose transient does not report Source
        # throughput leaves it at zero under the mean-field coupling, and the
        # zero propagates into XN and CN. Report that rather than substituting
        # the arrival rate, which would hide whose metric is missing.
        # A class the model never releases (a cache hit or miss class, say) has
        # a legitimately zero system throughput, so the test is the CONFIGURED
        # arrival rate at the reference station, not the reported queue length:
        # a model with no queueing station at all (Source -> Cache -> Sink)
        # leaves QN identically zero and the older guard reported nothing.
        njobs = np.asarray(sn.njobs, dtype=float).ravel()
        rates = np.asarray(sn.rates, dtype=float)
        open_zero = []
        for k in range(K):
            if not np.isinf(njobs[k]) or XN[k] != 0:
                continue
            ist = refstat[k]
            arrives = (0 <= ist < rates.shape[0] and k < rates.shape[1]
                       and np.isfinite(rates[ist, k]) and rates[ist, k] > 0)
            if arrives or np.sum(QN[:, k]) > 0:
                open_zero.append(k + 1)
        if open_zero:
            line_warning('mapEnvApprox',
                         'The %s environment coupling returned no reference-station throughput for open '
                         'class(es) %s, so their system throughput and system response time are reported as '
                         "zero. This stage solver does not measure Source throughput in transient mode; use "
                         "options.config['map_env_method']='dec' or 'avg' for system-level metrics."
                         % (env_method, open_zero))

        actualmethod = 'env.%s' % env_method
        requested = str(getattr(options, 'method', 'default') or 'default')
        reported = 'default/%s' % actualmethod if requested == 'default' else requested
        res = MapEnvResult(
            QN=QN, UN=UN, RN=RN, TN=TN, AN=AN, XN=XN, CN=CN, WN=WN,
            lG=0, runtime=_time.time() - t0, lastiter=1, method=reported,
        )
        # The native solvers read their averages from either store: MVA and NC
        # from _result, FLD and MAM from the public result. Populate both so the
        # fallback is transparent to whichever getAvg is on the other side.
        self._result = res
        self.result = res
        line_warning('mapEnvApprox',
                     'This solver has no native support for the non-renewal (MAP/MMPP) processes of this '
                     'model; the reported averages come from its %s random-environment approximation '
                     '(%d stages, %s image). Set options.config[\'map_env\']=\'off\' to reject the model '
                     'instead.' % (env_method, info['nstages'],
                                   'exact-modulation' if info['is_mmpp'] else 'intensity-matched'))
        return self

    def _selectEnvLimit(self, info):
        """Timescale test: compare the mean stage holding time of the
        environment with the relaxation time of the model, taken as the time the
        slowest station needs to clear the jobs it can hold. A stage that
        outlives the relaxation time lets each stage reach its own steady state
        (quasi-stationary regime, 'dec'); a stage that expires first leaves the
        model responding to the mean rate only (rate-averaged regime, 'avg').
        The closed population enters the relaxation time because a closed queue
        drains in N services."""
        tau_env = float(info.get('max_hold_time', 0.0))
        if tau_env <= 0:
            return 'dec'   # absorbing environment: every stage is its own steady state
        sn = self.model.getStruct()
        rates = np.asarray(sn.rates, dtype=float).ravel()
        rates = rates[np.isfinite(rates) & (rates > 0)]
        if rates.size == 0:
            return 'dec'
        njobs = np.asarray(sn.njobs, dtype=float).ravel()
        njobs = njobs[np.isfinite(njobs)]
        tau_sys = (1.0 + float(np.sum(njobs))) / float(np.min(rates))
        return 'dec' if tau_env >= tau_sys else 'avg'

    # snake_case aliases
    supports_transient_analysis = supportsTransientAnalysis
    needs_map_env = needsMapEnv
    map_env_approx = mapEnvApprox

    def _tran_avg_table(self):
        """The average table at the END of a finite options.timespan, or None on an infinite one.

        Port of the transient branch of @NetworkSolver/getAvgTable.m: QLen, Util
        and Tput are the last point of getTranAvg, while RespT, ResidT and ArvR
        are 0, since a transient average has no Little's-law response time.
        """
        import pandas as pd
        ts = getattr(self.options, 'timespan', None)
        if ts is None and getattr(self.options, 'max_simulated_time', None) is not None:
            ts = [0.0, self.options.max_simulated_time]  # JMT keeps only the horizon
        ts = np.atleast_1d(np.asarray(ts, dtype=float)) if ts is not None else np.asarray([])
        if ts.size < 2 or not np.isfinite(ts[1]) or not self.supportsTransientAnalysis():
            return None
        tran = self.getTranAvg()

        def last(grid, i, k):
            # [M][K] lists of TranResult (CTMC, FLD, LDES) or {(i, k): {'t', 'metric'}} dicts (JMT)
            e = grid.get((i, k)) if isinstance(grid, dict) else grid[i][k]
            if e is None:
                return 0.0
            m = e['metric'] if isinstance(e, dict) else e.metric
            m = np.asarray(m, dtype=float).ravel()
            return float(m[-1]) if m.size else 0.0

        sn = self.model.getStruct()
        M = int(sn.nstations)
        K = int(sn.nclasses)
        st_names = [sn.nodenames[int(sn.stationToNode[i])] for i in range(M)]
        cl_names = [sn.classnames[k] for k in range(K)]
        QN = np.array([[last(tran[0], i, k) for k in range(K)] for i in range(M)], dtype=float)
        UN = np.array([[last(tran[1], i, k) for k in range(K)] for i in range(M)], dtype=float)
        TN = np.array([[last(tran[2], i, k) for k in range(K)] for i in range(M)], dtype=float)
        Z = np.zeros((M, K), dtype=float)
        return build_avg_table(st_names, cl_names, QN, UN, Z, Z, Z, TN)

    def avg(self, *args):
        """getAvg as an AvgResult: unpacks as (QN, UN, RN, TN, AN, WN), fields also readable by name."""
        return _as_avg_result(self.getAvg(*args))

    def avg_table(self):
        """Get average performance metrics as an IndexedTable with proper formatting.

        Wraps the raw DataFrame from getAvgTable() in an IndexedTable
        to provide MATLAB-style number formatting (e.g., 0 instead of 0.00000).

        Returns:
            IndexedTable: Wrapped DataFrame with MATLAB-style formatting.
        """
        import pandas as pd
        from ..indexed_table import IndexedTable
        result = self.getAvgTable()
        if result is None:
            return None
        # If already an IndexedTable, return as-is
        if isinstance(result, IndexedTable):
            return result
        # If a DataFrame, wrap it
        if isinstance(result, pd.DataFrame):
            return IndexedTable(result, copy=False)
        return result

    get_avg_table = avg_table

    def _orbit_struct(self):
        """NetworkStruct backing this solver. Most solvers expose the model as
        self.model; SolverMAM keeps the already-refreshed struct on self.sn and
        the model on self.network, so both spellings are resolved here."""
        model = getattr(self, 'model', None)
        if model is not None and hasattr(model, 'getStruct'):
            return model.getStruct()
        sn = getattr(self, 'sn', None)
        if sn is not None:
            return sn
        network = getattr(self, 'network', None)
        if network is not None and hasattr(network, 'getStruct'):
            return network.getStruct()
        raise AttributeError('The solver exposes no network structure for getAvgOrbit.')

    def getAvgOrbit(self):
        """Mean number of jobs waiting in the ORBIT of each retrial station, as
        an (nstations, nclasses) array. Stations that are not retrial queues
        report 0.

        A retrial station has no waiting room: a job that finds every server
        busy joins the orbit instead of queueing, so its station population
        splits into the jobs currently in service and the jobs orbiting.
        getAvgQLen reports the whole station population, which is why the orbit
        had to be recovered by hand as QLen - Util. This method reports it
        directly.

        The in-service population is obtained from the station throughput by
        Little's law applied to the servers alone, E[in service] = X * E[S],
        which holds for any service distribution and any number of servers, so
        the orbit length is exact whenever QLen and Tput are.
        """
        import numpy as np
        avg = self.getAvg()
        QN = np.atleast_2d(np.asarray(avg[0], dtype=float))
        TN = np.atleast_2d(np.asarray(avg[3], dtype=float))
        sn = self._orbit_struct()
        ON = np.zeros_like(QN)

        rproc = getattr(sn, 'retrialProc', None)
        if rproc is None:
            return ON
        rates = np.atleast_2d(np.asarray(sn.rates, dtype=float))
        for ist in range(ON.shape[0]):
            if ist >= len(rproc):
                continue
            for r in range(ON.shape[1]):
                if r >= len(rproc[ist]) or rproc[ist][r] is None:
                    continue  # not a retrial station for this class: no orbit
                rate_ir = rates[ist, r] if ist < rates.shape[0] and r < rates.shape[1] else np.nan
                if not np.isfinite(rate_ir) or rate_ir <= 0:
                    continue
                in_service = TN[ist, r] / rate_ir  # Little's law on the servers
                ON[ist, r] = max(0.0, QN[ist, r] - in_service)
        return ON

    get_avg_orbit = getAvgOrbit

    def getAvgOrbitTable(self):
        """Table of the mean orbit length of every retrial station-class pair,
        with the station population and the in-service population it decomposes
        into.

        Reported as a separate table rather than as an extra column of
        getAvgTable so that the average table keeps its shape for models
        without retrials.
        """
        import numpy as np
        import pandas as pd
        from ..indexed_table import IndexedTable
        ON = self.getAvgOrbit()
        avg = self.getAvg()
        QN = np.atleast_2d(np.asarray(avg[0], dtype=float))
        TN = np.atleast_2d(np.asarray(avg[3], dtype=float))
        sn = self._orbit_struct()
        rproc = getattr(sn, 'retrialProc', None)
        rates = np.atleast_2d(np.asarray(sn.rates, dtype=float))

        rows = []
        if rproc is not None:
            for ist in range(ON.shape[0]):
                if ist >= len(rproc):
                    continue
                for r in range(ON.shape[1]):
                    if r >= len(rproc[ist]) or rproc[ist][r] is None:
                        continue
                    rate_ir = rates[ist, r] if ist < rates.shape[0] and r < rates.shape[1] else np.nan
                    if np.isfinite(rate_ir) and rate_ir > 0:
                        in_service = TN[ist, r] / rate_ir
                    else:
                        in_service = 0.0
                    rows.append({
                        'Station': str(sn.nodenames[int(sn.stationToNode[ist])]),
                        'JobClass': str(sn.classnames[r]),
                        'QLen': QN[ist, r],
                        'InService': in_service,
                        'Orbit': ON[ist, r],
                    })
        df = pd.DataFrame(rows, columns=['Station', 'JobClass', 'QLen',
                                         'InService', 'Orbit'])
        return IndexedTable(df)

    get_avg_orbit_table = getAvgOrbitTable

    def _fj_result(self):
        """The FJ field of the result container (see getAvgFJ), or None."""
        for name in ('_result', 'result'):
            try:
                res = getattr(self, name, None)
            except Exception:  # noqa: BLE001 - a result property may refuse before a solve
                res = None
            if res is None:
                continue
            fj = res.get('FJ') if isinstance(res, dict) else getattr(res, 'FJ', None)
            if fj is not None:
                return fj
        return None

    def getAvgFJ(self):
        """Fork-join section metrics, one row per Fork/Join pair, one column per class.

        Returns a tuple ``(FJQLen, FJRespT, FJTput, forks, joins)``. A pair is a
        nonzero (f, j) of ``sn.fj``, pairs being ordered by fork node and then
        join node; ``forks`` and ``joins`` are their 0-based node indices.

        - ``FJRespT[p, r]``: mean time from a class-r job's arrival at the Fork
          of pair p to its departure from the matching Join;
        - ``FJTput[p, r]``: class-r throughput through the pair;
        - ``FJQLen[p, r]``: mean number of class-r jobs inside the section.

        Computed by SolverMVA, SolverNC and SolverFLD (from the MMT/HT fork-join
        fixed point, FJQLen = FJTput * FJRespT exactly), SolverJMT (the 'Fork
        Join Response Time' and 'Fork Join Number of Customers' measures, FJTput
        being the Join throughput) and SolverLDES (measured per fork job on the
        sample path). Every other solver, and any model without a Fork/Join
        pair, returns empty arrays. Port of MATLAB NetworkSolver.getAvgFJ.
        """
        import numpy as np
        if not self.hasResults():
            self.getAvg()
        fj = self._fj_result()
        if fj is None:
            empty = np.zeros((0, 0))
            return (empty, empty.copy(), empty.copy(),
                    np.zeros(0, dtype=int), np.zeros(0, dtype=int))
        return (np.asarray(fj['QLen'], dtype=float), np.asarray(fj['RespT'], dtype=float),
                np.asarray(fj['Tput'], dtype=float),
                np.asarray(fj['forks'], dtype=int), np.asarray(fj['joins'], dtype=int))

    get_avg_fj = getAvgFJ

    def getAvgFJTable(self):
        """Table of the fork-join section metrics FJQLen, FJRespT and FJTput.

        Columns Fork, Join, JobClass, FJQLen, FJRespT, FJTput; one row per
        Fork/Join pair and class crossing it (any of the three values > 0).
        Reported as a separate table rather than as extra rows or columns of
        getAvgTable, so that the average table keeps its shape on fork-join
        models. Empty for a model without Fork/Join pairs and for a solver that
        does not compute these metrics. Port of MATLAB getAvgFJTable.
        """
        import pandas as pd
        from ..indexed_table import IndexedTable
        QF, RF, TF, forks, joins = self.getAvgFJ()
        rows = []
        if len(forks) > 0:
            sn = self._orbit_struct()
            for p in range(len(forks)):
                for r in range(QF.shape[1]):
                    if QF[p, r] > 0 or RF[p, r] > 0 or TF[p, r] > 0:
                        rows.append({
                            'Fork': str(sn.nodenames[int(forks[p])]),
                            'Join': str(sn.nodenames[int(joins[p])]),
                            'JobClass': str(sn.classnames[r]),
                            'FJQLen': float(QF[p, r]),
                            'FJRespT': float(RF[p, r]),
                            'FJTput': float(TF[p, r]),
                        })
        df = pd.DataFrame(rows, columns=['Fork', 'Join', 'JobClass', 'FJQLen',
                                         'FJRespT', 'FJTput'])
        return IndexedTable(df)

    get_avg_fj_table = getAvgFJTable

    def getAvgLossTable(self):
        """Table of loss (drop) metrics for every station-class pair that
        receives offered traffic: offered arrival rate (ArvR), carried
        throughput (Tput), loss rate (ArvR - Tput, the rate of jobs dropped by
        finite capacity, blocking, or reneging) and loss ratio (LossRate /
        ArvR).

        Only pairs with ArvR > 0 are listed, which excludes the Source (whose
        offered arrival rate is zero); a lossless station has ArvR = Tput and
        so LossRate = LossRatio = 0.
        """
        import numpy as np
        import pandas as pd
        from ..indexed_table import IndexedTable
        # Derived from the average table's ArvR (offered) and Tput (carried)
        # columns, so the loss identity stays consistent with what getAvgTable
        # reports. The native result's raw arrival-rate array carries the
        # station-carried rate, not the offered rate, so it is not used here.
        avgTable = self.getAvgTable()
        data = getattr(avgTable, 'data', avgTable)

        # Fork-Join sibling-drop rate, station-indexed. At a synchronizing Join the
        # identity LossRate = ArvR - Tput does not hold, because the two rates are
        # in different units: ArvR counts the SIBLINGS offered (N per parent job)
        # and Tput the PARENT jobs released. Reading ArvR - Tput there charges
        # (N-1)/N of the offered traffic as lost at EVERY join, standard joins
        # included. On a Join row the drop rate therefore replaces ArvR - Tput
        # unconditionally: the solver's own measurement when it supplies one
        # (SolverLDES counts the discards on its sample path), otherwise
        # sn_join_droprate's ArvR - K*Tput, which is exact given the two rates.
        # Look up by name since the avg table carries station/class names.
        from ..api.fjnative import sn_join_droprate
        from ..lang.base import NodeType

        def _nt_val(nt):
            return int(nt.value) if hasattr(nt, 'value') else int(nt)

        res = getattr(self, '_ldes_result', None) or getattr(self, '_result', None)
        dj = getattr(res, 'DropRateJoin', None) if res is not None else None
        sn = getattr(self, '_sn', None)
        join_names = set()
        if sn is not None and getattr(sn, 'fj', None) is not None and np.any(np.asarray(sn.fj)):
            join_val = _nt_val(NodeType.JOIN)
            nodenames0 = list(sn.nodenames)
            for ind, nt in enumerate(sn.nodetype):
                if _nt_val(nt) == join_val and ind < len(nodenames0):
                    join_names.add(str(nodenames0[ind]))
            if dj is None:
                TNm = np.zeros((int(sn.nstations), int(sn.nclasses)))
                ANm = np.zeros((int(sn.nstations), int(sn.nclasses)))
                nodenames1 = list(sn.nodenames)
                classnames1 = [str(c) for c in sn.classnames]
                s2n = np.asarray(sn.stationToNode).astype(int).flatten()
                idx = {}
                for ist0 in range(min(TNm.shape[0], len(s2n))):
                    idx[str(nodenames1[int(s2n[ist0])])] = ist0
                for _, row0 in data.iterrows():
                    ist0 = idx.get(str(row0['Station']))
                    if ist0 is None or str(row0['JobClass']) not in classnames1:
                        continue
                    r0 = classnames1.index(str(row0['JobClass']))
                    TNm[ist0, r0] = float(row0['Tput'])
                    ANm[ist0, r0] = float(row0['ArvR'])
                dj = sn_join_droprate(sn, TNm, ANm)
        drop_lookup = {}
        if dj is not None and sn is not None:
            dj = np.atleast_2d(np.asarray(dj, dtype=float))
            nodenames = list(sn.nodenames)
            classnames = [str(c) for c in sn.classnames]
            stationToNode = np.asarray(sn.stationToNode).astype(int).flatten()
            for ist in range(dj.shape[0]):
                if ist >= len(stationToNode):
                    continue
                sname = nodenames[int(stationToNode[ist])]
                for r in range(dj.shape[1]):
                    if r < len(classnames):
                        drop_lookup[(str(sname), classnames[r])] = float(dj[ist, r])

        rows = []
        for _, row in data.iterrows():
            a = float(row['ArvR'])
            if not np.isfinite(a) or a <= 0:
                continue
            t = float(row['Tput'])
            d = drop_lookup.get((str(row['Station']), str(row['JobClass'])), 0.0)
            if str(row['Station']) in join_names:
                lr = max(0.0, d)
                lc = lr / a
            else:
                lr = a - t
                lc = (a - t) / a
            rows.append({
                'Station': str(row['Station']),
                'JobClass': str(row['JobClass']),
                'ArvR': a,
                'Tput': t,
                'LossRate': lr,
                'LossRatio': lc,
            })
        df = pd.DataFrame(rows, columns=['Station', 'JobClass', 'ArvR', 'Tput',
                                         'LossRate', 'LossRatio'])
        return IndexedTable(df)

    get_avg_loss_table = getAvgLossTable

    def supportsExactSensitivity(self):
        """True when the solver evaluates a product-form recursion that
        getSensitivityTable can differentiate analytically. False here, so that
        a solver reaching this base implementation obtains its sensitivities by
        finite differences on its own predictions. Overridden by SolverMVA and
        SolverNC.
        """
        return False

    supports_exact_sensitivity = supportsExactSensitivity

    def getSensitivityTable(self, method='auto', step=None, scheme='forward'):
        """Performance sensitivities with respect to service rates.

        Returns a DataFrame with one row per (Station, JobClass) giving the
        derivative of that row's mean performance measures with respect to that
        station-class service RATE: dTput_dRate, dRespT_dRate, dQLen_dRate,
        dUtil_dRate.

        Two branches produce the derivatives, selected automatically:

        'exact'  Analytic differentiation of a product-form recursion, exact to
                 machine precision and cheaper than a single extra solve.
                 Closed networks use pfqn_sens (differentiated MVA), open
                 networks the closed-form BCMP sensitivities (their stations
                 decouple). Rate derivatives follow the chain rule
                 d(.)/d(rate) = -(L/rate) d(.)/dL, since
                 L(i,r) = visits(i,r)/rate(i,r). Available only on the solvers
                 that evaluate that recursion, SolverMVA and SolverNC, and only
                 for single-server queues plus an optional delay. A mixed
                 (open+closed) model differentiates the mixed MVA: the closed
                 chains see the demands inflated by 1/(1-U_open) and the open
                 classes the closed queue at their arrival instants.

        'fd'     Forward or central finite differences on the CALLING solver's
                 own predictions: the service process at (station,class) is
                 rate-scaled by (1+h), the same solver with the same options is
                 re-run, and the difference quotient is formed. This costs
                 1+M*R solves (forward) or 2*M*R (central), and it is the only
                 branch that applies to non-product-form models, so it is what
                 every solver other than SolverMVA and SolverNC uses.

        Args:
            method: 'auto' (default: exact where available and in scope, finite
                differences otherwise), 'exact' or 'fd'.
            step: relative step of the rate perturbation, default 1e-4 for
                deterministic solvers and 1e-2 for the simulators under
                'forward', whose Monte Carlo error would otherwise dominate the
                difference quotient. A simulator under 'central' with no step
                given uses the tuned step described below.
            scheme: 'forward' (default) or 'central'.

        Tuned step (simulators, 'central', ``step=None``). A fixed step trades
        the h^2 truncation bias against the sigma^2/h^2 Monte Carlo variance
        blindly. This branch estimates the optimal step from the simulator
        itself by the EM-CFD scheme of Li and Lam (2020), through
        ``line_solver.api.sim.sim_fd_emcfd``: the sample budget is split into
        32 independent replications of samples/32 samples each (so the cost
        matches the fixed-step central sweep); the first quarter of them, at
        varied pilot steps, estimate the third derivative and the noise
        variance, and the rest run at the MSE-optimal step
        ``(sigma^2/(4 n2 B^2))^(1/6)``. Replication k runs both perturbed
        solves with seed (solver seed + k - 1): common random numbers within a
        pair, independence across pairs. The step used for each row is
        reported in ``.attrs['step']`` (None on the exact branch).

        The branch actually taken is reported in ``.attrs['method']``.

        Simulation solvers must be run with common random numbers for the
        difference quotient to be meaningful: the same options, and hence the
        same seed, are reused for the base and the perturbed runs. An unset
        seed is pinned before the sweep so that the runs remain paired.
        """
        import numpy as np
        import pandas as pd
        from ..api.sn.network_struct import NodeType

        if isinstance(method, str):
            method = method.lower()
        if isinstance(scheme, str):
            scheme = scheme.lower()
        if method not in ('auto', 'exact', 'fd'):
            raise ValueError("The method must be one of 'auto', 'exact', 'fd'.")
        if scheme not in ('forward', 'central'):
            raise ValueError("The scheme must be 'forward' or 'central'.")

        sn = self.model.getStruct()
        R = int(sn.nclasses)
        queue_nodes = [i for i, nt in enumerate(sn.nodetype)
                       if nt == NodeType.QUEUE]
        Mq = len(queue_nodes)

        exact_available = self.supportsExactSensitivity()
        in_scope, scope_msg = self._sensitivityExactScope(sn)
        if method == 'exact':
            if not exact_available:
                raise ValueError(
                    "Exact analytic sensitivities differentiate a product-form "
                    "recursion and are available on SolverMVA and SolverNC "
                    "only; %s must use 'fd'." % type(self).__name__)
            if not in_scope:
                raise ValueError(scope_msg)
            use_exact = True
        elif method == 'fd':
            use_exact = False
        else:
            use_exact = exact_available and in_scope

        step_used = None
        if use_exact:
            dTput, dRespT, dQLen, dUtil, mask, sens = \
                self._sensitivityExact(sn, queue_nodes, R)
            method_used = 'exact'
        else:
            dTput, dRespT, dQLen, dUtil, mask, step_used = \
                self._sensitivityFD(sn, queue_nodes, R, step, scheme)
            method_used = 'fd'
            # The finite-difference branch differentiates the solver itself and
            # so has no Jacobian object to report, matching MATLAB (sens = [])
            # and the JAR (getSens() == null) on that branch.
            sens = None

        nodenames = list(sn.nodenames)
        classnames = list(sn.classnames)
        rows = []
        for ist, node in enumerate(queue_nodes):
            for r in range(R):
                if not mask[ist, r]:
                    continue
                rows.append({
                    'Station': str(nodenames[node]),
                    'JobClass': str(classnames[r]),
                    'dTput_dRate': float(dTput[ist, r]),
                    'dRespT_dRate': float(dRespT[ist, r]),
                    'dQLen_dRate': float(dQLen[ist, r]),
                    'dUtil_dRate': float(dUtil[ist, r]),
                })
        SensTable = pd.DataFrame(rows, columns=['Station', 'JobClass',
                                 'dTput_dRate', 'dRespT_dRate', 'dQLen_dRate',
                                 'dUtil_dRate'])
        SensTable.attrs['method'] = method_used
        # The pfqn_sens result of the closed exact branch, the counterpart of the
        # MATLAB second output and of NetworkSensitivityTable.getSens() in the
        # JAR. None on the open and the finite-difference branches.
        SensTable.attrs['sens'] = sens
        # The relative step of each row on the finite-difference branch (the
        # tuned EM-CFD step on the simulator central branch), as MATLAB's
        # UserData.step. None on the exact branch.
        SensTable.attrs['step'] = None if step_used is None else [
            float(step_used[ist, r]) for ist in range(Mq) for r in range(R)
            if mask[ist, r]]
        return SensTable

    get_sensitivity_table = getSensitivityTable

    @staticmethod
    def _sensitivityExactScope(sn):
        """Scope of the analytic branch: single-server stations (a delay, with
        infinite servers, is allowed), in an open, closed or mixed model.
        Class switching is supported: the branch aggregates classes into chains
        before differentiating.
        """
        import numpy as np
        from ..api.sn.transforms import sn_get_product_form_params
        try:
            _, _, _, _, _, S, _ = sn_get_product_form_params(sn)
        except Exception:  # noqa: BLE001 - reported to the caller as the scope refusal reason
            return False, ("getSensitivityTable could not extract the "
                           "product-form parameters of this model.")
        S = np.asarray(S, dtype=float).flatten()
        if np.any(S[np.isfinite(S)] > 1):
            return False, ("getSensitivityTable supports single-server "
                           "stations only.")
        N = np.asarray(sn.njobs, dtype=float).flatten()
        return True, ''

    def _sensitivityExact(self, sn, queue_nodes, R):
        """Analytic branch: differentiated MVA (closed) or closed-form BCMP
        (open), both evaluated at CHAIN level and then disaggregated back to the
        classes.

        A product-form model is solved per chain, not per class: a chain carries
        the population and the arrival rate, and a class is a share of it. With
        class switching the two differ, the whole chain population sitting on the
        reference class, so the recursion must see the chain demands
        Dc(i,c) = sum_{r in c} D(i,r), Nc(c) = sum_{r in c} N(r), Zc likewise.
        The parameter of the table is still the per-class rate mu(i,r), which
        enters exactly one chain demand, giving the chain rule
        d(.)/dmu(i,r) = -(D(i,r)/mu(i,r)) d(.)/dDc(i,c). The per-class measures
        are then composed from the chain ones, which is also what fixes the visit
        ratios: a class throughput at a station is X_c*v(i,r) and a per-visit
        response time is Q(i,r)/T(i,r), whereas the chain quantities are per
        chain and per visit-chain respectively.
        """
        import numpy as np
        from ..api.sn.transforms import sn_get_product_form_params
        from ..api.pfqn.sens import pfqn_sens

        lam, D, Np, Z, _, _, _ = sn_get_product_form_params(sn)
        D = np.atleast_2d(np.asarray(D, dtype=float))
        lam = np.asarray(lam, dtype=float).flatten()
        Np = np.asarray(Np, dtype=float).flatten()
        N = np.asarray(sn.njobs, dtype=float).flatten()
        is_open = bool(np.any(np.isinf(N)))
        Mq = len(queue_nodes)
        C = int(sn.nchains)
        chains = np.atleast_2d(np.asarray(sn.chains))
        node_to_station = np.asarray(sn.nodeToStation).flatten()

        dTput = np.zeros((Mq, R))
        dRespT = np.zeros((Mq, R))
        dQLen = np.zeros((Mq, R))
        dUtil = np.zeros((Mq, R))
        mask = np.zeros((Mq, R), dtype=bool)
        rates = np.zeros((Mq, R))
        for ist, node in enumerate(queue_nodes):
            s_idx = int(node_to_station[node])
            for r in range(R):
                rates[ist, r] = sn.rates[s_idx, r]
                mask[ist, r] = (np.isfinite(rates[ist, r]) and rates[ist, r] > 0
                                and D[ist, r] > 0)

        # chain_of[r] is the chain class r belongs to; Dc, Zc, Nc and lambda_c
        # aggregate the per-class quantities over the classes of each chain.
        Zrow = np.atleast_2d(np.asarray(Z, dtype=float)).sum(axis=0)
        chain_of = np.zeros(R, dtype=int)
        Dc = np.zeros((Mq, C))
        Zc = np.zeros(C)
        Nc = np.zeros(C)
        lambda_c = np.zeros(C)
        for c in range(C):
            cls = np.flatnonzero(np.asarray(chains[c, :]).flatten())
            for r in cls:
                chain_of[r] = c
            if len(cls) == 0:
                continue
            Dc[:, c] = D[:, cls].sum(axis=1)
            Zc[c] = float(Zrow[cls].sum())
            finite = Np[cls][np.isfinite(Np[cls])]
            Nc[c] = float(finite.sum()) if finite.size else 0.0
            # a class reached only by class switching has no source rate (NaN): it adds no external arrivals
            lambda_c[c] = float(np.nansum(lam[cls]))

        is_mixed = is_open and bool(np.any(np.isfinite(N)))
        if is_mixed:
            # ---- mixed branch: differentiated mixed MVA (pfqn_mvamx) ------
            # The open chains load station i with U_o(i) = sum of their
            # rho(i,r) = lambda_c(c)*D(i,r). The closed chains are then solved
            # by MVA on the inflated demands Dt(i,k) = Dc(i,k)/(1-U_o(i)), and
            # an open class sees the closed queue at its arrival instants:
            #   Q(i,r) = rho(i,r)*(1+Qct(i))/(1-U_o(i)),  Qct(i) = sum_k Q(i,k).
            # A closed rate mu(i,r) enters only Dt(i,k) of its own chain, so its
            # chain factor is -D(i,r)/mu(i,r)/(1-U_o(i)); an open rate moves
            # U_o(i) and through it every Dt(i,k) at that station.
            closed = [c for c in range(C) if np.isfinite(Nc[c]) and not any(
                np.isinf(N[r]) for r in np.flatnonzero(
                    np.asarray(chains[c, :]).flatten()))]
            kpos = {c: k for k, c in enumerate(closed)}
            Ck = len(closed)
            rho = np.zeros((Mq, R))
            for ist in range(Mq):
                for r in range(R):
                    if np.isinf(N[r]) and D[ist, r] > 0:
                        rho[ist, r] = lambda_c[int(chain_of[r])] * D[ist, r]
            Uo = rho.sum(axis=1)
            # An open load at or above 1 leaves the mixed model without a steady
            # state; the inflated demands Dc/(1-Uo) would then be negative or Inf.
            for ist in range(Mq):
                if not (Uo[ist] < 1.0):
                    raise LineInputError(
                        'getSensitivityTable: the open classes load station %d to %g >= 1; '
                        'the mixed model is unstable and has no exact sensitivities.'
                        % (ist + 1, Uo[ist]), error_id='LINE:input:Unstable')
            Dt = np.zeros((Mq, Ck))
            for k, c in enumerate(closed):
                Dt[:, k] = Dc[:, c] / (1.0 - Uo)
            sens = pfqn_sens(Dt, Nc[closed], Zc[closed])
            Qct = np.asarray(sens.Q, dtype=float).sum(axis=1)
            for ist in range(Mq):
                den = 1.0 - Uo[ist]
                for r in range(R):
                    if not mask[ist, r]:
                        continue
                    c = int(chain_of[r])
                    rate = rates[ist, r]
                    Dir = D[ist, r]
                    if c in kpos:
                        k = kpos[c]
                        visits = Dir * rate
                        p = ist * Ck + k
                        chain = -Dir / rate        # dDc(i,c)/dmu(i,r)
                        chainT = chain / den       # dDt(i,k)/dmu(i,r)
                        Xc = sens.X[k] if np.ndim(sens.X) == 1 else sens.X[0, k]
                        Qc = sens.Q[ist, k]
                        dXc = sens.dX[k, p] * chainT
                        dQc = sens.dQ[ist, k, p] * chainT
                        alpha = Dir / Dc[ist, c]
                        dalpha = chain * (Dc[ist, c] - Dir) / Dc[ist, c] ** 2
                        Qir = alpha * Qc
                        dQir = dalpha * Qc + alpha * dQc
                        Tir = Xc * visits
                        dTir = dXc * visits
                        dTput[ist, r] = dTir
                        dQLen[ist, r] = dQir
                        dUtil[ist, r] = dXc * Dir + Xc * chain
                        if Tir > 0:
                            dRespT[ist, r] = (dQir * Tir - Qir * dTir) / Tir ** 2
                    else:
                        drho = -rho[ist, r] / rate
                        dUo = drho                 # own class only
                        # dQct(i)/dmu(i,r) through every inflated demand at i
                        dQct = 0.0
                        for k2, c2 in enumerate(closed):
                            if Dc[ist, c2] <= 0:
                                continue
                            dDt = Dc[ist, c2] * dUo / den ** 2
                            p2 = ist * Ck + k2
                            dQct += float(np.sum(sens.dQ[ist, :, p2])) * dDt
                        G = 1.0 + Qct[ist]
                        svct = 1.0 / rate
                        dsvct = -svct / rate
                        dQLen[ist, r] = (drho * G / den + rho[ist, r] * dQct / den
                                         + rho[ist, r] * G * dUo / den ** 2)
                        dRespT[ist, r] = (dsvct * G / den + svct * dQct / den
                                          + svct * G * dUo / den ** 2)
                        dUtil[ist, r] = drho
                        dTput[ist, r] = 0.0        # open Tput = lambda*visits
        elif not is_open:
            # ---- closed branch: differentiated MVA at chain level ---------
            sens = pfqn_sens(Dc, Nc, Zc)
            for ist in range(Mq):
                for r in range(R):
                    if not mask[ist, r]:
                        continue
                    c = int(chain_of[r])
                    if Dc[ist, c] <= 0:
                        continue
                    rate = rates[ist, r]
                    Dir = D[ist, r]
                    visits = Dir * rate            # chain-normalized visit ratio
                    p = ist * C + c
                    chain = -Dir / rate            # dDc(i,c)/dmu(i,r)
                    Xc = sens.X[c] if np.ndim(sens.X) == 1 else sens.X[0, c]
                    Qc = sens.Q[ist, c]
                    dXc = sens.dX[c, p] * chain
                    dQc = sens.dQ[ist, c, p] * chain
                    # Class share of the chain queue at this station, and its own
                    # dependence on the rate.
                    alpha = Dir / Dc[ist, c]
                    dalpha = chain * (Dc[ist, c] - Dir) / Dc[ist, c] ** 2
                    Qir = alpha * Qc
                    dQir = dalpha * Qc + alpha * dQc
                    Tir = Xc * visits
                    dTir = dXc * visits
                    dTput[ist, r] = dTir
                    dQLen[ist, r] = dQir
                    dUtil[ist, r] = dXc * Dir + Xc * chain
                    if Tir > 0:
                        # Per-visit response time by Little's law, R = Q/T.
                        dRespT[ist, r] = (dQir * Tir - Qir * dTir) / Tir ** 2
        else:
            # ---- open branch: exact closed-form BCMP ----------------------
            # rho(i,r) = lambda_c(c)*D(i,r) with c the chain of r; U(i) is the
            # sum over classes. The stations decouple, so only the own service
            # rate mu(i,r) moves the measures at (i,r). The throughput
            # T(i,r) = lambda_c(c)*v(i,r) is fixed by the arrival rate, hence its
            # rate derivative is exactly zero.
            rho = np.zeros((Mq, R))
            for ist in range(Mq):
                for r in range(R):
                    if D[ist, r] > 0:
                        rho[ist, r] = lambda_c[int(chain_of[r])] * D[ist, r]
            Ui = rho.sum(axis=1)
            for ist in range(Mq):
                denom = 1.0 - Ui[ist]
                for r in range(R):
                    if not mask[ist, r]:
                        continue
                    rate = rates[ist, r]
                    svct = 1.0 / rate              # per-visit service time
                    drho = -rho[ist, r] / rate
                    dU = drho                      # own class only
                    dsvct = -svct / rate
                    dRespT[ist, r] = (dsvct * denom + svct * dU) / denom ** 2
                    dQLen[ist, r] = (drho * denom + rho[ist, r] * dU) / denom ** 2
                    dUtil[ist, r] = drho
                    dTput[ist, r] = 0.0            # open Tput = lambda*visits
            sens = None
        return dTput, dRespT, dQLen, dUtil, mask, sens

    def _sensitivityFD(self, sn, queue_nodes, R, step, scheme):
        """Finite-difference branch: re-run the calling solver on rate-perturbed
        copies of the model. The perturbation is a pure time scaling of the
        service process, so the shape of the distribution, and in particular its
        SCV, is preserved and only the rate moves.
        """
        import numpy as np
        from ..distributions.scaling import dist_scale_rate

        Mq = len(queue_nodes)
        central = (scheme == 'central')
        # A simulator differenced centrally with no step given takes the tuned
        # step.
        tuned = central and step is None and self._isSimulationSolver()

        h = step
        if h is None:
            h = 1e-2 if self._isSimulationSolver() else 1e-4
        if not np.isscalar(h) or not np.isfinite(h) or h <= 0 or h >= 1:
            raise ValueError("The finite-difference step must be a scalar in "
                             "(0,1).")
        h = float(h)
        if self._isSimulationSolver():
            # Common random numbers: the base and perturbed runs must share a
            # seed, otherwise the difference quotient measures Monte Carlo
            # noise.
            seed = getattr(self.options, 'seed', None)
            if seed is None or not np.isfinite(seed) or seed <= 0:
                self.options.seed = 23000

        node_to_station = np.asarray(sn.nodeToStation).flatten()
        visited = self._sensitivityVisitMask(sn)
        mask = np.zeros((Mq, R), dtype=bool)
        for ist, node in enumerate(queue_nodes):
            s_idx = int(node_to_station[node])
            for r in range(R):
                rate = sn.rates[s_idx, r]
                mask[ist, r] = (np.isfinite(rate) and rate > 0
                                and visited[s_idx, r])

        dTput = np.zeros((Mq, R))
        dRespT = np.zeros((Mq, R))
        dQLen = np.zeros((Mq, R))
        dUtil = np.zeros((Mq, R))
        step_used = np.full((Mq, R), h)

        if tuned:
            return self._sensitivityTuned(sn, queue_nodes, R, mask)

        Q0, U0, R0, T0 = self._sensitivitySolveOnce()

        stations = self.model.get_stations()
        classes = self.model.get_classes()
        for ist, node in enumerate(queue_nodes):
            s_idx = int(node_to_station[node])
            station = stations[s_idx]
            for r in range(R):
                if not mask[ist, r]:
                    continue
                jobclass = classes[r]
                rate = sn.rates[s_idx, r]
                base = station.get_service(jobclass)
                try:
                    self._sensitivitySetService(
                        station, jobclass, dist_scale_rate(base, 1.0 + h))
                    Qp, Up, Rp, Tp = self._sensitivitySolveOnce()

                    if central:
                        self._sensitivitySetService(
                            station, jobclass, dist_scale_rate(base, 1.0 - h))
                        Qm, Um, Rm, Tm = self._sensitivitySolveOnce()
                        denom = 2.0 * rate * h
                    else:
                        Qm, Um, Rm, Tm = Q0, U0, R0, T0
                        denom = rate * h

                    dTput[ist, r] = (Tp[s_idx, r] - Tm[s_idx, r]) / denom
                    dRespT[ist, r] = (Rp[s_idx, r] - Rm[s_idx, r]) / denom
                    dQLen[ist, r] = (Qp[s_idx, r] - Qm[s_idx, r]) / denom
                    dUtil[ist, r] = (Up[s_idx, r] - Um[s_idx, r]) / denom
                finally:
                    # restores the unperturbed service process
                    self._sensitivitySetService(station, jobclass, base)
        return dTput, dRespT, dQLen, dUtil, mask, step_used

    # Replications and E-stage ratio of the tuned simulator central branch.
    FD_EMCFD_PAIRS = 32
    FD_EMCFD_LAMBDA = 0.25

    def _sensitivityTuned(self, sn, queue_nodes, R, mask):
        """Central differences of a simulator at the EM-CFD step of Li and Lam
        (2020), see sim_fd_emcfd. The differentiation variable is the relative
        rate perturbation x, mu -> mu*(1+x), so d(.)/dmu = f'(0)/mu; the pilot
        law and the step bounds are therefore unit-free. The sample budget of
        the fixed-step central sweep (two solves of options.samples each) is
        split evenly over the FD_EMCFD_PAIRS pairs.
        """
        import copy
        import math
        import numpy as np
        from ..distributions.scaling import dist_scale_rate
        from ..api.sim.fdtune import sim_fd_emcfd

        npairs = self.FD_EMCFD_PAIRS
        Mq = len(queue_nodes)
        dTput = np.zeros((Mq, R))
        dRespT = np.zeros((Mq, R))
        dQLen = np.zeros((Mq, R))
        dUtil = np.zeros((Mq, R))
        step_used = np.zeros((Mq, R))
        seed0 = int(self.options.seed)
        samples = getattr(self.options, 'samples', None) or 10000
        rep_samples = max(1, int(math.ceil(float(samples) / npairs)))

        node_to_station = np.asarray(sn.nodeToStation).flatten()
        stations = self.model.get_stations()
        classes = self.model.get_classes()
        for ist, node in enumerate(queue_nodes):
            s_idx = int(node_to_station[node])
            station = stations[s_idx]
            for r in range(R):
                if not mask[ist, r]:
                    continue
                jobclass = classes[r]
                rate = sn.rates[s_idx, r]
                base = station.get_service(jobclass)

                def fhat(x, k, station=station, jobclass=jobclass, base=base,
                         s_idx=s_idx, r=r):
                    self._sensitivitySetService(
                        station, jobclass, dist_scale_rate(base, 1.0 + x))
                    opts = copy.copy(self.options)
                    opts.seed = seed0 + k - 1
                    opts.samples = rep_samples
                    solver = type(self)(self.model, opts)
                    QN, UN, RN, TN = [np.atleast_2d(np.asarray(a, dtype=float))
                                      for a in solver.getAvg()[:4]]
                    return [TN[s_idx, r], RN[s_idx, r], QN[s_idx, r],
                            UN[s_idx, r]]

                try:
                    out = sim_fd_emcfd(fhat, 0.0, npairs,
                                       lam=self.FD_EMCFD_LAMBDA,
                                       pilot_scale=0.1, min_step=1e-4,
                                       max_step=0.5)
                finally:
                    # restores the unperturbed service process
                    self._sensitivitySetService(station, jobclass, base)
                g = out['grad']
                dTput[ist, r] = g[0] / rate
                dRespT[ist, r] = g[1] / rate
                dQLen[ist, r] = g[2] / rate
                dUtil[ist, r] = g[3] / rate
                step_used[ist, r] = out['delta']
        return dTput, dRespT, dQLen, dUtil, mask, step_used

    def _sensitivitySolveOnce(self):
        """Solve with a fresh instance of the calling solver class, carrying its
        options over so that seeds, tolerances and method selection are those of
        the caller. A fresh instance is used because a solver caches its results,
        and reset() alone would not discard a warm start.
        """
        import numpy as np
        solver = type(self)(self.model, self.options)
        QN, UN, RN, TN = solver.getAvg()[:4]
        return (np.atleast_2d(np.asarray(QN, dtype=float)),
                np.atleast_2d(np.asarray(UN, dtype=float)),
                np.atleast_2d(np.asarray(RN, dtype=float)),
                np.atleast_2d(np.asarray(TN, dtype=float)))

    def _sensitivitySetService(self, station, jobclass, distrib):
        station.set_service(jobclass, distrib)
        self.model.refresh_rates()

    def _isSimulationSolver(self):
        return type(self).__name__ in ('SolverSSA', 'SolverJMT', 'SolverLDES')

    @staticmethod
    def _sensitivityVisitMask(sn):
        """A (nstations x nclasses) mask of the station-class pairs that carry
        visits, used in place of the demand matrix, which a non-product-form
        model may not admit.
        """
        import numpy as np
        from ..constants import GlobalConstants
        stateful = np.zeros((int(sn.nstateful), int(sn.nclasses)), dtype=bool)
        for c in range(int(sn.nchains)):
            V = sn.visits.get(c) if hasattr(sn.visits, 'get') else sn.visits[c]
            if V is None:
                continue
            V = np.atleast_2d(np.asarray(V, dtype=float))
            if V.size == 0:
                continue
            stateful = stateful | (V > GlobalConstants.Zero)
        # sn.visits is indexed by STATEFUL node, the mask by station.
        station_to_stateful = np.asarray(sn.stationToStateful).flatten()
        visited = np.zeros((int(sn.nstations), int(sn.nclasses)), dtype=bool)
        for i in range(int(sn.nstations)):
            visited[i, :] = stateful[int(station_to_stateful[i]), :]
        return visited

    def getMomentTable(self, order=None, method=None):
        """Exact higher moments of the per-class performance measures.

        Returns ``(MomentTable, mom)`` where MomentTable is a DataFrame with one
        row per (Station, JobClass) giving, in addition to the means that
        getAvgTable reports, the second moments of that row's queue length and
        response time: QLen, QLenVar, QLenSCV, RespT, RespTVar, RespTSCV.

        ``order`` selects which moment orders to report. It is a SET: a scalar
        ``k`` is read as ``1:k``, "everything up to order k"; an explicit
        list/vector selects exactly those orders::

            1        the means only:            QLen, RespT
            2        (default) means and second moments, i.e. the columns above
            3        also adds RespTSkew
            [1, 2]   the same as 2
            [2, 3]   second moments and skewness, without the means

        Order 1 contributes QLen and RespT, order 2 contributes the Var and SCV
        columns, order 3 contributes RespTSkew.

        ``order = 3`` also adds QLenSkew, the skewness of the per-class queue
        length. That quantity is reachable because the generating parameter need
        not scale a whole demand column: scaling ``L(i,r)`` alone is Theorem 1 of
        Akyildiz and Strelen with the class subset ``T = {r}``, and it generates
        the moments of ``n(i,r)`` itself. QLenSkew comes from pfqn_sens_mom on
        closed single-server models and from pfqn_sens_momldmx (load-dependent,
        mixed or purely open) on every other model the table supports.

        All of it is exact, not simulated and not approximated, EXCEPT on the
        momlin branch. The queue-length moments come from the product-form
        identity ``Cov[n(i,r),n(j,s)] = L(j,s) dQ(i,r)/dL(j,s)``, evaluated by
        the pfqn_sens_* family; see ``_kb/03-api-layer.md``.

        ``method`` selects how the queue-length moments are obtained on a closed
        single-server model::

            ''        (default) exact, unless the population lattice prod(N+1)
                      exceeds 1e6 points, in which case momlin is used and a
                      warning is raised
            'exact'   always the pfqn_sens_* recursion, however large the lattice
            'momlin'  always pfqn_momlin: the same covariance identity, with the
                      derivatives taken by linearizing the Schweitzer-Bard fixed
                      point. Cost is polynomial rather than exponential in the
                      number of classes, and BOTH moments then carry the AMVA
                      error. ``mom['qlen'].method`` is 'momlin' on this branch,
                      which also fills ``QCovFull``, the cross-station covariance
                      tensor the exact branch does not return.

        ``method`` is ignored on multiserver, mixed and purely open models, which
        have no momlin path.

        RESPONSE-TIME MOMENTS ARE FCFS OR PROCESSOR-SHARING. RespTVar and
        RespTSCV are NaN at any station that is neither, and at an LCFS center in
        particular, because the sojourn-time distribution there is not known in
        general (Strelen 1990, Section 4) and a wrong value is worse than a
        blank. The mean RespT is always reported, since it needs no
        distributional result.

        The FCFS moments come from pfqn_sens_respt and are closed-model only. The
        processor-sharing moments come from Mitra and Morrison (1983) and cover
        two configurations, both requiring exponential single-server service:
        purely open, where qsys_mm1_ps is exact at any PS station whose arrivals
        are Poisson, that is, that lies on no routing cycle; and purely closed,
        where pfqn_respt_ps_moments covers the terminal-driven system the paper
        analyses, one PS station visited once per think cycle with delay stations
        holding the think time. A PS station outside those configurations keeps
        RespTVar = NaN.

        Scope by model type::

            closed, single-server            -> pfqn_sens_mva
            closed, multiserver              -> pfqn_sens_mvaldmx
            mixed open and closed            -> pfqn_sens_mvaldmx
            purely open, single-server       -> exact BCMP closed form (below)
            purely open, multiserver         -> not supported, see the error

        ``mom`` is a dict carrying the raw results: ``mom['qlen']`` is the
        underlying pfqn_sens_mva / pfqn_sens_mvaldmx object (with the full
        covariance matrices, not just the diagonal this table shows),
        ``mom['respt']`` is the pfqn_sens_respt object or None, and
        ``mom['psrespt']`` is the pfqn_respt_ps_moments object or None. Use it
        when the per-pair covariances, or the route taken at a PS station, are
        needed.

        Per-station TOTAL moments, including the third moment and the skewness,
        are in getMomentStationTable: they are only defined for a station total,
        because the parameter that generates them scales a whole demand column.

        See also: getAvgTable, getSensitivityTable, getMomentStationTable.
        """
        import numpy as np
        import pandas as pd
        from ..api.sn.transforms import sn_get_product_form_params
        from ..api.pfqn.sens_mva import pfqn_sens_mva
        from ..api.pfqn.sens_mvaldmx import pfqn_sens_mvaldmx
        from ..api.pfqn.sens_respt import pfqn_sens_respt
        from ..api.pfqn.sens_mom import pfqn_sens_mom
        from ..api.sn.network_struct import NodeType

        if order is None:
            order = 2
        order = _validate_moment_order(order, 3)
        maxorder = max(order)

        mom_method = '' if method is None else str(method).lower()
        if mom_method == 'default':
            mom_method = ''
        if mom_method not in ('', 'exact', 'momlin'):
            raise ValueError(
                "getMomentTable: unknown moment method '%s'. "
                "Supported: '' (auto), 'exact', 'momlin'." % method)

        sn = self.model.getStruct()
        R = int(sn.nclasses)
        N = np.asarray(sn.njobs, dtype=float).flatten()

        # Same refusal as the chain and station tables: see _not_product_form_error.
        from ..api.sn.predicates import sn_has_product_form as _pf
        if not _pf(sn):
            raise _not_product_form_error('getMomentTable')

        lam, D, Np_, Z, mu, Ssrv, _ = sn_get_product_form_params(sn)
        lam = np.asarray(lam, dtype=float).flatten()
        D = np.atleast_2d(np.asarray(D, dtype=float))
        Np_ = np.asarray(Np_, dtype=float).flatten()
        mu = np.atleast_2d(np.asarray(mu, dtype=float))
        Ssrv = np.asarray(Ssrv, dtype=float).flatten()
        queue_nodes = [i for i, nt in enumerate(sn.nodetype)
                       if nt == NodeType.QUEUE]
        Mq = len(queue_nodes)
        Ztot = np.atleast_2d(np.asarray(Z, dtype=float)).sum(axis=0)
        is_open = bool(np.any(np.isinf(N)))
        is_closed = bool(np.any(np.isfinite(N) & (N > 0)))
        is_mixed = is_open and is_closed

        nodenames = list(sn.nodenames)
        classnames = list(sn.classnames)
        node_to_station = np.asarray(sn.nodeToStation).flatten()
        rates = np.asarray(sn.rates, dtype=float)

        mom = {'qlen': None, 'respt': None, 'qlenmom': None, 'psrespt': None}
        QLen = np.zeros((Mq, R))
        QLenVar = np.zeros((Mq, R))

        # ---- queue-length moments ------------------------------------------
        if not is_open:
            if np.all(Ssrv == 1) and _use_momlin_branch(mom_method, Np_):
                # Approximate branch: the exact recursion is exponential in the
                # number of classes, so above the lattice gate it is not run at
                # all. Announced, never silent.
                if mom_method == '':
                    line_warning(
                        "getMomentTable",
                        "The exact moment recursion needs %d population points; "
                        "falling back to the pfqn_momlin approximation. Pass "
                        "'exact' to force the recursion, or 'momlin' to select "
                        "this branch explicitly." % _lattice_points(Np_))
                from ..api.pfqn import pfqn_momlin
                mom['qlen'] = _pack_momlin(pfqn_momlin(D, Np_, Ztot))
            elif np.all(Ssrv == 1):
                mom['qlen'] = pfqn_sens_mva(D, Np_, Ztot)
            else:
                mom['qlen'] = pfqn_sens_mvaldmx(np.zeros(R), D, Np_, Ztot,
                                                mu, Ssrv)
            QLen = np.asarray(mom['qlen'].Q, dtype=float)
            QLenVar = np.asarray(mom['qlen'].QVar, dtype=float)
        elif is_mixed:
            mom['qlen'] = pfqn_sens_mvaldmx(lam, D, N, Ztot, mu, Ssrv)
            QLen = np.asarray(mom['qlen'].Q, dtype=float)
            QLenVar = np.asarray(mom['qlen'].QVar, dtype=float)
        else:
            # Purely open. The moment analysis of the pfqn_sens_* family needs at
            # least one closed class to have a population lattice to recurse on,
            # but a purely open BCMP single-server station has a closed-form
            # joint law that needs no recursion at all: with
            # rho(i,r) = lambda(r)*D(i,r) and rho_i = sum_r rho(i,r) < 1,
            #   P(n_i) = (1-rho_i) * (sum_r n(i,r))! / prod_r n(i,r)!
            #            * prod_r rho(i,r)^n(i,r)
            # so the total n_i is geometric with parameter rho_i and,
            # conditionally on n_i, the classes are multinomial with
            # p_r = rho(i,r)/rho_i. Compounding,
            #   Cov[n(i,r),n(i,s)] = E[n_i]*(delta_rs*p_r - p_r*p_s)
            #                        + p_r*p_s*Var[n_i]
            if np.any(Ssrv > 1):
                raise LineUnsupportedValueError(
                    "getMomentTable does not support multiserver stations in a "
                    "purely open model: the queue-length law is not geometric "
                    "there. Add a closed class, or use a single-server model.", error_id='LINE:unsupported:MultiServer')
            rho = np.zeros((Mq, R))
            for ist in range(Mq):
                for r in range(R):
                    if np.isinf(N[r]):
                        rho[ist, r] = lam[r] * D[ist, r]
            rho_tot = rho.sum(axis=1)
            for ist in range(Mq):
                ri = float(rho_tot[ist])
                if ri >= 1:
                    raise LineNumericalValueError(
                        "Station %s is unstable (utilization %.4f >= 1); its "
                        "queue-length moments do not exist."
                        % (str(nodenames[queue_nodes[ist]]), ri), error_id='LINE:numerical:Instability')
                if ri <= 0:
                    continue
                En = ri / (1 - ri)
                Vn = ri / (1 - ri) ** 2
                for r in range(R):
                    pr = rho[ist, r] / ri
                    QLen[ist, r] = pr * En
                    QLenVar[ist, r] = En * (pr - pr ** 2) + pr ** 2 * Vn

        # ---- per-class queue-length skewness ---------------------------------
        # groups = 1:R scale one class at a time, which is the class-subset
        # parameter T = {r} of Akyildiz and Strelen's Theorem 1, so the moments
        # are those of n(i,r) rather than of the station total. Closed
        # single-server models use pfqn_sens_mom; closed multiserver, mixed and
        # purely open models use the load-dependent mixed pfqn_sens_momldmx.
        QLenSkew = np.full((Mq, R), np.nan)
        if 3 in order and not is_open and np.all(Ssrv == 1):
            mom['qlenmom'] = pfqn_sens_mom(D, Np_, Ztot, np.ones(Mq),
                                           np.arange(1, R + 1))
            # single-class models give G == 1, where pfqn_sens_mom collapses the
            # group axis; reshape back so indexing by (station, class) is uniform
            QLenSkew = np.asarray(mom['qlenmom'].Skew,
                                  dtype=float).reshape(Mq, R)
        elif 3 in order:
            from ..api.pfqn.sens_momldmx import pfqn_sens_momldmx
            if is_open:
                mom['qlenmom'] = pfqn_sens_momldmx(lam, D, N, Ztot, mu, Ssrv,
                                                   np.arange(1, R + 1))
            else:
                mom['qlenmom'] = pfqn_sens_momldmx(np.zeros(R), D, Np_, Ztot,
                                                   mu, Ssrv, np.arange(1, R + 1))
            QLenSkew = np.asarray(mom['qlenmom'].Skew,
                                  dtype=float).reshape(Mq, R)

        # ---- response-time moments (FCFS only) -----------------------------
        RespT = np.zeros((Mq, R))
        RespTVar = np.full((Mq, R), np.nan)
        RespTSkew = np.full((Mq, R), np.nan)
        # pfqn_sens_respt carries one service time S(i) per station, but S enters
        # its queue-length recursion ONLY through the product
        # rho(i,r) = S(i)*V(i,r) = the demand. The rate mu(i) = 1/S(i) is read
        # directly by equation (4.5) alone, and (4.5) is only evaluated at FCFS
        # stations. So a non-FCFS station may keep class-dependent demands: give
        # it any nominal S and let V absorb the rest. Only the FCFS stations must
        # have class-independent rates, which BCMP requires of them anyway.
        resp_avail = (not is_open) and _fcfs_rates_are_class_independent(
            sn, queue_nodes, R, node_to_station, rates)
        if resp_avail:
            Ssvc = np.ones(Mq)
            Vq = np.zeros((Mq, R))
            for ist, node in enumerate(queue_nodes):
                s_idx = int(node_to_station[node])
                if _sched_is_fcfs(sn, s_idx):
                    st = _service_time_of(rates, s_idx, R)
                    if st > 0:
                        Ssvc[ist] = st     # the true per-visit rate; (4.5) needs it
                for r in range(R):
                    Vq[ist, r] = D[ist, r] / Ssvc[ist]
            mom['respt'] = pfqn_sens_respt(Ssvc, Vq, Np_, Ztot, Ssrv, maxorder)

        Xq = None
        if mom['qlen'] is not None:
            Xq = np.asarray(mom['qlen'].X, dtype=float).flatten()

        def throughput_of(r):
            if np.isinf(N[r]):
                return float(lam[r])
            if Xq is not None:
                return float(Xq[r])
            return 0.0

        for ist, node in enumerate(queue_nodes):
            s_idx = int(node_to_station[node])
            for r in range(R):
                if D[ist, r] <= 0:
                    continue
                # Mean response time per visit, by Little's law at the station:
                # the arrival rate of class r to station i is X(r) times the
                # visit ratio V(i,r) = D(i,r)/S(i,r) = D(i,r)*rate(i,r). This
                # needs no distributional result, so it is always reported.
                xr = throughput_of(r)
                Vir = D[ist, r] * rates[s_idx, r]
                if xr > 0 and Vir > 0:
                    RespT[ist, r] = QLen[ist, r] / (xr * Vir)
            # The variance needs the sojourn-time distribution, which is known
            # only at FCFS centers; elsewhere RespTVar stays NaN.
            if mom['respt'] is not None and _sched_is_fcfs(sn, s_idx):
                for r in range(R):
                    if D[ist, r] > 0:
                        RespT[ist, r] = mom['respt'].W[ist, r]
                        if maxorder >= 2:
                            RespTVar[ist, r] = mom['respt'].WVar[ist, r]
                        if maxorder >= 3:
                            RespTSkew[ist, r] = mom['respt'].WSkew[ist, r]

        # ---- response-time moments at processor-sharing stations ------------
        # Mitra and Morrison (1983) supply the sojourn-time moments the FCFS
        # block above cannot reach: exactly at an open PS station fed by Poisson
        # streams, and by expansion (or by exact enumeration when small) in the
        # closed terminal-driven system. see _kb/05-solvers-overview.md
        mom['psrespt'] = None
        if 2 in order and not is_mixed and Mq > 0:
            from ..api.qsys.ps import qsys_mm1_ps
            from ..api.pfqn.respt_ps import pfqn_respt_ps_moments
            ps_queues = [ist for ist, node in enumerate(queue_nodes)
                         if _sched_is_ps(sn, int(node_to_station[node]))]
            if is_open:
                for ist in ps_queues:
                    s_idx = int(node_to_station[queue_nodes[ist]])
                    visiting = [r for r in range(R) if D[ist, r] > 0]
                    if (Ssrv[ist] != 1
                            or not _rates_are_exponential(sn, s_idx, visiting)
                            or not _station_is_feedback_free(sn, s_idx, R)):
                        continue
                    mu_st = np.ones(R)
                    lam_st = np.zeros(R)
                    for r in visiting:
                        mu_st[r] = rates[s_idx, r]
                        lam_st[r] = lam[r] * D[ist, r] * rates[s_idx, r]
                    if float(np.sum(lam_st / mu_st)) >= 1:
                        continue
                    Wps, W2ps, _ = qsys_mm1_ps(lam_st, mu_st)
                    for r in visiting:
                        RespTVar[ist, r] = W2ps[r] - Wps[r] ** 2
            elif len(ps_queues) == 1 and Mq == 1:
                # the paper's closed system: terminals in series with one PS CPU
                ist = ps_queues[0]
                s_idx = int(node_to_station[queue_nodes[ist]])
                visiting = [r for r in range(R) if D[ist, r] > 0]
                Vps = np.array([D[ist, r] * rates[s_idx, r] for r in visiting])
                single_visit = bool(np.all(np.abs(Vps - 1) <= 1e-3))
                if (Ssrv[ist] == 1 and _rates_are_exponential(sn, s_idx, visiting)
                        and single_visit
                        and all(Ztot[r] > 0 for r in visiting)):
                    Sps = np.ones(R)
                    Zps = np.ones(R)
                    Nps = np.zeros(R)
                    for r in visiting:
                        Sps[r] = 1.0 / rates[s_idx, r]
                        Zps[r] = Ztot[r]
                        Nps[r] = N[r]
                    Wps, W2ps, mom['psrespt'] = pfqn_respt_ps_moments(Sps, Nps, Zps)
                    for r in visiting:
                        RespTVar[ist, r] = W2ps[r] - Wps[r] ** 2

        # ---- assemble -------------------------------------------------------
        rows = []
        for ist, node in enumerate(queue_nodes):
            for r in range(R):
                if D[ist, r] <= 0:
                    continue    # class r does not visit this station
                rows.append({
                    'Station': str(nodenames[node]),
                    'JobClass': str(classnames[r]),
                    'QLen': float(QLen[ist, r]),
                    'QLenVar': float(QLenVar[ist, r]),
                    'QLenSCV': _moment_scv(QLenVar[ist, r], QLen[ist, r]),
                    'QLenSkew': float(QLenSkew[ist, r]),
                    'RespT': float(RespT[ist, r]),
                    'RespTVar': float(RespTVar[ist, r]),
                    'RespTSCV': _moment_scv(RespTVar[ist, r], RespT[ist, r]),
                    'RespTSkew': float(RespTSkew[ist, r]),
                })
        # Column order is fixed; `order` filters it. Order 1 contributes QLen and
        # RespT, order 2 the Var/SCV columns, order 3 QLenSkew and RespTSkew.
        cols = ['Station', 'JobClass']
        if 1 in order:
            cols.append('QLen')
        if 2 in order:
            cols += ['QLenVar', 'QLenSCV']
        if 3 in order:
            cols.append('QLenSkew')
        if 1 in order:
            cols.append('RespT')
        if 2 in order:
            cols += ['RespTVar', 'RespTSCV']
        if 3 in order:
            cols.append('RespTSkew')
        MomentTable = pd.DataFrame(rows, columns=cols)
        return MomentResult(MomentTable, mom)

    get_moment_table = getMomentTable

    def getMomentStationTable(self, order=None):
        """Exact higher moments of the total queue length.

        Returns ``(MomentStationTable, mom)`` where MomentStationTable is a
        DataFrame with one row per Station giving the moments of the TOTAL queue
        length at that station, ``Q_i = sum_r n(i,r)``: QLen, QLenVar, QLenSCV.

        ``order`` selects which moment orders to report. It is a SET: a scalar
        ``k`` is read as ``1:k``, "everything up to order k"; an explicit
        list/vector selects exactly those orders::

            1        the mean only:             QLen
            2        (default) mean and second moment: QLen, QLenVar, QLenSCV
            3        also adds QLenM3 and QLenSkew
            [1, 3]   the mean and the third moment, without the variance

        Order 1 contributes QLen, order 2 contributes QLenVar and QLenSCV, order
        3 contributes QLenM3 and QLenSkew.

        Why this is a separate table from getMomentTable. The moments beyond the
        second are generated by differentiating with respect to ``x_i``, the
        reciprocal of the capacity of station i, which scales the service times
        of ALL classes at that station at once. That parameter therefore produces
        moments of the station total, not of any one class: there is no per-class
        third moment to report, and inventing one by splitting the total would be
        fiction. The per-class second moments, which do exist, are in
        getMomentTable. The two are consistent: ``Var[Q_i]`` here equals the sum
        of getMomentTable's per-class covariances at station i over all class
        pairs.

        The ALGORITHM is chosen by the solver's method, set at construction, not
        by an argument here: a method is a property of the solver object, so
        passing one per call would let a single solver answer with two different
        algorithms::

            SolverMVA(model)                 -> pfqn_sens_mom, exact, but it
                                                walks the whole population
                                                lattice at a cost of prod(N+1),
                                                so it is unusable once the
                                                populations are large.
            SolverMVA(model, method='lin')   -> pfqn_sens_linearizer,
                                                approximate and polynomial-time.
                                                The reference reports relative
                                                errors below 2.1% on E[Q], 4.1%
                                                on E[Q^2] and 6.2% on E[Q^3].

        Any Linearizer-family method ('lin', 'amva.lin', 'egflin', 'gflin') takes
        the approximate path; every other method takes the exact one.

        Restricted to closed models. Mixed and open second moments are available
        per class from getMomentTable; the higher moments of the reference are
        stated for closed networks only.

        ``mom`` is the underlying pfqn_sens_mom / pfqn_sens_linearizer object,
        which also carries the cross-station covariance matrix ``.Cov`` that this
        table does not show.

        Reference: J. C. Strelen, "Moment Analysis for Closed Queuing Networks
        and its Linearizer", Performance Evaluation 11:127-142, 1990,
        Theorem 3.1 and equation (3.2).

        See also: getMomentTable, getAvgTable, getSensitivityTable.
        """
        import numpy as np
        import pandas as pd
        from ..api.sn.transforms import sn_get_product_form_params
        from ..api.pfqn.sens_mom import pfqn_sens_mom
        from ..api.pfqn.sens_linearizer import pfqn_sens_linearizer
        from ..api.sn.network_struct import NodeType
        from ..api.sn.predicates import sn_has_product_form

        if order is None:
            order = 2
        order = _validate_moment_order(order, 3)
        # The algorithm is a property of the solver, not of this call: it comes
        # from the method set at construction, e.g. SolverMVA(model,
        # method='lin'). Taking a per-call method argument here would have given
        # the same solver object two disagreeing methods.
        method = self.options.method

        sn = self.model.getStruct()
        N = np.asarray(sn.njobs, dtype=float).flatten()

        _, D, Np_, Z, _, Ssrv, _ = sn_get_product_form_params(sn)
        D = np.atleast_2d(np.asarray(D, dtype=float))
        Np_ = np.asarray(Np_, dtype=float).flatten()
        Ssrv = np.asarray(Ssrv, dtype=float).flatten()
        queue_nodes = [i for i, nt in enumerate(sn.nodetype)
                       if nt == NodeType.QUEUE]
        Ztot = np.atleast_2d(np.asarray(Z, dtype=float)).sum(axis=0)

        # The moments rest on the product-form identity Cov = L dQ/dL, which is
        # a theorem about the product form; outside it, L dQ/dL is still
        # computable and simply is NOT a covariance. See
        # _not_product_form_error.
        if not sn_has_product_form(sn):
            raise _not_product_form_error('getMomentStationTable')
        if np.any(np.isinf(N)):
            raise ValueError(
                "getMomentStationTable supports closed models only. Per-class "
                "second moments of an open or mixed model are available from "
                "getMomentTable.")
        if np.any(Ssrv > 1):
            raise ValueError(
                "getMomentStationTable supports single-server stations only: "
                "the higher-moment recursion of the reference is stated for "
                "load-independent stations. Per-class second moments of a "
                "multiserver model are available from getMomentTable.")

        # The solver's method selects the algorithm: a Linearizer-family method
        # takes the approximate polynomial-time path, an exact-MVA method takes
        # the exact recursion, and every other method is differentiated
        # numerically off its own means.
        if _is_linearizer_method(method):
            mom = pfqn_sens_linearizer(D, Np_, Ztot)
        elif _is_exact_mva_method(method):
            mom = pfqn_sens_mom(D, Np_, Ztot)
        else:
            # A method with no hand-differentiated counterpart. The identity does
            # not care HOW the mean queue lengths were obtained, so the solver
            # itself is used as a mean-value oracle and differentiated
            # numerically. The moments inherit the accuracy of that method's
            # means.
            mom = _moments_by_finite_difference(self, sn, queue_nodes)

        nodenames = list(sn.nodenames)
        rows = []
        for ist, node in enumerate(queue_nodes):
            if np.all(D[ist, :] <= 0):
                continue    # no class visits this station
            m_i = float(mom.m[ist])
            var_i = float(mom.Var[ist])
            rows.append({
                'Station': str(nodenames[node]),
                'QLen': m_i,
                'QLenVar': var_i,
                'QLenSCV': (var_i / m_i ** 2) if m_i > 0 else float('nan'),
                'QLenM3': float(mom.M3[ist]),
                'QLenSkew': float(mom.Skew[ist]),
            })
        cols = ['Station']
        if 1 in order:
            cols.append('QLen')
        if 2 in order:
            cols += ['QLenVar', 'QLenSCV']
        if 3 in order:
            cols += ['QLenM3', 'QLenSkew']
        MomentStationTable = pd.DataFrame(rows, columns=cols)
        return MomentResult(MomentStationTable, mom)

    get_moment_station_table = getMomentStationTable

    def solveMeansForStruct(self, sn):
        """Mean queue lengths of a perturbed structure, under this solver's own
        method. Mirrors MATLAB's ``@NetworkSolver/solveMeansForStruct``.

        This is the mean-value oracle behind the numerical-derivative path of
        getMomentChainTable and getMomentStationTable. The moment identity
        Cov[n,n] = L dQ/dL does not care HOW the mean queue lengths were
        obtained, only that they are the means of a product-form model as a
        function of its demands. So rather than hand-differentiating each
        algorithm, the solver is re-run on a perturbed structure and
        differentiated numerically.

        Running THIS solver, rather than one chosen algorithm, is what makes the
        path general: it covers every method of every solver, including the
        normalizing-constant methods of SolverNC (comom, ca, le, mom, ...) and
        the summation methods of SolverMVA (sum, esum), none of which any
        hand-differentiated implementation reaches. Restricting the oracle to one
        analyzer would restrict the moments to that analyzer's methods for no
        mathematical reason.

        The perturbed ``sn`` is injected by copying the model and overwriting its
        cached structure, then constructing a fresh solver of this class with
        this solver's options. Every step is load-bearing:

        - ``model.copy()`` because Python objects are by-reference and numpy
          arrays alias, so writing ``_sn`` on the caller's model would corrupt
          every later solve off it;
        - ``_has_struct = True`` (MATLAB's ``hasStruct``) so ``get_struct()``
          does not regenerate the struct and discard the perturbation;
        - ``_rates_dirty = False`` because a solver's ``_extract_network_params``
          calls ``model.refresh_rates()`` when the flag is set, which would
          recompute ``rates`` from the model's distributions and discard the
          perturbation just as surely. ``Network.copy()`` already leaves it
          False; it is pinned here because the failure mode is SILENT -- the
          means come back unperturbed and every finite difference is exactly
          zero;
        - a FRESH solver because a solver caches its results (and its demands)
          at construction and would otherwise return the unperturbed answer.

        Returns the (nstations x nclasses) mean queue lengths.
        """
        import numpy as np
        model = self.model.copy()
        model._sn = sn
        model._has_struct = True
        model._rates_dirty = False
        solver = type(self)(model, self.options)
        return np.atleast_2d(np.asarray(solver.getAvgQLen(), dtype=float))

    solve_means_for_struct = solveMeansForStruct

    def getMomentChainTable(self, order=None):
        """Exact higher moments of the per-chain queue length.

        Returns ``(MomentChainTable, mom)`` where MomentChainTable is a DataFrame
        with one row per (Station, Chain) giving the moments of the queue length
        of that chain at that station, ``Q_(i,c) = sum_(r in chain c) n(i,r)``:
        QLen, QLenVar, QLenSCV.

        This is the chain-level analogue of getAvgChainTable, and it sits between
        the two other moment tables: getMomentTable is per class,
        getMomentStationTable is per station total, and this one is per chain,
        i.e. per group of classes that circulate together.

        ``order`` selects which moment orders to report. It is a SET: a scalar
        ``k`` is read as ``1:k``, "everything up to order k"; an explicit
        list/vector selects exactly those orders::

            1        the mean only:             QLen
            2        (default) mean and second moment: QLen, QLenVar, QLenSCV
            3        also adds QLenM3 and QLenSkew

        Unlike the per-class table, order 3 IS available here. All three tables
        are the same recursion under different groupings of the classes: the
        generating parameter scales the service times of a class subset ``T`` at
        a station, and the moments it produces are those of
        ``sum_(r in T) n(i,r)``. ``T = {r}`` gives getMomentTable, ``T = chain``
        gives this table, ``T = all classes`` gives getMomentStationTable. That is
        Theorem 1 of Akyildiz and Strelen; Strelen's own ``x_i`` is the last case.

        The ALGORITHM is chosen by the solver's method, set at construction, not
        by an argument here; see getMomentStationTable. A Linearizer-family
        method approximates the per-station totals only, so it cannot express a
        per-chain grouping and is rejected here unless every class already sits
        in one chain, in which case the chain IS the station total.

        Restricted to closed, single-server models, which is the scope of
        pfqn_sens_mom.

        ``mom`` is the underlying pfqn_sens_mom struct. Its ``.Cov`` is
        (M x C x M x C) and carries the cross-chain and cross-station
        covariances this table does not show.

        Reference: I. F. Akyildiz and J. C. Strelen, "Moment Analysis for
        Load-Dependent Mixed Product Form Queueing Networks", IEEE Trans.
        Communications 39(6):828-832, 1991, Theorem 1; J. C. Strelen, "Moment
        Analysis for Closed Queuing Networks and its Linearizer", Performance
        Evaluation 11:127-142, 1990, equation (3.2).

        See also: getMomentTable, getMomentStationTable, getAvgChainTable.
        """
        import numpy as np
        import pandas as pd
        from ..api.sn.transforms import sn_get_product_form_params
        from ..api.pfqn.sens_mom import pfqn_sens_mom
        from ..api.pfqn.sens_linearizer import pfqn_sens_linearizer
        from ..api.sn.network_struct import NodeType
        from ..api.sn.predicates import sn_has_product_form

        if order is None:
            order = 2
        order = _validate_moment_order(order, 3)
        # The algorithm is a property of the solver, not of this call: it comes
        # from the method set at construction, e.g. SolverMVA(model,
        # method='lin'). Taking a per-call method argument here would have given
        # the same solver object two disagreeing methods.
        method = self.options.method

        sn = self.model.getStruct()
        R = int(sn.nclasses)
        N = np.asarray(sn.njobs, dtype=float).flatten()

        _, D, Np_, Z, _, Ssrv, _ = sn_get_product_form_params(sn)
        D = np.atleast_2d(np.asarray(D, dtype=float))
        Np_ = np.asarray(Np_, dtype=float).flatten()
        Ssrv = np.asarray(Ssrv, dtype=float).flatten()
        queue_nodes = [i for i, nt in enumerate(sn.nodetype)
                       if nt == NodeType.QUEUE]
        Mq = len(queue_nodes)
        Ztot = np.atleast_2d(np.asarray(Z, dtype=float)).sum(axis=0)

        # See getMomentStationTable: the moment identity Cov = L dQ/dL is a
        # theorem about the product form, so outside it L dQ/dL is not a
        # covariance and no correct value exists to return.
        if not sn_has_product_form(sn):
            raise _not_product_form_error('getMomentChainTable')
        if np.any(np.isinf(N)):
            raise ValueError(
                "getMomentChainTable supports closed models only. Per-class "
                "second moments of an open or mixed model are available from "
                "getMomentTable.")
        if np.any(Ssrv > 1):
            raise ValueError(
                "getMomentChainTable supports single-server stations only: the "
                "higher-moment recursion of the reference is stated for "
                "load-independent stations.")

        # the chain of each class; sn.chains is (nchains x nclasses)
        chains = np.atleast_2d(np.asarray(sn.chains))
        classnames = list(sn.classnames)
        groups = np.zeros(R, dtype=int)
        for r in range(R):
            c = np.nonzero(chains[:, r])[0]
            if c.size == 0:
                raise ValueError("class %s belongs to no chain"
                                 % str(classnames[r]))
            groups[r] = int(c[0]) + 1      # 1-based, as pfqn_sens_mom expects
        # pfqn_sens_mom requires the group labels to be consecutive from 1, so
        # drop any chain that holds no class rather than leaving a hole in the
        # numbering
        used, compact = np.unique(groups, return_inverse=True)
        groups = compact + 1
        Cg = len(used)

        # See getMomentStationTable: the solver's method selects the algorithm.
        # The Linearizer approximates the per-station totals only, so it cannot
        # express a per-chain grouping unless every class already sits in one
        # chain, in which case the chain IS the station total.
        if _is_linearizer_method(method):
            if Cg > 1:
                raise ValueError(
                    "the solver method '%s' approximates the per-station "
                    "totals, so it cannot produce a per-chain grouping of %d "
                    "chains. Use an exact method, or getMomentStationTable."
                    % (method, Cg))
            mom = pfqn_sens_linearizer(D, Np_, Ztot)
        elif _is_exact_mva_method(method):
            mom = pfqn_sens_mom(D, Np_, Ztot, np.ones(Mq), groups)
        else:
            # See getMomentStationTable: the solver's own method supplies the
            # means and the derivatives are taken numerically. Here the parameter
            # scales the demands of one CHAIN's classes at one station, which is
            # the class subset T of Akyildiz-Strelen Theorem 1, so the moments it
            # generates are those of that chain's queue length.
            mom = _chain_moments_by_finite_difference(self, sn, queue_nodes,
                                                      groups, Cg)

        # a single group collapses the group axis in pfqn_sens_mom, and
        # pfqn_sens_linearizer is per-station only; reshape so (station, chain)
        # indexing is uniform
        m_g = np.asarray(mom.m, dtype=float).reshape(Mq, Cg)
        var_g = np.asarray(mom.Var, dtype=float).reshape(Mq, Cg)
        m3_g = np.asarray(mom.M3, dtype=float).reshape(Mq, Cg)
        skew_g = np.asarray(mom.Skew, dtype=float).reshape(Mq, Cg)

        nodenames = list(sn.nodenames)
        rows = []
        for ist, node in enumerate(queue_nodes):
            for g in range(Cg):
                classes_of = np.nonzero(groups == g + 1)[0]
                if np.all(D[ist, classes_of] <= 0):
                    continue    # no class of this chain visits this station
                m_i = float(m_g[ist, g])
                var_i = float(var_g[ist, g])
                rows.append({
                    'Station': str(nodenames[node]),
                    'Chain': 'Chain%d' % (int(used[g]),),
                    'QLen': m_i,
                    'QLenVar': var_i,
                    'QLenSCV': (var_i / m_i ** 2) if m_i > 0 else float('nan'),
                    'QLenM3': float(m3_g[ist, g]),
                    'QLenSkew': float(skew_g[ist, g]),
                })

        cols = ['Station', 'Chain']
        if 1 in order:
            cols.append('QLen')
        if 2 in order:
            cols += ['QLenVar', 'QLenSCV']
        if 3 in order:
            cols += ['QLenM3', 'QLenSkew']
        MomentChainTable = pd.DataFrame(rows, columns=cols)
        return MomentResult(MomentChainTable, mom)

    get_moment_chain_table = getMomentChainTable
    def _make_sys_table(self, CN, XN):
        """Build the chain-level system table (Chain, JobClasses, SysRespT,
        SysTput) shared across solvers, matching the MATLAB/JAR layout.

        Args:
            CN: per-chain system response times
            XN: per-chain system throughputs
        """
        import pandas as pd
        from ..indexed_table import IndexedTable
        sn = self.model.getStruct()
        classnames = list(getattr(sn, 'classnames', []) or [])
        inchain = getattr(sn, 'inchain', {}) or {}
        nchains = len(CN)
        chain_col = [f'Chain{c + 1}' for c in range(nchains)]
        jc_col = []
        for c in range(nchains):
            if c in inchain:
                idx = [int(k) for k in list(inchain[c].flatten())]
                names = [classnames[k] if k < len(classnames) else f'Class{k + 1}' for k in idx]
                jc_col.append('(' + ' '.join(names) + ')')
            else:
                jc_col.append('')
        df = pd.DataFrame({
            'Chain': chain_col,
            'JobClasses': jc_col,
            'SysRespT': np.asarray(CN, dtype=float).ravel(),
            'SysTput': np.asarray(XN, dtype=float).ravel(),
        })
        result = IndexedTable(df, copy=False)
        if not self._table_silent:
            print(result)
        return result

    @staticmethod
    def _forkJoinSyncDelay(sn, RN, njobs, nchains):
        """Fork-join step of MATLAB @NetworkSolver/getAvgSys.m, applied IN PLACE to a local RN.

        RN(join,:) is zeroed (the Join holds no service). Then, for each fork-join
        section and each OPEN chain, the join gets the expected maximum of the
        fork-to-join path times (inclusion-exclusion d0) and the branch stations
        are zeroed, so CNclass crosses the section once instead of summing its
        parallel branches. Closed chains skip the walk: their cycle time comes
        from Little's law. Mirrors the JAR NetworkSolver.forkJoinPaths and the
        C++ chain_detail::paths_cs (node-major sn.rtnodes, cycle refused,
        nested fork collapsed first).
        """
        import numpy as np

        def _name(nt):
            return getattr(nt, 'name', str(nt)).upper()

        nodetype = [_name(nt) for nt in sn.nodetype]
        if 'JOIN' not in nodetype:
            return
        n2s = np.asarray(sn.nodeToStation).flatten()

        def _st(node):
            v = n2s[node]
            return -1 if np.isnan(v) else int(v)

        for node, nt in enumerate(nodetype):
            if nt == 'JOIN' and _st(node) >= 0:
                RN[_st(node), :] = 0.0
        if 'FORK' not in nodetype or getattr(sn, 'fj', None) is None:
            return
        fj = np.asarray(sn.fj)
        if fj.size == 0:
            return
        P = np.asarray(sn.rtnodes)
        K = sn.nclasses
        nnodes = len(nodetype)

        def _exp_max_mean(times):
            # A zero-time path is a degenerate exponential at 0 and never the maximum, so it drops out, as in
            # MATLAB where its rate 1/0 = Inf makes every subset holding it contribute 0. This is what an
            # enclosing section leaves behind once it has absorbed and zeroed a nested one.
            for ri in times:
                if not ri >= 0.0:
                    raise LineNumericalError(
                        f"getAvgSys: a path from the fork to the join has a negative or undefined total response "
                        f"time ({ri}), so its exponential rate is not defined",
                        error_id='LINE:numerical:Degenerate')
            times = [ri for ri in times if ri > 0.0]
            n = len(times)
            if n == 0:
                return 0.0
            if n > 20:
                raise LineUnsupportedError(
                    f"getAvgSys: the fork-join section has {n} parallel paths, and the synchronization delay is "
                    "an inclusion-exclusion sum of 2^n alternating terms; past 20 paths that sum has lost every "
                    "significant digit to cancellation, so it is refused rather than reported",
                    error_id='LINE:unsupported:Fork')
            lam = [1.0 / ri for ri in times]
            d0 = 0.0
            for mask in range(1, 1 << n):
                rate = 0.0
                bits = 0
                for i in range(n):
                    if mask & (1 << i):
                        rate += lam[i]
                        bits += 1
                d0 += (1.0 / rate) if bits % 2 == 1 else -(1.0 / rate)
            return d0

        def _paths(cur, stop, cls, elapsed, acc, on_path, times, stations):
            if cur == stop:
                times.append(elapsed)
                stations.extend(acc)
                return
            if (cur, cls) in on_path:
                raise LineUnsupportedError(
                    f"getAvgSys: the fork-join section of node '{sn.nodenames[cur]}' contains a routing cycle, so "
                    "the set of paths from the fork to the join is infinite and the synchronization delay has no "
                    "inclusion-exclusion form",
                    error_id='LINE:unsupported:Fork')
            on_path.append((cur, cls))
            here = 0.0
            cur_acc = list(acc)
            ist = _st(cur)
            if ist >= 0:
                here = RN[ist, cls]
                cur_acc.append(ist)
            row = cur * K + cls
            for nxt in range(nnodes):
                for s in range(K):
                    if P[row, nxt * K + s] == 0:
                        continue
                    hop = nxt
                    if nodetype[nxt] == 'FORK':
                        inner = np.flatnonzero(fj[nxt, :])
                        if inner.size > 0:
                            inner_join = int(inner[-1])
                            jst = _st(inner_join)
                            if jst >= 0 and RN[jst, s] == 0:
                                it, ist_list = [], []
                                _paths(nxt, inner_join, s, 0.0, [], [], it, ist_list)
                                RN[jst, s] = _exp_max_mean(it)
                                for q in ist_list:
                                    RN[q, s] = 0.0
                            hop = inner_join
                    _paths(hop, stop, s, elapsed + here, cur_acc, on_path, times, stations)
            on_path.pop()

        chains = np.atleast_2d(np.asarray(sn.chains))
        for f in range(nnodes):
            if nodetype[f] != 'FORK':
                continue
            for join in np.flatnonzero(fj[f, :]):
                join = int(join)
                jst = _st(join)
                if jst < 0:
                    continue
                for c in range(nchains):
                    if c not in sn.inchain:
                        continue
                    nJobsChain = sum(njobs[k] for k in range(K) if chains[c, k] > 0)
                    if not np.isinf(nJobsChain):
                        continue
                    for r in np.asarray(sn.inchain[c]).flatten().astype(int):
                        if RN[jst, r] != 0:
                            continue
                        times, stations = [], []
                        _paths(f, join, int(r), 0.0, [], [], times, stations)
                        if not times:
                            continue
                        RN[jst, r] = _exp_max_mean(times)
                        for q in stations:
                            RN[q, r] = 0.0

    def _computeChainMetrics(self):
        """Compute chain-level response times and throughputs (CNchain, XNchain).

        Faithful port of MATLAB @NetworkSolver/getAvgSys.m (non fork-join path):
          1. CNclass: per-class residence time, visit-normalised to the reference
             station (source slot skipped for open classes).
          2. alpha: per-(station,class) weighting by completing-class visits.
          3. XNchain: carried system throughput = flow of completing classes
             routed back into the chain reference station (sum of rt*TN), NOT the
             offered/source rate.
          4. CNchain: open chains use sum(alpha*CNclass); closed chains apply
             Little's law nJobsChain/XNchain.

        Needs the station matrices R (response) and T (throughput) plus an sn
        carrying rt/visits/inchain/refstat. It is read through the shape-agnostic
        accessors rather than self._result.R/.T so that EVERY solver can use it:
        the result store is a dict in SolverMVA, an object in SolverNC and
        SolverCTMC, and self.result rather than self._result in SolverFLD and the
        AvgResultsMixin solvers. Sharing one chain computation is the whole point
        -- a solver that assembles the pair itself is a solver that can disagree
        with MATLAB @NetworkSolver/getAvgSys.m about the same solve.
        """
        import numpy as np
        if self._resultStore() is None:
            self.runAnalyzer()
        sn = self._snStore()
        if sn is None:
            sn = self.model.getStruct(True)
            self._sn = sn

        RN = self._avgStationClass('R')  # Station response times (M x K)
        # A LOCAL copy: the fork-join step below rewrites it, and the station table must not change
        RN = None if RN is None else np.array(RN, dtype=float, copy=True)
        TN = self._avgStationClass('T')  # Station throughputs (M x K)
        njobs = np.asarray(sn.njobs).flatten()
        nstations = sn.nstations
        nclasses = sn.nclasses
        nchains = sn.nchains if hasattr(sn, 'nchains') and sn.nchains > 0 else 1
        if RN is not None and RN.size > 0:
            self._forkJoinSyncDelay(sn, RN, njobs, nchains)

        completes = np.ones(nclasses, dtype=bool)
        classes = self.model.get_classes()
        for r in range(nclasses):
            if r < len(classes):
                completes[r] = classes[r].completes

        def _stf(i):
            return int(sn.stationToStateful[i]) if hasattr(sn, 'stationToStateful') else i

        # CNclass: visit-normalised per-class residence time
        CNclass = np.zeros(nclasses)
        for c in range(nchains):
            if c not in sn.inchain:
                continue
            inchain = sn.inchain[c].flatten().astype(int)
            for r in inchain:
                if r >= nclasses:
                    continue
                CNclass[r] = 0.0
                if RN is not None and np.asarray(RN).size > 0 and c in sn.visits and sn.visits[c] is not None:
                    refstat = int(sn.refstat[r]) if hasattr(sn, 'refstat') else 0
                    visits_c = sn.visits[c]
                    for i in range(nstations):
                        if np.isinf(njobs[r]) and i == refstat:
                            continue
                        si, sref = _stf(i), _stf(refstat)
                        if si < visits_c.shape[0] and r < visits_c.shape[1]:
                            visit_ref = visits_c[sref, r] if sref < visits_c.shape[0] else 1.0
                            if visit_ref > 0:
                                CNclass[r] += visits_c[si, r] * RN[i, r] / visit_ref

        # alpha: per-(station,class) completing-class visit weights, each class
        # normalized at its own reference station
        alpha = np.zeros((nstations, nclasses))
        for c in range(nchains):
            if c not in sn.inchain:
                continue
            inchain = sn.inchain[c].flatten().astype(int)
            completingclasses = [k for k in inchain if k < nclasses and completes[k]]
            if c not in sn.visits or sn.visits[c] is None:
                continue
            visits_c = sn.visits[c]
            for i in range(nstations):
                for k in inchain:
                    if k >= nclasses:
                        continue
                    refstat = int(sn.refstat[k]) if hasattr(sn, 'refstat') else 0
                    si, sref = _stf(i), _stf(refstat)
                    sum_visits = 0.0
                    for idx in completingclasses:
                        if sref < visits_c.shape[0] and idx < visits_c.shape[1]:
                            sum_visits += visits_c[sref, idx]
                    if sum_visits > 0 and si < visits_c.shape[0] and k < visits_c.shape[1]:
                        alpha[i, k] += visits_c[si, k] / sum_visits
        alpha[~np.isfinite(alpha)] = 0.0

        CNchain = np.zeros(nchains)
        XNchain = np.zeros(nchains)
        # classes in a chain may each name their own reference station; chain-level
        # throughput and cycle time are read at the chain anchor
        from ..api.sn.refstat_chain import sn_get_refstat_chain
        refstatchain = sn_get_refstat_chain(sn)
        # sn.rt is indexed by stateful node: absorb the non-station ones (e.g. a Cache)
        # so that rows and columns below are station indexed like TN (MATLAB sn_rt_stations)
        rtst = None
        if hasattr(sn, 'rt') and sn.rt is not None:
            from ..api.sn.transforms import sn_rt_stations
            rtst = sn_rt_stations(sn)[0]
        for c in range(nchains):
            if c not in sn.inchain:
                continue
            inchain = sn.inchain[c].flatten().astype(int)
            completingclasses = [k for k in inchain if k < nclasses and completes[k]]

            if TN is not None and np.asarray(TN).size > 0:
                # the chain system throughput is read at the chain anchor, which classes
                # in the chain need not individually share
                ref = int(refstatchain[c])
                for i in range(nstations):
                    for r in completingclasses:
                        if r >= nclasses or np.isnan(TN[i, r]):
                            continue
                        if rtst is not None:
                            for s in inchain:
                                if s >= nclasses:
                                    continue
                                rt_src = i * nclasses + r
                                rt_dst = ref * nclasses + s
                                if rt_src < rtst.shape[0] and rt_dst < rtst.shape[1]:
                                    XNchain[c] += rtst[rt_src, rt_dst] * TN[i, r]
                        elif i == ref:
                            XNchain[c] += TN[i, r]

            nJobsChain = sum(njobs[k] for k in inchain if k < nclasses)
            if np.isinf(nJobsChain):
                refstat = int(refstatchain[c])
                sumfinite = 0.0
                for k in inchain:
                    if k >= nclasses:
                        continue
                    val = alpha[refstat, k] * CNclass[k]
                    if np.isfinite(val):
                        sumfinite += val
                CNchain[c] = sumfinite
            else:
                CNchain[c] = nJobsChain / XNchain[c] if XNchain[c] > 0 else np.inf

        return CNchain, XNchain

    # ------------------------------------------------------------------
    # Chain aggregation, as MATLAB @NetworkSolver/getAvg*Chain.m. Every measure is summed over the classes of a
    # chain except the response time, which is weighted by the class-to-chain visit fractions alpha. A solver with
    # its own aggregation overrides these; the defaults give every NetworkSolver the full accessor set.
    # ------------------------------------------------------------------

    def _chainClassIndex(self, sn, c):
        inchain = getattr(sn, 'inchain', {}) or {}
        if c in inchain:
            return [int(k) for k in np.asarray(inchain[c]).flatten()]
        return [c]

    def _chainSum(self, X, sn):
        X = np.asarray(X, dtype=float)
        out = np.zeros((X.shape[0], sn.nchains))
        if X.size == 0:
            return out
        for c in range(sn.nchains):
            out[:, c] = np.sum(X[:, self._chainClassIndex(sn, c)], axis=1)
        return out

    def _chainAlpha(self, sn):
        from ..api.sn.demands import sn_get_demands_chain
        return np.asarray(sn_get_demands_chain(sn).alpha, dtype=float)

    def getAvgQLenChain(self):
        """Mean queue lengths per station and chain (nstations x nchains)."""
        return self._chainSum(self.getAvg()[0], self.model.getStruct())

    def getAvgUtilChain(self):
        """Utilizations per station and chain (nstations x nchains)."""
        return self._chainSum(self.getAvg()[1], self.model.getStruct())

    def getAvgRespTChain(self):
        """Response times per station and chain, weighted by the visit fractions alpha (nstations x nchains)."""
        sn = self.model.getStruct()
        RN = np.asarray(self.getAvg()[2], dtype=float)
        alpha = self._chainAlpha(sn)
        out = np.zeros((sn.nstations, sn.nchains))
        for c in range(sn.nchains):
            idx = self._chainClassIndex(sn, c)
            out[:, c] = np.sum(RN[:, idx] * alpha[:, idx], axis=1)
        return out

    def getAvgResidTChain(self):
        """Residence times per station and chain (nstations x nchains)."""
        return self._chainSum(self.getAvg()[5], self.model.getStruct())

    def getAvgArvRChain(self):
        """Arrival rates per station and chain (nstations x nchains)."""
        return self._chainSum(self.getAvg()[4], self.model.getStruct())

    def getAvgTputChain(self):
        """Throughputs per station and chain (nstations x nchains)."""
        return self._chainSum(self.getAvg()[3], self.model.getStruct())

    def getAvgChain(self):
        """Station-chain measures (QN, UN, RN, WN, AN, TN), as MATLAB @NetworkSolver/getAvgChain.m."""
        return (self.getAvgQLenChain(), self.getAvgUtilChain(), self.getAvgRespTChain(),
                self.getAvgResidTChain(), self.getAvgArvRChain(), self.getAvgTputChain())

    def getAvgNodeQLenChain(self):
        """Mean queue lengths per node and chain (nnodes x nchains)."""
        return self._chainSum(self.getAvgNode()[0], self.model.getStruct())

    def getAvgNodeUtilChain(self):
        """Utilizations per node and chain (nnodes x nchains)."""
        return self._chainSum(self.getAvgNode()[1], self.model.getStruct())

    def getAvgNodeRespTChain(self):
        """Response times per node and chain, alpha-weighted at the station nodes and zero elsewhere."""
        sn = self.model.getStruct()
        RNn = np.asarray(self.getAvgNode()[2], dtype=float)
        alpha = self._chainAlpha(sn)
        out = np.zeros((sn.nnodes, sn.nchains))
        n2s = np.asarray(sn.nodeToStation).flatten()
        for ind in range(sn.nnodes):
            ist = int(n2s[ind])
            if ist < 0 or np.isnan(n2s[ind]):
                continue
            for c in range(sn.nchains):
                idx = self._chainClassIndex(sn, c)
                out[ind, c] = float(np.dot(RNn[ind, idx], alpha[ist, idx]))
        return out

    def getAvgNodeResidTChain(self):
        """Residence times per node and chain, summed at the station nodes and zero elsewhere."""
        sn = self.model.getStruct()
        WNc = self._chainSum(self.getAvgNode()[3], sn)
        n2s = np.asarray(sn.nodeToStation, dtype=float).flatten()
        WNc[~((n2s >= 0) & np.isfinite(n2s)), :] = 0.0
        return WNc

    def getAvgNodeArvRChain(self):
        """Arrival rates per node and chain (nnodes x nchains)."""
        return self._chainSum(self.getAvgNode()[4], self.model.getStruct())

    def getAvgNodeTputChain(self):
        """Throughputs per node and chain (nnodes x nchains)."""
        return self._chainSum(self.getAvgNode()[5], self.model.getStruct())

    def getAvgNodeChain(self):
        """Node-chain measures (QN, UN, RN, WN, AN, TN), as MATLAB @NetworkSolver/getAvgNodeChain.m."""
        return (self.getAvgNodeQLenChain(), self.getAvgNodeUtilChain(), self.getAvgNodeRespTChain(),
                self.getAvgNodeResidTChain(), self.getAvgNodeArvRChain(), self.getAvgNodeTputChain())

    def _chainTable(self, measures, names, label):
        import pandas as pd
        from ..indexed_table import IndexedTable
        sn = self.model.getStruct()
        classnames = list(getattr(sn, 'classnames', []) or [])
        QN, UN, RN, WN, AN, TN = measures
        M = QN.shape[0]
        C = int(sn.nchains)
        chain_names = [f'Chain{c + 1}' for c in range(C)]
        jc_per_chain = [
            '(' + ' '.join(classnames[k] for k in self._chainClassIndex(sn, c)) + ')'
            for c in range(C)
        ]
        df = pd.DataFrame({
            label: [names[i] for i in range(M) for _ in range(C)],
            'Chain': chain_names * M,
            'JobClasses': jc_per_chain * M,
            'QLen': np.asarray(QN, dtype=float).ravel(),
            'Util': np.asarray(UN, dtype=float).ravel(),
            'RespT': np.asarray(RN, dtype=float).ravel(),
            'ResidT': np.asarray(WN, dtype=float).ravel(),
            'ArvR': np.asarray(AN, dtype=float).ravel(),
            'Tput': np.asarray(TN, dtype=float).ravel(),
        })
        result = IndexedTable(df, copy=False)
        if not self._table_silent:
            print(result)
        return result

    def getAvgChainTable(self):
        """Station-chain table, one row per (station, chain), as MATLAB @NetworkSolver/getAvgChainTable.m."""
        sn = self.model.getStruct()
        s2n = np.asarray(sn.stationToNode).flatten()
        names = [sn.nodenames[int(s2n[i])] for i in range(sn.nstations)]
        return self._chainTable(self.getAvgChain(), names, 'Station')

    def getAvgNodeChainTable(self):
        """Node-chain table, one row per (node, chain), as MATLAB @NetworkSolver/getAvgNodeChainTable.m."""
        sn = self.model.getStruct()
        return self._chainTable(self.getAvgNodeChain(), list(sn.nodenames), 'Node')

    def getAvgSys(self):
        """Chain system response times and throughputs (CN, XN), as MATLAB @NetworkSolver/getAvgSys.m."""
        return self._computeChainMetrics()

    def getAvgSysRespT(self):
        """Chain system response times."""
        return self.getAvgSys()[0]

    def getAvgSysTput(self):
        """Chain system throughputs."""
        return self.getAvgSys()[1]

    def getAvgSysTable(self):
        """System-level metrics table (one row per chain).

        Default implementation for solvers whose getAvgSys() returns
        per-class vectors: chains made of a single class map one-to-one onto
        the class metrics; for multi-class chains the chain throughput is the
        sum of the completing per-class throughputs and the chain response
        time is the throughput-weighted mean of the per-class values.
        Solvers with native chain-level getAvgSys() (e.g. NC) override this.
        """
        import numpy as np
        if type(self).getAvgSys is NetworkSolver.getAvgSys:
            # the inherited getAvgSys is already per chain
            return self._make_sys_table(*self.getAvgSys())
        R, T = self.getAvgSys()
        R = np.atleast_1d(np.asarray(R, dtype=float)).flatten()
        T = np.atleast_1d(np.asarray(T, dtype=float)).flatten()
        sn = self.model.getStruct()
        inchain = getattr(sn, 'inchain', {}) or {}
        nchains = int(getattr(sn, 'nchains', 0) or 0)
        if nchains <= 0 or len(inchain) < nchains:
            # No chain structure available: one chain per class
            return self._make_sys_table(R, T)
        CN = []
        XN = []
        for c in range(nchains):
            idx = [int(k) for k in list(inchain[c].flatten()) if int(k) < len(R)]
            Xc = float(np.nansum([T[k] for k in idx]))
            if len(idx) == 1:
                Cc = float(R[idx[0]])
            elif Xc > 0:
                Cc = float(np.nansum([R[k] * T[k] for k in idx]) / Xc)
            else:
                Cc = 0.0
            CN.append(Cc)
            XN.append(Xc)
        return self._make_sys_table(CN, XN)

    get_avg_sys_table = getAvgSysTable

    def _avg_metric_table(self, metric):
        """One metric's Station/JobClass/<metric> table, cut from getAvgTable row for row.

        Port of MATLAB @NetworkSolver/getAvg{QLen,Util,RespT,Tput}Table: the rows are
        the full table's rows, so a per-metric table never disagrees with getAvgTable.
        """
        import pandas as pd
        from ..indexed_table import IndexedTable
        table = self.getAvgTable()
        df = table.data if isinstance(table, IndexedTable) else table
        if df is None or not isinstance(df, pd.DataFrame):
            raise TypeError(f'{type(self).__name__}.getAvgTable returned {type(table).__name__}, not a DataFrame')
        if metric not in df.columns:
            raise KeyError(f'{type(self).__name__}.getAvgTable has no {metric} column')
        return df[['Station', 'JobClass', metric]].reset_index(drop=True)

    def getAvgQLenTable(self):
        """Average station queue lengths: the Station, JobClass and QLen columns of getAvgTable."""
        return self._avg_metric_table('QLen')

    def getAvgUtilTable(self):
        """Average station utilizations: the Station, JobClass and Util columns of getAvgTable."""
        return self._avg_metric_table('Util')

    def getAvgRespTTable(self):
        """Average station response times: the Station, JobClass and RespT columns of getAvgTable."""
        return self._avg_metric_table('RespT')

    def getAvgTputTable(self):
        """Average station throughputs: the Station, JobClass and Tput columns of getAvgTable."""
        return self._avg_metric_table('Tput')

    get_avg_qlen_table = getAvgQLenTable
    get_avg_util_table = getAvgUtilTable
    get_avg_respt_table = getAvgRespTTable
    get_avg_tput_table = getAvgTputTable

    # Table -> T shorthands and 4-letter aliases (MATLAB/JAR/wrapper-compatible)
    def avgT(self):
        """Short alias for getAvgTable."""
        return self.getAvgTable()

    def avgSysT(self):
        """Short alias for getAvgSysTable."""
        return self.getAvgSysTable()

    def avgNodeT(self):
        """Short alias for getAvgNodeTable."""
        return self.getAvgNodeTable()

    def avgChainT(self):
        """Short alias for getAvgChainTable."""
        return self.getAvgChainTable()

    def avgNodeChainT(self):
        """Short alias for getAvgNodeChainTable."""
        return self.getAvgNodeChainTable()

    # Table -> T shorthand aliases for the auxiliary result tables
    # (moment/sensitivity/cache/item/orbit/region), mirroring aT for
    # getAvgTable. The compact and get-prefixed spellings are assigned below.
    def momentT(self, *args, **kwargs):
        """Short alias for getMomentTable."""
        return self.getMomentTable(*args, **kwargs)

    def momentChainT(self, *args, **kwargs):
        """Short alias for getMomentChainTable."""
        return self.getMomentChainTable(*args, **kwargs)

    def momentStationT(self, *args, **kwargs):
        """Short alias for getMomentStationTable."""
        return self.getMomentStationTable(*args, **kwargs)

    def sensitivityT(self, *args, **kwargs):
        """Short alias for getSensitivityTable."""
        return self.getSensitivityTable(*args, **kwargs)

    def cacheAvgT(self, *args, **kwargs):
        """Short alias for getAvgCacheTable."""
        return self.getAvgCacheTable(*args, **kwargs)

    def itemAvgT(self, *args, **kwargs):
        """Short alias for getAvgItemTable."""
        return self.getAvgItemTable(*args, **kwargs)

    def orbitAvgT(self, *args, **kwargs):
        """Short alias for getAvgOrbitTable."""
        return self.getAvgOrbitTable(*args, **kwargs)

    def fjAvgT(self, *args, **kwargs):
        """Short alias for getAvgFJTable."""
        return self.getAvgFJTable(*args, **kwargs)

    def lossAvgT(self, *args, **kwargs):
        """Short alias for getAvgLossTable."""
        return self.getAvgLossTable(*args, **kwargs)

    def getAvgRegionLossTable(self):
        """Table of loss (drop) metrics per finite-capacity region and class,
        for regions that drop jobs (DROP rule). Each row reports the offered
        arrival rate (carried Tput plus drop rate), the carried throughput, the
        loss rate (region drop rate) and the loss ratio (LossRate / ArvR).

        Only regions with offered traffic are listed; empty for solvers that do
        not track region drops (only the LDES simulation populates the FCR drop
        rate DropRateNfcr).
        """
        import numpy as np
        import pandas as pd
        from ..indexed_table import IndexedTable
        self.getAvgTable()
        res = getattr(self, '_ldes_result', None) or getattr(self, '_result', None)

        def _get(name):
            if res is None:
                return None
            v = getattr(res, name, None) if not isinstance(res, dict) else res.get(name)
            return None if v is None else np.atleast_2d(np.asarray(v, dtype=float))

        TN = _get('TNfcr')
        DR = _get('DropRateNfcr')
        rows = []
        if TN is not None and DR is not None:
            sn = self._sn if hasattr(self, '_sn') else None
            classnames = (list(sn.classnames) if sn is not None
                          else ['Class%d' % (r + 1) for r in range(DR.shape[1])])
            for f in range(DR.shape[0]):
                for r in range(DR.shape[1]):
                    t = float(TN[f, r])
                    d = float(DR[f, r])
                    a = t + d
                    if not np.isfinite(a) or a <= 0:
                        continue
                    rows.append({
                        'Region': 'FCRegion%d' % (f + 1),
                        'JobClass': str(classnames[r]),
                        'ArvR': a,
                        'Tput': t,
                        'LossRate': d,
                        'LossRatio': d / a,
                    })
        df = pd.DataFrame(rows, columns=['Region', 'JobClass', 'ArvR', 'Tput',
                                         'LossRate', 'LossRatio'])
        return IndexedTable(df)

    get_avg_region_loss_table = getAvgRegionLossTable

    def regionLossAvgT(self, *args, **kwargs):
        """Short alias for getAvgRegionLossTable."""
        return self.getAvgRegionLossTable(*args, **kwargs)

    def regionAvgT(self, *args, **kwargs):
        """Short alias for getAvgRegionTable."""
        return self.getAvgRegionTable(*args, **kwargs)

    mT = momentT
    getMomentT = momentT
    mCT = momentChainT
    getMomentChainT = momentChainT
    mST = momentStationT
    getMomentStationT = momentStationT
    sT = sensitivityT
    getSensitivityT = sensitivityT
    aCaT = cacheAvgT
    getAvgCacheT = cacheAvgT
    aIT = itemAvgT
    getAvgItemT = itemAvgT
    aOT = orbitAvgT
    getAvgOrbitT = orbitAvgT
    aFJT = fjAvgT
    getAvgFJT = fjAvgT
    aLT = lossAvgT
    getAvgLossT = lossAvgT
    aRLT = regionLossAvgT
    getAvgRegionLossT = regionLossAvgT
    aRT = regionAvgT
    getAvgRegionT = regionAvgT

    def hasResults(self):
        """True if the solver has computed results."""
        return getattr(self, '_result', None) is not None

    def isSolved(self):
        """True if the solver has computed results (alias of hasResults)."""
        return self.hasResults()

    def getSolverType(self):
        """Get the solver type name (e.g. 'MVA' for SolverMVA)."""
        return self.__class__.__name__.replace('Solver', '')

    def reset(self):
        """Reset solver state and clear results."""
        self._clearResultStores()

    @classmethod
    def supportsModel(cls, model):
        """Check if this solver supports the given model type."""
        return True

    # ---- Method-aware feature gating (mirrors MATLAB NetworkSolver) ----
    # A solver declares capability per *method*: the coarse solver-level
    # getFeatureSet()/supports(model) is a union used for pre-checks, while
    # get_method_feature_set(method) yields the per-method envelope actually
    # gated at analysis time. Solvers whose methods do not diverge inherit the
    # base behavior transparently (get_method_feature_set returns None -> the
    # coarse supports(model) is used, preserving any structural checks).

    @staticmethod
    def checkBindingCapacity(model, solver_name):
        """(bool, reason) structural gate for finite station capacity (setCapacity)
        and finite per-class buffers (classCap), used by the product-form solvers
        (MVA, NC). A product-form solver has no representation of a finite buffer,
        so without this gate it silently returns the UNCONSTRAINED answer (e.g.
        QLen=4 instead of the M/M/1/2 value 0.8525). There is no registry feature
        name for plain capacity, hence the structural test. Port of MATLAB
        NetworkSolver.checkBindingCapacity.

        Reads the node-level capacity/class_capacity set by the user, NOT
        sn.cap/sn.classcap: _refresh_capacity derives a FINITE sn.classcap (= the
        chain population) for every closed model, so an sn-level test would reject
        every closed model.

        Only a capacity that can actually BIND is rejected. A closed model whose
        station capacity is at least the total population can never block a job,
        so the declaration is a no-op and the product-form answer stays exact (a
        common idiom: setCapacity(N) on a station of an N-job closed model). njobs
        is Inf for an open class, so any finite capacity reachable by an open
        class binds.

        Cache models are exempt: the Cache node sets class_capacity=1 on the
        retrieval queues it builds, and MVA/NC solve those through their dedicated
        cache/retrieval analyzers rather than as a buffer constraint.

        THE TEST ITSELF IS Network.find_binding_capacity, one predicate with two
        callers: this gate, which words the refusal, and get_used_lang_features,
        which marks the registry name 'FiniteCapacity' on the same answer, so a
        solver method that does not declare the name is refused by the feature
        set on exactly the models this gate refuses.
        """
        if not hasattr(model, 'getStruct') or not hasattr(model, 'find_binding_capacity'):
            return True, ''
        binds, node, cap, r, is_open = model.find_binding_capacity()
        if not binds:
            return True, ''
        if r < 0:
            return False, ("Finite station capacity (setCapacity=%g) at station '%s' is not "
                           "supported by %s. %s"
                           % (cap, node.getName(), solver_name,
                              _capacity_fallback_advice(is_open)))
        return False, ("Finite per-class capacity (classCap=%g for class %d) at "
                       "station '%s' is not supported by %s. %s"
                       % (cap, r + 1, node.getName(), solver_name,
                          _capacity_fallback_advice(is_open)))

    check_binding_capacity = checkBindingCapacity

    def resolveMethod(self, options):
        """Resolve the concrete method that will run. Base behavior is a no-op
        (returns options.method). Solvers that perform feature-driven selection
        for options.method='default' override this (typically via selectMethod)."""
        return getattr(options, 'method', 'default')

    def getMethodFeatureSet(self, method):
        """Per-method feature set as a set of feature-name strings, or None to
        signal 'this solver does not diverge per method' (the gate then uses the
        solver's own supports(model)). Divergent solvers override this."""
        return None

    def unsupported_refusal_id(self, method, reason):
        """The id the feature gate throws when the model is refused for METHOD
        (MATLAB/JAR unsupportedRefusalId); base rule :func:`feature_refusal_id`."""
        return feature_refusal_id(reason)

    def supportsModelMethod(self, method):
        """Fine, method-aware gate. Returns (bool, reason). Base behavior derives
        the answer from getMethodFeatureSet(method); when that is None, the
        solver's coarse supports(model) is used (reason left empty). Solvers with
        non-feature-set structural per-method rules override this."""
        feat_names = self.getMethodFeatureSet(method)
        if feat_names is None:
            model = getattr(self, 'model', None)
            ok = bool(type(self).supports(model)) if model is not None else True
            reason = ''
            # The coarse verdict stands; the solver's own feature set names WHICH
            # feature it refused, so the caller is not told only "unsupported".
            getfs = getattr(type(self), 'getFeatureSet', None)
            if not ok and getfs is not None and hasattr(model, 'get_used_lang_features'):
                fs = SolverFeatureSet()
                fs.set_true(list(getfs()))
                _, reason = SolverFeatureSet.supports_with_reason(fs, model.get_used_lang_features())
            return ok, reason
        model = getattr(self, 'model', None)
        if model is None:
            return True, ''
        if hasattr(model, 'get_used_lang_features'):
            feat_used = model.get_used_lang_features()
        elif hasattr(model, 'getUsedLangFeatures'):
            feat_used = model.getUsedLangFeatures()
        else:
            return True, ''
        feat_supported = SolverFeatureSet()
        feat_supported.set_true(list(feat_names))
        return SolverFeatureSet.supports_with_reason(feat_supported, feat_used)

    def selectMethod(self, preference_list):
        """Feature-driven selection: first method in preference_list whose
        per-method feature set covers the model; falls back to the last entry."""
        method = preference_list[-1]
        for cand in preference_list:
            ok, _ = self.supportsModelMethod(cand)
            if ok:
                return cand
        return method

    def unsupportedMethodReason(self, method):
        """A BY-NAME explanation for a method this solver does not implement,
        or '' when it has none.

        It answers about the NAME and not about the model, which is what makes
        it safe to call from :meth:`runAnalyzerChecks`: that gate runs before
        the struct is necessarily usable, so an override must not reach for the
        struct or for anything else that depends on the model. A reason that
        depends on the model belongs in :meth:`supportsModelMethod`, which runs
        later and is allowed to.

        The case this exists for is a method that MOVED. Dropping the name from
        ``listValidMethods`` is what makes the solver refuse it, and it is also
        what loses the forwarding address, so the two have to be declared
        together. C++ has always ordered the two this way -- ``check_method``
        calls ``rcat_moved_to_ag`` BEFORE its unlisted-method throw -- and this
        is the python counterpart of that helper.
        """
        return ''

    def runAnalyzerChecks(self, options):
        """Single, method-aware feature gate shared by every solver. Resolves the
        concrete method (default may map to a specific method), validates the
        method name, then gates the model against that method's feature set."""
        if not getattr(self, 'enableChecks', True):
            return
        method = self.resolveMethod(options)
        req = getattr(options, 'method', 'default')
        try:
            valid = list(self.listValidMethods())
        except AttributeError:  # solver declares no method list
            valid = None
        if valid is not None and req not in valid and req != 'default':
            # A solver that can SAY something about the name says it instead.
            # This gate sits above every dispatcher, so without the ask it
            # silently outranks them: SolverMAM's "the inap method moved to
            # SolverAG" would reach a caller only by the accident of its own
            # runAnalyzer firing first, and any other solver's forwarding
            # address would not reach one at all.
            moved = self.unsupportedMethodReason(req)
            if moved:
                raise LineUnsupportedError(moved, error_id='LINE:unsupported:Method')
            # a registered name dropped for THIS model is not an unknown name: say why it does not apply
            from . import method_registry
            try:
                registered = req in method_registry.methods(type(self).__name__)
            except KeyError:
                registered = False
            if registered:
                ok, reason = self.supportsModelMethod(req)
                why = reason if (not ok and reason) else 'listValidMethods() names the methods that do.'
                raise LineUnsupportedError("The '%s' method does not apply to this model. %s" % (req, why),
                                           error_id='LINE:unsupported:Method')
            raise LineUnsupportedError("The '%s' method is unsupported by this solver." % req,
                                       error_id='LINE:unsupported:Method')
        ok, reason = self.supportsModelMethod(method)
        if not ok:
            if method == req:
                raise make_line_error('This model contains features not supported by the solver. %s' % reason,
                                      self.unsupported_refusal_id(method, reason))
            raise make_line_error("This model contains features not supported by the solver's '%s' method. %s"
                                  % (method, reason), self.unsupported_refusal_id(method, reason))

    def supportsResolvedMethod(self, options):
        """The gate as the run asks it: resolve the method first, then
        supportsModelMethod of the RESOLVED name. Returns (ok, reason, method).
        MATLAB NetworkSolver.supportsResolvedMethod; findSolver reports through it."""
        method = self.resolveMethod(options)
        answer = self.supportsModelMethod(method)
        if isinstance(answer, tuple):
            return bool(answer[0]), (answer[1] or ''), method
        return bool(answer), '', method

    # snake_case aliases
    supports_resolved_method = supportsResolvedMethod
    resolve_method = resolveMethod
    get_method_feature_set = getMethodFeatureSet
    supports_model_method = supportsModelMethod
    select_method = selectMethod
    run_analyzer_checks = runAnalyzerChecks

    has_results = hasResults
    is_solved = isSolved
    solver_type = getSolverType

    def initFromSolver(self, init_solver):
        """Warm-start the solver from the steady-state solution of an
        auxiliary solver.

        The auxiliary solver's steady-state distribution decides an integer
        job placement (see warmstart.warm_start_placement): with SolverCTMC
        the mode of the exact aggregate stationary distribution, with any
        other solver the rounded mean queue lengths conserving each
        closed-class population. The placement is applied as the model initial
        state via initFromMarginal, which the state-driven solvers honor:
        SolverFLD starts the ODE integration from it, SolverSSA starts the
        simulated trajectory from it, and SolverJMT preloads the stations
        with it. Note that this modifies the initial state of the model
        object shared with any other solver instance.

        Args:
            init_solver: auxiliary solver used to compute the steady-state
                distribution (e.g. SolverCTMC or SolverMVA on the same model)

        Returns:
            self, for chaining
        """
        from .warmstart import warm_start_placement

        model = getattr(self, 'model', None)
        if model is None:
            model = getattr(self, 'network', None)
        if model is None or not hasattr(model, 'initFromMarginal'):
            raise LineInputError(
                'initFromSolver requires a Network model instance with initFromMarginal', error_id='LINE:input:Argument')

        sn = model.getStruct()
        placement = warm_start_placement(init_solver, sn)
        model.initFromMarginal(placement)

        # Re-sync any struct cached at construction time: initFromMarginal
        # resets the model struct, so a stale snapshot would miss the newly
        # assigned initial state.
        refreshed = model.getStruct()
        if hasattr(self, '_sn'):
            self._sn = refreshed
        if hasattr(self, 'sn'):
            self.sn = refreshed
        return self

    init_from_solver = initFromSolver

    def getQLen(self):
        """Get average queue lengths (alias for getAvgQLen)."""
        return self.getAvgQLen()

    def getUtil(self):
        """Get utilizations (alias for getAvgUtil)."""
        return self.getAvgUtil()

    def getRespT(self):
        """Get average response times (alias for getAvgRespT)."""
        return self.getAvgRespT()

    def getResidT(self):
        """Get average residence times (alias for getAvgResidT)."""
        return self.getAvgResidT()

    def getTput(self):
        """Get average throughputs (alias for getAvgTput), so (M, K).

        It is an ALIAS and nothing else. SolverFLD and AvgResultsMixin each used
        to override it with a reduction of their own -- mean(TN, axis=0) and
        TN.flatten() -- so one name meant three shapes and two of them were not
        throughputs: the mean over stations counts the Source row and every
        station a class never visits, and agreed with the real value only on a
        closed cycle, where every station carries the same X. A per-class system
        throughput is getAvgSysTput; the per station-class one is this.
        """
        return self.getAvgTput()

    def getWaitT(self):
        """Get average waiting times (alias for getAvgWaitT)."""
        return self.getAvgWaitT()

    def _response_quantiles(self, i, r, mean, probabilities):
        """Per-visit inverse CDF: service law at a delay, exponential fit elsewhere."""
        from ..lang.nodes import Delay
        from ..distributions import Det, Exp, Prior
        probabilities = np.asarray(probabilities, dtype=float)
        model = self.model
        if hasattr(model, 'get_stations'):
            station = model.get_stations()[i]
            if isinstance(station, Delay):
                law = station.get_service(model.get_classes()[r])
                if not np.isclose(law.getMean(), mean, rtol=1e-8, atol=0):
                    return -mean * np.log1p(-probabilities), 'exponential-fit'
                if isinstance(law, Det):
                    return np.full_like(probabilities, law.getMean()), 'service-law'
                if isinstance(law, Exp):
                    return -law.getMean() * np.log1p(-probabilities), 'service-law'
                return np.array([Prior.quantile(law, p) for p in probabilities]), 'service-law'
        return -mean * np.log1p(-probabilities), 'exponential-fit'

    def getCdfRespT(self, R=None):
        """Per-station [probability, time] quantiles, with the declared law at delays."""
        _, _, Rm, _, _, _ = self.getAvg()
        if R is None:
            R = Rm
        if R is None or getattr(R, 'size', 0) == 0:
            return []
        nstations, nclasses = R.shape
        RD = ResponseTimeCurves(nstations, nclasses)
        for i in range(nstations):
            for r in range(nclasses):
                mean_resp_t = R[i, r]
                if not np.isfinite(mean_resp_t) or mean_resp_t <= 0:
                    continue
                quantiles = np.linspace(0.001, 0.999, 100)
                times, RD.methods[i][r] = self._response_quantiles(i, r, mean_resp_t, quantiles)
                RD[i][r] = np.column_stack([quantiles, times])
        return RD

    def getTranCdfRespT(self, *args, **kwargs):
        """Not supported by this solver, as in the reference base class."""
        raise LineUnsupportedError(
            f"getTranCdfRespT is not supported by {type(self).__name__}", error_id='LINE:unsupported:Analysis')

    def getCdfPassT(self, *args, **kwargs):
        """Not supported by this solver, as in the reference base class."""
        raise LineUnsupportedError(
            f"getCdfPassT is not supported by {type(self).__name__}", error_id='LINE:unsupported:Analysis')

    def getTranCdfPassT(self, *args, **kwargs):
        """Not supported by this solver, as in the reference base class."""
        raise LineUnsupportedError(
            f"getTranCdfPassT is not supported by {type(self).__name__}", error_id='LINE:unsupported:Analysis')

    def getSjrnT(self, *args, **kwargs):
        """System sojourn-time distribution: alias of getCdfRespT (matching the
        JAR/wrapper API)."""
        return self.getCdfRespT(*args, **kwargs)

    sjrn_t = getSjrnT

    def getDistribRespT(self, *args, **kwargs):
        """Response time distributions (same data as getCdfRespT)."""
        return self.getCdfRespT(*args, **kwargs)

    getDistribRespTChain = getDistribRespT
    getDistribRespTNode = getDistribRespT
    getDistribRespTNodeChain = getDistribRespT
    distrib_respt = getDistribRespT
    distrib_respt_chain = getDistribRespT
    distrib_respt_node = getDistribRespT
    distrib_respt_node_chain = getDistribRespT

    def getCacheAvgT(self):
        """Cache metrics table: alias of getAvgCacheTable (JAR-compatible name)."""
        return self.getAvgCacheTable()

    def getItemAvgT(self):
        """Cache item metrics table: alias of getAvgItemTable (JAR-compatible name)."""
        return self.getAvgItemTable()

    cache_avg_t = getCacheAvgT
    item_avg_t = getItemAvgT

    def getAvgRegionTable(self):
        """Per-region finite capacity region (FCR) metrics table.

        One row per region per class with QLen, RespT, ResidT, ArvR, Tput and
        the FCR-specific Weight and MemOcc columns. Populated by solvers whose
        results carry FCR matrices (LDES); empty otherwise, matching the
        wrapper behavior.
        """
        import numpy as np
        import pandas as pd
        self.getAvgTable()
        res = getattr(self, '_ldes_result', None) or getattr(self, '_result', None)
        cols = ['Region', 'JobClass', 'QLen', 'RespT', 'ResidT', 'ArvR', 'Tput',
                'Weight', 'MemOcc']
        rows = []
        QN = getattr(res, 'QNfcr', None) if res is not None else None
        if QN is None and isinstance(res, dict):
            QN = res.get('QNfcr')
        if QN is not None:
            def _get(name):
                v = getattr(res, name, None) if not isinstance(res, dict) else res.get(name)
                return None if v is None else np.asarray(v)
            QN = np.asarray(QN)
            RN = _get('RNfcr'); WN = _get('WNfcr'); TN = _get('TNfcr')
            if WN is None:
                WN = RN  # a job crosses the region once per passage: residence equals response
            AN = _get('ANfcr'); WG = _get('WeightNfcr'); MO = _get('MemOccNfcr')
            sn = self._sn if hasattr(self, '_sn') else None
            classnames = (list(sn.classnames) if sn is not None
                          else ['Class%d' % (r + 1) for r in range(QN.shape[1])])

            def _at(mat, f, r):
                return float(mat[f, r]) if mat is not None else float('nan')

            for f in range(QN.shape[0]):
                for r in range(QN.shape[1]):
                    rows.append(['FCRegion%d' % (f + 1), classnames[r],
                                 float(QN[f, r]), _at(RN, f, r), _at(WN, f, r),
                                 _at(AN, f, r), _at(TN, f, r), _at(WG, f, r),
                                 _at(MO, f, r)])
        return pd.DataFrame(rows, columns=cols)

    avg_region_table = getAvgRegionTable
    getRegionAvgT = getAvgRegionTable
    regionAvgT = getAvgRegionTable

    def getDeadlineTable(self):
        """Deadline metrics table (RespT, tardiness, system tardiness).

        Requires a solver whose results carry the TardN/SysTardN matrices;
        returns None otherwise, matching the JAR getDeadlineTable behavior.
        """
        import numpy as np
        import pandas as pd
        self.getAvgTable()
        res = getattr(self, '_result', None)

        def _get(name):
            if res is None:
                return None
            return getattr(res, name, None) if not isinstance(res, dict) else res.get(name)

        TardN = _get('TardN')
        SysTardN = _get('SysTardN')
        RN = _get('RN')
        if RN is None:
            RN = _get('R')
        if TardN is None or SysTardN is None or RN is None:
            return None
        TardN = np.asarray(TardN); SysTardN = np.atleast_2d(np.asarray(SysTardN))
        RN = np.asarray(RN)
        rows = []
        sn = self._sn if hasattr(self, '_sn') else None
        for i in range(RN.shape[0]):
            for k in range(RN.shape[1]):
                if RN[i, k] > 0 or TardN[i, k] > 0 or SysTardN[0, k] > 0:
                    station = (sn.nodenames[int(sn.stationToNode[i])]
                               if sn is not None else 'Station%d' % (i + 1))
                    cls = (sn.classnames[k] if sn is not None else 'Class%d' % (k + 1))
                    rows.append([str(station), str(cls), float(RN[i, k]),
                                 float(TardN[i, k]), float(SysTardN[0, k])])
        if not rows:
            return None
        df = pd.DataFrame(rows, columns=['Station', 'JobClass', 'RespT', 'Trdn', 'SysTrdn'])
        tokeep = ~(df[['RespT', 'Trdn', 'SysTrdn']] <= 0.0).all(axis=1)
        return df.loc[tokeep]

    deadline_table = getDeadlineTable

    def getAvgTard(self):
        """Mean class tardiness E[(R - D)^+] against the JobClass.setDeadline due dates.

        Returns ``(TardN, SysTardN)``: the station-by-class matrix and the
        1-by-class system tardiness, or ``(None, None)`` when the solver does not
        compute them. Computed by JMT (on the sample path) and by MVA, exactly,
        on a single-station priority M/M/c queue (Hafizoglu, Gel and Keskinocak
        2013). Triggers the solve if no result is available.
        """
        self.getAvgTable()
        res = getattr(self, '_result', None)
        if res is None:
            return None, None
        if isinstance(res, dict):
            return res.get('TardN'), res.get('SysTardN')
        return getattr(res, 'TardN', None), getattr(res, 'SysTardN', None)

    get_avg_tard = getAvgTard

    def getTranProb(self, node):
        """Transient state probabilities for a node. Only available for solvers
        that compute transient state trajectories (LDES); raises otherwise,
        matching the JAR behavior for unsupported solvers."""
        raise LineUnsupportedError(
            'getTranProb is not available for %s' % type(self).__name__, error_id='LINE:unsupported:Analysis')

    def getTranProbAggr(self, node):
        """Aggregated transient state probabilities for a node (see getTranProb)."""
        raise LineUnsupportedError(
            'getTranProbAggr is not available for %s' % type(self).__name__, error_id='LINE:unsupported:Analysis')

    def getTranProbSys(self):
        """Transient system state probabilities (see getTranProb)."""
        raise LineUnsupportedError(
            'getTranProbSys is not available for %s' % type(self).__name__, error_id='LINE:unsupported:Analysis')

    def getTranProbSysAggr(self):
        """Aggregated transient system state probabilities (see getTranProb)."""
        raise LineUnsupportedError(
            'getTranProbSysAggr is not available for %s' % type(self).__name__, error_id='LINE:unsupported:Analysis')

    tran_prob = getTranProb
    tran_prob_aggr = getTranProbAggr
    tran_prob_sys = getTranProbSys
    tran_prob_sys_aggr = getTranProbSysAggr

    aT = avgT
    aST = avgSysT
    aNT = avgNodeT
    aCT = avgChainT
    aNCT = avgNodeChainT
    # MATLAB/JAR-canonical word order (chainAvgT vs avgChainT). Both spellings
    # are supported everywhere; get-prefixed forms (getChainAvgT, ...) resolve
    # through alias_getattr. Kept on the base so every NetworkSolver exposes the
    # full set uniformly, superseding the per-solver assignment blocks.
    chainAvgT = avgChainT
    nodeAvgT = avgNodeT
    nodeChainAvgT = avgNodeChainT
    sysAvgT = avgSysT
    avg_t = avgT
    avg_sys_t = avgSysT
    avg_node_t = avgNodeT
    avg_chain_t = avgChainT
    avg_node_chain_t = avgNodeChainT
    a_t = avgT
    a_st = avgSysT
    a_nt = avgNodeT
    a_ct = avgChainT
    a_nct = avgNodeChainT


class EnsembleSolver(Solver):
    """Base class for ensemble/multi-model LINE solvers.

    Used by: SolverLN, SolverUQ, SolverENV
    """

    def isStochastic(self):
        """An ensemble solver is stochastic if any of its submodel solvers is
        stochastic. Each submodel solver classifies itself, including from the
        method it resolved at runtime.
        """
        for solver in getattr(self, 'solvers', None) or []:
            if solver is not None and hasattr(solver, 'isStochastic') and solver.isStochastic():
                return True
        return False

    is_stochastic = isStochastic

    def avgT(self):
        """Short alias for getAvgTable (resolved on the concrete ensemble
        solver: SolverLN/SolverENV/SolverUQ)."""
        return self.getAvgTable()

    aT = avgT
    getAvgT = avgT
    avg_t = avgT
    a_t = avgT


def _capacity_fallback_advice(is_open_class):
    """Which solvers to point at when a finite capacity is refused.

    The two lists differ, and naming the wrong one sends the user to a solver
    that also refuses. An OPEN refused arrival is LOST, which SolverJMT
    reproduces (its queue section carries the drop rule directly). A CLOSED one
    BLOCKS: LINE disables the upstream departure and holds the job where it is,
    and no JMT drop strategy expresses that -- "waiting queue" does not enforce
    the size at all and "BAS blocking" completes the service before blocking, a
    different queueing model. SolverJMT refuses the closed case by name (see
    ``_jmt_station_cap_assert`` in ``api/solvers/jmt/handler.py`` and BUG-81), so
    it must not be advertised here for it.
    """
    if is_open_class:
        return "Use SolverCTMC, SolverJMT or SolverLDES."
    return "Use SolverCTMC, SolverSSA or SolverLDES."
