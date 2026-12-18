"""
Hardware-aware, profiling-calibrated memory guard for the CTMC solver.

This replaces the historical hard-coded state-space size threshold with a
model that (a) probes the amount of memory actually available on the host and
(b) calibrates the per-state cost of a sparse steady-state solve by profiling
the local linear-algebra stack once and caching the result per machine.

The public entry point is ``ctmc_memory_gate`` which, given the worst-case
log state-space size, decides whether solving is safe. It never depends on the
JVM (native-Python constraint); the JAR and MATLAB codebases carry mirrored
implementations that share the same model and cache format.
"""

import json
import math
import os
import platform
import tempfile
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# model constants, kept identical across codebases (see _kb/06-solver-catalog.md, CTMC)
BYTES_PER_NZ = 16.0  # 8 (double value) + 8 (index/pointer amortized), conservative
# Fraction of available memory the solver is allowed to target.
DEFAULT_SAFETY_FRACTION = 0.6
# Grid sizes (n = g*g states) used to fit the fill power law.
CALIB_G1 = 40
CALIB_G2 = 80
# Fallback power-law coefficients if calibration cannot run.
FALLBACK_ALPHA = BYTES_PER_NZ * 8.0
FALLBACK_BETA = 1.3
# Conservative available-memory default (bytes) when the probe fails.
FALLBACK_AVAIL_BYTES = 1.0 * 1024 ** 3
# Dense n-by-n arrays the steady-state SOLVE holds at once when it takes the
# LAPACK path: the generator, the normalized copy that is factorized, and the
# factor. The GENERATOR BUILDER no longer contributes: ``handler.py``
# accumulates every arc in triplet form and materializes scipy-sparse matrices,
# as ``solver_ctmc.m`` builds its filtrations from ``0*speye(n)`` and the JAR
# and C++ from arc lists. What is left is therefore a CONSTANT ceiling, not a
# term that grows with the state count -- ``ctmc_solve`` densifies only at or
# below ``DENSE_SOLVE_MAX_STATES`` states and stays sparse above it.
#
# It used to be a quadratic FLOOR, and that is what made native python refuse
# models the other three codebases solve in seconds: the gate is fed a
# WORST-CASE state count, so the estimator's own pessimism (21x in N on a
# two-queue closed model) came back squared, 51.5 GB predicted against a true
# 2275-state chain that solves in 14 s.
DENSE_SOLVE_ARRAYS = 3.0
BYTES_PER_DENSE_ENTRY = 8.0


def get_available_memory_bytes():
    """Portable available-physical-memory probe.

    Uses psutil when present (works on Windows/macOS/Linux). Falls back to
    POSIX sysconf, then to a conservative constant. Returns bytes, or the
    fallback constant when nothing is available. Never raises.
    """
    try:
        import psutil  # optional dependency; not a JVM dependency
        avail = psutil.virtual_memory().available
        if avail and avail > 0:
            return float(avail)
    except (ImportError, OSError):
        pass
    try:
        # POSIX only; absent on Windows.
        pages = os.sysconf('SC_AVPHYS_PAGES')
        page_size = os.sysconf('SC_PAGE_SIZE')
        if pages > 0 and page_size > 0:
            return float(pages) * float(page_size)
    except (AttributeError, ValueError, OSError):  # no os.sysconf (Windows) or unknown name
        pass
    return FALLBACK_AVAIL_BYTES


def _machine_signature():
    return "{}|{}|{}".format(platform.machine(),
                             os.cpu_count() or 1,
                             platform.system())


def _cache_path():
    return os.path.join(tempfile.gettempdir(), 'line_ctmc_calib_python.json')


def _build_lattice_generator(g):
    """Build an (n-1)x(n-1) nonsingular block of a 2D nearest-neighbour CTMC
    generator on a g-by-g lattice (n = g*g). The 5-point stencil mimics the
    quasi-birth-death coupling of multi-station queueing generators, whose
    sparse-LU fill is representative and, crucially, cheap and safe to
    factorize (unlike a random Erdos-Renyi matrix, whose factor is near dense).
    """
    n = g * g
    idx = np.arange(n).reshape(g, g)
    rows = []
    cols = []
    # right/left/up/down neighbours with unit rates
    for shift, axis in ((1, 1), (-1, 1), (1, 0), (-1, 0)):
        src = idx
        dst = np.roll(idx, shift, axis=axis)
        # drop wrap-around edges to keep it a genuine lattice
        if axis == 1:
            valid = np.ones_like(idx, dtype=bool)
            if shift == 1:
                valid[:, -1] = False
            else:
                valid[:, 0] = False
        else:
            valid = np.ones_like(idx, dtype=bool)
            if shift == 1:
                valid[-1, :] = False
            else:
                valid[0, :] = False
        rows.append(src[valid].ravel())
        cols.append(dst[valid].ravel())
    r = np.concatenate(rows)
    c = np.concatenate(cols)
    data = np.ones(r.size)
    Q = sp.csc_matrix((data, (r, c)), shape=(n, n))
    # make an infinitesimal generator: diagonal = -rowsum
    rowsum = np.asarray(Q.sum(axis=1)).ravel()
    Q = Q - sp.diags(rowsum)
    # drop last state to obtain a nonsingular system (as ctmc_solve does)
    A = Q[:n - 1, :n - 1].tocsc()
    return A


def _profile_point(g):
    """Factorize the lattice block of side g; return (n, factor_bytes, secs)."""
    A = _build_lattice_generator(g)
    n = A.shape[0]
    t0 = time.perf_counter()
    lu = spla.splu(A)
    secs = time.perf_counter() - t0
    factnnz = lu.L.nnz + lu.U.nnz
    return n, BYTES_PER_NZ * float(factnnz), secs


def _fit_power_law(x1, y1, x2, y2):
    """Fit y = alpha * x^beta through two positive points."""
    if x1 <= 0 or x2 <= 0 or y1 <= 0 or y2 <= 0 or x1 == x2:
        return None
    beta = math.log(y2 / y1) / math.log(x2 / x1)
    alpha = y1 / (x1 ** beta)
    return alpha, beta


def _load_cache(sig):
    try:
        with open(_cache_path(), 'r') as fh:
            data = json.load(fh)
        if data.get('sig') == sig:
            return data
    except (OSError, ValueError, AttributeError):  # missing/corrupt cache file is a miss
        pass
    return None


def _store_cache(data):
    try:
        with open(_cache_path(), 'w') as fh:
            json.dump(data, fh)
    except OSError:  # unwritable cache dir: calibration is simply not persisted
        pass


def get_calibration(verbose=False):
    """Return calibrated {alpha_mem,beta_mem,alpha_t,beta_t}, using a per-machine
    on-disk cache. Profiles the local sparse solver once on a cache miss.
    Falls back to conservative coefficients if profiling fails.
    """
    sig = _machine_signature()
    cached = _load_cache(sig)
    if cached is not None:
        return cached
    try:
        n1, b1, t1 = _profile_point(CALIB_G1)
        n2, b2, t2 = _profile_point(CALIB_G2)
        mem = _fit_power_law(n1, b1, n2, b2)
        tim = _fit_power_law(n1, max(t1, 1e-9), n2, max(t2, 1e-9))
        if mem is None:
            raise ValueError("degenerate memory fit")
        data = {
            'sig': sig,
            'alpha_mem': mem[0], 'beta_mem': mem[1],
            'alpha_t': (tim[0] if tim else 0.0),
            'beta_t': (tim[1] if tim else 1.0),
            'timestamp': time.time(),
        }
        _store_cache(data)
        if verbose:
            print("CTMC calibration: bytes ~ {:.3g}*N^{:.3f}".format(
                mem[0], mem[1]))
        return data
    except (ValueError, RuntimeError, MemoryError, ArithmeticError) as exc:
        if verbose:
            print("CTMC calibration failed ({}); using fallback model".format(exc))
        return {
            'sig': sig,
            'alpha_mem': FALLBACK_ALPHA, 'beta_mem': FALLBACK_BETA,
            'alpha_t': 0.0, 'beta_t': 1.0,
            'timestamp': time.time(),
        }


def predict_log_bytes(log_nstates, calib):
    """Log of the predicted peak solve bytes, as the larger of two footprints:
    the calibrated sparse-LU factor, which grows with the state count, and the
    dense working set of the LAPACK path, which does NOT -- it is capped at
    ``DENSE_SOLVE_MAX_STATES`` states because a larger generator is never
    densified. Above that cap the prediction is the power law alone, which is
    what MATLAB, the JAR and C++ use."""
    from ...mc.ctmc import DENSE_SOLVE_MAX_STATES
    log_factor = math.log(calib['alpha_mem']) + calib['beta_mem'] * log_nstates
    log_dense = (math.log(DENSE_SOLVE_ARRAYS * BYTES_PER_DENSE_ENTRY)
                 + 2.0 * min(log_nstates, math.log(DENSE_SOLVE_MAX_STATES)))
    return max(log_factor, log_dense)


def predict_bytes(log_nstates, calib):
    """Predicted peak solve bytes given the natural-log worst-case state count."""
    return math.exp(min(predict_log_bytes(log_nstates, calib), 700.0))


# Largest (m_1..m_K) grid the exact ordered-buffer sum will enumerate. Beyond
# this the estimator falls back to a looser geometric bound rather than spend
# unbounded time inside a memory GATE.
ORDER_GRID_MAX = 1.0e6

# Largest population whose phase-weighted placements are convolved exactly; past
# it each slot is priced at its largest phase weight (still an upper bound). The
# convolution costs O(n^2) per weighted slot.
PHASE_SERIES_MAX = 512


def _log_sum_exp(vals):
    finite = [v for v in vals if v > -float('inf')]
    if not finite:
        return -float('inf')
    top = max(finite)
    return top + math.log(sum(math.exp(v - top) for v in finite))


def _log_binom(n, k):
    if k < 0 or k > n:
        return -float('inf')
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def _log_unit_series(u, n):
    """Log of C(t+u-1, t), t = 0..n: placements of t jobs over u unit-weight slots."""
    if u <= 0:
        return [0.0] + [-float('inf')] * n
    return [math.lgamma(t + u) - math.lgamma(u) - math.lgamma(t + 1) for t in range(n + 1)]


def _log_conv(a, b, n):
    """Log-space convolution of two log series, truncated to degrees 0..n."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    out = []
    for t in range(n + 1):
        lo = max(0, t - (len(b) - 1))
        hi = min(t, len(a) - 1)
        if lo > hi:
            out.append(-float('inf'))
            continue
        v = a[lo:hi + 1] + b[t - hi:t - lo + 1][::-1]
        v = v[np.isfinite(v)]
        if v.size == 0:
            out.append(-float('inf'))
            continue
        top = float(np.max(v))
        out.append(top + math.log(float(np.sum(np.exp(v - top)))))
    return out


def _station_terms(caps, cap_total, log_phase=None, levels=None):
    """Allowed occupancy vectors at ONE order-preserving station, with the log of
    the ordering multiplicity of each. `caps[k]` bounds class k; `cap_total`
    bounds the SUM, which is what a finite station capacity actually constrains
    -- it is a buffer of that many slots, not that many PER CLASS. Ignoring it
    charged a capacity-3 station for buffers of length 15 across 5 classes.
    `log_phase[k]`, when given, is the log phase count of class k at a preempt-family
    station, whose every job carries its own phase (see ``_preempt_log_phases``).
    `levels`, when given, is (classprio of each class, servers) of an LCFSPRIO station."""
    import itertools
    out = []
    for m in itertools.product(*[range(c + 1) for c in caps]):
        t = sum(m)
        if cap_total is not None and t > cap_total:
            continue
        if levels is None:
            lm = math.lgamma(t + 1) - sum(math.lgamma(x + 1) for x in m)
        else:
            # LCFSPRIO keeps the order only WITHIN each priority level of the WAITING jobs,
            # and its servers may hold any class mix: sum over the in-service splits s of
            # the per-level multinomials of the buffer m - s (marginal._priority_canonical_space).
            lev, nsrv = levels
            ns = int(min(nsrv, t))
            terms = []
            for sp in itertools.product(*[range(x + 1) for x in m]):
                if sum(sp) != ns:
                    continue
                b = [x - y for x, y in zip(m, sp)]
                terms.append(sum(math.lgamma(sum(x for x, lv in zip(b, lev) if lv == l) + 1)
                                 for l in set(lev)) - sum(math.lgamma(x + 1) for x in b))
            lm = _log_sum_exp(terms)
        if log_phase is not None:
            lm += sum(x * lp for x, lp in zip(m, log_phase))
        out.append((m, lm))
    return out


def _log_ordered_joint(caps_per_station, cap_total_per_station, njobs, m_rem, log_phase_per_station=None,
                       levels_per_station=None, unit_of=None, m_rem_unit=None, log_w_per_station=None,
                       close_log_unit=None):
    """Log count of (placement, ordering) configurations over ALL
    order-preserving stations at once, with the leftovers spread over `m_rem`
    share stations.

    POPULATION IS CONSERVED. A closed class has N jobs to share out; an OPEN
    class truncated at `cutoff` has at most `cutoff` jobs IN THE NETWORK, which
    is exactly how the plain stars-and-bars term has always treated it. Either
    way a job placed at one station is not available to another. Charging every
    ordered station the full population independently priced a two-station PAS
    model at 1957 * 1957 = 3829849 against a true 5040, and treating an open
    class as per-station independent priced prio_hol_open (3 ordered stations,
    cutoff 1) at 32768 and refused a model that solves in a fraction of a second.

    POPULATION UNITS. `njobs` is indexed by UNIT and `caps_per_station[i]` by
    class; `unit_of[k]` names the unit of class k (identity when None). A closed
    chain whose jobs switch class is ONE unit: its N jobs are conserved across
    the chain, not per class, so each station enumerates the class mixes the
    chain's remaining jobs can take there. `m_rem_unit[u]`, when given, is the
    number of share (station, class) slots unit u can spread its leftovers over.

    PHASE WEIGHTS. `log_w_per_station[a][k]`, when given, is the log series of the
    phase (and MAP memory) configurations of m class-k jobs at ordered station a,
    m = 0..caps; `close_log_unit[u]`, when not None, is the log series of unit u's
    weighted placements over its remaining slots and replaces the plain binomial.
    """
    U = len(njobs)
    if unit_of is None:
        unit_of = list(range(U))
    if log_phase_per_station is None:
        log_phase_per_station = [None] * len(caps_per_station)
    if levels_per_station is None:
        levels_per_station = [None] * len(caps_per_station)
    if log_w_per_station is None:
        log_w_per_station = [None] * len(caps_per_station)
    state = {tuple(int(n) for n in njobs): 0.0}
    for caps, cap_tot, lph, lev, lw in zip(caps_per_station, cap_total_per_station, log_phase_per_station,
                                           levels_per_station, log_w_per_station):
        nxt = {}
        for rem, acc in state.items():
            avail = [min(int(caps[k]), rem[unit_of[k]]) for k in range(len(caps))]
            for m, lmult in _station_terms(avail, cap_tot, lph, lev):
                used = [0] * U
                for k, x in enumerate(m):
                    used[unit_of[k]] += x
                if any(used[u] > rem[u] for u in range(U)):
                    continue
                key = tuple(rem[u] - used[u] for u in range(U))
                v = acc + lmult
                if lw is not None:
                    v += sum(lw[k][x] for k, x in enumerate(m))
                prev = nxt.get(key)
                nxt[key] = v if prev is None else _log_sum_exp([prev, v])
        state = nxt
        if not state:
            return -float('inf')
    vals = []
    for rem, acc in state.items():
        v = acc
        ok = True
        for u, r in enumerate(rem):
            mr = m_rem if m_rem_unit is None else m_rem_unit[u]
            if close_log_unit is not None and close_log_unit[u] is not None:
                v += close_log_unit[u][r]
            elif mr >= 1:
                v += _log_binom(r + mr - 1, r)
            elif r > 0:
                ok = False
        if ok:
            vals.append(v)
    return _log_sum_exp(vals)


# Below this the chain visit ratio of a (station, class) pair is read as zero.
# A pair the chain never enters carries floating-point noise (~1e-17) rather
# than an exact 0, and ctmc_ssg uses the same tolerance for the same reason.
VISIT_ZERO_TOL = 1.0e-12


def _never_occupies(sn, M, K):
    """(M,K) boolean array: station i provably never holds a class-k job.

    THE STATE SPACE GENERATOR ALREADY KNOWS THIS, and the estimator claims to
    bound what the generator enumerates, so it has to read the same field.
    ``ctmc_ssg`` (and MATLAB ``State.spaceGeneratorNodes``, and the JAR and C++
    twins) sets ``capacityc[ind, r] = 0`` whenever the chain visit ratio
    ``sn.visits[c][isf, r]`` is zero, because a class the routing never delivers
    to a station cannot be there. Only an SPN PLACE escapes, keeping its declared
    initial marking, so a Place is left alone here too.

    Reading only ``sn.classcap`` missed all of it: refreshCapacity zeroes a
    (station, class) pair when its SERVICE RATE is NaN, which says the class is
    disabled at the station, not that nothing routes to it as that class. A class
    that exists only as a switch target on some departure arc has a perfectly
    good service rate everywhere and a visit ratio of zero everywhere.

    VISIT ROWS ARE STATEFUL-NODE INDEXED, not station indexed (see
    ``sn_refresh_visits``), so the station index is mapped through
    ``sn.stationToStateful`` first. Anything this cannot resolve -- no visits, no
    mapping, no chain for the class -- leaves the pair admitted, which keeps the
    estimate an upper bound.
    """
    from ...sn.network_struct import NodeType

    never = np.zeros((M, K), dtype=bool)
    visits = getattr(sn, 'visits', None)
    if not visits:
        return never
    chains = getattr(sn, 'chains', None)
    if chains is None or not np.size(chains):
        return never
    chains = np.atleast_2d(chains)
    st2sf = np.asarray(getattr(sn, 'stationToStateful', [])).flatten()
    if st2sf.size < M:
        return never
    st2nd = np.asarray(getattr(sn, 'stationToNode', [])).flatten()
    nodetype = getattr(sn, 'nodetype', None)

    for i in range(M):
        if nodetype is not None and i < st2nd.size:
            nd = int(st2nd[i])
            if 0 <= nd < len(nodetype) and nodetype[nd] == NodeType.PLACE:
                continue
        isf = int(st2sf[i])
        for k in range(K):
            col = np.nonzero(chains[:, k])[0] if k < chains.shape[1] else []
            if len(col) == 0:
                continue
            c = int(col[0])
            V = visits.get(c) if isinstance(visits, dict) else (
                visits[c] if c < len(visits) else None)
            if V is None or not np.size(V):
                continue
            V = np.atleast_2d(np.asarray(V, dtype=float))
            if isf >= V.shape[0] or k >= V.shape[1]:
                continue
            v = V[isf, k]
            if np.isfinite(v) and abs(v) < VISIT_ZERO_TOL:
                never[i, k] = True
    return never


def _matching_log_words(sn, i, K, cap_v):
    """Log of an upper bound on the words a Matching (FCFM) station can hold.

    A word is a sequence of at most W (class, patience phase) pairs whose classes
    are pairwise incompatible. Every letter after the first is therefore of the
    first letter's class or of a class incompatible with it, so with p_k patience
    phases for class k and b_k = p_k + sum of p_j over the j incompatible with k,

        words <= 1 + sum_k p_k * sum_{n=0}^{W-1} b_k^n.

    Equality holds when incompatibility is transitive, a complete compatibility
    graph included (b_k = p_k: the word holds one class). An uncapped station has
    only the empty word, as State.matchingSpace enumerates it.
    """
    W = float(cap_v[i]) if i < cap_v.size else float('inf')
    if not np.isfinite(W) or W < 1:
        return 0.0
    W = int(math.floor(W))
    ind = int(np.asarray(sn.stationToNode).flatten()[i])
    npar = sn.nodeparam.get(ind) if isinstance(sn.nodeparam, dict) else sn.nodeparam[ind]
    G = np.atleast_2d(np.asarray(npar['compatibility'], dtype=float))
    ph = np.ones(K)
    iproc = getattr(sn, 'impatienceProc', None)
    for k in range(K):
        try:
            proc = iproc[i][k] if iproc is not None else None
        except (IndexError, KeyError, TypeError):
            proc = None
        if proc is not None:
            ph[k] = max(1, np.asarray(proc[0]).shape[0])
    terms = [0.0]
    for k in range(K):
        b = ph[k] + sum(ph[j] for j in range(K) if j != k and G[k, j] == 0)
        lb = math.log(b)
        terms.append(math.log(ph[k]) + _log_sum_exp([n * lb for n in range(W)]))
    return _log_sum_exp(terms)


def _cache_transit_classes(sn, K):
    """Per Cache node (with an item count), the classes that visit it, i.e. the
    classes its in-transit job slot can hold."""
    from ...sn import NodeType
    out = []
    nodeparam = getattr(sn, 'nodeparam', None)
    nodetype = getattr(sn, 'nodetype', None)
    if nodeparam is None or nodetype is None:
        return out
    visits = getattr(sn, 'visits', None)
    n2sf = getattr(sn, 'nodeToStateful', None)
    for ind in range(len(nodetype)):
        if nodetype[ind] != NodeType.CACHE:
            continue
        par = nodeparam.get(ind) if isinstance(nodeparam, dict) else \
            (nodeparam[ind] if ind < len(nodeparam) else None)
        if par is None or getattr(par, 'nitems', None) is None:
            continue
        cls = []
        if visits and n2sf is not None:
            isf = int(np.asarray(n2sf).flatten()[ind])
            chains = np.atleast_2d(sn.chains)
            for k in range(K):
                cs = np.nonzero(chains[:, k])[0]
                if cs.size == 0:
                    continue
                v = visits.get(int(cs[0])) if isinstance(visits, dict) else None
                if v is not None and 0 <= isf < np.shape(v)[0] and v[isf, k] > VISIT_ZERO_TOL:
                    cls.append(k)
        out.append(cls)
    return out


def state_space_log_size(sn, options=None):
    """Worst-case log-size of the CTMC state space induced by ``sn``.

    The estimate multiplies four factors, summed in log space: stars-and-bars
    job placements per class (open classes truncated at the cutoff), the
    class-sequence multiplicity of every order-preserving buffer, the
    service-phase multiplicity of the jobs in service (weighted into the
    placements, see ``_log_weight``), and one routing pointer per (node, class)
    doing RROBIN (over the outlinks) or WRROBIN (over the positions of the
    weighted cycle). Mirrors MATLAB
    ctmc_state_space_logsize.m and JAR MemoryGuard.stateSpaceLogSize.

    Args:
        sn: the network structure, after PH conversion.
        options: solver options carrying the cutoff.

    Returns:
        The natural log of the worst-case number of states.
    """
    from ...sn.network_struct import SchedStrategy, RoutingStrategy
    from ...state.routing_pointer import wrr_weighted_outlinks

    M = sn.nstations
    K = sn.nclasses
    NK = np.asarray(sn.njobs).flatten() if sn.njobs is not None else np.ones(K)

    cutoff = getattr(options, 'cutoff', None) if options is not None else None
    cutoff_arr = np.asarray(cutoff, dtype=float).flatten() if cutoff is not None else np.array([])
    finite_cutoff = cutoff_arr[np.isfinite(cutoff_arr)] if cutoff_arr.size else cutoff_arr
    if finite_cutoff.size:
        cutoff_scalar = float(np.max(finite_cutoff))
    else:
        # Same default the CTMC analyzer installs for open/mixed models.
        cutoff_scalar = math.ceil(6000 ** (1.0 / (M * K)))

    share_sched = (SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.DPS,
                   SchedStrategy.GPS, SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO,
                   SchedStrategy.GPSPRIO, SchedStrategy.LPS)

    # ORDERED BUFFERS. A station outside the share family keeps the class
    # SEQUENCE of the jobs it holds, so one occupancy vector is as many states as
    # it has sequences. Omitting the factor let gallery_mmap1_multiclass be priced
    # at 726 states against 225840 enumerated -- a 311x UNDER-estimate that neither
    # ctmc_max_states nor AUTO's cap can catch (both sit at 3e6, ABOVE the harmful
    # count), and the solve then attempts one dense (225840,225840) array = 380 GiB.
    #
    # It is computed EXACTLY, not bounded. A geometric bound (sum_t Kb^t) times a
    # placement count over the remaining stations DOUBLE COUNTS -- the sequence
    # term already places the jobs it orders -- and that overlap priced
    # sdroute_twoclasses_closed at 38880 against 1980 true, refusing a working
    # model. The exact joint sum below is
    #     sum over m (jobs at the ordered station, m_k <= n_k) of
    #         multinomial(sum m; m) * prod_k C(n_k - m_k + Mrem - 1, n_k - m_k)
    # which counts placement and ordering together and cannot overlap. Measured:
    # sdroute 9504 then (passes; the residual 4.8x over truth was the phase
    # factor taken at full occupancy, closed since by _log_weight: 1980, exact),
    # mmap1 4.2e6 (refuses).
    #
    # A G-network signal is consumed on arrival and never occupies a buffer slot,
    # so it takes no position in a sequence and keeps its ordinary placement term.
    issignal = getattr(sn, 'issignal', None)
    if issignal is not None and np.size(issignal):
        issignal = np.asarray(issignal).astype(bool).flatten()
    else:
        issignal = np.zeros(K, dtype=bool)
    buffered = [k for k in range(K) if not (k < issignal.size and issignal[k])]

    # PREEMPT FAMILY. A preempt-family station stores the phase of EVERY job it
    # holds, the buffered ones as [class, phase] pairs (State.fromMarginal), so a
    # class-k job there is phasessz(i,k) states on its own. Pricing only the jobs
    # in service let a FCFSPRPRIO queue with an Erlang-2 class be read as 6862
    # states at cutoff 6 against 148863 enumerated, and cutoff 8 then ran past
    # 10 GB unrefused. Such a station enters the ordered DP even with a single
    # buffered class, carrying the per-job phase weight there.
    from ....lang.base import SCHED_PREEMPT
    phasessz_m = getattr(sn, 'phasessz', None)
    phasessz_m = np.atleast_2d(phasessz_m) if phasessz_m is not None and np.size(phasessz_m) else None
    preempt_idx = set()
    for i in range(M):
        sched = sn.sched.get(i) if isinstance(sn.sched, dict) else None
        if sched in SCHED_PREEMPT:
            preempt_idx.add(i)

    def _log_phases(i, k):
        if phasessz_m is None or i >= phasessz_m.shape[0] or k >= phasessz_m.shape[1]:
            return 0.0
        p = float(phasessz_m[i, k])
        return math.log(p) if np.isfinite(p) and p > 1 else 0.0

    ord_idx = []
    for i in range(M):
        sched = sn.sched.get(i) if isinstance(sn.sched, dict) else None
        if sched == SchedStrategy.FCFM:
            continue  # a Matching station is priced by its own word count below
        if i in preempt_idx or (len(buffered) > 1 and sched != SchedStrategy.EXT
                                and sched not in share_sched):
            ord_idx.append(i)
    n_ord = len(ord_idx)

    # A finite station capacity bounds the buffer TOTAL, and a per-class capacity
    # bounds each class; both are read because the ordering term enumerates
    # sequences and is therefore sensitive to them in a way the plain placement
    # count never was.
    cap_v = np.asarray(sn.cap).flatten() if getattr(sn, 'cap', None) is not None else np.array([])
    ccap = np.atleast_2d(sn.classcap) if getattr(sn, 'classcap', None) is not None and np.size(sn.classcap) else None
    never = _never_occupies(sn, M, K)

    # MATCHING (FCFM). The local state is the ordered word of WAITING jobs, and
    # the waiting classes are always pairwise incompatible, since an arrival
    # compatible with a waiting job leaves with it. Pricing the station as an
    # ordered FCFS buffer counted every word over all K classes: a complete
    # graph on 3 classes at capacity 12 read 7.97e5 states against the 37 the
    # generator enumerates, 21 GB under the byte model, and the gate refused it
    # whenever the host had less than 35 GB free. The station is therefore taken
    # out of the placement and ordering terms and priced by its words.
    log_match = 0.0
    for i in range(M):
        sched = sn.sched.get(i) if isinstance(sn.sched, dict) else None
        if sched == SchedStrategy.FCFM:
            never[i, :] = True
            log_match += _matching_log_words(sn, i, K, cap_v)

    def _admits(i, k):
        """Whether station i can hold a class-k job at all."""
        if ccap is not None and i < ccap.shape[0] and k < ccap.shape[1] and ccap[i, k] == 0:
            return False
        return not never[i, k]

    def _admitting(k, stations):
        """Stations of `stations` that can hold a job of class k at all.

        A ZERO per-class capacity means the class is disabled there, so it never
        occupies a slot and the placement term must not spread it over that
        station. ld_whittle_bandwidth disables each of its three PS routes for
        the other two classes; counting all M=4 stations priced it at
        C(9,6)^3 = 592704 states, 7852 GB under the quadratic byte model, and the
        gate refused a model whose true space is 7^3 = 343 and solves instantly.
        The ordered branch already reads classcap through caps_per; only the
        placement terms were blind to it.

        ZERO VISITS IS THE SECOND WAY IN, see ``_never_occupies``.
        """
        n = 0
        for i in stations:
            if not _admits(i, k):
                continue
            n += 1
        return n

    log_nstates = 0.0
    nk_eff = np.zeros(K)
    for k in range(K):
        nk_eff[k] = cutoff_scalar if not np.isfinite(NK[k]) else float(NK[k])
        # A class no station admits holds no job anywhere, so its population is
        # zero rather than the cutoff. Leaving it at the cutoff made the class
        # occupy ordered buffers it can never enter: test_classswitch_ctmc is a
        # Source -> FCFS Queue -> Sink model whose second open class exists only
        # as the switch target on the queue's departure arc, and pricing it as
        # cutoff = 10 jobs of BOTH classes in the FCFS buffer read 184755 states
        # against the 11 the generator enumerates, predicted 17.62 GB, and had
        # the gate refuse a model that solves in 0.05 s.
        if nk_eff[k] > 0 and _admitting(k, range(M)) == 0:
            nk_eff[k] = 0.0
    nk_eff_admit = [_admitting(k, range(M)) > 0 for k in range(K)]

    # AN OPEN CLASS HOLDS AT MOST nk_eff JOBS, not exactly nk_eff: the generator
    # enumerates 0..cutoff of them, so the placements are C(n+M', M') over the M'
    # non-Source stations admitting the class (the slack bin playing the Source).
    # A class that exists only as a switch target downstream (a cache's hit and
    # miss classes) was priced at ONE placement: an open LRU cache feeding a Delay
    # and a PS queue read 1 state against 46080 (MATLAB ctmc_placement_term).
    non_ext = [i for i in range(M)
               if (sn.sched.get(i) if isinstance(sn.sched, dict) else None) != SchedStrategy.EXT]

    # CLOSED CHAINS THAT SWITCH CLASS. Their population is conserved per CHAIN,
    # not per class: LINE gives the reference class all N jobs and the switch
    # targets none, so per-class terms placed N jobs over the reference class's
    # stations and NONE over the targets'. A closed cache loop (Client -> Cache ->
    # CD, hit/miss classes back to Client) read 2880 states against 4320. The
    # exact count spreads the chain's N jobs over every (station, class) pair the
    # chain can occupy, C(N + P - 1, P - 1); at an ordered station the DP sums over
    # the chain's class mixes there. Each class of such a chain may hold up to N
    # jobs, which also bounds its phase and capacity terms.
    unit_classes = []  # list of class lists; one entry per population unit
    unit_of = [None] * K
    chains_m = getattr(sn, 'chains', None)
    if chains_m is not None and np.size(chains_m):
        chains_m = np.atleast_2d(chains_m)
        for c in range(chains_m.shape[0]):
            cls = [k for k in range(K) if k < chains_m.shape[1] and chains_m[c, k]
                   and np.isfinite(NK[k]) and nk_eff_admit[k]]
            if len(cls) > 1:
                ntot = float(sum(NK[k] for k in cls))
                for k in cls:
                    nk_eff[k] = ntot
                    unit_of[k] = len(unit_classes)
                unit_classes.append(cls)
    for k in range(K):
        if unit_of[k] is None:
            unit_of[k] = len(unit_classes)
            unit_classes.append([k])

    # PHASES ARE PRICED PER PLACEMENT, NOT AT FULL OCCUPANCY. A station keeps the
    # phases of the jobs it is SERVING, so m class-k jobs at station i carry
    # C(s+P-1, P-1) phase configurations, s = m at a sharing station and
    # min(m, c) elsewhere. Multiplying every station's factor at its own maximum
    # occupancy, as a separate term, priced configurations in which every station
    # holds the whole population at once: sdroute_twoclasses_closed read 9504
    # against the 1980 the generator enumerates. The weight now rides with the
    # placement it belongs to. A MAP (or MMPP2) class at a FCFS station also keeps
    # its carried phase (the memory local variable of State.fromMarginal): P
    # values while no class-k job is served, determined by the served phase at a
    # single server, and P values beside the pair form (at most P^2 pairs) at a
    # multiserver station. The source's arrival phase stays a separate factor.
    nservers_v = np.asarray(sn.nservers, dtype=float).flatten() if getattr(sn, 'nservers', None) is not None \
        else np.array([])
    procid_m = getattr(sn, 'procid', None)
    from ....constants import ProcessType as _PT
    _lw_cache = {}

    def _log_weight(i, k, m):
        """Log of the phase (and MAP memory) configurations of m class-k jobs at station i."""
        key = (i, k, m)
        if key in _lw_cache:
            return _lw_cache[key]
        val = 0.0
        sched = sn.sched.get(i) if isinstance(sn.sched, dict) else None
        if sched != SchedStrategy.EXT and i not in preempt_idx and _admits(i, k):
            p = 1.0
            if phasessz_m is not None and i < phasessz_m.shape[0] and k < phasessz_m.shape[1]:
                p = float(phasessz_m[i, k])
                if not np.isfinite(p) or p < 1:
                    p = 1.0
            c = float(nservers_v[i]) if i < nservers_v.size else 1.0
            is_map = False
            if sched == SchedStrategy.FCFS and procid_m is not None:
                try:
                    is_map = procid_m[i, k] in (_PT.MAP, _PT.MMPP2)
                except (TypeError, KeyError, IndexError):
                    is_map = False
            if sched in share_sched or not np.isfinite(c):
                srv = float(m)
            else:
                srv = float(min(m, c))
            if is_map:
                if m == 0:
                    val = math.log(p)
                elif np.isfinite(c) and c <= 1:
                    val = _log_binom(srv + p - 1, p - 1)
                else:
                    pq = p * p
                    val = _log_binom(srv + pq - 1, pq - 1) + math.log(p)
            elif p > 1:
                val = _log_binom(srv + p - 1, p - 1)
        _lw_cache[key] = val
        return val

    def _is_weighted(i, k, n):
        # the weight never decreases with m and is never negative, so it is
        # nonzero somewhere in 0..n exactly when it is nonzero at n
        return _log_weight(i, k, int(n)) != 0.0

    def _weighted_series(slots, n):
        """Log series, t = 0..n, of the weighted placements of t jobs over `slots`,
        or None when every slot has unit weight (the plain binomial applies)."""
        n = int(n)
        weighted = [(i, k) for i, k in slots if _is_weighted(i, k, n)]
        if not weighted:
            return None
        if n > PHASE_SERIES_MAX:
            # past the cap the convolution is not affordable: every slot at its
            # largest weight (the weight never decreases with m), an upper bound
            top = sum(_log_weight(i, k, n) for i, k in weighted)
            return [v + top for v in _log_unit_series(len(slots), n)]
        series = _log_unit_series(len(slots) - len(weighted), n)
        for i, k in weighted:
            series = _log_conv(series, [_log_weight(i, k, m) for m in range(n + 1)], n)
        return series

    def _unit_placement_term(u, stations, nk):
        """Log count of placing unit u's jobs over its admitted (station, class) pairs."""
        cls = unit_classes[u]
        if len(cls) == 1:
            return _placement_term(cls[0], nk)
        n = nk[cls[0]]
        series = _weighted_series([(i, k) for i in stations for k in cls if _admits(i, k)], n)
        if series is not None:
            return series[int(n)]
        p = max(sum(_admitting(k, stations) for k in cls), 1)
        return math.lgamma(n + p) - math.lgamma(p) - math.lgamma(n + 1)

    def _placement_term(k, nk):
        if not np.isfinite(NK[k]):
            series = _weighted_series([(i, k) for i in non_ext if _admits(i, k)], nk[k])
            if series is not None:
                return _log_sum_exp(series)
            mo = _admitting(k, non_ext)
            return (math.lgamma(1 + nk[k] + mo) - math.lgamma(1 + mo)
                    - math.lgamma(1 + nk[k]))
        series = _weighted_series([(i, k) for i in range(M) if _admits(i, k)], nk[k])
        if series is not None:
            return series[int(nk[k])]
        mk = max(_admitting(k, range(M)), 1)
        return (math.lgamma(1 + nk[k] + mk - 1)
                - math.lgamma(1 + mk - 1) - math.lgamma(1 + nk[k]))

    def _placement_block(nk):
        """Log count of the job placements (and buffer orderings) with class
        populations `nk`."""
        lp = 0.0
        if n_ord == 0:
            for u in range(len(unit_classes)):
                lp += _unit_placement_term(u, range(M), nk)
        else:
            rem_idx = [i for i in range(M) if i not in ord_idx]
            for k in range(K):
                if k not in buffered:
                    lp += _placement_term(k, nk)
            njobs_b = [int(nk[k]) for k in buffered]
            m_rem = len(rem_idx)
            # Population units of the buffered classes (a signal is open, so never in a
            # switching closed chain). Each unit spreads its leftovers over the share
            # (station, class) pairs it can occupy, a switching chain over all of its classes'.
            bunits = []
            for k in buffered:
                if unit_of[k] not in bunits:
                    bunits.append(unit_of[k])
            b_unit_of = [bunits.index(unit_of[k]) for k in buffered]
            njobs_u = [int(nk[unit_classes[u][0]]) for u in bunits]
            m_rem_u = [sum(_admitting(k, rem_idx) for k in unit_classes[u]) for u in bunits]
            caps_per, captot_per = [], []
            for i in ord_idx:
                per = []
                for bi, k in enumerate(buffered):
                    c = njobs_b[bi]
                    if ccap is not None and i < ccap.shape[0] and k < ccap.shape[1] and np.isfinite(ccap[i, k]):
                        c = min(c, int(ccap[i, k]))
                    if not _admits(i, k):
                        c = 0
                    per.append(c)
                caps_per.append(per)
                ct = None
                if i < cap_v.size and np.isfinite(cap_v[i]) and cap_v[i] >= 0:
                    ct = int(cap_v[i])
                captot_per.append(ct)
            # The DP below carries ONE entry per remaining-population vector and steps
            # it once per ordered station, so the box it walks is prod_k (n_k+1) --
            # the same proxy MATLAB, the JAR and C++ use. Multiplying the per-station
            # box over EVERY station instead is exponential in the station count and
            # contradicts this constant's own name: on mqn_multiserver_fcfs it read
            # 16^5 = 1048576, tripped the 1e6 guard, and sent a DP costing some 1280
            # steps to the geometric fallback, which priced the model at 2.4e13 GB.
            grid = 1.0
            for c in njobs_u:
                grid *= (c + 1)
            if grid <= ORDER_GRID_MAX:
                log_phase_per = [[_log_phases(i, k) for k in buffered] if i in preempt_idx else None
                                 for i in ord_idx]
                # An LCFSPRIO station keeps only the order WITHIN a priority level
                # (priority-canonical buffers), so its ordering count is a per-level
                # multinomial; None marks a station that orders all its jobs.
                classprio = getattr(sn, 'classprio', None)
                classprio = np.asarray(classprio).flatten() if classprio is not None and np.size(classprio) else None
                lev_per = []
                for i in ord_idx:
                    sched = sn.sched.get(i) if isinstance(sn.sched, dict) else None
                    lev_per.append(([classprio[k] for k in buffered], float(np.asarray(sn.nservers).flatten()[i]))
                                   if sched == SchedStrategy.LCFSPRIO and classprio is not None else None)
                log_w_per = [[[_log_weight(i, k, x) for x in range(caps_per[a][bi] + 1)]
                              for bi, k in enumerate(buffered)] for a, i in enumerate(ord_idx)]
                close_log = [_weighted_series([(i, k) for i in rem_idx for k in unit_classes[u]
                                               if _admits(i, k)], njobs_u[ui])
                             for ui, u in enumerate(bunits)]
                lp += _log_ordered_joint(caps_per, captot_per, njobs_u, m_rem, log_phase_per,
                                                  lev_per, b_unit_of, m_rem_u, log_w_per, close_log)
            else:
                total = float(sum(njobs_b))
                if len(njobs_b) > 1:  # one class has a single sequence; only a preempt station gets here with it
                    log_k = math.log(len(njobs_b))
                    lp += n_ord * ((total + 1.0) * log_k - math.log(len(njobs_b) - 1.0)
                                            + math.log1p(-math.exp(-(total + 1.0) * log_k)))
                for k in buffered:
                    mk = _admitting(k, rem_idx)
                    if mk >= 1:
                        series = _weighted_series([(i, k) for i in rem_idx if _admits(i, k)], nk[k])
                        if series is not None:
                            lp += series[int(nk[k])]
                        else:
                            lp += (math.lgamma(1 + nk[k] + mk - 1)
                                            - math.lgamma(1 + mk - 1)
                                            - math.lgamma(1 + nk[k]))
                for i in preempt_idx:
                    for k in buffered:
                        lp += nk[k] * _log_phases(i, k)
                # an ordered station's phases at its largest occupancy (the weight
                # never decreases with m)
                for i in ord_idx:
                    for k in buffered:
                        lp += _log_weight(i, k, int(nk[k]))
        return lp

    # A CACHE'S IN-TRANSIT SLOT holds no job or one job of any class visiting the
    # cache. A closed job held there is NOT at a station, so it is taken out of
    # its chain's population; multiplying the placements by (1 + nin) instead
    # counted the job twice and read the closed cache loop at 2x truth. An open
    # job's truncated population is not reduced, as the generator enumerates it.
    transit = _cache_transit_classes(sn, K)
    combos = 1
    for tc in transit:
        combos *= 1 + len(set(unit_of[k] for k in tc))
    if not transit or combos > 4096:
        log_nstates += _placement_block(nk_eff)
        for tc in transit:
            log_nstates += math.log(1 + len(tc))
    else:
        import itertools
        opts = []
        for tc in transit:
            per = {}
            for k in tc:
                per[unit_of[k]] = per.get(unit_of[k], 0) + 1
            opts.append([(None, 1)] + list(per.items()))
        vals = []
        for pick in itertools.product(*opts):
            nk = nk_eff.copy()
            lw = 0.0
            ok = True
            for u, w in pick:
                if u is None:
                    continue
                lw += math.log(w)
                cls = unit_classes[u]
                if np.isfinite(NK[cls[0]]):
                    for k in cls:
                        nk[k] -= 1
                    if nk[cls[0]] < 0:
                        ok = False
            if ok:
                vals.append(lw + _placement_block(nk))
        log_nstates += _log_sum_exp(vals)

    phasessz = getattr(sn, 'phasessz', None)
    if phasessz is not None and np.size(phasessz):
        phasessz = np.atleast_2d(phasessz)
        nservers = np.asarray(sn.nservers).flatten() if sn.nservers is not None else np.array([])
        for i in range(min(M, phasessz.shape[0])):
            sched = sn.sched.get(i) if isinstance(sn.sched, dict) else None
            if sched != SchedStrategy.EXT:
                continue  # priced with the placements, see _log_weight
            for k in range(min(K, phasessz.shape[1])):
                p = float(phasessz[i, k])
                if not np.isfinite(p) or p <= 1 or not _admits(i, k):
                    continue  # a pair the class never occupies has no phase to keep
                if sched == SchedStrategy.EXT:
                    m = 1.0
                elif sched in share_sched:
                    m = nk_eff[k]
                else:
                    c = float(nservers[i]) if i < nservers.size else 1.0
                    m = min(nk_eff[k], c)
                if not np.isfinite(m):
                    m = nk_eff[k]
                log_nstates += (math.lgamma(1 + m + p - 1) - math.lgamma(1 + p - 1)
                                - math.lgamma(1 + m))

    routing = getattr(sn, 'routing', None)
    connmatrix = getattr(sn, 'connmatrix', None)
    if routing is not None and np.size(routing) and connmatrix is not None and np.size(connmatrix):
        routing = np.atleast_2d(routing)
        connmatrix = np.atleast_2d(connmatrix)
        for ind in range(min(routing.shape[0], connmatrix.shape[0])):
            nout = int(np.count_nonzero(connmatrix[ind, :]))
            nrr = int(np.count_nonzero(routing[ind, :] == RoutingStrategy.RROBIN))
            if nrr > 0 and nout > 1:
                log_nstates += nrr * math.log(nout)
            # A WRROBIN pointer is a POSITION in the weighted cycle (each outlink
            # repeated by its rounded weight, the positions ctmc_ssg enumerates),
            # so it takes as many values as the cycle is long: weights [3 1]
            # give 4 positions over 2 links. Pricing it at log(nout)
            # under-counted the space whenever a weight exceeded 1.
            for r in np.flatnonzero(routing[ind, :] == RoutingStrategy.WRROBIN):
                wol = wrr_weighted_outlinks(sn, ind, int(r))
                ncyc = len(wol) if wol else nout
                if ncyc > 1:
                    log_nstates += math.log(ncyc)

    # CACHE CONTENT: a Cache keeps the ORDERED placement of C = sum(itemcap)
    # distinct items out of n, n!/(n-C)! local states, times its in-transit job
    # slot (none or one job of any class routed to it), times the subsets of at
    # most the retrieval-system capacity of the other n-C items. Leaving it out
    # priced an open LRU cache (10 items, capacity 3) as if it had one local state
    # (MATLAB ctmc_state_space_logsize.m, factor 5).
    from ...sn import NodeType
    nodeparam = getattr(sn, 'nodeparam', None)
    nodetype = getattr(sn, 'nodetype', None)
    if nodeparam is not None and nodetype is not None:
        for ind in range(len(nodetype)):
            if nodetype[ind] != NodeType.CACHE:
                continue
            par = nodeparam.get(ind) if isinstance(nodeparam, dict) else \
                (nodeparam[ind] if ind < len(nodeparam) else None)
            n = getattr(par, 'nitems', None) if par is not None else None
            if n is None:
                continue
            n = int(n)
            C = min(int(np.sum(np.asarray(par.itemcap, dtype=float))), n)
            log_nstates += math.lgamma(n + 1) - math.lgamma(n - C + 1)
            # the in-transit job slot is counted with the placements (_cache_transit_classes)
            rs_cap = getattr(par, 'retrieval_system_capacity', None)
            if rs_cap is not None and np.isfinite(rs_cap) and rs_cap > 0:
                rest = n - C
                lts = [math.lgamma(rest + 1) - math.lgamma(j + 1) - math.lgamma(rest - j + 1)
                       for j in range(0, int(min(rs_cap, rest)) + 1)]
                log_nstates += _log_sum_exp(lts)

    # TRUNCATED FORK-JOIN. An open chain through a Fork, or a quorum join, is
    # solved over T = cutoff sibling tags (ModelAdapter.fjtag), and every tag
    # can sit at every station of its branch: the reachable space carries the
    # set (sharing station) or the sequence (ordered station) of tags held there,
    # which the placement count above never sees.
    log_nstates += _fj_tag_log_size(sn, cutoff_scalar, share_sched)
    return log_nstates + log_match


def _fj_tag_log_size(sn, cutoff, share_sched):
    """Log of the tag configurations of the truncated fork-join sections of ``sn``."""
    from ....constants import NodeType
    fj = getattr(sn, 'fj', None)
    if fj is None or not np.size(fj) or not np.isfinite(cutoff):
        return 0.0
    fj = np.asarray(fj)
    K = int(sn.nclasses)
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    rtn = np.asarray(sn.rtnodes) if getattr(sn, 'rtnodes', None) is not None else None
    if rtn is None:
        return 0.0
    from ...fjnative import sn_join_quorum
    total = 0.0
    for f in np.where(np.any(fj, axis=1))[0]:
        j = int(np.where(fj[f, :])[0][0])
        for r in range(K):
            row = rtn[f * K + r, :]
            heads = [int(c) // K for c in np.flatnonzero(row > 0) if int(c) % K == r]
            if len(heads) < 2:
                continue
            quorum = int(sn_join_quorum(sn, j, r, len(heads))) < len(heads)
            if np.isfinite(njobs[r]) and not quorum:
                continue
            T = int(max(cutoff, njobs[r] if np.isfinite(njobs[r]) else 0))
            seen, frontier = set(), list(heads)
            while frontier:
                n = frontier.pop()
                if n in seen or n == j:
                    continue
                seen.add(n)
                for c in np.flatnonzero(rtn[n * K + r, :] > 0):
                    if int(c) % K == r:
                        frontier.append(int(c) // K)
            for n in seen:
                if not sn.isstation[n]:
                    continue
                ist = int(sn.nodeToStation[n])
                sched = sn.sched.get(ist) if isinstance(sn.sched, dict) else None
                if sched in share_sched:
                    total += T * math.log(2.0)
                else:
                    # sequences of distinct tags: sum_k T!/(T-k)!
                    total += float(np.log(sum(math.factorial(T) // math.factorial(T - k)
                                              for k in range(T + 1))))
    return total


def ctmc_memory_gate(log_nstates, force=False, verbose=False,
                     safety_fraction=DEFAULT_SAFETY_FRACTION):
    """Hardware-aware, calibrated pre-gate for the CTMC solver.

    Args:
        log_nstates: natural log of the worst-case state-space size.
        force: bypass the hard stop (still emits a warning).
        verbose: print the estimate.
        safety_fraction: fraction of available memory allowed as the budget.

    Returns:
        (ok, message). ok is False only when the predicted footprint exceeds
        the budget and force is not set; the caller should then abort.
    """
    avail = get_available_memory_bytes()
    budget = safety_fraction * avail
    calib = get_calibration(verbose=verbose)

    log_pred = predict_log_bytes(log_nstates, calib)
    log_budget = math.log(max(budget, 1.0))
    pred_gb = math.exp(min(log_pred, 700.0)) / 1024 ** 3
    budget_gb = budget / 1024 ** 3

    if log_pred > log_budget:
        msg = ("CTMC predicted peak memory ~{:.2f} GB exceeds the safe budget "
               "~{:.2f} GB ({:.0f}% of {:.2f} GB available). Reduce the state "
               "space (e.g. lower 'cutoff'), use the 'mdd' method, use "
               "another solver (MVA/NC/FLD), or set force=true to override.").format(
                   pred_gb, budget_gb, 100 * safety_fraction, avail / 1024 ** 3)
        if not force:
            return False, msg
        if verbose:
            print("Warning (forced): " + msg)
        return True, msg

    if verbose and log_pred > math.log(max(0.5 * budget, 1.0)):
        print("CTMC predicted peak memory ~{:.2f} GB (budget ~{:.2f} GB).".format(
            pred_gb, budget_gb))
    return True, ""
