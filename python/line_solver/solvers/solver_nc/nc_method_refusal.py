"""Structural admissibility of the NC methods.

ONE PREDICATE, TWO CALLERS. :func:`nc_method_refusal` answers "may this method
run on this model?" once, and both callers ask it: ``SolverNC.runAnalyzer``
turns a non-empty answer into an error ahead of the dispatch, and
``SolverNC.supportsModelMethod`` uses it so that ``Network.findSolver`` and
``Network.help`` never offer a (solver, method) pair that would raise, and so
that ``SolverAUTO`` never delegates to one. Two copies of these rules is
precisely how the report and the run drift apart, which is the failure this
module exists to prevent: a new rule goes here, not at a call site.

ONLY WHAT THE FEATURE REGISTRY CANNOT NAME LIVES HERE. A feature set declares
what a method ACCEPTS, so it can refuse a model for HAVING a construct and
never for lacking one: "closed population only" and "no think time" are
expressed in ``SolverNC.getMethodFeatureSet`` by dropping ``OpenClass`` and
``SchedStrategy_INF``, while "requires a cache", "requires state-dependent
routing", "requires a loss network", "requires exactly two stations" and
"requires normal usage" have no such form and are decided here.

Mirrors MATLAB ``nc_method_refusal.m`` / ``nc_is_lossn_model.m`` /
``nc_is_normal_usage.m``, the JAR ``SolverNC.ncMethodRefusal`` and the C++
``nc::nc_method_refusal``.
"""

import numpy as np

from ...api.sn.network_struct import NodeType
from ...lang.base import DropStrategy, ReplacementStrategy
from .nc_multiserver import nc_multiserver_policy

__all__ = ['nc_method_refusal', 'nc_is_lossn_model', 'nc_is_normal_usage']


def _nodetypes(sn):
    if sn is None or getattr(sn, 'nodetype', None) is None:
        return np.zeros(0, dtype=int)
    return np.ravel(np.asarray(sn.nodetype, dtype=int))


def _has_nodetype(sn, ty) -> bool:
    return bool(np.any(_nodetypes(sn) == int(ty)))


def _param(nodeparam, name, default=None):
    """A nodeparam field, whichever of the two shapes the struct carries."""
    if nodeparam is None:
        return default
    if isinstance(nodeparam, dict):
        return nodeparam.get(name, default)
    return getattr(nodeparam, name, default)


def _is_slotted(options) -> bool:
    from ..slotted_request import slotted_request
    return options is not None and slotted_request(options)[0] == 'discrete'


def nc_is_lossn_model(sn):
    """(is_lossn, has_shape) for the loss network solver_nc_lossn_analyzer solves.

    The shape is an OPEN model with a single finite capacity region whose only
    member is an infinite server; it is a LOSS network when the admission rule
    DROPS every class. The two answers are returned separately because they have
    different remedies: a region of that shape under WAITQ (or any blocking
    rule) holds the arrival back instead of discarding it, which keeps the job in
    the region while it waits and is a queueing phenomenon the Erlang loss model
    has no state for, so switching the rule to DROP makes it solvable here.
    """
    if sn is None:
        return False, False
    from ...api.sn.predicates import sn_has_closed_classes
    if int(getattr(sn, 'nregions', 0) or 0) != 1:
        return False, False
    if sn_has_closed_classes(sn):
        return False, False
    region = getattr(sn, 'region', None)
    if region is None or len(region) == 0 or region[0] is None:
        return False, False
    region_matrix = np.asarray(region[0], dtype=float)
    K = int(sn.nclasses)
    members = []
    for i in range(int(sn.nstations)):
        per_class = bool(np.any(region_matrix[i, :K] >= 0))
        aggregate = bool(region_matrix[i, K] >= 0) if region_matrix.shape[1] > K else False
        if per_class or aggregate:
            members.append(i)
    if len(members) != 1 or not np.isinf(np.asarray(sn.nservers, dtype=float).flatten()[members[0]]):
        return False, False
    rule = getattr(sn, 'regionrule', None)
    if rule is None:
        return False, True
    rule = np.asarray(rule, dtype=float)
    # ALL classes, not merely one: a region that discards one class and holds
    # another back is a mixed system whose blocked class occupies the region
    # while it waits, so the per-class loss probabilities the Erlang fixed
    # point returns would not be the ones the model implies.
    for r in range(K):
        if rule[0, r] != float(DropStrategy.DROP):
            return False, True
    return True, True


def nc_is_normal_usage(sn, form='lattice') -> bool:
    """Is the closed model in NORMAL USAGE, the domain of the Mitra-McKenna
    PANACEA asymptotic expansion (J. ACM 33(3), 1986)?

    Normal usage asks that every queueing centre absorb the load the think
    stations offer it: with rho_j0 = Ztot(j) the aggregate think demand of chain
    j, r_ij = L_ij / rho_j0 and mu_i(Ntot) the saturation rate,

        alpha_i = 1 - (sum_j N_j r_ij) / mu_i(Ntot) > 0     for every centre i.

    Outside it the {phi(n)} series DIVERGES, which is why pfqn_panaceald returns
    NaN there and pfqn_ncld turns that NaN into a refusal rather than a warning.
    It is a property of the demands and not of a declared construct, so it has
    no feature-registry name and cannot live in a feature set.

    The rates are the ones solver_ncld would build: 1 for an ordinary single
    server, min(n, c) for a finite multiserver (the conversion runAnalyzer
    performs on the 'panald' arm), and the declared lldscaling row when the
    model sets one. An infinite server is a think station and feeds Ztot.

    ``form`` selects which of the two shapes the demands take on the way to the
    expansion. 'lattice' (default) is the load-dependent one above, what
    pfqn_panaceald receives. 'seidmann' is the load-INDEPENDENT one of the
    'pana' arm of pfqn_nc, which solver_nc reaches through Seidmann's
    approximation: a c-server centre enters as demand L/c with mu_i(n) = 1 and
    its remainder L(c-1)/c is added to the think demand, so a multiserver model
    may be in normal usage in one form and not in the other.
    """
    seidmann = form == 'seidmann'
    if sn is None:
        return True
    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    if np.any(np.isinf(njobs)):
        # An open or mixed chain is refused earlier by the closed-population
        # feature set of the load-dependent evaluators; there is no rho_j0.
        return True
    from ...api.sn.demands import sn_get_demands_chain
    dem = sn_get_demands_chain(sn)
    Lchain = np.asarray(dem.Lchain, dtype=float)
    Nchain = np.asarray(dem.Nchain, dtype=float).flatten()
    Nt = int(round(float(np.sum(Nchain[np.isfinite(Nchain)]))))
    if Nt < 1:
        return True  # the empty network: G = 1, nothing to expand

    M = int(sn.nstations)
    nservers = np.asarray(sn.nservers, dtype=float).flatten()
    lld = sn.lldscaling
    if seidmann or lld is None or np.size(lld) == 0:
        lld = np.ones((M, Nt))
        for i in range(M):
            if not seidmann and np.isfinite(nservers[i]) and nservers[i] > 1:
                lld[i, :] = np.minimum(np.arange(1, Nt + 1), nservers[i])
    else:
        lld = np.asarray(lld, dtype=float)
        if lld.shape[1] < Nt:
            pad = np.repeat(lld[:, -1:], Nt - lld.shape[1], axis=1)
            lld = np.hstack([lld, pad])

    is_is = np.isinf(nservers[:M])
    Ztot = np.sum(Lchain[is_is, :], axis=0) if np.any(is_is) else np.zeros(Lchain.shape[1])
    Lq = Lchain[~is_is, :].copy()
    if seidmann:
        # Seidmann's split, as solver_nc builds Lms and Zms before pfqn_nc
        cq = nservers[:M][~is_is]
        for i in range(cq.size):
            if np.isfinite(cq[i]) and cq[i] > 1:
                Ztot = Ztot + Lq[i, :] * (cq[i] - 1) / cq[i]
                Lq[i, :] = Lq[i, :] / cq[i]
    if np.any((Nchain > 0) & (Ztot <= 0)):
        # no think station on the route of a populated chain: the expansion
        # parameter rho_j0 is undefined
        return False

    if Lq.shape[0] == 0:
        return True  # no queueing centre: the delay-only constant is exact
    muq = lld[~is_is, :Nt]
    if np.any(muq <= 0) or np.any(~np.isfinite(muq)):
        return False

    r = np.zeros_like(Lq)
    for j in range(Ztot.size):
        if Ztot[j] > 0:
            r[:, j] = Lq[:, j] / Ztot[j]
    alpha = 1.0 - (r @ Nchain) / muq[:, Nt - 1]
    if not np.min(alpha) > 0:
        return False
    if not seidmann:
        # Normal usage is necessary, not sufficient: pfqn_panaceald also
        # returns NaN when the retained terms of its asymptotic series do not
        # decrease, which happens at small populations close to saturation.
        # The run evaluates the constant at N and at every N-e_r, so the
        # report asks the kernel itself at those populations.
        from ...api.pfqn.ncld import pfqn_panaceald
        if np.isnan(pfqn_panaceald(Lq, Nchain, Ztot, muq)[1]):
            return False
        for jr in np.flatnonzero(Nchain > 0):
            Nr = Nchain.copy()
            Nr[jr] -= 1
            if np.isnan(pfqn_panaceald(Lq, Nr, Ztot, muq)[1]):
                return False
    return True


def _nc_lc_refusal(sn, method) -> str:
    """Why 'lc'/'lc.ue' (Birman-Kogan load concealment) cannot run, or ''.

    Refused when a populated closed chain with no think demand has its whole
    demand at one queueing station that another populated chain also visits:
    that station is always busy and the concealment's residual capacity for
    the other chains is zero. Mirrors the MATLAB nc_method_refusal block.
    """
    from ...api.sn.demands import sn_get_demands_chain
    dem = sn_get_demands_chain(sn)
    Lchain = np.asarray(dem.Lchain, dtype=float)
    Nchain = np.asarray(dem.Nchain, dtype=float).flatten()
    M = int(sn.nstations)
    nservers = np.asarray(sn.nservers, dtype=float).flatten()[:M]
    is_is = np.isinf(nservers)
    popd = np.isfinite(Nchain) & (Nchain > 0)
    Lq = Lchain[~is_is, :]
    Lz = np.sum(Lchain[is_is, :], axis=0) if np.any(is_is) else np.zeros(Nchain.size)
    for jr in np.flatnonzero(popd):
        at = np.flatnonzero(Lq[:, jr] > 0)
        others = popd.copy()
        others[jr] = False
        if at.size == 1 and not Lz[jr] > 0 and np.any(Lq[at[0], others] > 0):
            return ("Method '%s' (Birman-Kogan load concealment) does not apply: a closed "
                    "chain with no think time is confined to a single queueing station shared "
                    "with other chains, so that station is always busy and the residual "
                    "capacity the concealment hands the other chains is zero. Use 'exact', "
                    "'default' or another approximate method instead." % method)
    return ''


def _closed_queueing_stations(sn) -> int:
    """How many queueing (non-infinite-server) stations carry demand from a
    CLOSED chain.

    That is the row count L reaches pfqn_nc and pfqn_comomrm_ld with, once the
    delay rows have been folded into Z and the zero-demand rows dropped. Zero
    when the model has no closed population at all.
    """
    from ...api.sn.demands import sn_get_demands_chain
    dem = sn_get_demands_chain(sn)
    Lchain = np.asarray(dem.Lchain, dtype=float)
    Nchain = np.asarray(dem.Nchain, dtype=float).flatten()
    closed = np.isfinite(Nchain) & (Nchain > 0)
    if not np.any(closed):
        return 0
    nservers = np.asarray(sn.nservers, dtype=float).flatten()
    nq = 0
    for i in range(int(sn.nstations)):
        if np.isinf(nservers[i]):
            continue
        if np.any(np.abs(Lchain[i, closed]) > 1e-8):
            nq += 1
    return nq


def _is_noreentrant_cache(sn) -> bool:
    """The Source-Cache-Sink model solver_nc_cache_analyzer serves."""
    nt = _nodetypes(sn)
    if int(getattr(sn, 'nclosedjobs', 0) or 0) != 0 or nt.size != 3:
        return False
    return sorted(nt.tolist()) == sorted([int(NodeType.SOURCE), int(NodeType.CACHE),
                                          int(NodeType.SINK)])


def nc_lcfs_refusal(sn) -> str:
    """May the paired LCFS / LCFS-PR route of solver_nc run on this model?

    '' when it may (or when the model has no LCFS station), otherwise the
    reason. A non-preemptive LCFS station is served by the lcfsqn convolution
    alone (pfqn_lcfsqn_ca), on the closed two-station network of one LCFS and
    one LCFS-PR station: it reads the two stations' per-class rates and the
    per-class populations and nothing else, so a third station, a self-loop, a
    server count above one, a rate lattice, a switching class or an open chain
    has no term in the product form. Mirrors MATLAB nc_lcfs_refusal.m, rule for
    rule and in its order.
    """
    from ...lang.base import SchedStrategy
    sched = getattr(sn, 'sched', None) or {}
    M = int(sn.nstations)

    def _named(i, name):
        return getattr(sched.get(i), 'name', None) == name

    lcfs = [i for i in range(M) if _named(i, SchedStrategy.LCFS.name)]
    if not lcfs:
        return ''
    lcfspr = [i for i in range(M) if _named(i, SchedStrategy.LCFSPR.name)]
    if not lcfspr:
        return 'LCFS scheduling requires a paired LCFS-PR station.'
    if len(lcfs) != 1 or len(lcfspr) != 1:
        return 'LCFS NC requires exactly one LCFS and one LCFS-PR station.'
    if M != 2:
        return ('LCFS NC requires a two-station network: pfqn_lcfsqn_ca convolves the LCFS and '
                'LCFS-PR stations only, so any other station would be dropped from the answer.')
    if np.any(np.isinf(np.asarray(sn.njobs, dtype=float))) or _has_nodetype(sn, NodeType.FORK):
        return 'LCFS NC requires a closed queueing network.'
    K = int(sn.nclasses)
    if int(sn.nchains) != K:
        return ('LCFS NC requires one class per chain: the convolution is over per-class '
                'populations with one rate per class at each station, which a switching chain has not.')
    rt = np.asarray(sn.rt)
    for ist in (lcfs[0], lcfspr[0]):
        isf = int(sn.stationToStateful[ist])
        for r in range(K):
            if rt[isf * K + r, isf * K + r] > 0:
                return 'LCFS NC does not support self-loops at stations.'
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    if any(float(nservers[i]) != 1.0 for i in (lcfs[0], lcfspr[0])):
        return ('LCFS NC requires single-server LCFS and LCFS-PR stations: the order-dependent '
                'product form is stated for one server at each, and the convolution reads no server count.')
    lld = getattr(sn, 'lldscaling', None)
    if (lld is not None and np.size(lld) > 0) or getattr(sn, 'cdscaling', None) \
            or getattr(sn, 'jdscaling', None):
        return ('LCFS NC does not support load-, class- or joint-dependent rates: those routes '
                '(solver_ncld, solver_nc_conv) never reach the LCFS arm and would serve the station as '
                'an ordinary product-form queue.')
    return ''


def nc_method_refusal(sn, method, options=None, for_report=True) -> str:
    """'' when METHOD may run on SN, else the reason it may not, in the words
    the analyzer refuses with.

    ``for_report`` says WHICH QUESTION IS BEING ASKED, and for two method names
    the two questions have different answers:

    ``True``
        "should ``model.help()`` offer this pair?" A pair that comes back as a
        table of zeros must not be offered, so the answer is no.
    ``False``
        "what does the reference DO when asked for it by name?" For 'mmint2' and
        'gleint' outside their shape the reference deliberately WARNS AND RETURNS
        A ZERO TABLE (pfqn_nc.m, case {'mmint2','gleint'}: lG = [] and return,
        unconditionally), and a caller who names the method keeps that answer.

    THE ASYMMETRY IS A RULING, NOT AN OVERSIGHT (2026-07-25, reaffirmed when this
    gate was added): the report answers "should this be offered" and the run
    answers "what does the reference do". 'comomld' is NOT in that bucket --
    pfqn_comomrm_ld raises 'The solver accepts at most a single queueing
    station.' natively -- so it is refused on both paths.
    """
    from ...api.sn.predicates import (sn_has_dps, sn_has_open_classes, sn_is_mm1k_loss)
    from .solver_nc_dps_analyzer import nc_is_dps_model
    from .solver_nc_oi_analyzer import nc_is_oi_model

    if sn is None:
        return ''
    m = str(method or 'default').lower()

    # The discrete-time route answers for itself: nc_is_dt_model decides
    # admissibility on the slot lattice, and every gate below is written about a
    # continuous-time queueing network.
    if _is_slotted(options):
        return ''

    # -- discriminatory processor sharing ---------------------------------
    # Morrison's heavy-usage expansion is the ONLY NC route that can see the DPS
    # weights; every other method builds a product-form normalizing constant
    # that silently drops them and answers with the egalitarian-PS network,
    # which is a wrong number rather than a coarse one.
    if nc_is_dps_model(sn):
        if m not in ('default', 'morrison'):
            return ("SolverNC: method %s cannot represent the DPS weights of a discriminatory "
                    "processor-sharing station; it would return the egalitarian-PS network. Use "
                    "method 'default' or 'morrison' (npfqn_dps_morrison), SolverMVA, SolverFLD or "
                    "SolverCTMC." % method)
        return ''
    if sn_has_dps(sn):
        # A DPS station outside Morrison's shape. SchedStrategy_DPS is declared
        # in the feature set because a boolean feature cannot express "this shape
        # only"; this is that imperative half.
        return ("SolverNC analyzes a discriminatory processor-sharing station only in the shape "
                "Morrison's expansion is derived for: a CLOSED network of exactly two stations, one "
                "infinite-server (think) station and one single-server DPS station, exponential "
                "service, each class visiting the two equally often. Use SolverMVA, SolverFLD or "
                "SolverCTMC for any other DPS model.")
    if m == 'morrison':
        # The method named on a model that is not the shape at all -- not even a
        # DPS station in it. Left ungated it reaches no route of its own and
        # falls through to the ordinary normalizing-constant path, which would
        # answer the product-form model UNDER THE CALLER'S LABEL.
        return ("SolverNC: method 'morrison' is the heavy-usage expansion of a CLOSED network of exactly two "
                "stations, one infinite-server (think) station and one single-server DPS station "
                "with exponential service, which this model is not. Remove the method option to let "
                "SolverNC choose, or use SolverMVA, SolverFLD or SolverCTMC.")

    # -- Krzesinski state-dependent routing -------------------------------
    # An SDR model is intercepted by solver_nc_sdr_analyzer whatever the method
    # says, so reaching the second test means the model declares none.
    if getattr(sn, 'sdr', None):
        return ''
    if m in ('sdr', 'sdr.mva'):
        return ("SolverNC: method %s requires state-dependent routing, which this model does not declare."
                % method)

    # -- Matching (FCFM) node ----------------------------------------------
    # The only NC route is solver_nc_matching_analyzer (qsys_match_fcfm), which
    # reads no method name beyond 'default'/'exact'. Every other method would
    # read the placeholder rates lambda(N(r)) as service rates of a queue.
    from .solver_nc_matching_analyzer import sn_is_matching_model, sn_matching_refusal
    if sn_is_matching_model(sn)[0]:
        if m not in ('default', 'exact'):
            return ("Method '%s' cannot represent a Matching node; use method 'default' or "
                    "'exact' (qsys_match_fcfm), or SolverCTMC." % method)
        return sn_matching_refusal(sn)

    # -- stochastic Petri net ---------------------------------------------
    # A net is served only by the MDD-rec route, and none of the gates below --
    # written about stations, capacities and the queueing-network product form --
    # says anything about a net. spn_pf decides its product-form class, by name.
    if _has_nodetype(sn, NodeType.PLACE):
        if m not in ('default', 'rec'):
            return ("SolverNC: a stochastic Petri net is solved by the MDD-rec route; method '%s' is a "
                    "normalizing-constant algorithm for queueing networks. Use 'rec' or 'default'"
                    % method)
        return ''

    # -- order-independent stations ---------------------------------------
    # Every method other than the four listed reads sn.rates, which holds only
    # the single-job rate mu([r]) of an OI station: the rank rate mu(n) is
    # silently dropped and the answer is that of an ordinary queue.
    if nc_is_oi_model(sn):
        if m not in ('default', 'exact', 'is', 'sampling'):
            return ("SolverNC: method '%s' cannot represent the rank rate mu(n) of an order-independent "
                    "station; use method 'default' or 'exact' (pfqn_ncoi), 'is', SolverMVA, or "
                    "SolverCTMC." % method)
        # What each OI route then refuses on its own shape (a finite buffer at
        # an open OI station, an open model under the sampler, ...) is in
        # nc_oi_refusal, which the analyzers ask too (MATLAB nc_method_refusal.m).
        from .solver_nc_oi_analyzer import nc_oi_refusal
        return nc_oi_refusal(sn, 'pas' if m in ('is', 'sampling') else 'oi')

    # -- the paired LCFS network -------------------------------------------
    # A non-preemptive LCFS station is served by the lcfsqn convolution alone,
    # on the closed two-station LCFS + LCFS-PR shape of nc_lcfs_refusal, and
    # that convolution reads no method name.
    lcfs_reason = nc_lcfs_refusal(sn)
    if lcfs_reason:
        return lcfs_reason
    if any(getattr(v, 'name', None) == 'LCFS' for v in (getattr(sn, 'sched', None) or {}).values()):
        if m not in ('default', 'exact'):
            return ("Method '%s' has no route on the paired LCFS / LCFS-PR network, which "
                    "solver_nc_lcfsqn answers by its own convolution (pfqn_lcfsqn_ca) whatever the method "
                    "says. Use 'default' or 'exact'." % method)
        return ''

    # -- caches ------------------------------------------------------------
    # 'rayint' and 'spm' both name the SPM saddle point of a cache (and, on a
    # retrieval model, the ray/WKB delayed-hit expansion), so they are
    # admissible here and nowhere else. Three cache routes, three name sets
    # (mirrors matlab/src/solvers/NC/nc_method_refusal.m):
    #   Source-Cache-Sink     solver_nc_cache_analyzer switches on exact / sampling
    #                         and sends EVERY other name to the SPM saddle point;
    #   open retrieval cache  solver_nc_retrieval_analyzer reads 'rayint' and
    #                         answers every other name with the exact recurrences;
    #   cache-queueing        da_cacheqn takes exact or SPM for the cache and hands
    #                         the name to the network solve, where pfqn_nc has no
    #                         arm for 'rayint'/'spm' and raises on a closed chain.
    # cache_prob_erec, which 'exact' uses on the first and the third, is exact for
    # the exchangeable (RR/FIFO) family only.
    if _has_nodetype(sn, NodeType.CACHE):
        ci = int(np.flatnonzero(_nodetypes(sn) == int(NodeType.CACHE))[0])
        nodeparam = getattr(sn, 'nodeparam', None)
        if isinstance(nodeparam, dict):
            ch = nodeparam.get(ci)
        else:
            ch = nodeparam[ci] if nodeparam is not None and len(nodeparam) > ci else None
        has_retrieval = int(_param(ch, 'retrieval_system_capacity', 0) or 0) > 0
        if _is_noreentrant_cache(sn):
            if m not in ('default', 'exact', 'sampling', 'rayint', 'spm'):
                return ("SolverNC: Method '%s' has no route on a Source-Cache-Sink model: "
                        "solver_nc_cache_analyzer would answer it with the SPM saddle point under that "
                        "name. Use 'default' (or 'spm'/'rayint'), 'exact' or 'sampling'." % method)
        elif has_retrieval and _has_nodetype(sn, NodeType.SOURCE):
            if m not in ('default', 'exact', 'rayint'):
                return ("SolverNC: Method '%s' has no route on a delayed-hit retrieval cache: "
                        "solver_nc_retrieval_analyzer would answer it with the exact recurrences under "
                        "that name. Use 'default', 'exact' or 'rayint'." % method)
        elif m in ('rayint', 'spm') and int(getattr(sn, 'nclosedjobs', 0) or 0) > 0:
            return ("SolverNC: Method '%s' names the SPM saddle point of an isolated cache; on an "
                    "integrated cache-queueing model the name is handed to the network solve, where "
                    "pfqn_nc has no arm for it. Use 'default' (SPM cache, default network) or 'exact'."
                    % method)
        if m == 'exact' and not has_retrieval:
            rs = _param(ch, 'replacestrat', _param(ch, 'replacement', None))
            # cache_prob_erec is exact for the exchangeable (RR/FIFO) family
            # only; anything else has to take the approximate route.
            if rs is not None and int(rs) not in (int(ReplacementStrategy.RR),
                                                  int(ReplacementStrategy.FIFO)):
                return ("SolverNC: NC does not support exact solution of the specified cache replacement "
                        "policy; use the default (approximate) method or SolverCTMC.")
        return ''
    if m in ('rayint', 'spm'):
        return ("SolverNC: method %s names the SPM saddle point of a cache and, on a retrieval model, the "
                "ray/WKB delayed-hit expansion; this model declares no Cache node." % method)

    # -- the maximum-entropy route reads ONE service law --------------------
    # solver_nc_mem builds Kouvatsos's GE/GE/1/N from the first two moments of a
    # SINGLE service law -- neither it nor solver_nc_mem_supports mentions
    # lldscaling, cdscaling or jdscaling -- so a station declaring one is
    # answered with the UNSCALED queue. That is worse than it looks: 'mem' is
    # also the one name exempt from the binding-capacity gate, so on a finite
    # buffer it is the last route standing and the silent answer is the one the
    # caller gets. A method that cannot read a declared field has no feature
    # name for it.
    _lld = getattr(sn, 'lldscaling', None)
    if m == 'mem' and ((_lld is not None and np.size(_lld) > 0)
                       or getattr(sn, 'cdscaling', None)
                       or getattr(sn, 'jdscaling', None)):
        return ("SolverNC: method 'mem' is the maximum-entropy GE/GE/1/N of solver_nc_mem, which "
                "reads the first two moments of ONE service law and cannot apply a declared "
                "load-, class- or joint-dependent rate. Use SolverMVA, SolverCTMC or SolverLDES.")

    # -- single-station M/M/1/K with tail drop -----------------------------
    # Answered exactly by the probability-based qsys_mm1k_loss branch, which
    # reads no method name at all, so no method name gate below applies to it.
    if sn_is_mm1k_loss(sn):
        return ''

    # -- loss networks and finite capacity regions -------------------------
    is_lossn, has_lossn_shape = nc_is_lossn_model(sn)
    if is_lossn:
        # The loss-network analyzer switches on its seven method names and would
        # answer any other name with the residue transform ('exact') under that name.
        if m not in ('default', 'exact', 'ms', 'erlangfp', 'asy', 'rec', 'mci'):
            return ("Method '%s' has no route on a loss network, which solver_nc_lossn_analyzer "
                    "would answer with the residue transform under that name. Use 'default', "
                    "'exact' (or 'ms'), 'rec', 'erlangfp', 'asy' or 'mci'." % method)
        return ''
    if has_lossn_shape:
        return ("SolverNC does not support finite capacity regions with WAITQ (blocking) policy. "
                "Use DROP policy instead.")
    if m in ('ms', 'erlangfp', 'asy'):
        return ("SolverNC: method %s is admissible only on a loss network (open model, one DROP region "
                "holding a single Delay)." % method)
    if m == 'rec':
        return ("SolverNC: method rec is the MDD-rec route, admissible on a stochastic Petri net or on a "
                "loss network (open model, one DROP region holding a single Delay); this model is "
                "neither.")
    if int(getattr(sn, 'nregions', 0) or 0) > 0:
        # NC does not enforce an aggregate region limit on queueing stations;
        # refuse rather than silently return the unconstrained answer.
        return ("SolverNC: this model uses a Finite Capacity Region (addRegion) on queueing "
                "stations, which is not supported by SolverNC. Use SolverCTMC, SolverSSA, SolverLDES or SolverJMT, or setCapacity for "
                "a single-station limit.")

    # -- class- and joint-dependent rates: closed only -----------------------
    # A model with sn.cdscaling or sn.jdscaling is diverted, on every route and
    # whatever the method, to solver_nc_conv, Sauer's multichain convolution.
    # That recursion is defined on the CLOSED population lattice and holds no
    # position for an open chain, so solver_nc_conv rounds Nchain and raises.
    # The rule is a CONJUNCTION -- class dependence AND an open chain -- which a
    # boolean feature set cannot express, so it lives here; said here as well as
    # at the run so the report and the run agree, or findSolver would offer
    # every NC row on a model no NC route can answer.
    if bool(getattr(sn, 'cdscaling', None)) or bool(getattr(sn, 'jdscaling', None)):
        if sn_has_open_classes(sn):
            return ("SolverNC: class- or joint-dependent rates are solved by the convolution of "
                    "solver_nc_conv, Sauer's multichain recursion on the CLOSED population "
                    "lattice, which holds no position for an open chain; this model is open or "
                    "mixed. Use SolverMVA, SolverCTMC or SolverLDES.")
        # The convolution reads sn.nservers only to tell a delay from a queue and
        # never reads sn.lldscaling: a c-server or load-dependent station beside a
        # class-dependent one would be solved as a single fixed-rate server.
        # Refused rather than answered wrongly, the same pattern as the residual
        # FCR above. A COUNT and a CONJUNCTION, so no feature set can say it.
        _ns = np.asarray(sn.nservers, dtype=float).ravel() if sn.nservers is not None else np.array([])
        _has_multi = bool(np.any(np.isfinite(_ns) & (_ns > 1.0)))
        _lld = getattr(sn, 'lldscaling', None)
        _has_lld = _lld is not None and np.asarray(_lld).size > 0
        if _has_multi or _has_lld:
            return ("SolverNC: class- or joint-dependent rates are solved by the convolution of "
                    "solver_nc_conv, which reads no server count above one and no load-dependent "
                    "rate lattice; fold the multiserver capacity into the class-dependent handle, "
                    "or use SolverMVA or SolverCTMC.")

    # -- PANACEA's domain ---------------------------------------------------
    # Normal usage is a property of the demands rather than of a declared
    # construct, so it has no feature name; an open chain is refused earlier by
    # the closed-population feature set of the load-dependent evaluators.
    #
    # BOTH TOKENS ARE GATED, because pfqn_ncld evaluates 'pana' and
    # 'panald' with the SAME pfqn_panaceald -- its case label is
    # ('pana', 'panald') -- so on a model carrying a rate lattice the
    # load-INDEPENDENT name reaches the load-dependent expansion and raises with
    # it. Off that lattice 'pana' takes its own pfqn_nc arm, which warns and
    # returns an empty constant rather than raising, so it is left alone there.
    # Class- or joint-dependent scaling diverts the whole model to
    # solver_nc_conv, which never reads the method at all.
    if m in ('pana', 'panald') and not sn_has_open_classes(sn):
        diverted_to_conv = (bool(getattr(sn, 'cdscaling', None))
                            or bool(getattr(sn, 'jdscaling', None)))
        lld = getattr(sn, 'lldscaling', None)
        reaches_ld_kernel = m == 'panald' or (lld is not None and np.size(lld) > 0)
        if not diverted_to_conv and reaches_ld_kernel and not nc_is_normal_usage(sn):
            reason = ("The model is not in normal usage, or the retained terms of the 'panald' "
                      "asymptotic series do not decrease at this population, so the expansion "
                      "does not apply. Use 'exact', 'clw' or an approximate load-dependent method "
                      "instead.")
            if m == 'pana':
                reason = ("Method 'pana' reaches the load-dependent kernel on this model, "
                          "where pfqn_ncld evaluates it as 'panald'. " + reason)
            return reason
        # Off the lattice 'pana' is gated for the REPORT ONLY, like 'mmint2':
        # pfqn_panacea returns NaN outside normal usage and pfqn_nc answers with
        # an empty constant, so the run renders an empty table under that name.
        # The question is asked in the Seidmann form solver_nc hands pfqn_nc.
        if (for_report and not diverted_to_conv and not reaches_ld_kernel
                and not nc_is_normal_usage(sn, 'seidmann')):
            return ("The model is not in normal usage, so the 'pana' asymptotic expansion "
                    "does not apply (pfqn_panacea returns NaN and the analyzer an empty table). "
                    "Use 'exact', 'clw' or 'default' instead.")

    # -- Birman-Kogan load concealment ---------------------------------------
    # pfqn_bklc solves each chain as a single-chain network on the RESIDUAL
    # capacity 1 - (sum of the other chains' utilizations) of every station. A
    # closed chain whose whole demand sits at ONE queueing station with no
    # think demand (a SelfLoopingClass, or a chain routed only there) keeps
    # that station busy all the time, so its single-chain MVA takes X = A/L and
    # the residual left to every other chain sharing the station is zero. Those
    # chains then collapse to X ~ FineTol and R ~ 1e7 (R = 6.7e7 against an
    # exact 2.0 on a repairman model with a two-job SelfLoopingClass at its
    # queue): a structural limit of the approximation, refused on both paths.
    if m in ('lc', 'lc.ue'):
        reason = _nc_lc_refusal(sn, m)
        if reason:
            return reason

    # -- the single-queueing-station recursions ------------------------------
    # Two families are stated for a model with a delay and ONE queueing station,
    # and neither can say so with a feature name: it is a COUNT, and a feature
    # set has no arithmetic. pfqn_nc states it for 'mmint2'/'gleint' in those
    # words and pfqn_comomrm_ld raises 'The solver accepts at most a single
    # queueing station.' 'comom' is the same recursion at fixed rates: pfqn_nc
    # raises for it on a multiclass model with more than one queue, and on a
    # single-class one the queue-length step augments the model with an auxiliary
    # class and raises there, so the rule is the station count alone.
    #
    # The count is taken over the CLOSED chains only, and the rule is inactive
    # without a closed population, because pfqn_nc answers an open network with
    # the exact open formulas BEFORE its method switch -- the method name is never read
    # there, so a purely open model with three queues runs these names correctly
    # today and must go on doing so.
    # 'mmint2' and 'gleint' are gated for the REPORT ONLY: pfqn_nc answers them
    # with an empty constant and the caller renders a table of zeros, which is a
    # pair the report must not offer and a run the reference nonetheless
    # performs. See for_report above.
    if m in ('comom', 'comomld') or (for_report and m in ('mmint2', 'gleint')):
        nq = _closed_queueing_stations(sn)
        if nq > 1:
            if m == 'comomld':
                return ("SolverNC: method 'comomld' is the load-dependent CoMoM recursion, and "
                        "pfqn_comomrm_ld accepts at most a single queueing station; this model "
                        "has %d." % nq)
            if m == 'comom':
                return ("SolverNC: method 'comom' is the CoMoM recursion of pfqn_comomrm, which "
                        "accepts at most a single queueing station; this model has %d. Use "
                        "'default' or 'ca' for an exact normalizing constant, or SolverJMT with "
                        "method 'jmva.recal'." % nq)
            return ("SolverNC: the '%s' method requires a model with a delay and a single "
                    "queueing station; this model has %d." % (method, nq))

    # -- 'exact' outside its domain ----------------------------------------
    if m == 'exact':
        nservers = np.asarray(sn.nservers, dtype=float).flatten()
        njobs = np.asarray(sn.njobs, dtype=float).flatten()
        multiserver = bool(np.any(nservers[np.isfinite(nservers)] > 1))
        # An open or mixed multiserver model IS served exactly: the 'exact' arm
        # represents each c-server station as mu(n)=min(n,c) and solver_ncld's
        # mixed route solves it (nc_method_refusal.m). Only
        # config.multiserver='seidmann' keeps the surrogate, which is not exact.
        if (multiserver and np.any(np.isinf(njobs)) and options is not None
                and nc_multiserver_policy(options) == 'seidmann'):
            return ("SolverNC: NC solver cannot provide exact solutions for open or mixed queueing "
                    "networks under config.multiserver='seidmann'. Remove the 'exact' option "
                    "or the config.multiserver setting.")
        # The fork-join fixed point hands the inner NC solve the MMT image, whose parallelism
        # rides on OPEN auxiliary classes, so the inner model is mixed (nc_method_refusal.m:462).
        if multiserver and _has_nodetype(sn, NodeType.FORK):
            return ("SolverNC: NC solver cannot provide exact solutions for a fork-join model with a "
                    "multiserver station: the fork-join transformation carries the parallelism as "
                    "open auxiliary classes, so the inner model is mixed. Remove the 'exact' option.")
        scaling = ((sn.lldscaling is not None and np.size(sn.lldscaling) > 0)
                   or bool(getattr(sn, 'cdscaling', None))
                   or bool(getattr(sn, 'jdscaling', None)))
        finite = njobs[np.isfinite(njobs)]
        fractional = bool(finite.size and np.any(np.abs(finite - np.floor(finite)) > 1e-12))
        if (scaling or multiserver) and fractional:
            # The load-dependent analyzer interpolates a fractional population
            # between the two integer neighbours, which is an approximation, so
            # it refuses the exactness the caller asked for by name.
            return ("SolverNC: NC load-dependent solver cannot provide exact solutions for fractional "
                    "populations.")
    return ''
