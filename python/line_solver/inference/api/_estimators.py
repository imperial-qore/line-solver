"""Estimator implementations dispatched from ParamEstimator.

Each function takes (self, nodes) where self is a ParamEstimator instance.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""
import copy

import numpy as np
from scipy.optimize import nnls, minimize

from line_solver import (MetricType, SchedStrategy, Network, Delay, Queue, Exp,
                         ClosedClass, SolverMVA, SolverCTMC, EventType, Source)

from line_solver.inference.api.infer_qmle import infer_qmle
from line_solver.inference.api.infer_mlps import infer_mlps
from line_solver.inference.api.infer_fmlps import infer_fmlps
from line_solver.inference.api.infer_gibbs import infer_gibbs as _infer_gibbs
from line_solver.inference.api.infer_compute_ql_at_arrival import infer_compute_ql_at_arrival
from line_solver.api.io.errors import LineInputError, LineUnsupportedError, LineUnsupportedValueError


def estimator_ubr(se, nodes):
    """Utilization-Based Regression."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()

    avg_aggr_util = None
    if np.isfinite(node.getNumberOfServers()):
        U = se.get_aggr_util(node)
        if U is not None:
            avg_aggr_util = U.data * node.getNumberOfServers()

    is_util_known = np.zeros(sn.nclasses, dtype=bool)
    avg_util = [None] * sn.nclasses
    avg_arvr = [None] * sn.nclasses
    for r in range(sn.nclasses):
        jc = se.model.getClasses()[r]
        Ur = se.get_util(node, jc)
        if Ur is not None:
            avg_util[r] = Ur.data * node.getNumberOfServers()
            is_util_known[r] = True
        arvr = se.get_arvr(node, jc)
        if arvr is None:
            raise ValueError(f'Arrival rate data for class {r + 1} is missing.')
        avg_arvr[r] = arvr.data

    # Check dimensions match
    n = len(avg_arvr[0])
    avg_a = np.column_stack(avg_arvr)
    sum_ur = np.zeros(n)
    for r in range(sn.nclasses):
        if is_util_known[r]:
            sum_ur += avg_util[r]

    est_val = np.zeros(sn.nclasses)

    # Known per-class utilization
    for r in np.where(is_util_known)[0]:
        x, _ = nnls(avg_a[:, r:r + 1], avg_util[r])
        est_val[r] = x[0]

    # Unknown classes: use aggregate utilization
    unknown = ~is_util_known
    if np.any(unknown) and avg_aggr_util is not None:
        residual_util = avg_aggr_util - sum_ur
        est_unknown, _ = nnls(avg_a[:, unknown], residual_util)
        est_val[unknown] = est_unknown

    return est_val


def estimator_ubo(se, nodes):
    """Utilization-Based Optimization (Liu et al. 2006)."""
    sn = se.model.refreshStruct() or se.model.getStruct()

    avg_u_list = []
    avg_arvr_dict = {}
    avg_respt_dict = {}

    for n_idx in range(len(nodes)):
        node = nodes[n_idx]
        if np.isfinite(node.getNumberOfServers()):
            U = se.get_aggr_util(node)
            if U is not None:
                avg_u_list.append(U.data * node.getNumberOfServers())

        for r in range(sn.nclasses):
            jc = se.model.getClasses()[r]
            arvr = se.get_arvr(node, jc)
            if arvr is None:
                raise ValueError(f'Arrival rate data for node {n_idx + 1} class {r + 1} missing.')
            avg_arvr_dict[(n_idx, r)] = arvr.data
            respt = se.get_respt(node, jc)
            if respt is None:
                raise ValueError(f'Response time data for node {n_idx + 1} class {r + 1} missing.')
            avg_respt_dict[(n_idx, r)] = respt.data

    M_nodes = len(nodes)
    R = sn.nclasses
    n_samples = len(avg_arvr_dict[(0, 0)])

    cpu_util = np.column_stack(avg_u_list) if avg_u_list else np.zeros((n_samples, M_nodes))
    avg_a = np.zeros((n_samples, M_nodes, R))
    avg_r = np.zeros((n_samples, M_nodes, R))
    for n_idx in range(M_nodes):
        for r in range(R):
            avg_a[:, n_idx, r] = avg_arvr_dict[(n_idx, r)]
            avg_r[:, n_idx, r] = avg_respt_dict[(n_idx, r)]

    return _ubo_qp(cpu_util, avg_r, avg_a)


def _ubo_qp(cpu_util, r_avg_times, avg_arvr):
    """Solve UBO as QP."""
    # Clean NaN
    valid = ~np.any(np.isnan(cpu_util), axis=1)
    cpu_util = cpu_util[valid]
    r_avg_times = r_avg_times[valid]
    avg_arvr = avg_arvr[valid]

    # Remove zero throughput
    valid2 = np.sum(np.sum(avg_arvr, axis=2), axis=1) > 0
    cpu_util = cpu_util[valid2]
    r_avg_times = r_avg_times[valid2]
    avg_arvr = avg_arvr[valid2]

    N_exp = cpu_util.shape[0]
    M = cpu_util.shape[1]
    R = r_avg_times.shape[2]
    MR = M * R

    H = np.zeros((MR, MR))
    h = np.zeros(MR)

    for n in range(N_exp):
        rho_n = cpu_util[n, :]
        beta_n = 1.0 / (1.0 - rho_n + 1e-10)

        lambda_n = avg_arvr[n, :, :]  # M x R
        R_n = r_avg_times[n, :, :]  # M x R

        lambda_r = np.sum(lambda_n, axis=0)  # R
        w_n = lambda_r / (np.sum(lambda_r) + 1e-10)

        E_n = np.sum(R_n, axis=0)  # R

        # A_delta: R x MR
        A_delta = np.zeros((R, MR))
        for r in range(R):
            A_delta[r, r * M:(r + 1) * M] = beta_n

        # A_eps: M x MR
        A_eps = np.zeros((M, MR))
        for i in range(M):
            for r in range(R):
                A_eps[i, r * M + i] = lambda_n[i, r]

        W_n = np.diag(w_n)

        H += 2 * (A_delta.T @ W_n @ A_delta + A_eps.T @ A_eps)
        h -= 2 * (A_delta.T @ W_n @ E_n + A_eps.T @ rho_n)

    # Solve QP: min 0.5 * s^T H s + h^T s, s.t. s >= 0
    # Use scipy minimize with bounds
    x0 = np.ones(MR) * 0.1
    bounds = [(0, None)] * MR

    def qp_obj(s):
        return 0.5 * s @ H @ s + h @ s

    def qp_grad(s):
        return H @ s + h

    result = minimize(qp_obj, x0, jac=qp_grad, method='L-BFGS-B', bounds=bounds)
    return result.x.reshape(M, R, order='F')


def estimator_erps(se, nodes):
    """Extended Regression for Processor Sharing."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()

    if node.getSchedStrategy() != SchedStrategy.PS:
        raise LineUnsupportedValueError('ERPS is only available for processor sharing stations.', error_id='LINE:unsupported:Scheduling')

    R = sn.nclasses
    avg_respt = [None] * R
    avg_aqlen = [None] * R

    for r in range(R):
        jc = se.model.getClasses()[r]

        respt = se.get_respt(node, jc)
        if respt is None:
            raise ValueError(f'Response time data for class {r + 1} missing.')
        avg_respt[r] = respt.data

        # Get aggregate queue-length conditional on class-r arrivals
        try:
            from line_solver import Event, EventType as ET
            arv_event = Event(ET.ARV, node, jc)
            aqlen = se.get_aggr_qlen(node, arv_event)
        except (ImportError, TypeError):
            aqlen = se.get_aggr_qlen(node)

        if aqlen is None:
            raise ValueError(f'Arrival queue-length data for class {r + 1} missing.')
        avg_aqlen[r] = aqlen.data

    # Estimate average busy cores
    busy_cores = np.concatenate([np.sum(avg_aqlen[r].reshape(-1, 1), axis=1) for r in range(R)])
    avg_busy_cores = min(np.mean(busy_cores), node.getNumberOfServers())

    est_val = np.zeros(R)
    for r in range(R):
        resp_times = avg_respt[r]
        total_ql = np.sum(avg_aqlen[r].reshape(-1, 1), axis=1) / avg_busy_cores
        x, _ = nnls(total_ql.reshape(-1, 1), resp_times)
        est_val[r] = x[0]

    return est_val


def _eval_struct(model, nodes):
    """Struct for evaluating the model at candidate demands.

    An Exp(NaN) "to be estimated" service compiles to DISABLED with a NaN rate,
    which the visit computation reads as a class that cannot reach the station:
    on an open model every visit then collapses to zero and any solver returns
    zero metrics. The placeholders at ``nodes`` get a unit mean while the struct
    is built, then are restored; visits do not depend on the rate value. Same
    rule as MATLAB's ParamEstimator.getEvalStruct.
    """
    from line_solver.distributions.continuous import Disabled
    classes = model.getClasses()
    held = []
    for nd in nodes:
        for jc in classes:
            try:
                dist = nd.getService(jc)
            except AttributeError:  # a node with no service (Source, Router, ...)
                continue
            if dist is None or isinstance(dist, Disabled):
                continue
            if np.isnan(dist.getMean()):
                nd.setService(jc, Exp(1.0))
                held.append((nd, jc, dist))
    if held:
        model.reset()
    model.refreshStruct()
    sn = copy.deepcopy(model.getStruct())
    for nd, jc, dist in held:
        nd.setService(jc, dist)
    if held:
        model.reset()
    return sn


def estimator_ekf(se, nodes):
    """Extended Kalman Filter resource demand estimator."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()

    avg_u = None
    if np.isfinite(node.getNumberOfServers()):
        U = se.get_aggr_util(node)
        if U is not None:
            avg_u = U.data * node.getNumberOfServers()

    avg_arvr = []
    avg_respt = []
    for r in range(sn.nclasses):
        jc = se.model.getClasses()[r]
        arvr = se.get_arvr(node, jc)
        if arvr is None:
            raise ValueError(f'Arrival rate data for class {r + 1} missing.')
        avg_arvr.append(arvr.data)
        respt = se.get_respt(node, jc)
        if respt is None:
            raise ValueError(f'Response time data for class {r + 1} missing.')
        avg_respt.append(respt.data)

    avg_a = np.column_stack(avg_arvr)
    avg_r = np.column_stack(avg_respt)

    solver_type = se.options.get('solver', SolverMVA)
    x0 = se.options.get('x0', None)

    return _ekf_data(avg_u, avg_r, avg_a, node.getNumberOfServers(),
                     se.options['iter_max'], se.model, node, solver_type, x0,
                     _eval_struct(se.model, [node]))


def _ekf_data(cpu_util, r_avg_times, avg_arvr, num_servers, iter_max,
              model, node, solver_type, x0_init, sn):
    # Clean NaN
    valid = ~np.isnan(cpu_util)
    cpu_util = cpu_util[valid]
    r_avg_times = r_avg_times[valid]
    avg_arvr = avg_arvr[valid]

    # Remove zero throughput
    valid2 = np.sum(avg_arvr, axis=1) > 0
    cpu_util = cpu_util[valid2]
    r_avg_times = r_avg_times[valid2]
    avg_arvr = avg_arvr[valid2]

    R = r_avg_times.shape[1]

    if x0_init is not None:
        x = np.asarray(x0_init, dtype=float).flatten()
        if x.size != R or not np.all(x > 0):
            raise ValueError('ParamEstimator.ekf: x0 must contain one positive demand per class.')
    else:
        r_max = np.max(r_avg_times, axis=0)
        x = np.random.rand(R) * r_max
        zero_start = ~(x > 0)
        x[zero_start] = np.maximum(1e-9, 0.5 * r_max[zero_start])

    p = np.diag(x ** 2)
    m_cov_noise = np.diag(np.full(R + 1, 0.01))
    p_cov_noise = np.eye(R) * 0.001

    # Initialize solver; sn comes from _eval_struct, which keeps the visits of Exp(NaN) placeholders
    st_idx = node.getStationIndex() - 1  # 0-based

    solver = solver_type(model)
    solver_analyzer = _get_solver_analyzer(solver, model, sn, st_idx)

    N_exp = cpu_util.shape[0]
    step_bound = 0.6
    a_min = np.zeros(R)
    a_max = np.full(R, np.inf)

    for n in range(min(N_exp, iter_max)):
        x_n = x.copy()
        P_n = p + p_cov_noise

        step_util = cpu_util[n]
        step_response = r_avg_times[n, :]

        z_n, sn = _get_predicted_measurement(x_n, R, sn, st_idx, solver_analyzer)
        H_n = _get_jacobian(x_n, R, sn, st_idx, solver_analyzer, z_n)
        z = np.concatenate([step_response, [step_util]])
        y_n = z - z_n

        H_nT = H_n.T
        S_n = H_n @ P_n @ H_nT + m_cov_noise
        K_n = P_n @ H_nT @ np.linalg.inv(S_n)

        x = x_n + K_n @ y_n
        x_lower = step_bound * a_min + (1 - step_bound) * x
        x_upper = step_bound * a_max + (1 - step_bound) * x
        x = np.minimum(x_upper, np.maximum(x_lower, x))
        # positivity guard: a step that would make a demand non-positive shrinks the previous estimate instead
        non_pos = ~(x > 0)
        x[non_pos] = (1 - step_bound) * x_n[non_pos]
        p = (np.eye(R) - K_n @ H_n) @ P_n

    return x


def _get_solver_analyzer(solver, model, sn, st_idx):
    """Return a callable that takes sn and returns (Q, U, R, T).

    The analyzer is asked for METHOD 'default', not the 'exact' that
    `SolverMVAOptions()` defaults to, because the likelihood is evaluated on
    whatever model the user brought: exact MVA refuses a network without a
    product form ("Unsupported exact MVA analysis"), which is most open models
    the estimators are pointed at. MATLAB's `estimator_mle` passes
    `SolverMVA.defaultOptions` for the same reason, and 'default' picks exact
    where exact applies and an AMVA where it does not.
    """
    from line_solver.api.solvers.mva.analyzers import solver_mva_analyzer
    from line_solver.api.solvers.mva.handler import SolverMVAOptions

    options = SolverMVAOptions()
    options.method = 'default'

    def analyzer(sn_arg):
        result = solver_mva_analyzer(sn_arg, options)
        return result.QN, result.UN, result.RN, result.TN

    return analyzer


def _get_predicted_measurement(x, R, sn, st_idx, solver_analyzer):
    from line_solver.api.sn.transforms import sn_set_service
    for c in range(R):
        sn_set_service(sn, st_idx, c, 1.0 / x[c], 1.0)
    Q, U, RN, T = solver_analyzer(sn)
    h = np.zeros(R + 1)
    for c in range(R):
        h[c] = RN[st_idx, c]
    h[R] = np.sum(U[st_idx, :])
    return h, sn


def _get_jacobian(x, R, sn, st_idx, solver_analyzer, h0):
    from line_solver.api.sn.transforms import sn_set_service
    delta = 1e-6
    Hx = np.zeros((R + 1, R))
    for c in range(R):
        x_pert = x.copy()
        x_pert[c] += delta
        sn_pert = copy.deepcopy(sn)
        for cc in range(R):
            sn_set_service(sn_pert, st_idx, cc, 1.0 / x_pert[cc], 1.0)
        Q, U_pert, R_pert, T = solver_analyzer(sn_pert)
        h_pert = np.zeros(R + 1)
        for cc in range(R):
            h_pert[cc] = R_pert[st_idx, cc]
        h_pert[R] = np.sum(U_pert[st_idx, :])
        Hx[:, c] = (h_pert - h0) / delta
    return Hx


def estimator_mcmc(se, nodes):
    """Gibbs Sampling MCMC-based optimization."""
    sn = se.model.refreshStruct() or se.model.getStruct()

    Nopen = se.options.get('openPopulation', 100)

    P_pop = np.zeros(sn.nclasses)
    for r in range(sn.nclasses):
        if sn.njobs[r] < np.inf:
            P_pop[r] = sn.njobs[r]
        else:
            P_pop[r] = Nopen

    Z = np.zeros(sn.nclasses)
    classes = se.model.getClasses()
    all_nodes = se.model.getNodes()
    for nd in all_nodes:
        if isinstance(nd, Delay):
            for r in range(sn.nclasses):
                if sn.njobs[r] < np.inf:
                    Z[r] += nd.getService(classes[r]).getMean()
        elif isinstance(nd, Source):
            for r in range(sn.nclasses):
                if sn.njobs[r] == np.inf:
                    lambda_r = 1.0 / nd.getService(classes[r]).getMean()
                    Z[r] = P_pop[r] / lambda_r

    # Per-class samples when every class of the node has them; otherwise the aggregate, which identifies
    # only sum_r Q(i,r), so it is shared equally by the classes (the symmetric split, as no sample tells
    # the classes apart). Mirrors MATLAB estimator_mcmc.m: the aggregate used to fill every class column
    # in full, so a K-class station was fitted to K times its queue length.
    avg_ql_list = []
    for n_idx in range(len(nodes)):
        node = nodes[n_idx]
        cols = []
        for r in range(sn.nclasses):
            qr = se.get_qlen(node, classes[r])
            if qr is None or isinstance(qr, list):
                cols = None
                break
            cols.append(np.asarray(qr.data, dtype=float).ravel())
        if cols is None:
            aqlen = se.get_aggr_qlen(node)
            if aqlen is None:
                raise ValueError(f'Transient queue-length data for node {n_idx + 1} is missing.')
            aggr = np.asarray(aqlen.data, dtype=float).ravel()
            cols = [aggr / sn.nclasses for _ in range(sn.nclasses)]
        avg_ql_list.extend(cols)

    avg_ql = np.column_stack(avg_ql_list)
    # MATLAB stacks the nodes' series vertically (cell2mat of the node x class cell), so N counts
    # samples times nodes
    experiments = avg_ql.shape[0] * len(nodes)
    avg_ql_mean = np.mean(avg_ql, axis=0).reshape(len(nodes), int(sn.nclasses))  # stations x classes

    # visit ratio of each class at each estimated node, to turn demands into mean service times
    esn = _eval_struct(se.model, nodes)
    V = np.zeros((len(nodes), int(sn.nclasses)))
    chains = np.atleast_2d(np.asarray(esn.chains))
    for n_idx, node in enumerate(nodes):
        ist = int(esn.nodeToStation[se.model.get_node_index(node) - 1])
        for r in range(sn.nclasses):
            c = int(np.flatnonzero(chains[:, r])[0])
            V[n_idx, r] = np.asarray(esn.visits[c])[ist, r]

    # prior density of a demand; None keeps the uniform prior on the grid
    prior = se.options.get('prior', None)

    return _mcmc_data(avg_ql_mean, V, experiments, se.options['iter_max'], P_pop, Z, prior)


def _mcmc_data(avg_ql, V, experiments, iter_max, P_pop, Z, prior=None):
    """Gibbs sampler over the demand grid (MATLAB estimator_mcmc.m mcmc_data); returns the posterior mean
    demands divided by the visit ratios V, i.e. mean service times (stations x classes).

    ``prior`` is a callable giving the (unnormalised) prior density of a demand theta, shared by every
    estimated station and class (``options['prior']``); None keeps the uniform prior on the grid."""
    from line_solver.api.pfqn.nc import pfqn_ca, pfqn_nc

    M = avg_ql.shape[0]
    R = avg_ql.shape[1] if avg_ql.ndim > 1 else 1
    if avg_ql.ndim == 1:
        avg_ql = avg_ql.reshape(M, 1)
    P_pop = np.asarray(P_pop, dtype=float).ravel()
    Z = np.asarray(Z, dtype=float).ravel()
    N = experiments

    S = 100
    # a demand cannot exceed 1/X(c) (unit utilization), and X(c) is at least (P(c)-sum_i Q(i,c))/Z(c)
    # when the rest of the population thinks at Z(c); the grid used to stop at max(Q), below the
    # demand itself whenever the queues are short
    upper = float(np.max(avg_ql))
    for c in range(R):
        if Z[c] > 0 and P_pop[c] > np.sum(avg_ql[:, c]):
            upper = max(upper, Z[c] / (P_pop[c] - np.sum(avg_ql[:, c])))
    integral_range = [0.0, upper]
    theta_step = integral_range[1] / 400
    log_prior = np.log(theta_step / (integral_range[1] - integral_range[0]))  # uniform prior

    # exact convolution while the population lattice is small, else pfqn_nc
    exact_g = np.prod(P_pop + 1) <= 1e4
    theta = np.zeros((S + 1, M, R))
    steps = np.arange(0, 401) * theta_step  # integralRange(1):thetaStep:integralRange(2)

    # log prior of each grid demand: the density must be finite and nonnegative on [0, upper] and positive
    # somewhere on it; constant factors cancel in the posterior, so the default adds the same constant
    # to every point
    if prior is None:
        log_prior_steps = np.full(len(steps), log_prior)
    else:
        prior_steps = np.array([float(prior(float(t))) for t in steps])
        if not np.all(np.isfinite(prior_steps)) or np.any(prior_steps < 0) or not np.any(prior_steps > 0):
            raise LineInputError(
                f"estimator_mcmc: options['prior'] must return a finite, nonnegative density on the demand "
                f"grid [0, {integral_range[1]:g}], positive somewhere on it.",
                error_id='LINE:input:Option')
        with np.errstate(divide='ignore'):
            log_prior_steps = np.log(prior_steps)

    for s in range(S):
        sample_theta = theta[s].copy()
        for i in range(M):
            for c in range(R):
                log_posteriors = np.zeros(len(steps))
                for st in range(len(steps)):
                    # the normalizing constant is a function of the candidate demand, so it is
                    # evaluated with theta(i,c) set to it; it used to be computed once per (i,c)
                    # at the current sample, which left the posterior a pure power of theta
                    cand = sample_theta.copy()
                    cand[i, c] = steps[st]
                    if exact_g:
                        _, lG = pfqn_ca(cand, P_pop, Z)
                    else:
                        _, lG, _, _, _ = pfqn_nc(cand, P_pop, Z)
                    with np.errstate(divide='ignore'):
                        log_posteriors[st] = N * avg_ql[i, c] * np.log(steps[st]) - N * lG + log_prior_steps[st]

                probs = np.exp(log_posteriors - np.max(log_posteriors))
                probs /= np.sum(probs)

                cum_prob = np.cumsum(probs)
                u = np.random.rand()
                index = int(np.flatnonzero(u < cum_prob)[0])
                sample_theta[i, c] = steps[index]

        theta[s + 1] = sample_theta

    # posterior mean over the second half of the chain (MATLAB theta(cutoff:end) with 1-based cutoff)
    cutoff = int(round(S / 2))
    return np.mean(theta[cutoff - 1:], axis=0) / V


def estimator_mle(se, nodes):
    """Maximum Likelihood Estimation."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()

    avg_u = None
    if np.isfinite(node.getNumberOfServers()):
        U = se.get_aggr_util(node)
        if U is not None:
            avg_u = U.data * node.getNumberOfServers()

    avg_arvr = []
    avg_respt = []
    for r in range(sn.nclasses):
        jc = se.model.getClasses()[r]
        arvr = se.get_arvr(node, jc)
        if arvr is None:
            raise ValueError(f'Arrival rate data for class {r + 1} missing.')
        avg_arvr.append(arvr.data)
        respt = se.get_respt(node, jc)
        if respt is None:
            raise ValueError(f'Response time data for class {r + 1} missing.')
        avg_respt.append(respt.data)

    avg_a = np.column_stack(avg_arvr)
    avg_r = np.column_stack(avg_respt)

    solver_type = se.options.get('solver', SolverMVA)

    return _mle_data(avg_u, avg_r, avg_a, node.getNumberOfServers(),
                     se.options['iter_max'], se.model, node, solver_type,
                     _eval_struct(se.model, [node]))


def _mle_data(cpu_util, r_avg_times, avg_arvr, num_servers, iter_max,
              model, node, solver_type, sn):
    valid = ~np.isnan(cpu_util)
    cpu_util = cpu_util[valid]
    r_avg_times = r_avg_times[valid]
    avg_arvr = avg_arvr[valid]

    valid2 = np.sum(avg_arvr, axis=1) > 0
    cpu_util = cpu_util[valid2]
    r_avg_times = r_avg_times[valid2]
    avg_arvr = avg_arvr[valid2]

    R = r_avg_times.shape[1]

    st_idx = node.getStationIndex() - 1

    solver = solver_type(model)
    solver_analyzer = _get_solver_analyzer(solver, model, sn, st_idx)

    x0 = np.random.rand(R) * np.max(r_avg_times, axis=0)

    N_exp = cpu_util.shape[0]
    w = avg_arvr / (np.sum(avg_arvr, axis=1, keepdims=True) + 1e-10)

    def objfun(x):
        from line_solver.api.sn.transforms import sn_set_service
        for c in range(R):
            sn_set_service(sn, st_idx, c, 1.0 / x[c], 1.0)
        Q, U_pred, R_pred, T = solver_analyzer(sn)
        pred_r = R_pred[st_idx, :R]
        pred_u = np.sum(U_pred[st_idx, :R])

        delta_j = np.tile(pred_r, (N_exp, 1)) - r_avg_times
        epsi = pred_u * np.ones(N_exp) - cpu_util
        f = np.sum(w * delta_j ** 2) + np.sum(epsi ** 2)
        return f

    x_lb = np.full(R, 1e-8)
    x_ub = np.max(r_avg_times, axis=0)
    bounds = list(zip(x_lb, x_ub))

    result = minimize(objfun, x0, method='L-BFGS-B', bounds=bounds,
                      options={'maxiter': iter_max})
    return result.x


def estimator_mlps(se, nodes):
    """Maximum Likelihood for Processor Sharing."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()
    R = sn.nclasses

    if node.getSchedStrategy() != SchedStrategy.PS:
        raise LineUnsupportedValueError('MLPS is only available for processor sharing stations.', error_id='LINE:unsupported:Scheduling')

    has_open = np.any(sn.njobs == np.inf)
    if has_open:
        eq_model, eq_node = se._build_closed_equivalent_for_ps(node)
    else:
        eq_model = se.model
        eq_node = node

    rt_all, class_all, at_all = [], [], []
    for r in range(R):
        jc = se.model.getClasses()[r]
        arv_data = se.get_arvr(node, jc)
        if arv_data is None:
            raise ValueError(f'Arrival timestamp data for class {r + 1} missing.')
        if not arv_data.is_trace():
            raise ValueError('MLPS requires trace-format arrival data.')

        rt_data = se.get_respt(node, jc)
        if rt_data is None:
            raise ValueError(f'Response time data for class {r + 1} missing.')
        if not rt_data.is_trace():
            raise ValueError('MLPS requires trace-format response time data.')

        n_samples = len(rt_data.data)
        rt_all.append(rt_data.data)
        at_all.append(arv_data.data)
        class_all.append(np.full(n_samples, r + 1, dtype=int))

    rt_arr = np.concatenate(rt_all)
    at_arr = np.concatenate(at_all)
    class_arr = np.concatenate(class_all)

    n = len(at_arr)
    jobid = np.arange(1, n + 1)
    ql = infer_compute_ql_at_arrival(at_arr, jobid, rt_arr, jobid, class_arr, R)

    sort_idx = np.argsort(at_arr)
    rt_sorted = rt_arr[sort_idx]
    class_sorted = class_arr[sort_idx]
    ql = ql[sort_idx, :]

    valid = rt_sorted > 0
    rt_sorted = rt_sorted[valid]
    class_sorted = class_sorted[valid]
    ql = ql[valid, :]

    return infer_mlps(eq_model, eq_node, rt_sorted, class_sorted, ql)


def estimator_fmlps(se, nodes):
    """Fluid Maximum Likelihood for Processor Sharing."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()
    R = sn.nclasses

    if node.getSchedStrategy() != SchedStrategy.PS:
        raise LineUnsupportedValueError('FMLPS is only available for processor sharing stations.', error_id='LINE:unsupported:Scheduling')

    has_open = np.any(sn.njobs == np.inf)
    if has_open:
        eq_model, eq_node = se._build_closed_equivalent_for_ps(node)
        eq_sn = eq_model.refreshStruct() or eq_model.getStruct()
        W = int(np.sum(eq_sn.njobs))
    else:
        eq_model = se.model
        eq_node = node
        W = int(np.sum(sn.njobs))

    rt_all, class_all, at_all = [], [], []
    for r in range(R):
        jc = se.model.getClasses()[r]
        arv_data = se.get_arvr(node, jc)
        if arv_data is None:
            raise ValueError(f'Arrival timestamp data for class {r + 1} missing.')
        if not arv_data.is_trace():
            raise ValueError('FMLPS requires trace-format arrival data.')

        rt_data = se.get_respt(node, jc)
        if rt_data is None:
            raise ValueError(f'Response time data for class {r + 1} missing.')
        if not rt_data.is_trace():
            raise ValueError('FMLPS requires trace-format response time data.')

        n_samples = len(rt_data.data)
        rt_all.append(rt_data.data)
        at_all.append(arv_data.data)
        class_all.append(np.full(n_samples, r + 1, dtype=int))

    rt_arr = np.concatenate(rt_all)
    at_arr = np.concatenate(at_all)
    class_arr = np.concatenate(class_all)

    n = len(at_arr)
    jobid = np.arange(1, n + 1)
    ql = infer_compute_ql_at_arrival(at_arr, jobid, rt_arr, jobid, class_arr, R)

    sort_idx = np.argsort(at_arr)
    rt_sorted = rt_arr[sort_idx]
    class_sorted = class_arr[sort_idx]
    ql = ql[sort_idx, :]

    valid = rt_sorted > 0
    rt_sorted = rt_sorted[valid]
    class_sorted = class_sorted[valid]
    ql = ql[valid, :]

    return infer_fmlps(eq_model, eq_node, rt_sorted, class_sorted, ql, W)


def estimator_qmle(se, nodes):
    """Quick Maximum Likelihood Estimation."""
    sn = se.model.refreshStruct() or se.model.getStruct()
    R = sn.nclasses
    M = len(nodes)

    Nopen = se.options.get('openPopulation', 100)

    N = np.zeros(R)
    for r in range(R):
        if sn.njobs[r] < np.inf:
            N[r] = sn.njobs[r]
        else:
            N[r] = Nopen

    Z = np.zeros(R)
    classes = se.model.getClasses()
    all_nodes = se.model.getNodes()
    for nd in all_nodes:
        if isinstance(nd, Delay):
            for r in range(R):
                if sn.njobs[r] < np.inf:
                    Z[r] += nd.getService(classes[r]).getMean()
        elif isinstance(nd, Source):
            for r in range(R):
                if sn.njobs[r] == np.inf:
                    lambda_r = 1.0 / nd.getService(classes[r]).getMean()
                    Z[r] = N[r] / lambda_r

    Q = np.zeros((M, R))
    for n_idx in range(M):
        for r in range(R):
            jc = classes[r]
            ql_data = se.get_qlen(nodes[n_idx], jc)
            if ql_data is None:
                raise ValueError(f'Queue-length data for node {n_idx + 1} class {r + 1} missing.')
            if isinstance(ql_data, list):
                ql_data = ql_data[0]
            Q[n_idx, r] = np.mean(ql_data.data)

    return infer_qmle(Q, N, Z)


def estimator_gibbs(se, nodes):
    """Gibbs Sampling from trace data."""
    node = nodes[0]
    sn = se.model.refreshStruct() or se.model.getStruct()
    R = sn.nclasses
    nb_cores = node.getNumberOfServers()

    # Build legacy data format
    data = [[] for _ in range(6)]
    for _ in range(R):
        for j in range(6):
            data[j].append(None)

    for r in range(R):
        jc = se.model.getClasses()[r]

        arv_data = se.get_arvr(node, jc)
        if arv_data is None:
            raise ValueError(f'Arrival data for class {r + 1} missing.')
        if arv_data.is_trace():
            data[2][r] = arv_data.data * 1000  # s -> ms
        else:
            raise ValueError('Gibbs requires trace-format arrival data.')

        rt_data = se.get_respt(node, jc)
        if rt_data is None:
            raise ValueError(f'Response time data for class {r + 1} missing.')
        if rt_data.is_trace():
            data[3][r] = rt_data.data
        else:
            raise ValueError('Gibbs requires trace-format response time data.')

        tput_data = se.get_tput(node, jc)
        if tput_data is None:
            raise ValueError(f'Throughput data for class {r + 1} missing.')
        data[5][r] = tput_data.data

    seed = se.options.get('seed')
    rng = None if seed is None else np.random.default_rng(seed)
    return _infer_gibbs(data, nb_cores, se.options['tol'], rng)


def estimator_variational(se, nodes):
    """Variational inference for Markovian queueing networks.

    Estimates service rates from noisy queue-length readings taken over time,
    with the method of I. Perez, G. Casale, "Variational Inference for
    Markovian Queueing Networks", Advances in Applied Probability 53(3), 2021.
    The network is translated into the transition set eta=(i,j,c) of the paper,
    with the transition rate lambda_eta = mu_{i,c} p^c_{i,j}; routing
    probabilities are taken as known and only the station rates of the
    requested nodes are estimated.

    Options read from ``se.options``: epsilon, prior_shape, iter_max, tol,
    ngrid, dt, ymax, nsamples, delta, rate_max, tmax, verbose. The posterior of
    each estimated rate is left in ``se.options['posterior']``.
    """
    from line_solver.api.sn.transforms import sn_rt_stations
    from line_solver.inference.api.infer_variational import (
        VariationalSpec, VariationalOptions, infer_variational)

    sn = se.model.refreshStruct() or se.model.getStruct()
    M = int(sn.nstations)
    R = int(sn.nclasses)
    csmask = np.asarray(sn.csmask, dtype=bool).reshape(R, R)
    if np.any(csmask & ~np.eye(R, dtype=bool)):
        raise LineUnsupportedValueError('The variational estimator does not support class switching.', error_id='LINE:unsupported:ClassSwitch')

    rtst = np.asarray(sn_rt_stations(sn)[0] if isinstance(sn_rt_stations(sn), tuple)
                      else sn_rt_stations(sn), dtype=float)
    sched = np.zeros(M, dtype=int)
    source_idx = []
    # sn.sched may hold the enum member or its raw value, and the value sets
    # differ across codebases, so compare on the value in both cases
    def _sv(x):
        return x.value if hasattr(x, 'value') else int(x)
    shared = set(_sv(x) for x in (SchedStrategy.PS, SchedStrategy.FCFS, SchedStrategy.DPS,
                                  SchedStrategy.GPS, SchedStrategy.SIRO, SchedStrategy.LCFS))
    for i in range(M):
        s = _sv(sn.sched[i])
        if s == _sv(SchedStrategy.INF):
            sched[i] = 0
        elif s == _sv(SchedStrategy.EXT):
            sched[i] = 2
            source_idx.append(i)
        elif s in shared:
            sched[i] = 1
        else:
            raise LineUnsupportedValueError('The variational estimator does not support scheduling %s '
                             'at station %d.' % (str(s), i + 1), error_id='LINE:unsupported:Scheduling')

    # transitions eta = (i,j,c), one per positive routing probability; the
    # pseudo-closed sink-to-source feedback is not a job transition
    arcs = []
    routeprob = []
    for c in range(R):
        for i in range(M):
            for j in range(M):
                if i == j or j in source_idx:
                    continue
                p = rtst[i * R + c, j * R + c]
                if p <= 0:
                    continue
                arcs.append([i + 1, j + 1, c + 1])
                routeprob.append(p)
    if not arcs:
        raise ValueError('The model has no job transitions to infer from.')

    rates = np.asarray(sn.rates, dtype=float).reshape(M, R)
    nservers = np.asarray(sn.nservers, dtype=float).flatten()
    nservers[~np.isfinite(nservers)] = 1.0

    # which station-class rates are being estimated
    estimated = np.zeros((M, R), dtype=int)
    P = 0
    node_station = []
    all_nodes = se.model.getNodes()
    node_pos = dict((id(nd), k) for k, nd in enumerate(all_nodes))
    for nd in nodes:
        if id(nd) not in node_pos:
            raise ValueError('A node handed to the estimator does not belong to the model.')
        i = int(sn.nodeToStation[node_pos[id(nd)]])
        node_station.append(i)
        if i < 0 or i >= M:
            raise ValueError('A node handed to the estimator is not a station.')
        for r in range(R):
            if rates[i, r] > 0 and np.isfinite(rates[i, r]):
                P += 1
                estimated[i, r] = P
    if P == 0:
        raise ValueError('No station-class pair with a positive service rate was selected: the variational estimator centres its Gamma priors on the current rates, so give each unknown service an initial guess instead of NaN.')

    arcparam = np.zeros(len(arcs), dtype=int)
    arcrate = np.full(len(arcs), np.nan)
    for e, arc in enumerate(arcs):
        i, c = arc[0] - 1, arc[2] - 1
        if estimated[i, c] > 0:
            arcparam[e] = estimated[i, c]
        else:
            arcrate[e] = rates[i, c]
            if not (arcrate[e] > 0) or not np.isfinite(arcrate[e]):
                raise ValueError('Station %d class %d has no usable rate to hold fixed.'
                                 % (i + 1, c + 1))

    # observations: QLen timeseries, one column per (station, class) pair
    classes = se.model.getClasses()
    series = {}
    times = set()
    for nd in all_nodes:
        i = int(sn.nodeToStation[node_pos[id(nd)]])
        if i < 0 or i >= M:
            continue
        for r in range(R):
            ql = se.get_qlen(nd, classes[r])
            if ql is None:
                continue
            if isinstance(ql, list):
                if not ql:
                    continue
                ql = ql[0]
            series[(i, r)] = (np.asarray(ql.t, dtype=float).flatten(),
                              np.asarray(ql.data, dtype=float).flatten())
            times.update(series[(i, r)][0].tolist())
    if not series:
        raise ValueError('The variational estimator needs QLen timeseries data.')
    obsTimes = np.array(sorted(times), dtype=float)
    obsData = np.full((obsTimes.size, M * R), np.nan)
    for (i, r), (tv, dv) in series.items():
        for k in range(tv.size):
            pos = np.searchsorted(obsTimes, tv[k])
            if pos < obsTimes.size and obsTimes[pos] == tv[k]:
                obsData[pos, r * M + i] = round(float(dv[k]))

    # population per class bounds both the contamination support and the load
    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    popr = np.zeros(R)
    for r in range(R):
        if np.isfinite(njobs[r]):
            popr[r] = njobs[r]
        else:
            col = obsData[:, r * M:(r + 1) * M]
            col = col[~np.isnan(col)]
            popr[r] = max(1.0, 2.0 * (col.max() if col.size else 1.0))
    obsRange = np.zeros((M, R))
    capacity = np.full((M, R), np.inf)
    for r in range(R):
        obsRange[:, r] = popr[r]
        if np.isfinite(njobs[r]):
            capacity[:, r] = popr[r]

    x0 = np.zeros((M, R))
    refstat = np.asarray(sn.refstat, dtype=int).flatten()
    for r in range(R):
        if np.isfinite(njobs[r]) and njobs[r] > 0:
            ref = int(refstat[r])
            x0[ref if 0 <= ref < M else 0, r] = njobs[r]

    shape0 = float(se.options.get('prior_shape', 1.0))
    alpha0 = np.zeros(P)
    beta0 = np.zeros(P)
    for i in range(M):
        for r in range(R):
            p = estimated[i, r]
            if p > 0:
                alpha0[p - 1] = shape0
                beta0[p - 1] = shape0 / rates[i, r]

    spec = VariationalSpec(arcs=arcs, x0=x0, sched=sched, nservers=nservers,
                           routeprob=routeprob, arcparam=arcparam, arcrate=arcrate,
                           alpha0=alpha0, beta0=beta0, obsTimes=obsTimes, obsData=obsData,
                           obsRange=obsRange, epsilon=float(se.options.get('epsilon', 0.05)),
                           capacity=capacity)
    vopt = VariationalOptions()
    vopt.iter_max = int(se.options.get('iter_max', 20))
    for name in ('tol', 'ngrid', 'dt', 'ymax', 'nsamples', 'delta', 'rate_max', 'tmax', 'verbose'):
        if se.options.get(name, None) is not None:
            setattr(vopt, name, se.options[name])

    out = infer_variational(spec, vopt)
    se.options['posterior'] = np.column_stack([out.alpha, out.beta])
    se.options['bound'] = out.bound

    est_val = np.zeros((len(nodes), R))
    for n_idx, i in enumerate(node_station):
        for r in range(R):
            p = estimated[i, r]
            if p > 0:
                est_val[n_idx, r] = out.meanServiceTime[p - 1]
            elif rates[i, r] > 0:
                est_val[n_idx, r] = 1.0 / rates[i, r]
    return est_val
