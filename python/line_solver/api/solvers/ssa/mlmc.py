"""Split-coupled MLMC for terminal rewards (Anderson--Higham, 1107.2181).

The approximation retains signed counts and evaluates rates on an explicitly
defined extension. Production allocation uses independent, discarded pilots.
Normal intervals describe sampling uncertainty, not certified total error.
"""
from dataclasses import dataclass
from statistics import NormalDist
import numpy as np
from line_solver.api.io.errors import LineNumericalError, LineNumericalValueError


@dataclass
class JumpProcess:
    x0: object
    nu: object
    rates: object
    observe: object


def estimate(problem, time, **kwargs):
    """Generic vector-reward API; ``nu`` has one fixed increment per column."""
    o = dict(absTol=0.1, confidenceLevel=0.95, levels=3, baseSteps=4,
             refinementFactor=2, pilotPaths=64, minPaths=64, maxPaths=1000000,
             maxEvents=1000000, seed=23000)
    unknown = set(kwargs) - set(o)
    if unknown:
        raise ValueError('Unknown MLMC options: ' + ', '.join(sorted(unknown)))
    o.update(kwargs)
    if not np.isscalar(time) or not np.isfinite(time) or time < 0:
        raise ValueError('MLMC time must be finite and nonnegative')
    for key in ('levels', 'baseSteps', 'refinementFactor', 'pilotPaths', 'minPaths',
                'maxPaths', 'maxEvents', 'seed'):
        if not np.isscalar(o[key]) or not np.isfinite(o[key]) or o[key] < 0 or int(o[key]) != o[key]:
            raise ValueError('Invalid MLMC option: ' + key)
        o[key] = int(o[key])
    if (o['levels'] > 20 or o['baseSteps'] < 1 or o['refinementFactor'] < 2
            or min(o['pilotPaths'], o['minPaths'], o['maxPaths']) < 2 or o['maxEvents'] < 1):
        raise ValueError('Invalid MLMC hierarchy or sampling budget')
    if not 0 < o['confidenceLevel'] < 1:
        raise ValueError('Invalid MLMC confidenceLevel')
    x0 = np.asarray(problem.x0, dtype=float).reshape(-1)
    nu = np.asarray(problem.nu, dtype=float)
    if (x0.size == 0 or nu.ndim != 2 or nu.shape[0] != x0.size or not np.all(np.isfinite(nu))
            or np.any(nu != np.floor(nu)) or not np.all(np.isfinite(x0))
            or np.any(x0 < 0) or np.any(x0 != np.floor(x0))):
        raise ValueError('MLMC requires integer increments and nonnegative integer initial counts')
    k = nu.shape[1]

    def rates(x):
        a = np.asarray(problem.rates(x), dtype=float).reshape(-1).copy()
        if a.size != k or np.any(a < 0) or not np.all(np.isfinite(a)) or not np.isfinite(a.sum()):
            raise ValueError('MLMC rates must be finite and nonnegative, including auxiliary states')
        return a

    def observe(x):
        y = np.asarray(problem.observe(x), dtype=float).reshape(-1).copy()
        if not y.size or not np.all(np.isfinite(y)):
            raise ValueError('MLMC rewards must be finite on physical and auxiliary states')
        return y

    initial = observe(x0)
    q = initial.size
    tol = np.asarray(o['absTol'], dtype=float).reshape(-1)
    if tol.size == 1:
        tol = np.repeat(tol, q)
    if tol.size != q or np.any(tol <= 0) or not np.all(np.isfinite(tol)):
        raise ValueError('absTol must be positive, scalar or one per reward')
    nsteps = [o['baseSteps'] * o['refinementFactor'] ** l for l in range(o['levels'] + 1)]
    if nsteps[-1] > o['maxEvents']:
        raise ValueError('MLMC hierarchy exceeds maxEvents per path')
    steps = np.asarray([time / n for n in nsteps])
    if time > 0 and np.any(steps == 0):
        raise ValueError('MLMC time steps underflow; use a coarser grid')
    nl = o['levels'] + 2
    z = -NormalDist().inv_cdf((1 - o['confidenceLevel']) / 2)
    # A local RNG never resets the caller's random stream.
    rng = np.random.default_rng(o['seed'])

    def sample(level):
        x, c, work = x0.copy(), x0.copy(), 0
        if level == 0:
            for _ in range(nsteps[0]):
                x += nu @ rng.poisson(rates(x) * steps[0])
                work += max(k, 1)
            return observe(x), work
        if level <= o['levels']:
            h = steps[level]
            for j in range(nsteps[level]):
                if j % o['refinementFactor'] == 0:
                    ac = rates(c)
                af = rates(x)
                shared = np.minimum(af, ac)
                common = rng.poisson(shared * h)
                x += nu @ (common + rng.poisson((af - shared) * h))
                c += nu @ (common + rng.poisson((ac - shared) * h))
                work += 3 * max(k, 1)
            return observe(x) - observe(c), work
        t, events, h = 0.0, 0, steps[-1]
        for j in range(1, nsteps[-1] + 1):
            ac = rates(c)
            boundary = j * h
            while t < boundary:
                ax = rates(x)
                shared = np.minimum(ax, ac)
                a = np.concatenate((shared, ax - shared, ac - shared))
                total = float(a.sum())
                if not np.isfinite(total):
                    raise LineNumericalValueError('MLMC split rate overflow', error_id='LINE:numerical:Overflow')
                work += 3 * max(k, 1)
                if total == 0:
                    t = boundary
                    break
                dt = rng.exponential(1 / total)
                if t + dt >= boundary:
                    t = boundary
                    break
                if t + dt == t:
                    raise ValueError('MLMC event time cannot advance at this rate')
                channel = int(np.searchsorted(np.cumsum(a), rng.random() * total, side='right'))
                if channel < 2 * k:
                    x += nu[:, channel % k]
                if channel < k or channel >= 2 * k:
                    c += nu[:, channel % k]
                if np.any(x < 0):
                    raise ValueError('MLMC exact process left the nonnegative domain')
                t += dt
                events += 1
                if events > o['maxEvents']:
                    raise ValueError('MLMC exact correction exceeds maxEvents')
        return observe(x) - observe(c), work

    def batch(level, n):
        mean, m2, work = np.zeros(q), np.zeros(q), 0
        for i in range(1, n + 1):
            y, w = sample(level)
            if not np.all(np.isfinite(y)):
                raise LineNumericalValueError('MLMC reward difference overflow', error_id='LINE:numerical:Overflow')
            if y.size != q:
                raise ValueError('MLMC reward dimension changed')
            delta = y - mean
            mean += delta / i
            m2 += delta * (y - mean)
            work += w
        if not np.all(np.isfinite(mean)) or not np.all(np.isfinite(m2)):
            raise LineNumericalValueError('MLMC moment overflow', error_id='LINE:numerical:Overflow')
        return mean, np.maximum(m2 / (n - 1), 0), max(work / n, 1)

    means, variances, pilot = (np.zeros((q, nl)) for _ in range(3))
    costs, counts = np.zeros(nl), np.zeros(nl, dtype=np.int64)
    if time > 0:
        if nl * (o['pilotPaths'] + o['minPaths']) > o['maxPaths']:
            raise ValueError('MLMC minimum sampling allocation exceeds maxPaths')
        for l in range(nl):
            _, pilot[:, l], costs[l] = batch(l, o['pilotPaths'])
        allocation = np.zeros(nl)
        for r in range(q):
            v = pilot[r]
            allocation = np.maximum(allocation, np.ceil(np.sqrt(v * costs).sum()
                                    / (tol[r] / z) ** 2 * np.sqrt(v / costs)))
        allocation = np.maximum(allocation, o['minPaths'])
        if not np.all(np.isfinite(allocation)) or allocation.sum() + nl * o['pilotPaths'] > o['maxPaths']:
            raise ValueError('MLMC pilot allocation exceeds maxPaths; increase budget or tolerance')
        counts = allocation.astype(np.int64)
        for l in range(nl):
            means[:, l], variances[:, l], _ = batch(l, int(counts[l]))
        value = means.sum(axis=1)
        se = np.sqrt((variances / counts).sum(axis=1))
    else:
        value, se = initial, np.zeros(q)
    return dict(estimate=value, standardError=se,
                confidenceInterval=np.column_stack((value - z * se, value + z * se)),
                samplingToleranceMet=z * se <= tol,
                exactCorrectionIncluded=True,
                biasStatus=('zero' if time == 0 else 'zero-discretization-bias'),
                steps=steps, pathsPerLevel=counts, levelMeans=means,
                levelVariances=variances, pilotVariances=pilot, costsPerSample=costs,
                confidenceLevel=o['confidenceLevel'], time=time)


ALLOWED = set(('Source Sink JobSink Queue Delay DelayStation ClassSwitch StatelessClassSwitcher Router Exp Disabled InfiniteServer '
               'SharedServer Server Buffer Dispatcher RandomSource ServiceTunnel '
               'SchedStrategy_EXT SchedStrategy_INF SchedStrategy_PS SchedStrategy_FCFS '
               'RoutingStrategy_PROB RoutingStrategy_RAND OpenClass ClosedClass '
               'SelfLoopingClass MultiServer').split())


def network_problem(model, reward_name=None):
    """Compile a LINE exponential population network, preserving routed channels."""
    from ...sn.network_struct import NodeType
    from ....lang.base import SchedStrategy
    from ....lang.reward_state import RewardState
    # Features are model declarations; derived closed-chain capacities are not
    # physical buffer limits and must not be mistaken for declared capacities.
    used = model.getUsedLangFeatures().list
    unsupported = sorted(k for k, v in used.items() if v and k not in ALLOWED)
    if unsupported:
        raise ValueError('SSA MLMC does not support features: ' + ', '.join(unsupported))
    for node in model.get_nodes():
        if hasattr(node, 'get_state_prior'):
            prior = node.get_state_prior()
            if prior is not None and np.asarray(prior).size > 1:
                raise ValueError('MLMC requires a deterministic initial state')
    sn = model.getStruct()
    m, r = int(sn.nstations), int(sn.nclasses)
    sched = [sn.sched[i] for i in range(m)]
    if r > 1 and any(s == SchedStrategy.FCFS for s in sched):
        raise ValueError('SSA MLMC requires a population state; multiclass FCFS needs queue order')
    rewards = model.getRewards()
    if reward_name is not None:
        if reward_name not in rewards:
            raise ValueError('Unknown reward: ' + str(reward_name))
        rewards = {reward_name: rewards[reward_name]}
    nodes = np.asarray(sn.stationToNode, dtype=int).reshape(-1)
    node_to_station = np.asarray(sn.nodeToStation, dtype=int).reshape(-1)
    nt = np.asarray(sn.nodetype).reshape(-1)
    mu = np.asarray(sn.rates, dtype=float).copy()
    mu[np.isnan(mu)] = 0
    if np.any(mu < 0) or not np.all(np.isfinite(mu)):
        raise ValueError('MLMC requires finite exponential rates')
    x0 = np.zeros(m * r)
    from ...mc.dtmc import dtmc_stochcomp
    retained = [i for i in range(sn.nnodes) if sn.isstation[i] or nt[i] == NodeType.SINK]
    keep = [i*r+c for i in retained for c in range(r)]
    routing = dtmc_stochcomp(np.asarray(sn.rtnodes), np.asarray(keep))
    route_index = {i:j for j,i in enumerate(retained)}
    columns, origins, weights = [], [], []
    # Initial populations are decoded by the established state decoder below;
    # no NRM path or propensity (which can hide routing marks) is reused.
    from ...state import toMarginalAggr
    for i, node in enumerate(nodes):
        if nt[node] != NodeType.SOURCE:
            a = np.atleast_2d(np.asarray(sn.state[int(np.asarray(sn.nodeToStateful).reshape(-1)[node])]))
            if a.shape[1] != r:
                _, a = toMarginalAggr(sn, int(node), a)
                a = np.asarray(a)
            if a.ndim > 1 and a.shape[0] != 1:
                raise ValueError('MLMC requires a deterministic initial state')
            x0[i*r:(i+1)*r] = a.reshape(-1)
        for c in range(r):
            if mu[i, c] == 0:
                continue
            row = routing[route_index[node]*r+c]
            if not np.all(np.isfinite(row)) or np.any(row < 0) or abs(row.sum()-1) > 1e-10:
                raise ValueError('Active station/class routing must sum to one')
            for dest in np.flatnonzero(row > 0):
                jj, s = divmod(int(dest), r)
                j = retained[jj]
                change = np.zeros(m*r)
                if nt[node] != NodeType.SOURCE:
                    change[i*r+c] -= 1
                if nt[j] != NodeType.SINK:
                    if nt[j] == NodeType.SOURCE or not sn.isstation[j]:
                        raise ValueError('MLMC routes directly to queues, delays or sinks')
                    change[node_to_station[j]*r+s] += 1
                columns.append(change)
                origins.append(i*r+c)
                weights.append(row[dest])
    origins = np.asarray(origins, dtype=int)
    weights = np.asarray(weights)
    servers = np.asarray(sn.nservers).reshape(-1)

    def rates(x):
        pop = np.maximum(x, 0).reshape(m, r)
        d = np.zeros((m, r))
        for i, node in enumerate(nodes):
            if nt[node] == NodeType.SOURCE:
                d[i] = mu[i]
            elif sched[i] == SchedStrategy.INF:
                d[i] = mu[i] * pop[i]
            elif pop[i].sum() > 0:
                n = pop[i].sum()
                d[i] = mu[i] * pop[i] * min(n, servers[i]) / n
        return d.reshape(-1)[origins] * weights

    # RewardState's map values are one-based station/class positions.
    node_map = {int(node)+1: i+1 for i, node in enumerate(nodes)}
    classes = model.classes
    class_map = {c.get_index(): i+1 for i, c in enumerate(classes)}

    import inspect
    arities = [len(inspect.signature(fn).parameters) for fn in rewards.values()]

    def observe(x):
        state = RewardState(x, sn, node_map, class_map)
        return np.asarray([fn(x, sn) if arity == 2 else fn(state)
                           for fn, arity in zip(rewards.values(), arities)])

    return JumpProcess(x0, np.column_stack(columns) if columns else np.zeros((m*r, 0)),
                       rates, observe), list(rewards)
