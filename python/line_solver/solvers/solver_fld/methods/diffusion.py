"""
Diffusion method for FLD solver (SDE solver for closed networks).

Port of matlab/src/solvers/FLD/solver_fluid_diffusion.m (and of the JAR
DiffusionAnalyzer). Euler-Maruyama simulation of the diffusion limit of a
closed network of PS, FCFS, SIRO and INF stations (single-server or
infinite-server). Every routing arc a -> b carries the flux
phi_a(x) P(a,b), with phi = mu*x at an INF station and mu*x/max(1,n_i) at a
single server (n_i the station total), plus its own Brownian noise
sqrt(phi_a P(a,b) dt) Z moved from a to b, so each step conserves the chain
populations exactly. A transfer that would drive a coordinate below zero is
scaled down until it lands there, which keeps the population exact without
re-projecting the state.

QN is the time average over the second half of the trajectory (the first is
discarded as warm-up). TN is X_c * V(i,r) per chain, with X_c the mean
departure rate E[phi]/V at the chain's bottleneck (largest V/mu, single
servers before INF stations), so the
throughputs are flow-balanced by construction; UN is TN/mu at a single
server and QN at an INF station. options.timestep is the step length
(default 0.01); a finite options.timespan end sets the horizon, otherwise
100000 steps are taken (options.iter_max, the closing-iteration count, is
not read). IT IS A
STOCHASTIC METHOD: a run is reproducible for a fixed options.seed, and agrees
with MATLAB, the JAR and C++ in distribution only.
"""

import numpy as np
import time

from ....constants import GlobalConstants
from typing import Optional

from ..options import SolverFLDOptions, FLDResult
from line_solver.api.io.errors import LineUnsupportedValueError


class DiffusionMethod:
    """Diffusion approximation of a closed network by Euler-Maruyama."""

    DEFAULT_STEPS = 100000
    DEFAULT_DT = 0.01

    def __init__(self, sn, options: SolverFLDOptions):
        """Validate the model as solver_fluid_diffusion.m does.

        Raises:
            LineUnsupportedValueError: On open classes, a Source, an unsupported
                scheduling strategy or a finite multi-server station.
        """
        from ....api.sn import SchedStrategy
        self.sn = sn
        self.options = options
        self.iterations = 0
        self.runtime = 0.0

        njobs = np.asarray(sn.njobs, dtype=float).ravel()
        if njobs.size == 0 or np.any(np.isinf(njobs)):
            raise LineUnsupportedValueError(
                "Diffusion method only supports closed queueing networks (no open classes).",
                error_id='LINE:unsupported:OpenClass')
        sched = list(np.asarray(sn.sched, dtype=object).ravel()) if not isinstance(sn.sched, dict) \
            else [sn.sched[i] for i in range(sn.nstations)]
        for ist in range(sn.nstations):
            if sched[ist] == SchedStrategy.EXT:
                raise LineUnsupportedValueError(
                    "Diffusion method does not support Source nodes. Use closed networks only.",
                    error_id='LINE:unsupported:OpenClass')
        for ist in range(sn.nstations):
            if sched[ist] not in (SchedStrategy.PS, SchedStrategy.FCFS, SchedStrategy.INF, SchedStrategy.SIRO):
                raise LineUnsupportedValueError(
                    "Diffusion method does not support scheduling strategy %s at station %d."
                    % (SchedStrategy.toText(sched[ist]) if hasattr(SchedStrategy, 'toText') else sched[ist], ist + 1),
                    error_id='LINE:unsupported:Scheduling')
        nservers = np.asarray(sn.nservers, dtype=float).ravel()
        for ist in range(sn.nstations):
            if nservers[ist] > 1 and np.isfinite(nservers[ist]):
                raise LineUnsupportedValueError(
                    "Diffusion method only supports single-server (c=1) or infinite-server stations. "
                    "Station %d has %d servers." % (ist + 1, int(nservers[ist])),
                    error_id='LINE:unsupported:MultiServer')

    def solve(self) -> FLDResult:
        """Run the trajectory and derive the metrics as the reference does."""
        start_time = time.time()
        sn = self.sn
        M, K = sn.nstations, sn.nclasses
        N = np.asarray(sn.njobs, dtype=float).ravel()[:K]
        nservers = np.asarray(sn.nservers, dtype=float).ravel()

        # options.iter_max is the closing-iteration count every FLD run carries a
        # default for, so it cannot size the trajectory: a finite timespan does
        dt = self.options.timestep if getattr(self.options, 'timestep', None) else self.DEFAULT_DT
        tspan = getattr(self.options, 'timespan', None)
        tend = float(np.asarray(tspan, dtype=float).ravel()[-1]) if tspan is not None and np.size(tspan) > 0 else np.inf
        steps = max(2, int(np.ceil(tend / dt))) if np.isfinite(tend) else self.DEFAULT_STEPS

        # inverse service rates, Inf where the class is not served at the station
        rates = np.asarray(sn.rates, dtype=float)
        mu = np.where((rates > 0) & ~np.isnan(rates), rates, 0.0)
        served = mu > 0

        # station-level routing in (station, class) blocks, from the stateful rt
        P = np.zeros((M * K, M * K))
        isf = np.asarray(sn.stationToStateful, dtype=int).ravel()
        rt = np.asarray(sn.rt, dtype=float)
        for i in range(M):
            for r in range(K):
                for j in range(M):
                    for s in range(K):
                        P[i * K + r, j * K + s] = rt[isf[i] * K + r, isf[j] * K + s]

        np.fill_diagonal(P, 0.0)  # a self-loop moves no job
        src, dst = np.nonzero(P)
        prob = P[src, dst]
        MK = M * K

        seed = getattr(self.options, 'seed', None)
        rng = np.random.RandomState(int(seed)) if seed is not None else np.random.RandomState()

        def phi(xv):
            X = xv.reshape(M, K)
            den = np.where(np.isinf(nservers)[:, None], 1.0, np.maximum(1.0, X.sum(axis=1, keepdims=True)))
            return (mu * X / den).ravel()

        # each class starts spread evenly over the stations that serve it
        x = np.zeros(MK)
        for r in range(K):
            sv = np.nonzero(served[:, r])[0]
            if sv.size > 0:
                x[sv * K + r] = N[r] / sv.size

        burn = steps // 2
        Xt = np.zeros((steps, M, K))
        Ft = np.zeros((steps, M, K))
        Xt[0] = x.reshape(M, K)
        Ft[0] = phi(x).reshape(M, K)
        Qsum = np.zeros(MK)
        Fsum = np.zeros(MK)
        for step in range(1, steps):
            fl = phi(x)[src] * prob
            inc = fl * dt + np.sqrt(fl * dt) * rng.randn(src.size)
            # a transfer drains its source when positive and its destination when negative
            loser = np.where(inc > 0, src, dst)
            gainer = np.where(inc > 0, dst, src)
            amt = np.abs(inc)
            for _ in range(100):
                gain = np.bincount(gainer, amt, MK)
                loss = np.bincount(loser, amt, MK)
                xn = x + gain - loss
                neg = xn < -GlobalConstants.FineTol
                if not neg.any():
                    break
                theta = np.ones(MK)
                theta[neg] = (x[neg] + gain[neg]) / loss[neg]
                amt = amt * theta[loser]
            x = np.maximum(xn, 0.0)
            f = phi(x)
            Xt[step] = x.reshape(M, K)
            Ft[step] = f.reshape(M, K)
            if step >= burn:
                Qsum += x
                Fsum += f
        navg = steps - max(burn, 1)
        QN = (Qsum / navg).reshape(M, K)
        Fbar = (Fsum / navg).reshape(M, K)

        # per chain: the mean rate at its bottleneck, spread over the visits
        TN = np.zeros((M, K))
        nchains = np.asarray(sn.chains).shape[0]
        for c in range(nchains):
            V = np.asarray(sn.visits[c], dtype=float)
            Vst = np.zeros((M, K))
            for i in range(M):
                Vst[i, :] = V[isf[i], :K]
            cl = np.nonzero(np.asarray(sn.chains)[c, :K] > 0)[0]
            # the reference is the coordinate holding the MOST MEAN MASS. The transfers
            # are clipped at the boundary, which inflates the mean of a coordinate that
            # sits near zero, so E[phi] is not flow-balanced across stations and the
            # chain rate can be read at one station only. Reading it where the mass is
            # largest reads it where clipping bites least; an INF station read this way
            # keeps R = 1/mu exactly (phi is linear there), which the former rule (the
            # single server with the largest V/mu) broke whenever that server held
            # little mass: T exceeded mu*Q at the delay
            best, key = None, None
            for i in range(M):
                for r in cl:
                    if served[i, r] and Vst[i, r] > 0:
                        k = QN[i, r]
                        if key is None or k > key:
                            best, key = (i, r), k
            if best is None:
                continue
            Xc = Fbar[best] / Vst[best]
            for r in cl:
                TN[:, r] = np.where(served[:, r], Xc * Vst[:, r], 0.0)

        UN = np.zeros((M, K))
        QNt, UNt, TNt = {}, {}, {}
        for i in range(M):
            for r in range(K):
                QNt[(i, r)] = Xt[:, i, r].copy()
                TNt[(i, r)] = Ft[:, i, r].copy()
                if np.isinf(nservers[i]):
                    UN[i, r] = QN[i, r]
                    UNt[(i, r)] = Xt[:, i, r].copy()
                else:
                    UN[i, r] = TN[i, r] / mu[i, r] if served[i, r] else 0.0
                    UNt[(i, r)] = Ft[:, i, r] / mu[i, r] if served[i, r] else np.zeros(steps)
        RN = np.where(TN > GlobalConstants.Zero, QN / np.where(TN > 0, TN, 1.0), 0.0)
        CN = np.sum(RN, axis=0, keepdims=True)
        XN = np.mean(TN, axis=0, keepdims=True)

        t = np.arange(steps) * dt
        result = FLDResult(QN=QN, UN=UN, RN=RN, TN=TN, CN=CN, XN=XN, xvec=QN.ravel().copy(), t=t,
                           QNt=QNt, UNt=UNt, TNt=TNt, iterations=1, method='diffusion')
        from ....api.sn.getters import sn_get_arvr_from_tput
        try:
            result.AN = sn_get_arvr_from_tput(sn, TN)
        except AttributeError:
            pass  # a partial struct lacks the routing fields; AN stays unset
        result.runtime = time.time() - start_time
        self.runtime = result.runtime
        return result


def solve_diffusion(sn, options: Optional[SolverFLDOptions] = None) -> FLDResult:
    """Convenience function to solve using diffusion method."""
    if options is None:
        options = SolverFLDOptions(method='diffusion')
    return DiffusionMethod(sn, options).solve()
