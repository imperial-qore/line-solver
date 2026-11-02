"""
An attack graph driving a layered queueing network, inspired by J. Soikkeli,
G. Casale, L. Munoz-Gonzalez, E. C. Lupu, "Redundancy Planning for Cost
Efficient Resilience to Cyber Attacks", IEEE TDSC 2023.

The attack model is the one of passage_attackgraph_redundancy: each scenario is
a plan of exploits, step k takes an exponential time of mean tau and is detected
with probability pd, and every end state of the chain is an outcome in which the
attacker disrupts the servers it holds. Here the chain becomes a random
ENVIRONMENT. Every state of the chain is a stage; while the attack is in
progress the service runs at full capacity, an outcome takes the disrupted
servers out for an exponential repair time of mean tr, and the restored and
contained stages are ABSORBING. The environment is therefore an absorbing chain,
which SolverENV method 'occupation' solves: each distinct stage LQN is solved
once in steady state, and the stages are weighted by the time the environment
is expected to spend in them over the horizon [0,T], starting from the scenario
weights given in options config['env_init'].

The service is a three-tier LQN: 260 clients call an application tier whose
processor multiplicity is the number of available application servers (regular
plus alternative), which calls a database-server tier, which calls the database.
A tier with no server left has multiplicity 0 and stops the service. As in the
paper, a stage counts as DOWNTIME when its throughput falls below 90% of the
undisrupted one.

Allocation x = [SA, SAA, SD, DB]: regular and alternative application servers,
database servers, databases. See passage_attackgraph_redundancy for the
privileges and vulnerabilities.

Twin of matlab/examples/advanced/randomEnv/renv_lqn_attackgraph.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..'))

import numpy as np
from scipy.linalg import expm

from line_solver.layered import LayeredNetwork, Processor, Task, Entry, Activity
from line_solver.constants import SchedStrategy
from line_solver.distributions import Exp, Immediate
from line_solver import Environment, SolverENV, SolverLN, SolverMVA
from line_solver.api.mc.ctmc import ctmc_makeinfgen

TARGETS = [({'P2', 'P6'}, 'SA'), ({'P2A', 'P6A'}, 'SAA'), ({'P9'}, 'SD'), ({'P11'}, 'DB')]


def step(steps, used, privs, vulns, stype, copies):
    """Obtain PRIVS on COPIES servers of STYPE, one server after the other."""
    steps, used = list(steps), list(used)
    for j in range(1, copies + 1):
        for p, v in zip(privs, vulns):
            if j > 1:
                tau = 4.0      # same exploit on an identical server
            elif v in used:
                tau = 6.0      # vulnerability already exploited elsewhere
            else:
                tau = 24.0
            steps.append({'atom': (p, stype, j), 'tau': tau, 'rep': j > 1})
            used.append(v)
    return steps, used


def sa_part(steps, used, x, cap, preg, vreg, palt, valt):
    if cap in ('reg', 'both'):
        steps, used = step(steps, used, preg, vreg, 'SA', x[0])
    if cap in ('alt', 'both'):
        steps, used = step(steps, used, palt, valt, 'SAA', x[1])
    return steps, used


def db_part(steps, used, x):
    steps, used = step(steps, used, ['P7'], ['V4'], 'net', 1)
    steps, used = step(steps, used, ['P8', 'P9'], ['V5', 'V6'], 'SD', 1)  # one database server is a stepping stone
    steps, _ = step(steps, used, ['P11'], ['V9'], 'DB', x[3])
    return steps


def attack_plans(x):
    """Scenario 1: WebLogic exploits on the application servers. Scenario 2: the
    database through the admin LAN. Scenario 3: the application servers through
    their OS, then the database, reusing V4-V6."""
    caps = ['reg', 'alt', 'both'] if x[1] > 0 else ['reg']
    st, used = step([], [], ['P3'], ['V3'], 'net', 1)
    plans = []
    for cap in caps:
        wc = 1 / 3 / len(caps)
        st1, _ = sa_part([], [], x, cap, ['P1', 'P2'], ['V1', 'V2'], ['P1A', 'P2A'], ['V1A', 'V2A'])
        plans.append((wc, st1))
        st3, used3 = step(st, used, ['P4'], ['V4'], 'net', 1)
        st3, used3 = sa_part(st3, used3, x, cap, ['P5', 'P6'], ['V5', 'V6'], ['P5A', 'P6A'], ['V5A', 'V6A'])
        plans.append((wc, db_part(st3, used3, x)))
    plans.append((1 / 3, db_part(st, used, x)))  # no diversified server on this path
    return plans


def disrupted(atoms, x):
    """Servers made unavailable by the disruptive privileges held: [SA SAA SD DB]."""
    down = []
    for t, (privs, stype) in enumerate(TARGETS):
        hit = {j for (p, s, j) in atoms if p in privs and s == stype}
        down.append(len([j for j in hit if j <= x[t]]))
    return np.array(down)


def attack_chain(x, pd, case_no):
    """One path per (scenario, capability) plan, with a detection exit after
    every detectable step; the paths share nothing, so Q is block diagonal."""
    trans, start, outc = [], [], []
    n = 0
    for wplan, steps in attack_plans(x):
        s = n
        n += 1
        start.append((s, wplan))
        for k, st in enumerate(steps):
            rate = 1.0 / st['tau']
            detectable = k > 0 and (not st['rep'] or case_no == 2)
            nxt = n
            n += 1
            if detectable:
                det = n
                n += 1
                trans += [(s, nxt, (1 - pd) * rate), (s, det, pd * rate)]
                outc.append({'state': det, 'down': disrupted([q['atom'] for q in steps[:k]], x)})
            else:
                trans.append((s, nxt, rate))
            s = nxt
        outc.append({'state': s, 'down': disrupted([q['atom'] for q in steps], x)})
    Q = np.zeros((n, n))
    for i, j, r in trans:
        Q[i, j] += r
    Q = ctmc_makeinfgen(Q)
    pi0 = np.zeros(n)
    for s, w in start:
        pi0[s] = w
    return Q, pi0, outc


def three_tier_lqn(a):
    """Clients -> application tier (SA + SAA servers) -> database servers -> database."""
    model = LayeredNetwork('Service%s' % str([int(v) for v in a]).replace(' ', ''))
    PC = Processor(model, 'ClientHost', float('inf'), SchedStrategy.INF)
    PA = Processor(model, 'AppServers', int(a[0] + a[1]), SchedStrategy.PS)
    PS = Processor(model, 'DBServers', int(a[2]), SchedStrategy.PS)
    PD = Processor(model, 'Databases', int(a[3]), SchedStrategy.PS)
    TC = Task(model, 'Clients', 260, SchedStrategy.REF).on(PC)
    TC.set_think_time(Exp.fit_mean(7))
    TA = Task(model, 'App', float('inf'), SchedStrategy.INF).on(PA)
    TS = Task(model, 'DBServer', float('inf'), SchedStrategy.INF).on(PS)
    TD = Task(model, 'DB', float('inf'), SchedStrategy.INF).on(PD)
    EC = Entry(model, 'Browse').on(TC)
    EA = Entry(model, 'Serve').on(TA)
    ES = Entry(model, 'Query').on(TS)
    ED = Entry(model, 'Access').on(TD)
    AC = Activity(model, 'Request', Immediate()).on(TC)
    AC.bound_to(EC).synch_call(EA, 1)
    AA = Activity(model, 'Render', Exp.fit_mean(0.05)).on(TA)
    AA.bound_to(EA).synch_call(ES, 1)
    AA.replies_to(EA)
    AS = Activity(model, 'Plan', Exp.fit_mean(0.04)).on(TS)
    AS.bound_to(ES).synch_call(ED, 1)
    AS.replies_to(ES)
    AD = Activity(model, 'Read', Exp.fit_mean(0.02)).on(TD)
    AD.bound_to(ED).replies_to(ED)
    return model


def layer_solver(layer):
    return SolverMVA(layer, verbose=False)


def stage_tput(a, xcache):
    """Client throughput of the LQN with availability a, solved once per vector."""
    key = tuple(int(v) for v in a)
    if key not in xcache:
        model = three_tier_lqn(a)
        TN = SolverLN(model, layer_solver, verbose=False).getAvg()[3]
        lsn = model.getStruct()
        xcache[key] = float(TN[lsn.tshift])  # the reference task Clients
    return xcache[key]


def ln_solver(model, ln_solvers):
    """Stages sharing an LQN share its solver."""
    if model.get_name() not in ln_solvers:
        ln_solvers[model.get_name()] = SolverLN(model, layer_solver, verbose=False)
    return ln_solvers[model.get_name()]


def attack_environment(x, pd, case_no, tr):
    """Stages 0..n-1 are the states of the attack chain; an outcome state that
    took servers out runs the disrupted LQN until repair, then moves to the
    absorbing restored stage n. Stages with the same availability share one LQN
    object."""
    Q, pi0, outc = attack_chain(x, pd, case_no)
    n = Q.shape[0]
    avail = np.tile(np.array(x), (n + 1, 1))
    for o in outc:
        avail[o['state'], :] = np.array(x) - o['down']
    models = {}
    env = Environment('AttackGraph')
    for e in range(n + 1):
        key = str([int(v) for v in avail[e, :]])
        if key not in models:
            models[key] = three_tier_lqn(avail[e, :])
        env.addStage('S%d' % (e + 1), key, models[key])
    for i in range(n):
        for j in range(n):
            if j != i and Q[i, j] > 0:
                env.addTransition('S%d' % (i + 1), 'S%d' % (j + 1), Exp(Q[i, j]))
    for o in outc:
        if np.any(o['down']):
            env.addTransition('S%d' % (o['state'] + 1), 'S%d' % (n + 1), Exp(1.0 / tr))
    return env, np.append(pi0, 0.0), avail


def expm_final(env, pi0, T):
    """Probability of each stage at time T, from the same exponential arcs."""
    E = len(pi0)
    A = np.zeros((E, E))
    for e in range(E):
        for h in range(E):
            arc = env.env[e][h]
            if h != e and arc is not None and type(arc).__name__ != 'Disabled':
                A[e, h] = arc.getRate()
    A = A - np.diag(A.sum(axis=1))
    # Squared here rather than inside expm: scipy's expm mishandles the squaring of a triangular matrix with a
    # repeated diagonal, which this acyclic chain is, and returned rows of exp(A*T) summing above 1.
    s = max(0, int(np.ceil(np.log2(max(np.abs(A).sum(axis=1).max() * T, 1.0)))) + 1)
    P = expm(A * T / 2.0 ** s)
    for _ in range(s):
        P = P @ P
    return pi0 @ P


def main():
    pd = 0.3       # detection probability of a detectable step
    T = 720        # horizon [h]: one month
    case_no = 1    # repeats on identical servers are not detectable
    xcache = {}
    xref = stage_tput([2, 0, 3, 1], xcache)
    print('Undisrupted throughput Xref = %.4f req/s, downtime when X < %.4f\n' % (xref, 0.9 * xref))
    print('%-14s %-6s %-8s %-14s %-12s %s' % ('allocation', 'tr[h]', 'stages', 'E[X]/Xref', 'E[down] [h]',
                                             'P(in repair at T)'))
    for x in ([2, 0, 3, 1], [2, 2, 3, 1]):
        for tr in (10, 72):
            env, pi0, avail = attack_environment(x, pd, case_no, tr)
            ln_solvers = {}
            solver = SolverENV(env, lambda m: ln_solver(m, ln_solvers),
                               {'method': 'occupation', 'timespan': [0, T],
                                'config': {'env_init': pi0}, 'verbose': False})
            solver.getAvg()
            occ, w = solver.getStageOccupation()
            X = np.array([stage_tput(avail[e, :], xcache) for e in range(len(occ))])
            down = X < 0.9 * xref
            p = expm_final(env, pi0, T)
            print('%-14s %-6g %-8d %-14.4f %-12.2f %.4f'
                  % (str(x).replace(' ', ''), tr, len(occ), np.sum(w * X) / xref, np.sum(occ[down]),
                     np.sum(p[np.any(avail < np.array(x), axis=1)])))


if __name__ == '__main__':
    main()
