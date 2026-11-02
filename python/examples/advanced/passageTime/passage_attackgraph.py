"""
Security questions asked as first passages with a TABOO set: the passage into a
target set B counts only if the chain does not enter the taboo set C first. In
the CSL notation of Baier, Haverkort, Hermanns and Katoen (IEEE TSE 2003) this
is the time-bounded until P=?[ !C U<=t B ].

Part 1 is a timed attack graph. Its state is the set of security conditions the
attacker holds; the attacker starts with a foothold on the web server. Two
exploits race to a database account (an OR), phishing yields a credential, and
privilege escalation needs BOTH the account and the credential (an AND) to
reach root. An intrusion detection system (IDS) raises the alarm at a constant
rate. Conditions are never lost, so the reachable state space is the lattice of
condition sets and is built here directly.

Part 2 asks the same kind of question of a queueing model: a flooding attack
leaves a backlog in a finite buffer, and the question is whether the buffer
overflows before the server clears the backlog. Here the state sets are named
by predicates over the model's state, and SolverCTMC answers directly.

Twin of matlab/examples/advanced/passageTime/passage_attackgraph.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import numpy as np

from line_solver import (Exp, Network, OpenClass, Queue, SchedStrategy, Sink,
                         SolverCTMC, Source)
from line_solver.api.mc import (ctmc_passage_moments, ctmc_passage_taboo,
                                ctmc_passage_taboo_moments)
from line_solver.api.mc.ctmc import ctmc_makeinfgen


def attack_chain(exploits, ncond):
    """Generator of a monotone attack graph over the condition sets reachable
    from the empty set: an exploit fires when its preconditions are held and its
    postcondition is not. S[i, :] is the 0/1 condition vector of state i."""
    S = [tuple([0] * ncond)]
    index = {S[0]: 0}
    arcs = []
    i = 0
    while i < len(S):
        for _, pre, post, rate in exploits:
            if all(S[i][c] for c in pre) and not S[i][post]:
                s = list(S[i])
                s[post] = 1
                s = tuple(s)
                if s not in index:
                    index[s] = len(S)
                    S.append(s)
                arcs.append((i, index[s], rate))
        i += 1
    n = len(S)
    Q = np.zeros((n, n))
    for r, c, v in arcs:
        Q[r, c] += v
    return ctmc_makeinfgen(Q), np.array(S, dtype=int)


def main():
    # 1. Timed attack graph
    # condition bits: 0 = cred, 1 = dbuser, 2 = root, 3 = detected
    # each exploit: (name, preconditions, postcondition, rate [1/h])
    for ids_rate in [0.05, 0.10]:
        exploits = [
            ('phish', [], 0, 0.30),
            ('sqli', [], 1, 0.50),
            ('rce', [], 1, 0.20),
            ('privesc', [0, 1], 2, 0.40),
            ('ids', [], 3, ids_rate)]
        Q, S = attack_chain(exploits, 4)
        pi0 = (S.sum(axis=1) == 0).astype(float)    # nothing held but the foothold
        root = np.flatnonzero(S[:, 2])                # target: root obtained
        detected = np.flatnonzero((S[:, 3] == 1) & (S[:, 2] == 0))  # taboo: alarm before root

        tset = np.array([1, 6, 24, np.inf])
        Fu, _, _ = ctmc_passage_taboo(Q, pi0, root, detected, tset)
        Fa, _, _ = ctmc_passage_taboo(Q, pi0, root, [], tset)
        _, mu, _ = ctmc_passage_taboo_moments(Q, pi0, root, detected, 2)
        _, mttsf = ctmc_passage_moments(Q, pi0, root, 1)

        print('Attack graph, %d states, IDS alarm rate %.2f/h' % (S.shape[0], ids_rate))
        print('  t [h]   P(root before alarm by t)   P(root by t)')
        for i in range(tset.size):
            print('  %-7g %-27.6f %.6f' % (tset[i], Fu[i], Fa[i]))
        print('  mean time to root, given no alarm first = %.4f h (st.dev. %.4f h)'
              % (mu[0], np.sqrt(mu[1] - mu[0] ** 2)))
        print('  mean time to root (MTTSF)               = %.4f h\n' % mttsf[0])

    # 2. Flooding a finite buffer
    # M/M/1/K web server; a flood has left 3 requests queued. Does the buffer
    # fill (requests start being dropped) before the backlog is cleared?
    lam, mu_s, K, n0 = 1.2, 1.0, 8, 3
    model = Network('flood')
    source = Source(model, 'Attacker')
    server = Queue(model, 'WebServer', SchedStrategy.FCFS)
    sink = Sink(model, 'Sink')
    req = OpenClass(model, 'Request')
    source.setArrival(req, Exp(lam))
    server.setService(req, Exp(mu_s))
    server.setNumberOfServers(1)
    server.setCapacity(K)
    model.link(Network.serialRouting(source, server, sink))

    solver = SolverCTMC(model, cutoff=K, verbose=0)

    def backlog(s):
        return s.at(server).total() == n0

    def full(s):
        return s.at(server).total() == K

    def cleared(s):
        return s.at(server).total() == 0

    RD, out = solver.getCdfFirstPassT(backlog, full, cleared, [5, 20, np.inf])
    m, _, p = solver.getFirstPassTMoments(backlog, full, 1, cleared)
    # gambler's ruin: probability of hitting K before 0 from n0
    r = mu_s / lam
    p_exact = (1 - r ** n0) / (1 - r ** K)
    print('Flooded M/M/1/%d, lambda=%g, mu=%g, backlog %d' % (K, lam, mu_s, n0))
    print('  P(buffer full before backlog cleared, by t=5)  = %.6f' % RD[0, 0])
    print('  P(buffer full before backlog cleared, by t=20) = %.6f' % RD[1, 0])
    print("  P(buffer full before backlog cleared, ever)    = %.6f (gambler's ruin %.6f)"
          % (out['reachprob'], p_exact))
    print('  mean time to fill, given it fills first        = %.4f' % m[0])
    print('  same probability from every backlog level      = %s'
          % np.round(np.asarray(p).ravel(), 4))


if __name__ == '__main__':
    main()
