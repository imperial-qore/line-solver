"""
The attack model of J. Soikkeli, G. Casale, L. Munoz-Gonzalez, E. C. Lupu,
"Redundancy Planning for Cost Efficient Resilience to Cyber Attacks", IEEE TDSC
2023, Sec. 5.2-5.4, solved as first passages with a TABOO set.

Each attack scenario is a fixed plan of exploits. Step k takes an exponential
time of mean tau (24 h for a first exploit, 6 h when the vulnerability was
already used elsewhere, 4 h to repeat a privilege on another server of the same
type) and is detected with probability pd, which SPLITS its rate: (1-pd)/tau
onward, pd/tau into "contained after k-1 steps". The first step, launched from
outside, is never detected; in Case 1 neither are the repeats on identical
servers. Scenarios have weight 1/3, and on a diversified allocation the attacker
can exploit the regular servers, the alternative ones or both, again 1/3 each.
Both enter through the initial distribution.

Every end state of the chain is an attack OUTCOME. Its weight w_M is the
probability of reaching it before any other end state (the others are the taboo
set), and the conditional mean passage time is the time at which the attacker
launches the disruption. The weights do not depend on tau, so they must equal
the paper's (1-pd)^(m-1)*pd products, which is checked below.

Allocation x = [SA, SAA, SD, DB]: regular and alternative application servers,
database servers, databases. Privileges: P1/P2 user/admin WebLogic, P3 user LAN,
P4 server admin, P5/P6 user/admin OS of an application server, P7 DB admin,
P8/P9 user/admin OS of a database server, P11 admin Oracle; an A suffix marks
the alternative server type. Disruptive privileges: P2, P6 (SA), P2A, P6A (SAA),
P9 (SD), P11 (DB).

Twin of matlab/examples/advanced/passageTime/passage_attackgraph_redundancy.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import numpy as np

from line_solver.api.mc import ctmc_passage_taboo, ctmc_passage_taboo_moments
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
        wsurv = wplan
        for k, st in enumerate(steps):
            rate = 1.0 / st['tau']
            detectable = k > 0 and (not st['rep'] or case_no == 2)
            nxt = n
            n += 1
            if detectable:
                det = n
                n += 1
                trans += [(s, nxt, (1 - pd) * rate), (s, det, pd * rate)]
                outc.append({'state': det, 'wexact': wsurv * pd,
                             'down': disrupted([q['atom'] for q in steps[:k]], x)})
                wsurv *= 1 - pd
            else:
                trans.append((s, nxt, rate))
            s = nxt
        outc.append({'state': s, 'wexact': wsurv, 'down': disrupted([q['atom'] for q in steps], x)})
    Q = np.zeros((n, n))
    for i, j, r in trans:
        Q[i, j] += r
    Q = ctmc_makeinfgen(Q)
    pi0 = np.zeros(n)
    for s, w in start:
        pi0[s] = w
    return Q, pi0, outc


def report(x, pd, case_no):
    Q, pi0, outc = attack_chain(x, pd, case_no)
    ends = [o['state'] for o in outc]
    w = np.zeros(len(outc))
    tm = np.zeros(len(outc))
    for o, oc in enumerate(outc):
        others = [e for e in ends if e != oc['state']]
        _, _, out = ctmc_passage_taboo(Q, pi0, [oc['state']], others, [])
        w[o] = out['reachprob']
        _, m, _ = ctmc_passage_taboo_moments(Q, pi0, [oc['state']], others, 1)
        tm[o] = m[0]
    err = np.max(np.abs(w - np.array([oc['wexact'] for oc in outc])))
    avail = np.array([np.array(x) - oc['down'] for oc in outc])
    print(f"Allocation {list(x)}, Case {case_no}, pd = {pd:.1f}: {len(outc)} outcomes, "
          f"sum w = {w.sum():.6f}, max |w - (1-pd)^(m-1)*pd| = {err:.1e}")
    print("  available [SA SAA SD DB]   probability   mean time to disruption [h]")
    rows = sorted({tuple(int(v) for v in a) for a in avail}, reverse=True)
    for r in rows:
        inr = np.all(avail == np.array(r), axis=1)
        pw = w[inr].sum()
        label = str([int(v) for v in r])
        if list(r) == list(x):
            print(f"  {label:<26s} {pw:<13.4f} (no disruption)")
        else:
            print(f"  {label:<26s} {pw:<13.4f} {np.sum(w[inr] * tm[inr]) / pw:.1f}")
    print(f"  P(application tier fully down) = {w[avail[:, 0] + avail[:, 1] == 0].sum():.4f}, "
          f"P(database down) = {w[avail[:, 3] == 0].sum():.4f}\n")


def main():
    pd = 0.3
    for x in ([2, 0, 3, 1], [2, 2, 3, 1]):
        for case_no in (1, 2):
            report(x, pd, case_no)


if __name__ == '__main__':
    main()
