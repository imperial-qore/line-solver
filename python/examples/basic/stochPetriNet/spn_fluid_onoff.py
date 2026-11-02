"""
A Fluid Stochastic Petri Net: an On-Off Source Feeding a Fluid Buffer

A FLUID place holds one real level instead of tokens (Place.set_fluid). The
transitions move it: a FLOW changes the level continuously while its mode runs
(set_fluid_rate, per running server), an IMPULSE jumps it when the mode fires
(set_fluid_impulse), a GUARD enables a mode only while the level is on one side
of a threshold (set_fluid_guard), and a level-dependent multiplier re-times an
exponential mode (set_fluid_rate_dependence). The level stays in [0, B]: an
empty place passes on what it receives, a full one admits what it releases.

Two solvers answer such a net:

  * SolverFLD 'dae' solves the level as one more coordinate of the same
    mean-field drift it solves the marking with, and the two bounds as rows of
    its active set. A level the fixed point pins to a bound is reported there
    (fluid_boundary='reflect'), or replaced by the mean of a reflected Brownian
    motion with the net inflow's drift and variance rate
    (fluid_boundary='diffusion'), which is what a stable buffer's level is.
  * SolverSSA simulates the piecewise-deterministic sample path on its NRM
    Petri runner: levels move linearly between firings, and guard crossings
    and bound hits are scheduled events.
"""

import numpy as np
from scipy.linalg import null_space

from line_solver import *

# A single token toggles between Off and On: it switches on at rate a and off
# at rate b. While Off the buffer drains at c; while On it fills at r - c. With
# a = 1, b = 2, r = 3, c = 1.5 the mean inflow r*a/(a+b) = 1 is below c.
A_ON, B_OFF, R_IN, C_OUT = 1.0, 2.0, 3.0, 1.5


def spn_fluid_onoff(capacity=2.0) -> Network:
    """The classical on-off buffer, with a fluid place of the given capacity."""
    model = Network('spn_fluid_onoff')
    Poff = Place(model, 'Off')
    Pon = Place(model, 'On')
    Buf = Place(model, 'Buf')
    Buf.set_fluid(True)
    Buf.set_fluid_capacity(capacity)
    Ton = Transition(model, 'Ton')
    Toff = Transition(model, 'Toff')
    jc = ClosedClass(model, 'Source', 1, Poff)

    m1 = Ton.add_mode('switchOn')
    Ton.set_distribution(m1, Exp(A_ON))
    Ton.set_enabling_conditions(m1, jc, Poff, 1)
    Ton.set_firing_outcome(m1, jc, Pon, 1)
    Ton.set_fluid_rate(m1, Buf, -C_OUT)          # runs while Off: the buffer drains

    m2 = Toff.add_mode('switchOff')
    Toff.set_distribution(m2, Exp(B_OFF))
    Toff.set_enabling_conditions(m2, jc, Pon, 1)
    Toff.set_firing_outcome(m2, jc, Poff, 1)
    Toff.set_fluid_rate(m2, Buf, R_IN - C_OUT)   # runs while On: the buffer fills

    R = model.init_routing_matrix()
    R.set(jc, jc, Poff, Ton, 1.0)
    R.set(jc, jc, Ton, Pon, 1.0)
    R.set(jc, jc, Pon, Toff, 1.0)
    R.set(jc, jc, Toff, Poff, 1.0)
    model.link(R)
    Poff.set_state([1])
    Pon.set_state([0])
    return model


def spn_fluid_guard() -> Network:
    """A level guard and an impulse.

    The source may switch on only while the buffer holds at most 1, each
    switch-off dumps 0.2 into it, and it drains at 0.5 while Off: the guard now
    binds, and the level settles at the threshold. The transient starts from a
    level of 3.
    """
    gmodel = Network('spn_fluid_guard')
    Goff = Place(gmodel, 'Off')
    Gon = Place(gmodel, 'On')
    Gbuf = Place(gmodel, 'Buf')
    Gbuf.set_fluid(True)
    Gbuf.set_fluid_capacity(5)
    Gbuf.set_fluid_level(3)
    Gt1 = Transition(gmodel, 'Ton')
    Gt2 = Transition(gmodel, 'Toff')
    gc = ClosedClass(gmodel, 'Source', 1, Goff)

    g1 = Gt1.add_mode('switchOn')
    Gt1.set_distribution(g1, Exp(1))
    Gt1.set_enabling_conditions(g1, gc, Goff, 1)
    Gt1.set_firing_outcome(g1, gc, Gon, 1)
    Gt1.set_fluid_guard(g1, Gbuf, '<=', 1)
    g0 = Gt1.add_mode('idle')                    # carries the drain, unguarded
    Gt1.set_distribution(g0, Exp(1))
    Gt1.set_enabling_conditions(g0, gc, Goff, 1)
    Gt1.set_firing_outcome(g0, gc, Goff, 1)
    Gt1.set_fluid_rate(g0, Gbuf, -0.5)

    g2 = Gt2.add_mode('switchOff')
    Gt2.set_distribution(g2, Exp(2))
    Gt2.set_enabling_conditions(g2, gc, Gon, 1)
    Gt2.set_firing_outcome(g2, gc, Goff, 1)
    Gt2.set_fluid_rate(g2, Gbuf, 2.5)
    Gt2.set_fluid_impulse(g2, Gbuf, 0.2)

    Rg = gmodel.init_routing_matrix()
    Rg.set(gc, gc, Goff, Gt1, 1.0)
    Rg.set(gc, gc, Gt1, Gon, 1.0)
    Rg.set(gc, gc, Gt1, Goff, 1.0)
    Rg.set(gc, gc, Gon, Gt2, 1.0)
    Rg.set(gc, gc, Gt2, Goff, 1.0)
    gmodel.link(Rg)
    Goff.set_state([1])
    Gon.set_state([0])
    return gmodel


def exact_level(B):
    """The exact mean level (Anick-Mitra-Sondhi, one source).

    F(x) = c0*pi + k*v*e^(z*x) on [0, B), with z the nonzero root of
    det(Q - z*Rd) = 0, no On mass at 0 and no Off mass at B.
    """
    a, b, r, c = A_ON, B_OFF, R_IN, C_OUT
    Q = np.array([[-a, a], [b, -b]])
    Rd = np.diag([-c, r - c])
    pi0 = np.array([b, a]) / (a + b)
    z = a / c - b / (r - c)
    v = null_space((Q - z * Rd).T).ravel()
    v = v / v.sum()
    sol = np.linalg.solve(np.array([[pi0[1], v[1]], [pi0[0], v[0] * np.exp(z * B)]]),
                          np.array([0.0, pi0[0]]))
    return B - (sol[0] * B + sol[1] * v.sum() * (np.exp(z * B) - 1.0) / z)


if __name__ == "__main__":
    GlobalConstants.set_verbose(VerboseLevel.STD)

    # The fixed point pins a stable buffer to its empty level; the diffusion
    # refinement reports the level its fluctuations hold it at.
    model = spn_fluid_onoff()
    print(FLD(model, 'dae').getAvgTable())
    print(FLD(model, 'dae', config={'fluid_boundary': 'diffusion'}).getAvgTable())
    print(SSA(model, samples=200000, seed=23000).getAvgTable())
    print('exact mean buffer level: %.6f' % exact_level(2.0))

    gmodel = spn_fluid_guard()
    print(FLD(gmodel, 'dae').getAvgTable())
    print(SSA(gmodel, samples=200000, seed=23000).getAvgTable())

    # The level drains at 0.5 from 3 to the guard, reaching it at t = 4, then holds.
    fld = FLD(spn_fluid_guard(), 'dae', timespan=[0, 10])
    QNt, _, _ = fld.getTranAvg()
    level = QNt[2][0]
    print('level at t = %g: %.4f, at t = %g: %.4f' % (level.t[0], level.metric[0],
                                                      level.t[-1], level.metric[-1]))
