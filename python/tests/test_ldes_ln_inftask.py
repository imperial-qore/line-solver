"""
An infinite-server task in the LDES layered engine (BUG-108).

Open Poisson arrivals of rate 5 reach an INF task whose single-core PS processor
serves Exp(0.1): an M/M/1-PS queue, with throughput 5 and response time
0.1 / (1 - 0.5) = 0.2. A task with no callers keeps an infinite multiplicity, and
the JAR engine allocated per-thread setup state that long, dying with
OutOfMemoryError before simulating. An independent reference task (one user
cycling through Exp(1) work on a delay processor) keeps the model the same as its
C++ twin, whose engine refuses a model with no reference task.

Twin of the JAR test jline.solvers.ldes.LDESLayeredINFTaskTest and of the C++
cpp/tests/test_ldes_ln_inftask.cpp.
"""

import pytest

from line_solver import Activity, Entry, Exp, LayeredNetwork, Processor, SchedStrategy, Task
from line_solver.solvers import LDES


def test_open_inf_task_solves():
    m = LayeredNetwork('inftask')
    PC = Processor(m, 'PC', float('inf'), SchedStrategy.INF)
    PS = Processor(m, 'PS', 1, SchedStrategy.PS)
    TC = Task(m, 'C', 1, SchedStrategy.REF).on(PC)
    EC = Entry(m, 'EC').on(TC)
    Activity(m, 'AC', Exp.fit_mean(1.0)).on(TC).bound_to(EC)
    TS = Task(m, 'S', float('inf'), SchedStrategy.INF).on(PS)
    ES = Entry(m, 'ES').on(TS)
    ES.set_arrival(Exp.fit_mean(0.2))
    Activity(m, 'AS', Exp.fit_mean(0.1)).on(TS).bound_to(ES).replies_to(ES)
    t = LDES(m, seed=23000, samples=200000).get_avg_table()
    t = getattr(t, 'data', t).set_index('Node')
    assert t.loc['ES', 'Tput'] == pytest.approx(5.0, rel=2e-2)
    assert t.loc['ES', 'RespT'] == pytest.approx(0.2, rel=5e-2)
