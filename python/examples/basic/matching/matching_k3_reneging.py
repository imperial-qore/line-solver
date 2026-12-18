"""
Stochastic matching on K3 with impatient jobs (Kempton 2026, Table 6.1)

Three open classes arrive as Poisson processes of rate 1 at a Matching node
with capacity 10. A waiting job reneges after a patience time of mean 2:
Erlang-2 for class C1, exponential for C2 and C3. Patience breaks the product
form, so the model is solved by SolverCTMC on the ordered word of (class,
patience phase) pairs, and checked against SolverSSA.
Thesis values: QLen = (0.365779, 0.291260, 0.291260), reneging rates
(0.107629, 0.145630, 0.145630), so Tput = 1 - reneging rate.
"""

import numpy as np
from line_solver import *


def matching_k3_reneging():
    model = Network('K3reneging')
    source = Source(model, 'Source')
    match = Matching(model, 'Match')
    sink = Sink(model, 'Sink')

    jobclass = []
    for i in range(3):
        jobclass.append(OpenClass(model, f'C{i + 1}'))
        source.set_arrival(jobclass[i], Exp(1))
    match.set_compatibility(np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]))
    match.set_cap(10)
    match.set_patience(jobclass[0], Erlang.fit_mean_and_order(2, 2))
    match.set_patience(jobclass[1], Exp(0.5))
    match.set_patience(jobclass[2], Exp(0.5))

    model.link(Network.serial_routing(source, match, sink))
    return model


if __name__ == "__main__":
    GlobalConstants.set_verbose(VerboseLevel.STD)
    model = matching_k3_reneging()
    avg_table_ctmc = CTMC(model).get_avg_table()
    print(avg_table_ctmc)
    model.reset()
    avg_table_ssa = SSA(model, samples=50000, seed=23000).get_avg_table()
    print(avg_table_ssa)
