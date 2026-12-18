"""
Stochastic matching on the 5-cycle C5 (Comte 2022, FCFM)

Five open classes arrive at rate 1 and class i is compatible with classes
i-1 and i+1 (mod 5). The waiting jobs form an independent set of the cycle,
so at most two classes wait at once. The product form gives Z = 16 and
L_i = 3/4 jobs waiting per class.
"""

import numpy as np
from line_solver import *


def matching_c5():
    model = Network('C5matching')
    source = Source(model, 'Source')
    match = Matching(model, 'Match')
    sink = Sink(model, 'Sink')

    R = 5
    jobclass = []
    for i in range(R):
        jobclass.append(OpenClass(model, f'C{i + 1}'))
        source.set_arrival(jobclass[i], Exp(1))
    for i in range(R):
        match.set_compatibility(jobclass[i], jobclass[(i + 1) % R])

    model.link(Network.serial_routing(source, match, sink))
    return model


if __name__ == "__main__":
    GlobalConstants.set_verbose(VerboseLevel.STD)
    model = matching_c5()
    solver = NC(model)
    avg_table = solver.get_avg_table()
    print(avg_table)
    print('Z =', np.exp(solver.result.lG))   # 16
