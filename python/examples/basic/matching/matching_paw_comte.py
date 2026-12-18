"""
The paw graph of Comte (2022, Fig. 1)

A triangle on classes 1, 2, 3 and a pendant class 4 compatible only with
class 3. Arrival rates are alpha = (1/4, 1/4, 3/8, 1/8). The maximal
independent sets are {1,4} and {2,4}. The example solves the model without a
capacity and with a buffer of at most 3 waiting jobs, where arrivals finding
it full and unmatched are lost.
"""

import numpy as np
from line_solver import *


def matching_paw_comte(cap=None):
    alpha = [0.25, 0.25, 0.375, 0.125]
    G = np.array([[0, 1, 1, 0],
                  [1, 0, 1, 0],
                  [1, 1, 0, 1],
                  [0, 0, 1, 0]])

    model = Network('PawMatching')
    source = Source(model, 'Source')
    match = Matching(model, 'Match')
    sink = Sink(model, 'Sink')

    for i in range(4):
        jobclass = OpenClass(model, f'C{i + 1}')
        source.set_arrival(jobclass, Exp(alpha[i]))
    match.set_compatibility(G)
    if cap is not None:
        match.set_cap(cap)

    model.link(Network.serial_routing(source, match, sink))
    return model


if __name__ == "__main__":
    GlobalConstants.set_verbose(VerboseLevel.STD)
    solver = NC(matching_paw_comte())
    avg_table = solver.get_avg_table()
    print(avg_table)
    print('Z =', np.exp(solver.result.lG))                  # 6
    print('pair rates:\n', solver.result.Match['rmatch'])   # rate of matched {i,j} pairs

    # finite buffer: at most 3 jobs wait, unmatched arrivals to a full buffer are lost
    solver = NC(matching_paw_comte(cap=3))
    avg_table_cap3 = solver.get_avg_table()
    print(avg_table_cap3)
    print('loss probability:', solver.result.Match['pblock'])
