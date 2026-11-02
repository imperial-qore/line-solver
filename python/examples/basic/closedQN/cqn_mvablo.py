"""
Closed cyclic network with Blocking-After-Service (BAS) finite buffers,
solved by MVABLO (Akyildiz, IEEE TSE 14(4), 1988) and by the exact CTMC.

Three FCFS queues with rates 1, 2, 3 and capacities 12, 10, 14 hold 27 jobs:
the model of Sec. V of the paper. MVABLO counts a blocked job at the station
holding it, the CTMC at the full destination, so their QLen columns follow
different conventions; Tput is comparable directly.
"""

from line_solver import *
import numpy as np


def cqn_mvablo():
    model = Network('cqn_mvablo')

    node = np.empty(3, dtype=object)
    node[0] = Queue(model, 'Queue1', SchedStrategy.FCFS)
    node[1] = Queue(model, 'Queue2', SchedStrategy.FCFS)
    node[2] = Queue(model, 'Queue3', SchedStrategy.FCFS)

    jobclass = ClosedClass(model, 'Class1', 27, node[0], 0)

    rates = [1.0, 2.0, 3.0]
    caps = [12, 10, 14]
    for i in range(3):
        node[i].set_service(jobclass, Exp(rates[i]))
        node[i].setCapacity(caps[i])
        node[i].setDropRule(jobclass, DropStrategy.BAS)

    model.link(Network.serialRouting(node[0], node[1], node[2]))
    return model


if __name__ == "__main__":
    GlobalConstants.set_verbose(VerboseLevel.STD)

    model = cqn_mvablo()

    print('\nSOLVER: MVA (method=mvablo)')
    print(MVA(model, 'mvablo').getAvgTable())

    print('\nSOLVER: CTMC')
    print(CTMC(model).getAvgTable())
