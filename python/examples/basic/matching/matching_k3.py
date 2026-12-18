"""
Stochastic matching on the complete graph K3 (Comte 2022, FCFM)

Three open classes arrive as Poisson processes of rate 1. Any two distinct
classes are compatible: an arrival is matched with the oldest waiting job of
another class, otherwise it waits. The waiting jobs are always of a single
class, and by the product form each class has L_i = 1/2 jobs waiting.
"""

from line_solver import *


def matching_k3():
    model = Network('K3matching')
    source = Source(model, 'Source')
    match = Matching(model, 'Match')
    sink = Sink(model, 'Sink')

    lam = [1, 1, 1]
    jobclass = []
    for i in range(3):
        jobclass.append(OpenClass(model, f'C{i + 1}'))
        source.set_arrival(jobclass[i], Exp(lam[i]))

    match.set_compatibility(jobclass[0], jobclass[1])
    match.set_compatibility(jobclass[0], jobclass[2])
    match.set_compatibility(jobclass[1], jobclass[2])
    # equivalently: match.set_compatibility(np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]))

    model.link(Network.serial_routing(source, match, sink))
    return model


if __name__ == "__main__":
    GlobalConstants.set_verbose(VerboseLevel.STD)
    model = matching_k3()
    avg_table = NC(model).get_avg_table()
    print(avg_table)
