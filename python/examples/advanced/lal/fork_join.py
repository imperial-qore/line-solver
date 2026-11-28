"""One closed job forks into two exponential branches and joins again.

Run from the repository root with PYTHONPATH=python:
    python python/examples/advanced/lal/fork_join.py
"""
from line_solver import SolverAG
from line_solver.lal import Agent, Composition


def fork_join(delay_rate=1, branch1_rate=2, branch2_rate=3):
    # The coordinator combines the delay and join state, allowing the last
    # branch completion to return the job to the delay without an immediate
    # transition. Exactly one job exists in this example.
    coordinator = Agent('Coordinator', states=['delay', 'both', 'wait1', 'wait2'], initial='delay')
    coordinator.active('delay', 'fork', rate=delay_rate, target='both')
    coordinator.passive('both', 'done1', target='wait2')
    coordinator.passive('wait1', 'done1', target='delay')
    coordinator.passive('both', 'done2', target='wait1')
    coordinator.passive('wait2', 'done2', target='delay')

    branch1 = Agent('Branch1', states=['idle', 'busy'], initial='idle')
    branch1.passive('idle', 'start', target='busy')
    branch1.active('busy', 'finish', rate=branch1_rate, target='idle')
    branch2 = Agent('Branch2', states=['idle', 'busy'], initial='idle')
    branch2.passive('idle', 'start', target='busy')
    branch2.active('busy', 'finish', rate=branch2_rate, target='idle')

    model = Composition(coordinator, branch1, branch2)
    model.synchronize(coordinator.action('fork'), branch1.action('start'), branch2.action('start'))
    model.synchronize(branch1.action('finish'), coordinator.action('done1'))
    model.synchronize(branch2.action('finish'), coordinator.action('done2'))
    return model


if __name__ == '__main__':
    solver = SolverAG(fork_join())
    print(solver.getAvgTable())
    print(solver.getActTable())
