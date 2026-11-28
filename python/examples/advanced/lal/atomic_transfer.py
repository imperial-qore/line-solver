"""Two input agents and two output agents change in one timed event.

Run with PYTHONPATH=python python python/examples/advanced/lal/atomic_transfer.py
"""
from line_solver import SolverAG
from line_solver.lal import Agent, Composition


def atomic_transfer(rate=2):
    first = Agent('First', states=['full', 'empty'], initial='full')
    first.active('full', 'move', rate=rate, target='empty')
    second = Agent('Second', states=['full', 'empty'], initial='full')
    second.passive('full', 'take', target='empty')
    left = Agent('Left', states=['empty', 'full'], initial='empty')
    left.passive('empty', 'put', target='full')
    right = Agent('Right', states=['empty', 'full'], initial='empty')
    right.passive('empty', 'put', target='full')
    model = Composition(first, second, left, right)
    model.synchronize(first.action('move'), second.action('take'),
                      left.action('put'), right.action('put'))
    return model


if __name__ == '__main__':
    result = SolverAG(atomic_transfer()).getAGResult()
    print(result.state_table)
    print(result.action_table)
