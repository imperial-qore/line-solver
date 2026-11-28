"""Compare LAL AG methods with CTMC and seeded serial/NRM simulation.

Run: PYTHONPATH=python python python/examples/advanced/lal/ag_solver_comparison.py
"""
import pandas as pd

from line_solver import SolverAG, SolverCTMC, SolverSSA
from line_solver.lal import Agent, Composition


def certified():
    a = Agent('A', states=['a', 'b'], initial='a')
    a.active('a', 'local', rate=1, target='b').active('b', 'local', rate=1, target='a')
    a.active('a', 'send', rate=2, target='b').active('b', 'send', rate=2, target='a')
    b = Agent('B', states=['x', 'y'], initial='x')
    b.active('x', 'local', rate=3, target='y').active('y', 'local', rate=3, target='x')
    b.passive('x', 'receive', target='y').passive('y', 'receive', target='x')
    return Composition(a, b).synchronize(a.action('send'), b.action('receive'))


def blocking():
    producer = Agent('Producer', states=['ready', 'waiting'], initial='ready')
    producer.active('ready', 'send', rate=2, target='waiting')
    producer.passive('waiting', 'done', target='ready')
    server = Agent('Server', states=['idle', 'busy'], initial='idle')
    server.passive('idle', 'receive', target='busy')
    server.active('busy', 'complete', rate=3, target='idle')
    model = Composition(producer, server)
    model.synchronize(producer.action('send'), server.action('receive'))
    return model.synchronize(server.action('complete'), producer.action('done'))


def mmap_agent(name, d0, mark):
    """Two-phase MMAP agent: _phase for the off-diagonal of D0, one marked action."""
    agent = Agent(name, states=['phase_0', 'phase_1'], initial='phase_0')
    for i in range(2):
        for j in range(2):
            if i != j and d0[i][j] > 0:
                agent.active(f'phase_{i}', '_phase', rate=d0[i][j], target=f'phase_{j}')
    for i in range(2):
        for j in range(2):
            if mark[i][j] > 0:
                agent.active(f'phase_{i}', 'mark', rate=mark[i][j], target=f'phase_{j}')
    return agent


def minimum():
    a = mmap_agent('A', [[-4, 1], [2, -6]], [[0, 3], [4, 0]])
    b = mmap_agent('B', [[-4, 2], [1, -4]], [[0, 2], [3, 0]])
    return Composition(a, b).synchronize_min(a.action('mark'), b.action('mark'))


def compare(model, method, *, events=30000, seed=42):
    solvers = {'CTMC': SolverCTMC(model), 'AG': SolverAG(model, method=method, tol=1e-10),
               'SSA serial': SolverSSA(model, method='serial', events=events, seed=seed, warmupfrac=.1),
               'SSA NRM': SolverSSA(model, method='nrm', events=events, seed=seed, warmupfrac=.1)}
    state = pd.concat({name: solver.getAvgTable().set_index(['Agent', 'State'])['Probability']
                       for name, solver in solvers.items()}, axis=1)
    actions = pd.concat({name: solver.getActTable().set_index('Action')['Throughput']
                         for name, solver in solvers.items()}, axis=1)
    return state, actions, solvers['AG'].getAGResult()


if __name__ == '__main__':
    for title, factory, method in [('Certified active–passive', certified, 'rcat'),
                                   ('Blocking handshake', blocking, 'meanfield'),
                                   ('Minimum with phase changes', minimum, 'meanfield')]:
        states, actions, ag_result = compare(factory(), method)
        print(f'\n{title} (AG {ag_result.method}, exact={ag_result.exact})')
        print('Agent-state probabilities:')
        print(states.to_string(float_format=lambda x: f'{x:.6f}'))
        print('Action throughputs:')
        print(actions.to_string(float_format=lambda x: f'{x:.6f}'))
