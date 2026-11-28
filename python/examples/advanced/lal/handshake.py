"""Run: PYTHONPATH=python python python/examples/advanced/lal/handshake.py"""
from pathlib import Path
import numpy as np
from line_solver.lal import parse, compile_model
from line_solver.api.mc.ctmc import ctmc_solve

model = parse(Path(__file__).with_suffix('.lal').read_text())
compiled = compile_model(model)
# The full product has unreachable states; solve the reachable two-state class.
reachable = [compiled.initial]
for state in reachable:
    for nxt in np.flatnonzero(compiled.generator[state] > 0):
        if int(nxt) not in reachable:
            reachable.append(int(nxt))
q = compiled.generator[np.ix_(reachable, reachable)]
pi = ctmc_solve(q)
print('Reachable states:', [compiled.states[i] for i in reachable])
print('Generator:\n', q)
print('Stationary probabilities:', pi)
print('Throughput:', pi[0] * 2.0)
