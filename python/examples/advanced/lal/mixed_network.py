"""A LINE Network embedded in a LAL composition with hand agents.

Run: PYTHONPATH=python python python/examples/advanced/lal/mixed_network.py

Every node of an embedded Network is an agent whose actions are keyed by
LINE's EventType, (node, EventType, class), and shown as 'Node.EVENT[class]'.
The example
  1. embeds a closed network alone and checks that the node action
     throughputs are SolverCTMC's own station throughputs;
  2. gates the server departures with a hand agent that is sometimes shut
     (the hand passive joins every departure event and blocks it while
     disabled);
  3. feeds an open queue, whose Source arrival is Disabled, from a hand MAP
     source declared action by action (the hand action injects an arrival);
  4. adds an immediate branch to a hand agent, whose vanishing state is
     eliminated by the solver.
"""
import numpy as np

from line_solver import (ClosedClass, Delay, Disabled, Exp, Network, OpenClass, Queue,
                         SchedStrategy, Sink, SolverCTMC, Source)
from line_solver.constants import EventType
from line_solver.lal import Agent, Composition

# 1. a closed network, embedded alone
net = Network('closed')
delay = Delay(net, 'Think')
queue = Queue(net, 'Server', SchedStrategy.FCFS)
jobs = ClosedClass(net, 'Jobs', 3, delay)
delay.set_service(jobs, Exp(1.0))
queue.set_service(jobs, Exp(2.0))
net.link(Network.serial_routing(delay, queue))
ref = np.asarray(SolverCTMC(net).getAvgTput())
comp = Composition(net)
comp.setReward('QServer', lambda v: v.jobs('closed', 'Server'))
lal = SolverCTMC(comp)
print(lal.getActTable())
print('Server DEP throughput: LAL %.10f, SolverCTMC %.10f'
      % (lal.getAvgAct(queue, EventType.DEP, jobs), ref[1, 0]))
R, names = lal.getAvgReward()
print('%s = %.10f' % (names[0], R[0]))

# 2. a hand gate on the server departures
gate = Agent('Gate', states=['open', 'shut'], initial='open')
gate.passive('open', 'pass', target='open')
gate.active('open', 'close', rate=1.0, target='shut')
gate.active('shut', 'reopen', rate=1.0, target='open')
gated = Composition(net, gate)
gated.synchronize(gated.action(queue, EventType.DEP, jobs), gate.action('pass'))
print('Gated Server DEP throughput: %.10f' % SolverCTMC(gated).getAvgAct(queue, EventType.DEP, jobs))

# 3. an open queue fed by a hand MAP source
D0 = np.array([[-3.0, 1.0], [0.5, -2.5]])
D1 = np.array([[1.5, 0.5], [1.0, 1.0]])
onet = Network('net')
src = Source(onet, 'Src')
oq = Queue(onet, 'Q', SchedStrategy.FCFS)
sink = Sink(onet, 'Snk')
ojobs = OpenClass(onet, 'Jobs')
src.set_arrival(ojobs, Disabled())
oq.set_service(ojobs, Exp(4.0))
onet.link(Network.serial_routing(src, oq, sink))
phases = ['p0', 'p1']
mapsrc = Agent('Src2', states=phases, initial='p0')
for i in range(2):
    for j in range(2):
        if i != j and D0[i, j] > 0:
            mapsrc.active(phases[i], 'phase', rate=D0[i, j], target=phases[j])
        if D1[i, j] > 0:
            mapsrc.active(phases[i], 'arr', rate=D1[i, j], target=phases[j])
mixed = Composition(mapsrc).add(onet, cutoff=5)
mixed.synchronize(mapsrc.action('arr'), mixed.action(oq, EventType.ARV, ojobs))
solver = SolverCTMC(mixed)
print('Q departures %.10f, injected arrivals %.10f'
      % (solver.getAvgAct(oq, EventType.DEP, ojobs), solver.getAvgAct(mapsrc.action('arr'))))

# 4. an immediate branch
agent = Agent('A', states=['work', 'choose', 'a', 'b'], initial='work')
agent.active('work', 'done', rate=2.0, target='choose')
agent.immediate('choose', 'left', weight=1.0, target='a')
agent.immediate('choose', 'right', weight=3.0, target='b')
agent.active('a', 'back', rate=1.0, target='work')
agent.active('b', 'back2', rate=3.0, target='work')
branch = SolverCTMC(Composition(agent))
print('A.done throughput %.10f (closed form %.10f)'
      % (branch.getAvgAct('A.done'), 1 / (0.5 + 0.25 + 0.75 / 3)))
