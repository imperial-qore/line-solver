"""
Layered Queueing Network Solved Through its Petri Net Image

This example demonstrates:
- LQN2PN, which translates a whole LQN into one generalised stochastic Petri
  net (Places and Transitions), with no layer decomposition: a reference task
  is a closed class of tokens circulating through a think place, a finite
  thread pool or processor is a class of free/busy tokens, and a synchronous
  call moves the caller's token to the callee's request place and back at the
  reply
- Solving the net exactly with SolverCTMC on its REACHABLE state space (a
  lattice over the places would be far larger than the net ever visits)
- Comparing with the layered decomposition of SolverLN

LQN2PN releases the caller's processor while it waits for a synchronous reply,
as lqns does; on this model the two agree to the third digit.
"""

from line_solver import *


def lqn_petrinet():

    model = LayeredNetwork('lqnPetriNet')

    P1 = Processor(model, 'P1', 1, SchedStrategy.FCFS)
    P2 = Processor(model, 'P2', 1, SchedStrategy.FCFS)

    T1 = Task(model, 'T1', 3, SchedStrategy.REF).on(P1).set_think_time(Exp.fit_mean(10))
    T2 = Task(model, 'T2', 1, SchedStrategy.FCFS).on(P2)

    E1 = Entry(model, 'E1').on(T1)
    E2 = Entry(model, 'E2').on(T2)

    AS1 = Activity(model, 'AS1', Exp.fit_mean(1.6)).on(T1).bound_to(E1)
    AS2 = Activity(model, 'AS2', Immediate()).on(T1).synch_call(E2, 1)
    AS3 = Activity(model, 'AS3', Exp.fit_mean(5)).on(T2).bound_to(E2)
    AS4 = Activity(model, 'AS4', Exp.fit_mean(1)).on(T2).replies_to(E2)
    T1.add_precedence(ActivityPrecedence.serial([AS1, AS2]))
    T2.add_precedence(ActivityPrecedence.serial([AS3, AS4]))

    return model


if __name__ == '__main__':
    GlobalConstants.set_verbose(VerboseLevel.STD)
    model = lqn_petrinet()

    # Petri net image of the whole LQN
    pn, pn_map = LQN2PN(model, return_map=True)
    print('Petri net with %d nodes and %d classes.' % (pn.get_number_of_nodes(), pn.get_number_of_classes()))

    # Exact solution of the net on its reachable state space
    solver_ctmc = CTMC(pn, config={'state_space_gen': 'reachable'}, force=True, verbose=False)
    avg_table_pn = solver_ctmc.get_avg_table()
    # The map names the place holding the reference task's thinking customers.
    think_place = pn_map['tasks']['T1']['think'][0]
    x_pn = float(avg_table_pn[avg_table_pn['Station'] == think_place]['Tput'].iloc[0])
    print('Reference task throughput (Petri net, CTMC): %.6f' % x_pn)

    # Layered decomposition, for comparison
    solver_ln = LN(model, verbose=False)
    avg_table_ln = solver_ln.get_avg_table()
    x_ln = float(avg_table_ln[avg_table_ln['Node'] == 'T1']['Tput'].iloc[0])
    print('Reference task throughput (LN):               %.6f' % x_ln)
