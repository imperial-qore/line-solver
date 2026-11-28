package jline.examples.java.advanced.lal;

import jline.lang.lal.Agent;
import jline.lang.lal.Composition;
import jline.solvers.ag.SolverAG;

/**
 * One closed job forks into two exponential branches and joins again (twin of
 * {@code python/examples/advanced/lal/fork_join.py}). The coordinator combines
 * the delay and join state, so the last branch completion returns the job to
 * the delay without an immediate transition. Exactly one job exists, and the
 * fork, branch and join throughputs all equal 1/(1/d + 1/b1 + 1/b2 - 1/(b1+b2)).
 */
public class ForkJoin {

    /** The fork/join composition with delay rate 1 and branch rates 2 and 3. */
    public static Composition forkJoin() {
        return forkJoin(1, 2, 3);
    }

    public static Composition forkJoin(double delayRate, double branch1Rate, double branch2Rate) {
        Agent coordinator = new Agent("Coordinator", new String[]{"delay", "both", "wait1", "wait2"}, "delay");
        coordinator.active("delay", "fork", delayRate, "both");
        coordinator.passive("both", "done1", "wait2");
        coordinator.passive("wait1", "done1", "delay");
        coordinator.passive("both", "done2", "wait1");
        coordinator.passive("wait2", "done2", "delay");

        Agent branch1 = new Agent("Branch1", new String[]{"idle", "busy"}, "idle");
        branch1.passive("idle", "start", "busy");
        branch1.active("busy", "finish", branch1Rate, "idle");
        Agent branch2 = new Agent("Branch2", new String[]{"idle", "busy"}, "idle");
        branch2.passive("idle", "start", "busy");
        branch2.active("busy", "finish", branch2Rate, "idle");

        Composition model = new Composition(coordinator, branch1, branch2);
        model.synchronize(coordinator.action("fork"), branch1.action("start"), branch2.action("start"));
        model.synchronize(branch1.action("finish"), coordinator.action("done1"));
        model.synchronize(branch2.action("finish"), coordinator.action("done2"));
        return model;
    }

    public static void main(String[] args) {
        SolverAG solver = new SolverAG(forkJoin());
        solver.getLALAvgTable().print();
        solver.getActTable().print();
    }
}
