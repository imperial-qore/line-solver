package jline.examples.java.advanced.lal;

import jline.lang.ClosedClass;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.constant.EventType;
import jline.lang.constant.SchedStrategy;
import jline.lang.lal.Agent;
import jline.lang.lal.Composition;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Disabled;
import jline.lang.processes.Exp;
import jline.solvers.ctmc.SolverCTMC;

/**
 * Markovian LAL compositions that mix hand-declared agents with embedded LINE
 * networks (the two routes of {@code python/line_solver/lal}). Each node of an
 * embedded network is an agent whose actions are keyed by LINE's
 * {@code EventType}:
 * <ul>
 * <li>a hand MAP source injects the arrivals of an open queue
 * ({@code Src2.arr -> Q.ARV[Jobs]});</li>
 * <li>a hand gate joins the departures of a closed queue and blocks them while
 * it is shut;</li>
 * <li>a hand agent with an immediate branch, whose vanishing state the solver
 * eliminates.</li>
 * </ul>
 */
public class MixedComposition {

    /** An open M/M/1 whose arrivals come from a two-phase hand MAP source. */
    public static Composition injectedMapSource() {
        Network net = new Network("net");
        Source source = new Source(net, "Src");
        Queue queue = new Queue(net, "Q", SchedStrategy.FCFS);
        Sink sink = new Sink(net, "Snk");
        OpenClass jobs = new OpenClass(net, "Jobs");
        source.setArrival(jobs, new Disabled());
        queue.setService(jobs, new Exp(4.0));
        net.link(Network.serialRouting(jobs, source, queue, sink));
        Agent src = new Agent("Src2", new String[]{"p0", "p1"}, "p0");
        src.active("p0", "phase", 1.0, "p1").active("p1", "phase", 0.5, "p0");
        src.active("p0", "arr", 1.5, "p0").active("p0", "arr", 0.5, "p1");
        src.active("p1", "arr", 1.0, "p0").active("p1", "arr", 1.0, "p1");
        Composition comp = new Composition(src).add(net, null, 5);
        comp.synchronize(src.action("arr"), comp.action(queue, EventType.ARV, jobs));
        return comp;
    }

    /** A closed think-and-serve network whose server departures pass a hand gate. */
    public static Composition gatedClosedNetwork() {
        Network net = new Network("closed");
        Delay delay = new Delay(net, "Think");
        Queue queue = new Queue(net, "Server", SchedStrategy.FCFS);
        ClosedClass jobs = new ClosedClass(net, "Jobs", 2, delay);
        delay.setService(jobs, new Exp(1.0));
        queue.setService(jobs, new Exp(2.0));
        net.link(Network.serialRouting(jobs, delay, queue));
        Agent gate = new Agent("Gate", new String[]{"open", "shut"}, "open");
        gate.passive("open", "pass", "open");
        gate.active("open", "close", 1.0, "shut");
        gate.active("shut", "reopen", 1.0, "open");
        Composition comp = new Composition(net, gate);
        comp.synchronize(comp.action(queue, EventType.DEP, jobs), gate.action("pass"));
        comp.setReward("QServer", v -> v.jobs("closed", "Server"));
        return comp;
    }

    /** A worker that, after each job, chooses its next mode in zero time (weights 1:3). */
    public static Composition immediateBranch() {
        Agent agent = new Agent("A", new String[]{"work", "choose", "a", "b"}, "work");
        agent.active("work", "done", 2.0, "choose");
        agent.immediate("choose", "left", "a", 1.0);
        agent.immediate("choose", "right", "b", 3.0);
        agent.active("a", "back", 1.0, "work");
        agent.active("b", "back2", 3.0, "work");
        return new Composition(agent);
    }

    public static void main(String[] args) {
        SolverCTMC open = new SolverCTMC(injectedMapSource());
        open.getActTable().print();
        System.out.printf("Q throughput: %.6f%n", open.getAvgAct("Q", EventType.DEP, "Jobs"));
        SolverCTMC gated = new SolverCTMC(gatedClosedNetwork());
        gated.getActTable().print();
        System.out.println("Server queue length: " + gated.getAvgReward().get("QServer"));
        SolverCTMC branch = new SolverCTMC(immediateBranch());
        System.out.printf("A.done = %.6f (closed form %.6f)%n", branch.getAvgAct("A.done"),
                1.0 / (0.5 + 0.25 + 0.25));
    }
}
