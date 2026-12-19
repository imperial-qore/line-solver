package jline.solvers.ldes;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.Activity;
import jline.lang.layered.Entry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.processes.Det;
import jline.lang.processes.Immediate;
import jline.solvers.LayeredNetworkAvgTable;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Routed call groups (synchCallRoundRobin, synchCallJSQ) in the LDES layered engine.
 *
 * <p>Two users with no think time each make exactly one call per cycle to a group of
 * two single-threaded targets of deterministic demand 1. Round robin and JSQ both
 * send the two users to different targets, so no call ever queues: each user cycles
 * in 1, the reference throughput is 2 and each target is busy all the time. The same
 * calls dispatched independently (probability 1/2 each, the ungrouped model) collide
 * and queue, so the engine must actually route the group to reach these values.
 * With targets of demands 1 and 3, round robin splits the calls evenly while JSQ
 * favours the fast target.</p>
 *
 * <p>Twin of the C++ cpp/tests/test_ldes_ln_callgroup.cpp and the Python
 * python/tests/test_ldes_ln_callgroup.py.</p>
 */
public class LDESLayeredCallGroupTest {

    private static final double TOL = 1e-2;

    @BeforeAll
    public static void setUp() {
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
    }

    /** strategy: "rr", "jsq" or "none" (the same per-target means, ungrouped). */
    private static LayeredNetwork model(String strategy, double demandB) {
        LayeredNetwork model = new LayeredNetwork("callgroup");
        Processor PC = new Processor(model, "PC", Integer.MAX_VALUE, SchedStrategy.INF);
        Processor PA = new Processor(model, "PA", 1, SchedStrategy.FCFS);
        Processor PB = new Processor(model, "PB", 1, SchedStrategy.FCFS);
        Task TC = new Task(model, "C", 2, SchedStrategy.REF).on(PC);
        TC.setThinkTime(Immediate.getInstance());
        Task TA = new Task(model, "A", 1, SchedStrategy.FCFS).on(PA);
        Task TB = new Task(model, "B", 1, SchedStrategy.FCFS).on(PB);
        Entry EC = new Entry(model, "EC").on(TC);
        Entry EA = new Entry(model, "EA").on(TA);
        Entry EB = new Entry(model, "EB").on(TB);
        Activity AC = new Activity(model, "AC", Immediate.getInstance()).on(TC);
        AC.boundTo(EC);
        List<Entry> group = Arrays.asList(EA, EB);
        if (strategy.equals("rr")) {
            AC.synchCallRoundRobin(group, 1.0);
        } else if (strategy.equals("jsq")) {
            AC.synchCallJSQ(group, 1.0);
        } else {
            AC.synchCall(EA, 0.5);
            AC.synchCall(EB, 0.5);
        }
        Activity AA = new Activity(model, "AA", new Det(1.0)).on(TA);
        AA.boundTo(EA);
        AA.repliesTo(EA);
        Activity AB = new Activity(model, "AB", new Det(demandB)).on(TB);
        AB.boundTo(EB);
        AB.repliesTo(EB);
        return model;
    }

    private static LayeredNetworkAvgTable solve(LayeredNetwork model) {
        return new SolverLDES(model, "seed", 23000, "samples", 20000).getLNAvgTable();
    }

    private static double get(LayeredNetworkAvgTable t, List<Double> col, String node) {
        return col.get(t.getNodeNames().indexOf(node));
    }

    @Test
    public void testGroupedCallsNeverQueue() {
        for (String strategy : new String[]{"rr", "jsq"}) {
            LayeredNetworkAvgTable t = solve(model(strategy, 1.0));
            assertEquals(2.0, get(t, t.getTput(), "EC"), 2.0 * TOL, strategy + " Tput of EC");
            assertEquals(1.0, get(t, t.getRespT(), "EC"), TOL, strategy + " RespT of EC");
            for (String p : new String[]{"PA", "PB"}) {
                assertEquals(1.0, get(t, t.getUtil(), p), TOL, strategy + " Util of " + p);
            }
        }
    }

    @Test
    public void testUngroupedCallsQueue() {
        LayeredNetworkAvgTable t = solve(model("none", 1.0));
        assertTrue(get(t, t.getTput(), "EC") < 1.9, "ungrouped Tput of EC " + get(t, t.getTput(), "EC"));
    }

    @Test
    public void testRoundRobinSplitsEvenlyAndJSQFavoursTheFastTarget() {
        LayeredNetworkAvgTable rr = solve(model("rr", 3.0));
        assertEquals(get(rr, rr.getTput(), "EA"), get(rr, rr.getTput(), "EB"), TOL * get(rr, rr.getTput(), "EA"),
                "round robin Tput of EA and EB");
        LayeredNetworkAvgTable jsq = solve(model("jsq", 3.0));
        assertTrue(get(jsq, jsq.getTput(), "EA") > 1.5 * get(jsq, jsq.getTput(), "EB"), "JSQ Tput of EA over EB");
        assertTrue(get(jsq, jsq.getTput(), "EC") > get(rr, rr.getTput(), "EC"), "JSQ against round robin Tput of EC");
    }
}
