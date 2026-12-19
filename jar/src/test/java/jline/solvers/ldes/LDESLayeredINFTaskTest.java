package jline.solvers.ldes;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.Activity;
import jline.lang.layered.Entry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.processes.Exp;
import jline.solvers.LayeredNetworkAvgTable;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * An infinite-server task in the LDES layered engine (BUG-108).
 *
 * <p>Open Poisson arrivals of rate 5 reach an INF task whose single-core PS
 * processor serves Exp(0.1): an M/M/1-PS queue, with throughput 5 and response
 * time 0.1 / (1 - 0.5) = 0.2. A task with no callers keeps the integer infinity
 * as its multiplicity (callers bound it otherwise), and the engine used to
 * allocate per-thread setup state that long, dying with OutOfMemoryError
 * before simulating. An independent reference task (one user cycling through
 * Exp(1) work on a delay processor) keeps the model the same as its C++ twin,
 * whose engine refuses a model with no reference task.</p>
 *
 * <p>Twin of the C++ cpp/tests/test_ldes_ln_inftask.cpp and the Python
 * python/tests/test_ldes_ln_inftask.py.</p>
 */
public class LDESLayeredINFTaskTest {

    @BeforeAll
    public static void setUp() {
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
    }

    @Test
    public void testOpenINFTaskSolves() {
        LayeredNetwork model = new LayeredNetwork("inftask");
        Processor PC = new Processor(model, "PC", Integer.MAX_VALUE, SchedStrategy.INF);
        Processor PS = new Processor(model, "PS", 1, SchedStrategy.PS);
        Task TC = new Task(model, "C", 1, SchedStrategy.REF).on(PC);
        Entry EC = new Entry(model, "EC").on(TC);
        Activity AC = new Activity(model, "AC", Exp.fitMean(1.0)).on(TC);
        AC.boundTo(EC);
        Task TS = new Task(model, "S", Integer.MAX_VALUE, SchedStrategy.INF).on(PS);
        Entry ES = new Entry(model, "ES").on(TS);
        ES.setArrival(Exp.fitMean(0.2));
        Activity AS = new Activity(model, "AS", Exp.fitMean(0.1)).on(TS);
        AS.boundTo(ES);
        AS.repliesTo(ES);
        LayeredNetworkAvgTable t = new SolverLDES(model, "seed", 23000, "samples", 200000).getLNAvgTable();
        int es = t.getNodeNames().indexOf("ES");
        assertEquals(5.0, t.getTput().get(es), 0.02 * 5.0, "Tput of ES");
        assertEquals(0.2, t.getRespT().get(es), 0.05 * 0.2, "RespT of ES");
    }
}
