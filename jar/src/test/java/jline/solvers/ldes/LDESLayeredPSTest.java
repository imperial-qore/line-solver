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

import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Jobs that finish together on a PS processor of the LDES layered engine.
 *
 * <p>A closed client with no think time calls a task of {@code threads} threads on a
 * PS processor of {@code cores} cores, with a deterministic host demand of 1. With
 * more callers than threads, every completion frees a thread that takes a queued
 * request onto the same processor at once, and the jobs in service always finish
 * together. Solver_ssj_ln used to complete those jobs twice (once in a nested call
 * from the new job's rescheduling, once in its own loop), which lost a busy server
 * per double count and duplicated the exits: processor Util 0.5 for a saturated
 * 2-core processor and a task queue length of 1 for 4 callers. The model is
 * deterministic, so the exact values hold: every core busy, all threads busy (task
 * QLen is its busy threads, min(threads, callers), since BUG-109; the queued callers'
 * wait lands in the client RespT), throughput min(cores, threads) and response time
 * callers / throughput.
 */
public class LDESLayeredPSTest {

    private static final double TOL = 1e-2;

    @BeforeAll
    public static void setUp() {
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
    }

    private static LayeredNetwork model(int cores, int threads, int callers) {
        LayeredNetwork model = new LayeredNetwork("psTogether");
        Processor PC = new Processor(model, "PC", 1, SchedStrategy.INF);
        Processor P = new Processor(model, "P", cores, SchedStrategy.PS);
        Task TC = new Task(model, "C", callers, SchedStrategy.REF).on(PC).setThinkTime(Immediate.getInstance());
        Task T = new Task(model, "T", threads, SchedStrategy.FCFS).on(P);
        Entry EC = new Entry(model, "EC").on(TC);
        Entry E = new Entry(model, "E").on(T);
        Activity AC = new Activity(model, "AC", Immediate.getInstance()).on(TC);
        AC.boundTo(EC);
        AC.synchCall(E, 1);
        Activity A = new Activity(model, "A", new Det(1.0)).on(T);
        A.boundTo(E);
        A.repliesTo(E);
        return model;
    }

    private static void check(int cores, int threads, int callers) {
        LayeredNetworkAvgTable t = new SolverLDES(model(cores, threads, callers), "seed", 23000, "samples", 20000).getLNAvgTable();
        List<String> names = t.getNodeNames();
        int p = names.indexOf("P"), task = names.indexOf("T"), ec = names.indexOf("EC");
        double x = Math.min(cores, threads);
        String c = String.format("cores=%d threads=%d callers=%d: ", cores, threads, callers);
        assertEquals(1.0, t.getUtil().get(p), TOL, c + "processor Util");
        assertEquals(Math.min(threads, callers), t.getQLen().get(task), TOL * Math.min(threads, callers), c + "task QLen (busy threads)");
        assertEquals(x, t.getTput().get(task), TOL * x, c + "task Tput");
        assertEquals(callers / x, t.getRespT().get(ec), TOL * callers / x, c + "client RespT");
    }

    @Test
    public void testSaturatedTwoCoreProcessor() {
        check(2, 2, 4);
    }

    @Test
    public void testSaturatedFourCoreProcessor() {
        check(4, 4, 8);
    }

    @Test
    public void testMoreThreadsThanCores() {
        check(2, 4, 8);
    }
}
