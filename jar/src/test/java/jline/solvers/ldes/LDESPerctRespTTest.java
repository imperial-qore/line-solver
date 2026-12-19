/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ldes;

import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import org.junit.jupiter.api.Test;

import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

/**
 * SolverLDES.getPerctRespT: FQUEST on one run, FIRQUEST on replications.
 * M/M/1 FCFS, lambda=0.5, mu=1: the response time is Exp(mu-lambda), so the
 * 90th percentile is -ln(0.1)/0.5 = 4.6052.
 */
public class LDESPerctRespTTest {

    private static final double P90 = -Math.log(0.1) / 0.5;

    private static Network mm1() {
        Network m = new Network("mm1");
        Source src = new Source(m, "Source");
        Queue q = new Queue(m, "Queue", SchedStrategy.FCFS);
        Sink snk = new Sink(m, "Sink");
        OpenClass c = new OpenClass(m, "Class1");
        src.setArrival(c, new Exp(0.5));
        q.setService(c, new Exp(1.0));
        m.link(Network.serialRouting(src, q, snk));
        return m;
    }

    private static LDESPercentileResult queueRow(List<LDESPercentileResult> rows) {
        for (LDESPercentileResult r : rows) {
            if ("Queue".equals(r.station)) return r;
        }
        fail("no row for Queue");
        return null;
    }

    private static void checkCovers(LDESPercentileResult r, String method) {
        assertEquals(method, r.method);
        assertEquals(1, r.percentiles.length);
        assertEquals(0.9, r.percentiles[0], 1e-12);
        assertEquals(0.95, r.level, 1e-12);
        assertTrue(r.lower[0] < r.values[0] && r.values[0] < r.upper[0],
                "estimate outside its interval: " + r.lower[0] + " " + r.values[0] + " " + r.upper[0]);
        // Width sanity rather than strict coverage, which fails 5% of seeds by design.
        assertEquals(P90, r.values[0], 0.15 * P90);
        assertTrue(r.halfwidth[0] > 0 && r.halfwidth[0] < 0.25 * P90, "halfwidth " + r.halfwidth[0]);
    }

    @Test
    public void singleRunUsesFquest() {
        LDESOptions opt = new LDESOptions();
        opt.seed = 23000;
        opt.samples = 200000;
        SolverLDES s = new SolverLDES(mm1(), opt);
        List<LDESPercentileResult> rows = s.getPerctRespT(new double[]{90});
        checkCovers(queueRow(rows), "fquest");
    }

    @Test
    public void replicationsUseFirquest() {
        LDESOptions opt = new LDESOptions();
        opt.seed = 23000;
        opt.samples = 50000;
        opt.replications = 4;
        SolverLDES s = new SolverLDES(mm1(), opt);
        LDESPercentileResult r = queueRow(s.getPerctRespT(new double[]{0.9}));
        checkCovers(r, "firquest");
        assertEquals(0, r.samples % 4);
    }

    @Test
    public void defaultLevelsAndTooFewSamples() {
        LDESOptions opt = new LDESOptions();
        opt.seed = 23000;
        opt.samples = 30;
        SolverLDES s = new SolverLDES(mm1(), opt);
        LDESPercentileResult r = queueRow(s.getPerctRespT());
        assertEquals(7, r.percentiles.length);
        for (int k = 0; k < r.percentiles.length; k++) {
            assertTrue(Double.isFinite(r.values[k]));
            assertTrue(Double.isNaN(r.lower[k]) && Double.isNaN(r.upper[k]));
        }
    }

    @Test
    public void rejectsOutOfRangeAndUnknownMethod() {
        SolverLDES s = new SolverLDES(mm1(), new LDESOptions());
        assertThrows(RuntimeException.class, () -> s.getPerctRespT(new double[]{150}));
        assertThrows(RuntimeException.class, () -> s.getPerctRespT(new double[]{0.9}, "fquest"));
    }
}
