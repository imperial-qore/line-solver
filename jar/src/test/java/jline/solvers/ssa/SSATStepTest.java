package jline.solvers.ssa;

import jline.lang.ClosedClass;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Exp;
import jline.solvers.SolverOptions;
import jline.solvers.ssa.analyzers.Solver_ssa_analyzer_tstep;
import jline.util.matrix.Matrix;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

/**
 * SSA method 'tstep' (fixed-increment time-stepped approximation, WanSH23) against
 * exact values. Tolerances: the method has an O(h) bias (the step pushes every
 * arrival to the end of its step, so a visit is over-counted by about h/2 on
 * average, ~ mu*h/2 relative: +2.5% at a rate-1 Delay with h = 0.05; the M/M/2 and
 * M/M/1 PS of the tandem measured +2.0% and +2.5% on QN at h = 0.05, an estimated
 * bias of order 2% in magnitude plus noise) plus the sampling error of one seeded
 * run (horizons of 5e4-1e5 time units: about 1-3% on the most loaded queue). 8%
 * relative on queue lengths and 5% on throughputs and utilizations cover both with
 * margin; the runs are seeded so the outcome is deterministic.
 */
public class SSATStepTest {

    private static SolverOptions opts(int samples, Double h, int seed) {
        SolverOptions o = new SolverOptions(SolverType.SSA);
        o.method = "tstep";
        o.samples = samples;
        o.timestep = h;
        o.seed = seed;
        o.verbose = jline.VerboseLevel.SILENT;
        return o;
    }

    private static void run(SolverSSA s) {
        try {
            s.runAnalyzer();
        } catch (RuntimeException e) {
            throw e;
        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }

    private static void near(String what, double exact, double got, double rtol) {
        double rel = Math.abs(got - exact) / Math.abs(exact);
        System.out.printf("tstep %-28s exact=%.5f tstep=%.5f rel=%+.4f%n", what, exact, got, (got - exact) / exact);
        assertTrue(rel <= rtol, what + ": exact " + exact + " tstep " + got + " rel " + rel + " > " + rtol);
    }

    /** Source(1.5) -> M/M/2 FCFS (mu 1) -> M/M/1 PS (mu 2.5) -> Sink. */
    private static Network openTandem() {
        Network m = new Network("tstep open tandem");
        Source src = new Source(m, "Source");
        Queue q1 = new Queue(m, "Q1", SchedStrategy.FCFS);
        Queue q2 = new Queue(m, "Q2", SchedStrategy.PS);
        Sink snk = new Sink(m, "Sink");
        OpenClass jobs = new OpenClass(m, "Jobs");
        src.setArrival(jobs, new Exp(1.5));
        q1.setService(jobs, new Exp(1.0));
        q1.setNumberOfServers(2);
        q2.setService(jobs, new Exp(2.5));
        m.link(Network.serialRouting(src, q1, q2, snk));
        return m;
    }

    @Test
    public void openTandemVsExact() {
        SolverSSA s = new SolverSSA(openTandem(), opts(4000000, 0.05, 23000));
        s.getAvg();
        Matrix Q = s.getAvgQLen(), T = s.getAvgTput(), U = s.getAvgUtil();
        assertEquals("tstep", s.result.method);
        assertNotNull(s.getAvgTable());
        // M/M/2, a = 1.5, rho = 0.75: P0 = 1/7, Lq = 13.5/7, L = Lq + a = 24/7
        near("open Q1 QLen (M/M/2)", 24.0 / 7.0, Q.get(1, 0), 0.08);
        near("open Q2 QLen (M/M/1 PS)", 1.5, Q.get(2, 0), 0.08);
        near("open Q1 Tput", 1.5, T.get(1, 0), 0.05);
        near("open Q2 Tput", 1.5, T.get(2, 0), 0.05);
        near("open Q1 Util", 0.75, U.get(1, 0), 0.05);
        near("open Q2 Util", 0.6, U.get(2, 0), 0.05);
    }

    @Test
    public void closedDelayMultiserverVsExact() {
        int N = 10;
        Network m = new Network("tstep closed");
        Delay d = new Delay(m, "Delay");
        Queue q = new Queue(m, "Queue", SchedStrategy.FCFS);
        ClosedClass c = new ClosedClass(m, "C", N, d);
        d.setService(c, new Exp(1.0));
        q.setService(c, new Exp(0.5));
        q.setNumberOfServers(3);
        m.link(Network.serialRouting(d, q));
        // exact birth-death on the queue population n
        double[] pi = new double[N + 1];
        pi[0] = 1.0;
        for (int k = 1; k <= N; k++) pi[k] = pi[k - 1] * (N - k + 1) * 1.0 / (Math.min(k, 3) * 0.5);
        double z = 0, qq = 0, x = 0;
        for (int k = 0; k <= N; k++) z += pi[k];
        for (int k = 0; k <= N; k++) {
            qq += k * pi[k] / z;
            x += Math.min(k, 3) * 0.5 * pi[k] / z;
        }
        SolverSSA s = new SolverSSA(m, opts(2000000, 0.05, 7));
        s.getAvg();
        Matrix Q = s.getAvgQLen(), T = s.getAvgTput();
        near("closed Delay QLen", N - qq, Q.get(0, 0), 0.08);
        near("closed Queue QLen", qq, Q.get(1, 0), 0.08);
        near("closed Queue Tput", x, T.get(1, 0), 0.05);
        near("closed Delay Tput", x, T.get(0, 0), 0.05);
        // closed population is conserved exactly by the step
        assertEquals(N, Q.get(0, 0) + Q.get(1, 0), 1e-9);
        // default step (min(0.1, 1/sqrt(3 ln 3))/1 = 0.1): runs, conserves, throughput close
        SolverSSA sd = new SolverSSA(m, opts(1000000, null, 7));
        sd.getAvg();
        assertEquals(N, sd.getAvgQLen().get(0, 0) + sd.getAvgQLen().get(1, 0), 1e-9);
        near("closed Queue Tput (default h)", x, sd.getAvgTput().get(1, 0), 0.05);
    }

    @Test
    public void twoClassClosedPSVsExactMVA() {
        int N1 = 4, N2 = 3;
        double[] Z = {1.0 / 1.0, 1.0 / 0.5};
        double[] D = {1.0 / 2.0, 1.0 / 1.5};
        Network m = new Network("tstep 2-class PS");
        Delay d = new Delay(m, "Delay");
        Queue q = new Queue(m, "PS", SchedStrategy.PS);
        ClosedClass c1 = new ClosedClass(m, "C1", N1, d);
        ClosedClass c2 = new ClosedClass(m, "C2", N2, d);
        d.setService(c1, new Exp(1.0));
        d.setService(c2, new Exp(0.5));
        q.setService(c1, new Exp(2.0));
        q.setService(c2, new Exp(1.5));
        m.link(Network.serialRouting(d, q));
        // exact MVA over the population lattice
        double[][][] Qps = new double[N1 + 1][N2 + 1][2];
        double[][][] X = new double[N1 + 1][N2 + 1][2];
        for (int a = 0; a <= N1; a++) {
            for (int b = 0; b <= N2; b++) {
                int[] n = {a, b};
                for (int r = 0; r < 2; r++) {
                    if (n[r] == 0) continue;
                    int pa = r == 0 ? a - 1 : a, pb = r == 1 ? b - 1 : b;
                    double R = D[r] * (1 + Qps[pa][pb][0] + Qps[pa][pb][1]);
                    X[a][b][r] = n[r] / (Z[r] + R);
                    Qps[a][b][r] = X[a][b][r] * R;
                }
            }
        }
        SolverSSA s = new SolverSSA(m, opts(2000000, 0.025, 11));
        s.getAvg();
        Matrix Q = s.getAvgQLen(), T = s.getAvgTput();
        for (int r = 0; r < 2; r++) {
            int nr = r == 0 ? N1 : N2;
            near("2cl PS QLen class " + (r + 1), Qps[N1][N2][r], Q.get(1, r), 0.08);
            near("2cl Delay QLen class " + (r + 1), nr - Qps[N1][N2][r], Q.get(0, r), 0.08);
            near("2cl PS Tput class " + (r + 1), X[N1][N2][r], T.get(1, r), 0.05);
        }
    }

    @Test
    public void multiclassFCFSRefused() {
        Network m = new Network("tstep refused");
        Delay d = new Delay(m, "Delay");
        Queue q = new Queue(m, "FCFS", SchedStrategy.FCFS);
        ClosedClass c1 = new ClosedClass(m, "C1", 2, d);
        ClosedClass c2 = new ClosedClass(m, "C2", 2, d);
        d.setService(c1, new Exp(1.0));
        d.setService(c2, new Exp(1.0));
        q.setService(c1, new Exp(2.0));
        q.setService(c2, new Exp(2.0));
        m.link(Network.serialRouting(d, q));
        SolverSSA s = new SolverSSA(m, opts(1000, 0.05, 1));
        String why = s.supportsModelMethod("tstep");
        assertTrue(why.contains("single class"), why);
        assertEquals(why, Solver_ssa_analyzer_tstep.refusal(m.getStruct(false)));
        assertTrue(s.supportsModelMethod("serial").isEmpty());
        RuntimeException e = assertThrows(RuntimeException.class, () -> run(s));
        assertTrue(String.valueOf(e.getMessage()).contains("single class"), e.getMessage());
    }

    @Test
    public void lcfsStationRefused() {
        Network m = new Network("tstep LCFS refused");
        Delay d = new Delay(m, "Delay");
        Queue q = new Queue(m, "LCFS", SchedStrategy.LCFS);
        ClosedClass c = new ClosedClass(m, "C", 3, d);
        d.setService(c, new Exp(1.0));
        q.setService(c, new Exp(2.0));
        m.link(Network.serialRouting(d, q));
        SolverSSA s = new SolverSSA(m, opts(1000, 0.05, 1));
        String why = Solver_ssa_analyzer_tstep.refusal(m.getStruct(false));
        assertTrue(why.contains("supports INF, PS, FCFS and SIRO stations only"), why);
        assertFalse(s.supportsModelMethod("tstep").isEmpty());
        RuntimeException e = assertThrows(RuntimeException.class, () -> run(s));
        assertTrue(String.valueOf(e.getMessage()).contains("INF, PS, FCFS and SIRO"), e.getMessage());
    }

    @Test
    public void samplePathRefused() throws Exception {
        Network m = openTandem();
        SolverSSA s = new SolverSSA(m, opts(1000, 0.05, 1));
        assertTrue(s.listValidMethods().contains("tstep"));
        assertTrue(s.supportsModelMethod("tstep").isEmpty());
        assertThrows(jline.io.LineUnsupportedException.class, () -> s.sampleSys(100));
        assertThrows(jline.io.LineUnsupportedException.class, () -> s.sampleSysAggr(100));
        assertThrows(jline.io.LineUnsupportedException.class, () -> s.sample(m.getNodeByName("Q1"), 100));
        assertThrows(jline.io.LineUnsupportedException.class, () -> s.sampleAggr(m.getNodeByName("Q1"), 100));
        // a non-positive timestep is an input error
        SolverSSA bad = new SolverSSA(m, opts(1000, -1.0, 1));
        assertThrows(RuntimeException.class, () -> run(bad));
    }

    @Test
    public void samplersMoments() {
        jline.util.RandomManager.setMasterSeed(5);
        long[][] cases = {{20, 0}, {1000, 0}, {1000000, 0}};
        double[] ps = {0.3, 0.004, 0.37};
        for (int i = 0; i < cases.length; i++) {
            long n = cases[i][0];
            double p = ps[i];
            int reps = 200000;
            double s1 = 0, s2 = 0;
            for (int k = 0; k < reps; k++) {
                long x = Solver_ssa_analyzer_tstep.binomial(n, p);
                assertTrue(x >= 0 && x <= n);
                s1 += x;
                s2 += (double) x * x;
            }
            double mean = s1 / reps, var = s2 / reps - mean * mean;
            double em = n * p, ev = n * p * (1 - p);
            assertEquals(em, mean, 5 * Math.sqrt(ev / reps), "binomial mean n=" + n + " p=" + p);
            assertEquals(ev, var, 0.03 * ev, "binomial var n=" + n + " p=" + p);
        }
        for (double lam : new double[]{0.075, 3.0, 50.0, 4000.0}) {
            int reps = 200000;
            double s1 = 0, s2 = 0;
            for (int k = 0; k < reps; k++) {
                long x = Solver_ssa_analyzer_tstep.poisson(lam);
                assertTrue(x >= 0);
                s1 += x;
                s2 += (double) x * x;
            }
            double mean = s1 / reps, var = s2 / reps - mean * mean;
            assertEquals(lam, mean, 5 * Math.sqrt(lam / reps), "poisson mean " + lam);
            assertEquals(lam, var, 0.03 * lam, "poisson var " + lam);
        }
    }
}
