/**
 * @file Multi-server queue with setup and delayed-off servers
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.api.mc.Ctmc_solve;
import jline.GlobalConstants;
import jline.lang.processes.Coxian;
import jline.lang.processes.Exp;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import org.ejml.data.DMatrixSparseCSC;
import org.ejml.data.DMatrixSparseTriplet;
import org.ejml.ops.DConvertMatrixStruct;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
public final class Qbd_setupdelayoff_mmk {
    private Qbd_setupdelayoff_mmk() {}

    /** Mean number present and throughput of the setup/delayed-off pool. */
    public static final class Result {
        /** Mean number at the station: queued, waiting for a setup or in service. */
        public final double QN;
        /** Throughput of the station. */
        public final double XN;
        /** Probability of the top level of the chain, used by the open truncation. */
        final double ptop;

        Result(double QN, double XN, double ptop) {
            this.QN = QN;
            this.XN = XN;
            this.ptop = ptop;
        }
    }

    /** Arrival rate at level n. */
    private interface Arrival {
        double rate(int n);
    }

    /**
     * Mean number present and throughput of a k-SERVER queue whose servers each
     * pay a setup when woken from off and count down a delay-off when idle.
     *
     * <p>The M/M/k/setup/delayedoff model of Gandhi, Harchol-Balter and Adan
     * (Performance Evaluation 67(11), 2010), solved exactly as a finite CTMC over
     * its REACHABLE states, under the admission rules of the LDES engine
     * (Solver_ssj_ln.admitWithSetup), which are what a SetupTask means:</p>
     * <ul>
     * <li>an arrival takes an ACTIVE idle server if one exists, else one still
     * counting down its delay-off (the countdown is cancelled and it pays
     * nothing), else it queues and wakes ONE off server, if any is off;</li>
     * <li>a server that completes takes the head of the queue, or starts its
     * delay-off when the queue is empty, and powers off when that expires;</li>
     * <li>a setup is never cancelled: a server finishing it takes the head of the
     * queue, or stays ACTIVE and idle with no countdown when the queue is
     * empty.</li>
     * </ul>
     *
     * <p>A state is (queued, busy, active-idle, setup phase counts, delay-off
     * phase counts), the remaining servers being off. Both phases are taken in
     * canonical Coxian form, entered at phase 1 for every SCV; servers in a phase
     * are exchangeable, so an arrival that catches a delay-off server catches one
     * in phase j with probability proportional to the count there, which is exact
     * whenever the delay-off is exponential. With k = 1 the chain is the one
     * {@code Qbd_setupdelayoff_closed} solves.</p>
     *
     * <p>With N finite the population is closed and ARV is the complementary
     * delay Z, so lambda(n) = (N-n)/Z. With N infinite ARV is the Poisson rate and
     * the level is truncated where the probability of the top level falls below
     * GlobalConstants.Zero, doubling the truncation until it does; the queue must
     * then be stable, arv &lt; k*mu.</p>
     *
     * @param k number of servers
     * @param N closed population, or infinity for an open queue
     * @param arv complementary delay Z when N is finite, arrival rate when it is not
     * @param mu service rate of one server
     * @param alpharate rate of the setup phase
     * @param alphascv squared coefficient of variation of the setup phase
     * @param betarate rate of the delay-off phase
     * @param betascv squared coefficient of variation of the delay-off phase
     * @return the mean number present and the throughput
     */
    public static Result qbd_setupdelayoff_mmk(int k, double N, double arv, double mu,
                                               double alpharate, double alphascv,
                                               double betarate, double betascv) {
        if (k <= 0 || mu <= 0) {
            throw new IllegalArgumentException(
                    "qbd_setupdelayoff_mmk needs k >= 1 servers and a positive service rate");
        }
        if (!Double.isInfinite(N)) {
            final int pop = (int) Math.round(N);
            if (pop <= 0) {
                return new Result(0.0, 0.0, 0.0);
            }
            final double Z = Math.max(arv, GlobalConstants.FineTol);
            return solve(k, pop, new Arrival() {
                public double rate(int n) {
                    return (pop - n) / Z;
                }
            }, mu, alpharate, alphascv, betarate, betascv);
        }
        final double lam = arv;
        if (lam <= 0) {
            return new Result(0.0, 0.0, 0.0);
        }
        if (lam >= k * mu) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), String.format(
                    "qbd_setupdelayoff_mmk: the open queue is unstable, arrival rate %g against capacity %g",
                    lam, k * mu));
        }
        int nmax = 2 * k + 32;
        while (true) {
            Result r = solve(k, nmax, new Arrival() {
                public double rate(int n) {
                    return lam;
                }
            }, mu, alpharate, alphascv, betarate, betascv);
            if (r.ptop < GlobalConstants.Zero) {
                return r;
            }
            nmax *= 2;
        }
    }

    /** Canonical PH sub-generator of a phase, entered at phase 1 for every SCV. */
    private static Matrix coxianSubgen(double rate, double scv) {
        MatrixCell proc = scv == 1.0 ? new Exp(rate).getProcess()
                                     : Coxian.fitMeanAndSCV(1.0 / rate, scv).getProcess();
        return proc.get(0);
    }

    /**
     * Stationary (QN, XN, P(n = nmax)) of the chain with arrivals at rate
     * lam.rate(n) while n &lt; nmax jobs are present.
     */
    private static Result solve(final int k, final int nmax, Arrival lam, double mu,
                                double alpharate, double alphascv,
                                double betarate, double betascv) {
        Matrix Ta = coxianSubgen(alpharate, alphascv);
        final int na = Ta.getNumRows();
        Matrix Tb = coxianSubgen(betarate, betascv);
        final int nb = Tb.getNumRows();
        double[] ta = new double[na];
        for (int i = 0; i < na; i++) {
            for (int j = 0; j < na; j++) {
                ta[i] -= Ta.get(i, j);
            }
        }
        double[] tb = new double[nb];
        for (int i = 0; i < nb; i++) {
            for (int j = 0; j < nb; j++) {
                tb[i] -= Tb.get(i, j);
            }
        }

        // state = [q, b, a, s_1..s_na, d_1..d_nb]; off = k - b - a - sum(s) - sum(d).
        // A state is keyed by its mixed-radix code, q in base nmax+1 and every
        // server count in base k+1.
        final int L = 3 + na + nb;
        List<int[]> states = new ArrayList<int[]>();
        Map<Long, Integer> index = new HashMap<Long, Integer>();
        int[] init = new int[L];
        states.add(init);
        index.put(code(init, nmax, k), 0);
        List<Integer> rows = new ArrayList<Integer>();
        List<Integer> cols = new ArrayList<Integer>();
        List<Double> vals = new ArrayList<Double>();
        List<int[]> nxt = new ArrayList<int[]>();
        List<Double> rts = new ArrayList<Double>();
        for (int head = 0; head < states.size(); head++) {
            int[] st = states.get(head);
            nxt.clear();
            rts.clear();
            int q = st[0], b = st[1], a = st[2];
            int ssum = 0, dsum = 0;
            for (int i = 0; i < na; i++) ssum += st[3 + i];
            for (int j = 0; j < nb; j++) dsum += st[3 + na + j];
            int off = k - b - a - ssum - dsum;
            int n = q + b;
            double l = n < nmax ? lam.rate(n) : 0.0;
            if (l > 0) {
                if (a > 0) {
                    emit(nxt, rts, st, l, 2, -1, 1, 1);
                } else if (dsum > 0) {
                    for (int j = 0; j < nb; j++) {
                        if (st[3 + na + j] > 0) {
                            emit(nxt, rts, st, l * st[3 + na + j] / dsum, 3 + na + j, -1, 1, 1);
                        }
                    }
                } else if (off > 0) {
                    emit(nxt, rts, st, l, 0, 1, 3, 1);
                } else {
                    emit(nxt, rts, st, l, 0, 1, -1, 0);
                }
            }
            if (b > 0) {
                if (q > 0) {
                    emit(nxt, rts, st, b * mu, 0, -1, -1, 0);
                } else {
                    emit(nxt, rts, st, b * mu, 1, -1, 3 + na, 1);
                }
            }
            for (int i = 0; i < na; i++) {
                int si = st[3 + i];
                if (si <= 0) continue;
                for (int i2 = 0; i2 < na; i2++) {
                    if (i2 != i && Ta.get(i, i2) > 0) {
                        emit(nxt, rts, st, si * Ta.get(i, i2), 3 + i, -1, 3 + i2, 1);
                    }
                }
                if (ta[i] > 0) {
                    int[] x = st.clone();
                    x[3 + i]--;
                    if (q > 0) {
                        x[0]--;
                        x[1]++;
                    } else {
                        x[2]++;
                    }
                    nxt.add(x);
                    rts.add(si * ta[i]);
                }
            }
            for (int j = 0; j < nb; j++) {
                int dj = st[3 + na + j];
                if (dj <= 0) continue;
                for (int j2 = 0; j2 < nb; j2++) {
                    if (j2 != j && Tb.get(j, j2) > 0) {
                        emit(nxt, rts, st, dj * Tb.get(j, j2), 3 + na + j, -1, 3 + na + j2, 1);
                    }
                }
                if (tb[j] > 0) {
                    emit(nxt, rts, st, dj * tb[j], 3 + na + j, -1, -1, 0);
                }
            }
            for (int t = 0; t < nxt.size(); t++) {
                int[] x = nxt.get(t);
                long c = code(x, nmax, k);
                Integer idx = index.get(c);
                if (idx == null) {
                    idx = states.size();
                    index.put(c, idx);
                    states.add(x);
                }
                rows.add(head);
                cols.add(idx);
                vals.add(rts.get(t));
            }
        }
        int m = states.size();
        // duplicates are summed before the CSC conversion, which does not merge them
        Map<Long, Double> entries = new HashMap<Long, Double>();
        for (int t = 0; t < rows.size(); t++) {
            int r = rows.get(t), c = cols.get(t);
            double v = vals.get(t);
            Long kr = (long) r * m + c;
            Long kd = (long) r * m + r;
            Double old = entries.get(kr);
            entries.put(kr, old == null ? v : old + v);
            old = entries.get(kd);
            entries.put(kd, old == null ? -v : old - v);
        }
        DMatrixSparseTriplet triplet = new DMatrixSparseTriplet(m, m, entries.size());
        for (Map.Entry<Long, Double> en : entries.entrySet()) {
            if (en.getValue() != 0.0) {
                triplet.addItem((int) (en.getKey() / m), (int) (en.getKey() % m), en.getValue());
            }
        }
        Matrix Q = new Matrix(DConvertMatrixStruct.convert(triplet, (DMatrixSparseCSC) null));
        Matrix pi = Ctmc_solve.ctmc_solve(Q);
        double total = 0.0;
        double[] p = new double[m];
        for (int i = 0; i < m; i++) {
            p[i] = Math.max(0.0, pi.get(i));
            total += p[i];
        }
        double QN = 0.0, B = 0.0, ptop = 0.0;
        for (int i = 0; i < m; i++) {
            int[] st = states.get(i);
            double pi_i = p[i] / total;
            QN += pi_i * (st[0] + st[1]);
            B += pi_i * st[1];
            if (st[0] + st[1] == nmax) {
                ptop += pi_i;
            }
        }
        return new Result(QN, mu * B, ptop);
    }

    /** Append ST moved by (+dv1 at i1, +dv2 at i2) with RATE; i2 &lt; 0 skips it. */
    private static void emit(List<int[]> nxt, List<Double> rts, int[] st, double rate,
                             int i1, int dv1, int i2, int dv2) {
        int[] x = st.clone();
        x[i1] += dv1;
        if (i2 >= 0) {
            x[i2] += dv2;
        }
        nxt.add(x);
        rts.add(rate);
    }

    private static long code(int[] st, int nmax, int k) {
        long c = st[0];
        long w = nmax + 1;
        for (int i = 1; i < st.length; i++) {
            c += w * st[i];
            w *= (k + 1);
        }
        return c;
    }
}
