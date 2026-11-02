/**
 * @file Exact MMAP[K]/MAP[K]/1 FCFS queue with carried service phases
 *
 * @since LINE 3.1.0
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.api.mam.Mam_is_renewal_map;
import jline.api.mam.Map_pie;
import jline.api.mam.Map_prob;
import jline.lib.butools.MMAPPH1FCFS;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * The MMAP[K]/MAP[K]/1 FCFS queue in which each class's service phase is CARRIED.
 *
 * THE SERVICE LAW. Each class owns ONE service process whose successive draws are
 * chained in the start order of THAT class: a class-k job starts in the phase the
 * previous class-k draw ended in, whatever was served in between. That is how JMT
 * and both LDES engines sample a MAP service, and the law SolverCTMC follows
 * through the per-class carried-phase local variable. A renewal class keeps its
 * marginal phase-type law, which is exact for it.
 *
 * THE REDUCTION. Under FCFS at one server the service-start order IS the arrival
 * order, so the landing phase of each class-k draw can be decided at the ARRIVAL of
 * its job. With V_k = (-S0)^-1 S1 a draw started in h ends in j with probability
 * V_k(h,j); conditioned on (h,j) it is phase type: S0 restricted to the phases i
 * with V_k(i,j) &gt; 0, moved by the Doob transform S0(i,i')V_k(i',j)/V_k(i,j) and
 * started in h. The queue is then a MMAP[K']/PH[K']/1 FCFS queue whose arrival
 * environment is (arrival phase, carried phase of every carried class) and whose
 * marks are (k,h,j). MMAPPH1FCFS (He, 2012) solves it exactly; the class measures
 * are the sums over each class's marks.
 *
 * References:
 * Q. He, "Analysis of a continuous time SM[K]/PH[K]/1/FCFS queue: Age process,
 * sojourn times, and queue lengths", Journal of Systems Science and Complexity,
 * 25(1):133-155, 2012.
 */
public final class Qsys_mmapmap1 {
    private Qsys_mmapmap1() {}

    /** Return value of qsys_mmapmap1, mirroring the MATLAB struct. */
    public static final class Result {
        public final Matrix meanQueueLength;
        public final Matrix meanSojournTime;
        public final Matrix arrivalRate;
        public final boolean[] carry;
        public final int markCount;
        public final String analyzer;

        Result(Matrix meanQueueLength, Matrix meanSojournTime, Matrix arrivalRate,
               boolean[] carry, int markCount, String analyzer) {
            this.meanQueueLength = meanQueueLength;
            this.meanSojournTime = meanSojournTime;
            this.arrivalRate = arrivalRate;
            this.carry = carry;
            this.markCount = markCount;
            this.analyzer = analyzer;
        }
    }

    /**
     * @param D     marked arrival process {D0, D1_1..D1_K} (BUTools layout)
     * @param svc   svc.get(k) = {S0, S1}, the service MAP of class k
     * @param carry per-class flags of the carried classes, or null for every arriving
     *              class whose MAP is not renewal
     * @return per-class mean queue lengths and sojourn times
     */
    public static Result qsys_mmapmap1(MatrixCell D, List<MatrixCell> svc, boolean[] carry) {
        final int K = D.size() - 1;
        if (svc.size() != K) {
            throw new IllegalArgumentException("svc must give one service MAP per arrival mark (" + K + ")");
        }
        final Matrix D0 = D.get(0);
        final int ma = D0.getNumRows();
        Matrix Dsum = D.get(1).copy();
        for (int k = 2; k <= K; k++) Dsum = Dsum.add(D.get(k));
        final Matrix piA = Map_prob.map_prob(D0, Dsum);
        final Matrix lamk = new Matrix(1, K);
        for (int k = 0; k < K; k++) {
            lamk.set(0, k, piA.mult(D.get(k + 1)).mult(Matrix.ones(ma, 1)).get(0, 0));
        }
        final boolean[] car = new boolean[K];
        for (int k = 0; k < K; k++) {
            final boolean want = carry != null ? carry[k]
                    : !Mam_is_renewal_map.mam_is_renewal_map(svc.get(k).get(0), svc.get(k).get(1));
            // A class that never arrives draws no service, so it has nothing to carry
            car[k] = want && lamk.get(0, k) > 0;
        }

        final int[] pk = new int[K];
        final List<Integer> cidx = new ArrayList<Integer>();
        int P = 1;
        for (int k = 0; k < K; k++) {
            pk[k] = car[k] ? svc.get(k).get(0).getNumRows() : 1;
            if (car[k]) {
                cidx.add(k);
                P *= pk[k];
            }
        }

        final List<Matrix> DL = new ArrayList<Matrix>();
        final Map<Integer, Matrix> sigmaL = new HashMap<Integer, Matrix>();
        final Map<Integer, Matrix> SL = new HashMap<Integer, Matrix>();
        final List<Integer> markClass = new ArrayList<Integer>();
        DL.add(D0.kron(Matrix.eye(P)));
        for (int k = 0; k < K; k++) {
            final Matrix S0 = svc.get(k).get(0);
            final Matrix S1 = svc.get(k).get(1);
            if (!car[k]) {
                sigmaL.put(markClass.size(), Map_pie.map_pie(S0, S1));
                SL.put(markClass.size(), S0);
                DL.add(D.get(k + 1).kron(Matrix.eye(P)));
                markClass.add(k);
                continue;
            }
            final int p = pk[k];
            final Matrix V = S0.scale(-1.0).inv().mult(S1);
            for (int i = 0; i < p; i++) {
                for (int j = 0; j < p; j++) {
                    if (Math.abs(V.get(i, j)) < 1e-14) V.set(i, j, 0.0);
                }
            }
            for (int h = 0; h < p; h++) {
                for (int j = 0; j < p; j++) {
                    if (V.get(h, j) <= 0) continue;
                    // carried coordinate of class k moves h -> j, the others stay
                    Matrix E = Matrix.ones(1, 1);
                    for (int kk : cidx) {
                        Matrix Ek;
                        if (kk == k) {
                            Ek = new Matrix(p, p);
                            Ek.set(h, j, V.get(h, j));
                        } else {
                            Ek = Matrix.eye(pk[kk]);
                        }
                        E = E.kron(Ek);
                    }
                    final List<Integer> Jset = new ArrayList<Integer>();
                    for (int i = 0; i < p; i++) {
                        if (V.get(i, j) > 0) Jset.add(i);
                    }
                    final int nJ = Jset.size();
                    final Matrix G = new Matrix(nJ, nJ);
                    final Matrix sig = new Matrix(1, nJ);
                    for (int a = 0; a < nJ; a++) {
                        final int i = Jset.get(a);
                        G.set(a, a, S0.get(i, i));
                        for (int b = 0; b < nJ; b++) {
                            if (b == a) continue;
                            final int i2 = Jset.get(b);
                            G.set(a, b, S0.get(i, i2) * V.get(i2, j) / V.get(i, j));
                        }
                        if (i == h) sig.set(0, a, 1.0);
                    }
                    sigmaL.put(markClass.size(), sig);
                    SL.put(markClass.size(), G);
                    DL.add(D.get(k + 1).kron(E));
                    markClass.add(k);
                }
            }
        }

        final MatrixCell Dcell = new MatrixCell(DL.toArray(new Matrix[DL.size()]));
        final Map<String, Map<Integer, Matrix>> r = MMAPPH1FCFS.MMAPPH1FCFS(
                Dcell, sigmaL, SL, 1, null, null, null, false, false, null, null);
        final Map<Integer, Matrix> moms = r.get("ncMoms");
        final Matrix Qk = new Matrix(1, K);
        for (int m = 0; m < markClass.size(); m++) {
            final int k = markClass.get(m);
            Qk.set(0, k, Qk.get(0, k) + moms.get(m).get(0));
        }
        final Matrix Wk = new Matrix(1, K);
        for (int k = 0; k < K; k++) {
            if (lamk.get(0, k) > 0) Wk.set(0, k, Qk.get(0, k) / lamk.get(0, k));
        }
        return new Result(Qk, Wk, lamk, car, markClass.size(),
                "LINE:MMAP[" + K + "]/MAP[" + K + "]/1");
    }
}
