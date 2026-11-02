package jline.api.pfqn.ld;

import java.util.ArrayList;
import java.util.List;

import jline.api.pfqn.mva.Pfqn_schmidt_amva;
import jline.io.Ret;
import jline.lang.constant.SchedStrategy;
import jline.util.matrix.Matrix;

/**
 * Schmidt's exact MVA for networks with general scheduling disciplines and
 * multi-server stations ([XN,QN,UN,CN] = pfqn_schmidt(D,N,S,sched,v)).
 *
 * <p>This class is a thin front-end over {@link Pfqn_schmidt_amva#pfqn_schmidt}, the
 * port of matlab/src/api/pfqn/pfqn_schmidt.m, exposing the result as a
 * {@link Ret.pfqnSchmidt}. It previously implemented a different algorithm
 * (own-class queue lengths, Poisson marginals); it now follows MATLAB.</p>
 *
 * Reference: R. Schmidt, "An approximate MVA algorithm for exponential, class-dependent
 * multiple server stations," Performance Evaluation, vol. 29, no. 4, pp. 245-254, 1997.
 */
public final class Pfqn_schmidt {
    private Pfqn_schmidt() {}

    public static Ret.pfqnSchmidt pfqn_schmidt(Matrix D, Matrix N, Matrix S, List<SchedStrategy> sched) {
        return pfqn_schmidt(D, N, S, sched, null);
    }

    /**
     * @param D     service demand matrix (M x R)
     * @param N     population vector (1 x R)
     * @param S     number of servers per station (M x 1, or M x R per class)
     * @param sched scheduling discipline per station
     * @param v     visit ratio matrix (M x R); null for ones
     */
    public static Ret.pfqnSchmidt pfqn_schmidt(Matrix D, Matrix N, Matrix S, List<SchedStrategy> sched, Matrix v) {
        long startTime = System.nanoTime();
        int M = D.getNumRows();
        int R = D.getNumCols();

        Ret.pfqnAMVASchmidt res = Pfqn_schmidt_amva.pfqn_schmidt(D, N, S, v, sched);
        Matrix XN = res.X;
        Matrix QN = res.Q;
        Matrix UN = res.U;
        Matrix CN = res.C;

        Matrix RN = Matrix.zeros(M, R);
        Matrix TN = Matrix.zeros(M, R);
        for (int ist = 0; ist < M; ist++) {
            for (int c = 0; c < R; c++) {
                RN.set(ist, c, XN.get(0, c) > 0 ? QN.get(ist, c) / XN.get(0, c) : 0.0);
                TN.set(ist, c, XN.get(0, c));
            }
        }
        // MATLAB pfqn_schmidt does not return the state probabilities
        List<Matrix> PN = new ArrayList<Matrix>();
        for (int ist = 0; ist < M; ist++) {
            PN.add(Matrix.zeros(1, 1));
        }
        double totalStates = 1.0;
        for (int r = 0; r < R; r++) {
            totalStates *= (N.get(r) + 1);
        }
        double runtime = (System.nanoTime() - startTime) / 1e9;
        return new Ret.pfqnSchmidt(QN, UN, RN, TN, CN, XN, PN, "schmidt", (int) totalStates, runtime);
    }
}
