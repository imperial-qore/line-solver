/**
 * @file Exact MAP/MAP/c FCFS queue with a carried service phase
 *
 * @since LINE 3.1.0
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.List;

import jline.api.mam.LdqbdMphc;
import jline.api.mam.Qbd_R_logred;
import jline.util.matrix.Matrix;

/**
 * The MAP/MAP/c FCFS queue whose service MAP is CARRIED in service-start order.
 *
 * THE SERVICE LAW. The service MAP is one station-level process whose successive
 * draws are chained in service-START order, idle periods included: each job starts
 * in the phase the previous draw ENDED in, which is how JMT and both LDES engines
 * sample a MAP service and the law SolverCTMC follows through its pair form. A
 * renewal reading of the marginal (qsys_mapphc, or the single-fast-server
 * surrogate) discards the autocorrelation of the service times.
 *
 * THE STATE SPACE. With V = (-S0)^-1 S1, a draw started in h lands in j with
 * probability V(h,j); a busy server is a PAIR (i,j) of current phase i and landing
 * j, run under S0 conditioned on ending in j. A level holds the MULTISET of busy
 * pairs and the landing phase of the draw started last. LdqbdMphc with carry=true
 * builds those blocks; this class lifts them to a MAP arrival stream and solves the
 * level-independent QBD above level c matrix-geometrically, as Qsys_mapphc does for
 * a renewal service. At c = 1 the chain is the frozen-phase MAP/MAP/1 queue.
 *
 * References:
 * S. Asmussen and J.R. Moller, "Calculation of the steady state waiting time
 * distribution in GI/PH/c and MAP/PH/c queues", Queueing Systems 37(1):9-29, 2001.
 * M.F. Neuts, "Matrix-geometric solutions in stochastic models", Johns Hopkins
 * University Press, 1981.
 */
public final class Qsys_mapmapc {
    private Qsys_mapmapc() {}

    public static QsysMapPhcResult qsys_mapmapc(Matrix D0, Matrix D1, Matrix S0, Matrix S1, int c) {
        return qsys_mapmapc(D0, D1, S0, S1, c, 500, 3);
    }

    /**
     * @param D0         arrival MAP hidden block, order ma
     * @param D1         arrival MAP arrival block, order ma
     * @param S0         service MAP hidden block, order p
     * @param S1         service MAP completion block, order p
     * @param c          number of servers
     * @param maxNumComp cap on the queue length probabilities returned
     * @param numWMoms   how many waiting-time moments to return
     * @return the exact solution
     */
    public static QsysMapPhcResult qsys_mapmapc(Matrix D0, Matrix D1, Matrix S0, Matrix S1, int c,
                                                int maxNumComp, int numWMoms) {
        final int ma = D0.getNumRows();
        final int p = S0.getNumRows();
        if (D0.getNumCols() != ma || D1.getNumRows() != ma || D1.getNumCols() != ma) {
            throw new IllegalArgumentException("D0 and D1 must be square and of equal order");
        }
        if (S0.getNumCols() != p || S1.getNumRows() != p || S1.getNumCols() != p) {
            throw new IllegalArgumentException("S0 and S1 must be square and of equal order");
        }
        if (c < 1) {
            throw new IllegalArgumentException("The number of servers c must be at least one");
        }

        final Matrix theta = Qsys_mapphc.statLeftNull(D0.add(D1));
        final double lambda = theta.mult(D1).mult(Matrix.ones(ma, 1)).get(0, 0);
        final Matrix thetaS = Qsys_mapphc.statLeftNull(S0.add(S1));
        final double meanService = 1.0 / thetaS.mult(S1).mult(Matrix.ones(p, 1)).get(0, 0);
        final double rho = lambda * meanService / c;
        if (rho >= 1.0) {
            throw new jline.io.LineNumericalException(jline.io.ErrorId.numerical("Instability"), "The load " + rho + " of the system is not below one");
        }

        // Carried-phase blocks at unit arrival rate: Q1[k] = LOC_k - I, Q0[k] = UP_k (k < c),
        // Q2[k-1] = DN_k (k <= c), and Q2[c] the repeating completion that hands the server on.
        final Matrix alpha = Matrix.ones(1, p).scale(1.0 / p);
        final double[] arr = new double[c + 2];
        java.util.Arrays.fill(arr, 1.0);
        final LdqbdMphc.Blocks B = LdqbdMphc.ldqbd_mphc(S0, S1, alpha, c, arr, null, true);
        final List<Matrix> LOC = new ArrayList<Matrix>();
        for (int k = 0; k <= c; k++) {
            final Matrix q1 = B.Q1.get(k);
            LOC.add(q1.add(Matrix.eye(q1.getNumRows())));
        }
        final Matrix CDEP = B.Q2.get(c);
        final int nc = CDEP.getNumRows();

        final Matrix Ima = Matrix.eye(ma);
        final Matrix Inc = Matrix.eye(nc);
        final Matrix A_up = D1.kron(Inc);
        final Matrix A_loc = D0.kron(Inc).add(Ima.kron(LOC.get(c)));
        final Matrix A_dn = Ima.kron(CDEP);
        final Matrix R = Qbd_R_logred.qbd_R_logred(A_dn, A_loc, A_up);

        final int[] sz = new int[c + 1];
        final int[] off = new int[c + 2];
        for (int k = 0; k <= c; k++) {
            sz[k] = ma * LOC.get(k).getNumRows();
            off[k + 1] = off[k] + sz[k];
        }
        final int tot = off[c + 1];
        final Matrix Q = new Matrix(tot, tot);
        for (int k = 0; k <= c; k++) {
            final Matrix Ick = Matrix.eye(LOC.get(k).getNumRows());
            final Matrix diag = (k < c)
                    ? D0.kron(Ick).add(Ima.kron(LOC.get(k)))
                    : A_loc.add(R.mult(A_dn));
            Qsys_mapphc.placeBlock(Q, diag, off[k], off[k]);
            if (k < c) {
                Qsys_mapphc.placeBlock(Q, D1.kron(B.Q0.get(k)), off[k], off[k + 1]);
            }
            if (k > 0) {
                Qsys_mapphc.placeBlock(Q, Ima.kron(B.Q2.get(k - 1)), off[k], off[k - 1]);
            }
        }
        Matrix piVec = Qsys_mapphc.statLeftNull(Q);

        final int nOp = nc * ma;
        final Matrix ImRinv = Matrix.eye(nOp).sub(R).inv();
        Matrix piC = Qsys_mapphc.rowSlice(piVec, off[c], sz[c]);
        double massBoundary = 0.0;
        for (int i = 0; i < off[c]; i++) massBoundary += piVec.get(i);
        final double massTail = piC.mult(ImRinv).mult(Matrix.ones(nOp, 1)).get(0, 0);
        piVec = piVec.scale(1.0 / (massBoundary + massTail));
        piC = Qsys_mapphc.rowSlice(piVec, off[c], sz[c]);

        final List<Double> ql = new ArrayList<Double>();
        double acc = 0.0;
        for (int k = 0; k < c; k++) {
            double s = 0.0;
            for (int i = 0; i < sz[k]; i++) s += piVec.get(off[k] + i);
            ql.add(s);
            acc += s;
        }
        Matrix tail = piC.copy();
        final double head = tail.elementSum();
        ql.add(head);
        acc += head;
        while (acc < 1 - 1e-12 && ql.size() < maxNumComp) {
            tail = tail.mult(R);
            final double v = tail.elementSum();
            ql.add(v);
            acc += v;
        }
        // E[N] in closed form over the matrix-geometric tail, as in Qsys_mapphc
        double meanQL = 0.0;
        for (int k = 0; k < c; k++) meanQL += k * ql.get(k);
        final Matrix uTail = ImRinv.mult(Matrix.ones(nOp, 1));
        meanQL += c * piC.mult(uTail).get(0, 0)
                + piC.mult(R.mult(ImRinv.mult(uTail))).get(0, 0);

        // Waiting time: an arrival finding j waiting waits for j+1 completions of the
        // full-bank configuration process (LOC_c, CDEP), started at its arrival epoch.
        final Matrix Lj = Ima.kron(LOC.get(c));
        final Matrix Cj = Ima.kron(CDEP);
        final Matrix G0 = ImRinv.mult(D1.kron(Inc)).scale(1.0 / lambda);
        final double probWait = piC.mult(G0).mult(Matrix.ones(nOp, 1)).get(0, 0);
        final Matrix wMoms = new Matrix(1, Math.max(numWMoms, 1));
        if (numWMoms >= 1) {
            // Solved DENSE, not inverted: Kop is nOp^2 square and full, and Matrix.inv() writes
            // its dense result back into CSC entry by entry, which is quartic in nOp.
            final Matrix Kop = Lj.scale(-1.0).transpose().kron(Matrix.eye(nOp))
                    .sub(Cj.transpose().kron(R));
            Kop.toDense();
            Matrix gPrev = null;
            for (int k = 1; k <= numWMoms; k++) {
                final Matrix rhs = Qsys_mapphc.vec((k == 1) ? G0 : gPrev.scale(-(k - 1)));
                rhs.toDense();
                final Matrix sol = Matrix.dense(nOp * nOp, 1);
                Matrix.solve(Kop, rhs, sol);
                final Matrix g = Qsys_mapphc.unvec(sol, nOp);
                final double mk = k * ((k % 2 == 1) ? 1.0 : -1.0)
                        * piC.mult(g).mult(Matrix.ones(nOp, 1)).get(0, 0);
                wMoms.set(0, k - 1, mk);
                gPrev = g;
            }
        }
        final double meanWT = numWMoms >= 1 ? wMoms.get(0, 0) : meanQL / lambda - meanService;

        final Matrix qlM = new Matrix(1, ql.size());
        for (int i = 0; i < ql.size(); i++) qlM.set(0, i, ql.get(i));

        return new QsysMapPhcResult(meanQL, meanWT, meanWT + meanService, rho, qlM, wMoms,
                null, null, probWait, nc, "LINE:MAP/MAP/" + c);
    }
}
