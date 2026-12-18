/**
 * @file General-purpose MVA for mixed networks with multi-server stations
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.api.pfqn.ld.Pfqn_mvaldms;
import jline.io.Ret;
import jline.util.Utils;
import jline.util.matrix.Matrix;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
public final class Pfqn_mvams {
    private Pfqn_mvams() {}

    /**
     * General purpose script to handle mixed Query Networks with multiserver nodes.
     * Standard arrival theorem throughout; for the interlocked-flow correction of
     * Franks (1999), Ch. 4, Eq. (4.7) call {@link Pfqn_mvams_ilock} instead.
     */
    public static Ret.pfqnMVA pfqn_mvams(Matrix lambda, Matrix L, Matrix N, Matrix Z, Matrix mi, Matrix S) {
        Matrix Zlocal = (Z == null || Z.isEmpty()) ? new Matrix(1, L.getNumCols()) : Z.copy();
        if (Zlocal.getNumRows() > 1) {
            Zlocal = Zlocal.sumCols();
        }
        Matrix miLocal = (mi == null) ? null : mi.copy();
        Matrix Slocal = (S == null) ? null : S.copy();
        int M = L.getNumRows();
        double Ntot = 0.0;
        boolean NhasInf = false;
        for (int i = 0; i < N.getNumRows(); i++) {
            for (int j = 0; j < N.getNumCols(); j++) {
                double num = N.get(i, j);
                if (Double.isFinite(num)) {
                    Ntot += num;
                } else if (Utils.isInf(num)) {
                    NhasInf = true;
                }
            }
        }
        if (Slocal == null) {
            Slocal = Matrix.ones(M, 1);
        }
        if (miLocal == null) {
            miLocal = Matrix.ones(M, 1);
        }
        // see _kb/03-api-layer.md for rationale
        boolean hasMultiServer = false;
        for (int i = 0; i < Slocal.getNumRows() && !hasMultiServer; i++) {
            for (int j = 0; j < Slocal.getNumCols(); j++) {
                double num = Slocal.get(i, j);
                if (Double.isFinite(num) && num > 1.0) {
                    hasMultiServer = true;
                    break;
                }
            }
        }
        Ret.pfqnMVA returnObject;
        if (!hasMultiServer) {
            if (NhasInf) {
                Ret.pfqnMVA retMVAMX = Pfqn_mvamx.pfqn_mvamx(lambda, L, N, Zlocal, miLocal);
                returnObject = new Ret.pfqnMVA(retMVAMX.X, retMVAMX.Q, retMVAMX.U, retMVAMX.R, retMVAMX.lGN);
            } else {
                Ret.pfqnMVA retMVA = Pfqn_mva.pfqn_mva(L, N, Zlocal, miLocal);
                returnObject = new Ret.pfqnMVA(retMVA.X, retMVA.Q, retMVA.U, retMVA.R, retMVA.lGN);
            }
        } else {
            if (NhasInf) {
                if (miLocal.elementMax() == 1.0) {
                    double lG = Double.NaN;
                    Ret.pfqnMVA retMVALDMS = Pfqn_mvaldms.pfqn_mvaldms(lambda, L, N, Zlocal, Slocal);
                    returnObject = new Ret.pfqnMVA(retMVALDMS.X, retMVALDMS.Q, retMVALDMS.U, retMVALDMS.R, lG);
                } else {
                    throw new LineUnsupportedException(ErrorId.unsupported("Replication"), "pfqn_mvams: Queue replicas not available in exact MVA for mixed models.");
                }
            } else {
                // Reiser (1981) limited queue-dependent MVA: marginals only up to
                // c_i-1, two population levels in memory, p_i(0|n) from the
                // complement system rather than by subtraction. It returns the
                // (M x R) residence time of the Pfqn_mva contract and honours mi as
                // Pfqn_mva does (replicas). Its U is the per-station busy
                // probability 1-p_i(0|N) (M x 1); this dispatcher returns the
                // per-class utilization U(i,r) = X(r)*L(i,r)/S(i) on every branch
                // instead, the (M x R) quantity Pfqn_mvaldms returns on the mixed one.
                Pfqn_mvams_closed.Result rc = Pfqn_mvams_closed.pfqn_mvams_closed(L, N, Zlocal, miLocal, Slocal, false);
                int R = L.getNumCols();
                Matrix Upc = new Matrix(M, R);
                for (int i = 0; i < M; i++) {
                    for (int r = 0; r < R; r++) {
                        Upc.set(i, r, rc.X.get(r) * L.get(i, r) / Slocal.get(i));
                    }
                }
                returnObject = new Ret.pfqnMVA(rc.X, rc.Q, Upc, rc.C, rc.lG);
            }
        }
        return returnObject;
    }

    public static Ret.pfqnMVA pfqn_mvams(Matrix lambda, Matrix L, Matrix N, Matrix mi, Matrix S) {
        return pfqn_mvams(lambda, L, N, new Matrix(1, L.getNumCols()), mi, S);
    }
}
