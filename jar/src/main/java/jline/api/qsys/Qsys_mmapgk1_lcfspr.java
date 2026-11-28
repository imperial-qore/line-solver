/**
 * @file Matrix product-form solution of the MMAP[K]/G[K]/1 LCFS-PR queue
 *
 * @since LINE 3.1.0
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Function;

import org.apache.commons.math3.complex.Complex;

import jline.lang.processes.Distribution;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * The MMAP[K]/G[K]/1 queue with preemptive-resume last-come-first-served
 * service: K customer types with class-dependent GENERAL service, fed by a
 * marked Markovian arrival process.
 *
 * THE METHOD, Takine (2002). With C = D0, D_k = D^(k) and F_k the service law
 * of type k, let Q be the minimal solution of
 *
 *     Q = C + sum_k D_k F_k(Q),      F_k(Q) = int_0^inf exp(Qx) dF_k(x),
 *
 * the generator of the arrival phase with the busy periods excised (the same
 * matrix as He's U in {@link Qsys_mmapgk1}), and kappa its stationary vector.
 * With beta_k = D_k e E[S_k], Takine's Theorem 1 gives the rate matrices
 *
 *     R_k = (beta_k kappa + D_k (I - F_k(Q))) (e kappa - Q)^-1,  R = sum_k R_k,
 *
 * and the joint distribution of the per-class numbers in system has the matrix
 * product form y(n) = sum_k y(n - e_k) R_k, y(0) = (1 - rho) kappa. From it:
 *
 *     P(N = n)      = (1 - rho) kappa R^n e,
 *     P(Y_k = m)    = (1 - rho) kappa (A_k R_k)^m A_k e,  A_k = (I - R + R_k)^-1,
 *     E[Y_k]        = pi R_k (I - R)^-1 e,
 *
 * with pi the stationary vector of C + D. A type-k sojourn under LCFS-PR is the
 * sub-busy period its own service generates, so its transform is
 *
 *     E[exp(-s W_k)] = pi D_k F_k(Q*(s)) e / lambda_k,
 *     Q*(s) = C - sI + sum_j D_j F_j(Q*(s)),
 *
 * evaluated at complex s for the CDF by Euler inversion. A complex matrix
 * A + iB is carried through the real matrix transform by its real embedding
 * [A -B; B A], which the transform of a real law maps to [ReF -ImF; ImF ReF],
 * since g(conj z) = conj g(z) for such a law.
 *
 * Reference:
 * T. Takine, "Matrix product-form solution for an LCFS-PR single-server queue
 * with multiple arrival streams governed by a Markov chain", Queueing Systems
 * 42:131-151, 2002.
 */
public final class Qsys_mmapgk1_lcfspr {
    private Qsys_mmapgk1_lcfspr() {}

    public static QsysMmapGk1LcfsprResult qsys_mmapgk1_lcfspr(MatrixCell MMAP, List<?> svc) {
        return qsys_mmapgk1_lcfspr(MMAP, svc, -1, null, Qsys_mmapgk1.DEFAULT_QUAD_NODES, 1e-12);
    }

    /**
     * @param MMAP      LINE convention {D0, D1, D^(1), ..., D^(K)} with D1 = sum_k D^(k)
     * @param svc       K service laws, each a {@link Distribution}, a {@link MatrixCell}
     *                  {D0s, D1s} or a {@link Qsys_mmapgk1.LstLaw}
     * @param nMax      if nonnegative, also return P(N = n) and P(Y_k = m) on 0..nMax
     * @param wPoints   times at which to evaluate the per-type sojourn time CDF, or null
     * @param quadNodes quadrature order for a law with no closed-form matrix transform
     * @param tol       fixed point tolerance on Q and Q*(s)
     * @return the per-type solution
     */
    public static QsysMmapGk1LcfsprResult qsys_mmapgk1_lcfspr(MatrixCell MMAP, List<?> svc, int nMax,
                                                               Matrix wPoints, int quadNodes, double tol) {
        final int K = MMAP.size() - 2;
        if (K < 1) {
            throw new IllegalArgumentException("The MMAP must carry at least one marked arrival block");
        }
        if (svc.size() != K) {
            throw new IllegalArgumentException("One service law per marked type is required ("
                    + svc.size() + " given, " + K + " types)");
        }
        for (int k = 0; k < K; k++) {
            final Object law = svc.get(k);
            if (!(law instanceof Distribution || law instanceof MatrixCell || law instanceof Qsys_mmapgk1.LstLaw)) {
                throw new IllegalArgumentException("Service law " + (k + 1) + " must be a Distribution, "
                        + "a MatrixCell {D0s, D1s} or an LstLaw {lst, moments}");
            }
        }
        final Matrix D0 = MMAP.get(0);
        final int ma = D0.getNumRows();
        final Matrix e = Matrix.ones(ma, 1);
        final Matrix I = Matrix.eye(ma);
        final List<Matrix> Dk = new ArrayList<Matrix>();
        Matrix Dsum = D0.copy();
        for (int k = 0; k < K; k++) {
            Dk.add(MMAP.get(k + 2));
            Dsum = Dsum.add(Dk.get(k));
        }

        final Matrix piArr = Qsys_mmapgk1.statLeftNull(Dsum);
        final double[] lambda = new double[K];
        final double[] meanS = new double[K];
        double rho = 0.0;
        for (int k = 0; k < K; k++) {
            lambda[k] = piArr.mult(Dk.get(k)).mult(e).get(0, 0);
            meanS[k] = Qsys_mmapgk1.meanOf(svc.get(k));
            rho += lambda[k] * meanS[k];
        }
        if (rho >= 1.0 - Math.ulp(1.0)) {
            throw new jline.io.LineNumericalException(jline.io.ErrorId.numerical("Instability"),
                    "The load " + rho + " of the system is not below one");
        }

        // Q = C + sum_k D_k F_k(Q), iterated from C
        Matrix Q = fixedPoint(D0, Dk, svc, quadNodes, tol);
        // Q e = 0 holds at the fixed point but only to the iteration tolerance in
        // the iterate; restore it so that kappa and (e kappa - Q)^-1 are those of
        // a proper generator.
        for (int i = 0; i < ma; i++) {
            double rowsum = 0.0;
            for (int j = 0; j < ma; j++) rowsum += Q.get(i, j);
            Q.set(i, i, Q.get(i, i) - rowsum);
        }
        final List<Matrix> FQ = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            FQ.add(Qsys_mmapgk1.matrixLst(svc.get(k), Q, quadNodes));
        }
        final Matrix kappa = Qsys_mmapgk1.statLeftNull(Q);

        // Rate matrices (Takine, Theorem 1)
        final Matrix Z = e.mult(kappa).sub(Q).inv();
        final List<Matrix> Rk = new ArrayList<Matrix>();
        Matrix R = new Matrix(ma, ma);
        for (int k = 0; k < K; k++) {
            final Matrix betak = Dk.get(k).mult(e).scale(meanS[k]);
            final Matrix Rkk = betak.mult(kappa).add(Dk.get(k).mult(I.sub(FQ.get(k)))).mult(Z);
            Rk.add(Rkk);
            R = R.add(Rkk);
        }
        final Matrix IRinv = I.sub(R).inv();

        final Matrix classQL = new Matrix(1, K);
        final Matrix meanST = new Matrix(1, K);
        double totQL = 0.0;
        for (int k = 0; k < K; k++) {
            final double q = Math.max(piArr.mult(Rk.get(k)).mult(IRinv).mult(e).get(0, 0), 0.0);
            classQL.set(0, k, q);
            meanST.set(0, k, lambda[k] > 0 ? q / lambda[k] : 0.0);
            totQL += q;
        }

        Matrix queueLengthDistr = null;
        Matrix classQueueLengthDistr = null;
        if (nMax >= 0) {
            final Matrix y0 = kappa.scale(1.0 - rho);
            queueLengthDistr = new Matrix(1, nMax + 1);
            Matrix v = y0;
            for (int n = 0; n <= nMax; n++) {
                queueLengthDistr.set(0, n, Math.max(v.mult(e).get(0, 0), 0.0));
                v = v.mult(R);
            }
            classQueueLengthDistr = new Matrix(K, nMax + 1);
            for (int k = 0; k < K; k++) {
                final Matrix Ak = I.sub(R).add(Rk.get(k)).inv();
                final Matrix Ake = Ak.mult(e);
                final Matrix ARk = Ak.mult(Rk.get(k));
                v = y0;
                for (int m = 0; m <= nMax; m++) {
                    classQueueLengthDistr.set(k, m, Math.max(v.mult(Ake).get(0, 0), 0.0));
                    v = v.mult(ARk);
                }
            }
        }

        final Function<Complex, Complex[]> respLST =
                s -> sojournLst(D0, Dk, svc, piArr, lambda, s, quadNodes, tol);

        Matrix respCDF = null;
        if (wPoints != null && wPoints.length() > 0) {
            respCDF = new Matrix(K, wPoints.length());
            // one Q*(s) solve serves every type at the same s
            final Map<Complex, Complex[]> cache = new HashMap<Complex, Complex[]>();
            final Function<Complex, Complex[]> cached = s -> cache.computeIfAbsent(s, respLST);
            for (int it = 0; it < wPoints.length(); it++) {
                for (int k = 0; k < K; k++) {
                    final int kk = k;
                    respCDF.set(k, it, Qsys_mmapgk1.eulerInvertLst(s -> cached.apply(s)[kk], wPoints.get(it)));
                }
            }
        }

        final Matrix lam = new Matrix(1, K);
        double lamTot = 0.0;
        for (int k = 0; k < K; k++) {
            lam.set(0, k, lambda[k]);
            lamTot += lambda[k];
        }
        return new QsysMmapGk1LcfsprResult(lam, lamTot, rho, Q, kappa, Rk, R, classQL, totQL, meanST,
                queueLengthDistr, classQueueLengthDistr, respLST, respCDF, wPoints,
                "LINE:MMAP[" + K + "]/G[" + K + "]/1-LCFSPR");
    }

    /** Minimal solution of X = base + sum_k Dk Fk(X), iterated from base. */
    private static Matrix fixedPoint(Matrix base, List<Matrix> Dk, List<?> svc, int quadNodes, double tol) {
        final int n = base.getNumRows();
        Matrix X = base.copy();
        for (int it = 0; it < 10000; it++) {
            Matrix Xnew = base.copy();
            for (int k = 0; k < Dk.size(); k++) {
                Xnew = Xnew.add(Dk.get(k).mult(Qsys_mmapgk1.matrixLst(svc.get(k), X, quadNodes)));
            }
            double diff = 0.0;
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    diff = Math.max(diff, Math.abs(Xnew.get(i, j) - X.get(i, j)));
                }
            }
            X = Xnew;
            if (diff <= tol) break;
        }
        return X;
    }

    /**
     * Per-type sojourn LST pi D_k F_k(Q*(s)) e / lambda_k, with Q*(s) the minimal
     * solution of Q* = C - sI + sum_j D_j F_j(Q*). For Re(s) &gt; 0 the iteration
     * from C - sI converges as the real one does. A complex s is carried by the
     * real embedding of Q*(s), so every service-law form keeps its matrix route.
     */
    static Complex[] sojournLst(Matrix D0, List<Matrix> Dk, List<?> svc, Matrix piArr, double[] lambda,
                                Complex s, int quadNodes, double tol) {
        final int K = Dk.size();
        final int ma = D0.getNumRows();
        final Complex[] w = new Complex[K];
        if (s.abs() < 1e-14) {
            for (int k = 0; k < K; k++) w[k] = Complex.ONE;
            return w;
        }
        final double x = s.getReal();
        final double y = s.getImaginary();
        final boolean cplx = y != 0.0;
        final int n = cplx ? 2 * ma : ma;
        final Matrix base = new Matrix(n, n);
        for (int i = 0; i < ma; i++) {
            for (int j = 0; j < ma; j++) {
                final double a = D0.get(i, j) - (i == j ? x : 0.0);
                base.set(i, j, a);
                if (cplx) base.set(ma + i, ma + j, a);
            }
            if (cplx) {
                // C - sI = (C - xI) + i(-yI), embedded as [A -B; B A]
                base.set(i, ma + i, y);
                base.set(ma + i, i, -y);
            }
        }
        final List<Matrix> DkE = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            DkE.add(cplx ? Matrix.eye(2).kron(Dk.get(k)) : Dk.get(k));
        }
        final Matrix Qs = fixedPoint(base, DkE, svc, quadNodes, tol);
        for (int k = 0; k < K; k++) {
            if (!(lambda[k] > 0)) {
                w[k] = Complex.ONE;
                continue;
            }
            final Matrix F = Qsys_mmapgk1.matrixLst(svc.get(k), Qs, quadNodes);
            final Matrix piD = piArr.mult(Dk.get(k));
            double re = 0.0, im = 0.0;
            for (int i = 0; i < ma; i++) {
                double rowRe = 0.0, rowIm = 0.0;
                for (int j = 0; j < ma; j++) {
                    rowRe += F.get(i, j);
                    if (cplx) rowIm += F.get(ma + i, j);
                }
                re += piD.get(0, i) * rowRe;
                im += piD.get(0, i) * rowIm;
            }
            w[k] = new Complex(re / lambda[k], im / lambda[k]);
        }
        return w;
    }
}
