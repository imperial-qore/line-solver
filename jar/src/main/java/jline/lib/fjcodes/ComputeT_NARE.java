package jline.lib.fjcodes;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RRQRDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.ejml.data.DMatrixRMaj;
import org.ejml.dense.row.factory.DecompositionFactory_DDRM;
import org.ejml.interfaces.decomposition.EigenDecomposition_F64;

import java.lang.reflect.Constructor;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

/**
 * Compute T-matrix using NARE (Nonsymmetric Algebraic Riccati Equation) method.
 */
public final class ComputeT_NARE {
    private ComputeT_NARE() {}

    public static Matrix computeT_NARE(Matrix D0, Matrix D1, Matrix S, Matrix A_jump) {
        int m = S.getNumRows();
        int ma = D0.getNumRows();
        int ms = m / ma;

        Matrix Ims = Matrix.eye(ms);
        Matrix Ima = Matrix.eye(ma);

        Matrix A = Ims.kron(D0);
        Matrix B = Ims.kron(D1);
        Matrix C = A_jump.kron(Ima);
        Matrix D = S;

        Matrix H = new Matrix(2 * m, 2 * m);
        setSubMatrix(H, 0, 0, A);
        setSubMatrix(H, 0, m, B);
        setSubMatrix(H, m, 0, C.scale(-1.0));
        setSubMatrix(H, m, m, D.scale(-1.0));

        // computeT_NARE.m orders the m eigenvalues of SMALLEST real part to the front
        // (ordschur on sort(real(ordeig),'ascend')). That set is not "the negative
        // ones": H always has a zero eigenvalue, because its rows sum to zero (D0 + D1
        // and S + A_jump are generators), and H has only m - 1 eigenvalues of negative
        // real part, so the zero is the m-th. Taking columns [lead, lead + m) of the
        // [zero, negative, positive] ordering dropped the zero and took a positive
        // eigenvalue instead, so T was the Riccati solution of an unstable subspace
        // (invariance residual 663 at lambda = 0.5, C = 100) and the K = 2 P99 came out
        // 10.252 for MATLAB's 10.552 at C = 20. Shifting H by a point strictly between
        // the m-th and (m + 1)-th smallest real parts makes MATLAB's set exactly the
        // negative cluster of H - sigma*I.
        int n2 = 2 * m;
        double[][] h = H.toArray2D();
        EigenDecomposition_F64<DMatrixRMaj> evd = DecompositionFactory_DDRM.eig(n2, false);
        if (!evd.decompose(new DMatrixRMaj(h))) {
            throw new LineNumericalException(ErrorId.numerical("Degenerate"),
                    "computeT_NARE: the eigenvalue iteration on the Riccati pencil did not converge, so the "
                            + "split between its m smallest and its other eigenvalues is unknown");
        }
        double[] sorted = new double[n2];
        for (int i = 0; i < n2; i++) {
            sorted[i] = evd.getEigenvalue(i).real;
        }
        java.util.Arrays.sort(sorted);
        double below = sorted[m - 1];
        double above = sorted[m];
        if (!(above > below)) {
            throw new LineNumericalException(ErrorId.numerical("Degenerate"),
                    "computeT_NARE: the m eigenvalues of smallest real part split a complex conjugate pair "
                            + "or a repeated eigenvalue, so the stable invariant subspace of the Riccati pencil is "
                            + "not defined and neither is the T matrix of this model");
        }
        double sigma = 0.5 * (below + above);

        // The invariant subspace of the negative cluster of H - sigma*I is the range of
        // the spectral projector P = (I - sign(H - sigma*I)) / 2, and its graph basis
        // X = Q21 / Q11 is the same for every basis of that range, so this is the T of
        // the ordered Schur route of computeT_NARE.m up to rounding. It replaces a real
        // Schur form, whose commons-math iteration does not converge on the clustered,
        // defective spectrum of an Erlang service (HE2 arrivals, Erlang-2 service,
        // C = 10: H is 176 x 176), after which Matrix.schur fell back to 200*n unshifted
        // QR steps that took about 90 minutes and did not resolve the cluster either.
        // The sign function is Newton's iteration Z <- (mu Z + Z^-1 / mu) / 2 with the
        // Frobenius-norm scaling mu = sqrt(|Z^-1|_F / |Z|_F) (Higham, Functions of
        // Matrices, Sec. 5.5); it converges quadratically because sigma keeps every
        // eigenvalue of H - sigma*I at least (above - below) / 2 off the imaginary axis.
        RealMatrix Z = MatrixUtils.createRealMatrix(h);
        for (int i = 0; i < n2; i++) {
            Z.addToEntry(i, i, -sigma);
        }
        boolean converged = false;
        for (int it = 0; it < 100 && !converged; it++) {
            RealMatrix Zi = new LUDecomposition(Z).getSolver().getInverse();
            double mu = Math.sqrt(Zi.getFrobeniusNorm() / Z.getFrobeniusNorm());
            RealMatrix Zn = Z.scalarMultiply(0.5 * mu).add(Zi.scalarMultiply(0.5 / mu));
            double change = Zn.subtract(Z).getNorm() / Zn.getNorm();
            Z = Zn;
            converged = change < 1e-13;
        }
        RealMatrix P = MatrixUtils.createRealIdentityMatrix(n2).subtract(Z).scalarMultiply(0.5);
        // trace(P) counts the eigenvalues of H below sigma
        double count = P.getTrace();
        if (!converged || Math.abs(count - m) > 0.5) {
            throw new LineNumericalException(ErrorId.numerical("Degenerate"),
                    "computeT_NARE: the spectral projector of the shifted Riccati pencil "
                            + (converged ? "counts " + count + " eigenvalues below the split, where " + m
                            + " are needed" : "did not converge in 100 Newton steps"));
        }
        // An orthonormal basis of range(P): the leading m columns of the Q factor of a
        // column-pivoted QR of P, which has rank m.
        RealMatrix Qf = new RRQRDecomposition(P, 0.0).getQ();

        // Rows split at the physical midpoint m (upper/lower halves of the 2m x 2m
        // orthogonal factor), columns [0, m) span the selected invariant subspace.
        Matrix Q1_11 = new Matrix(Qf.getSubMatrix(0, m - 1, 0, m - 1).getData());
        Matrix Q1_21 = new Matrix(Qf.getSubMatrix(m, n2 - 1, 0, m - 1).getData());

        Matrix X = Q1_21.rightMatrixDivide(Q1_11);
        return S.add(1.0, X.mult(Ims.kron(D1)));
    }

    private static void setSubMatrix(Matrix dest, int rowOff, int colOff, Matrix src) {
        for (int i = 0; i < src.getNumRows(); i++) {
            for (int j = 0; j < src.getNumCols(); j++) {
                dest.set(rowOff + i, colOff + j, src.get(i, j));
            }
        }
    }

    private static List<Complex> extractSchurEigenvalues(Matrix Q) {
        int n = Q.getNumRows();
        List<Complex> eigenvalues = new ArrayList<Complex>();
        int i = 0;
        while (i < n) {
            if (i < n - 1 && Math.abs(Q.get(i + 1, i)) > 1e-10) {
                double a = Q.get(i, i);
                double b = Q.get(i, i + 1);
                double c = Q.get(i + 1, i);
                double d = Q.get(i + 1, i + 1);
                double trace = a + d;
                double det = a * d - b * c;
                double discriminant = trace * trace / 4.0 - det;
                if (discriminant >= 0) {
                    double sqrtDisc = Math.sqrt(discriminant);
                    eigenvalues.add(new Complex(trace / 2.0 + sqrtDisc, 0.0));
                    eigenvalues.add(new Complex(trace / 2.0 - sqrtDisc, 0.0));
                } else {
                    double sqrtDisc = Math.sqrt(-discriminant);
                    eigenvalues.add(new Complex(trace / 2.0, sqrtDisc));
                    eigenvalues.add(new Complex(trace / 2.0, -sqrtDisc));
                }
                i += 2;
            } else {
                eigenvalues.add(new Complex(Q.get(i, i), 0.0));
                i++;
            }
        }
        return eigenvalues;
    }

    private static Matrix orderedSchur(Matrix U, Matrix T, boolean[] sel) {
        int n = U.getNumRows();
        Matrix U1 = U.copy();
        Matrix T1 = T.copy();
        boolean changed = true;
        int iter = 0;
        int maxIter = n * n;
        while (changed && iter < maxIter) {
            changed = false;
            iter++;
            for (int i = 0; i < n - 1; i++) {
                if (!sel[i] && sel[i + 1]) {
                    swapAdjacentEigenvalues(U1, T1, i);
                    boolean tmp = sel[i];
                    sel[i] = sel[i + 1];
                    sel[i + 1] = tmp;
                    changed = true;
                }
            }
        }
        return U1;
    }

    private static void swapAdjacentEigenvalues(Matrix U, Matrix T, int k) {
        int n = T.getNumRows();
        double t11 = T.get(k, k);
        double t22 = T.get(k + 1, k + 1);
        if (Math.abs(T.get(k + 1, k)) < 1e-14) {
            double t12 = T.get(k, k + 1);
            if (Math.abs(t12) < 1e-14) {
                T.set(k, k, t22);
                T.set(k + 1, k + 1, t11);
                return;
            }
        }
        double t12 = T.get(k, k + 1);
        double cs;
        double sn;
        if (Math.abs(t11 - t22) < 1e-14) {
            cs = 1.0; sn = 0.0;
        } else {
            double sign = (t22 - t11 > 0) ? 1.0 : -1.0;
            double temp = (t22 - t11) / (2.0 * t12);
            double tau = sign / (Math.abs(temp) + Math.sqrt(1.0 + temp * temp));
            cs = 1.0 / Math.sqrt(1.0 + tau * tau);
            sn = tau * cs;
        }
        for (int i = 0; i < n; i++) {
            double temp1 = T.get(i, k);
            double temp2 = T.get(i, k + 1);
            T.set(i, k, cs * temp1 + sn * temp2);
            T.set(i, k + 1, -sn * temp1 + cs * temp2);
        }
        for (int j = 0; j < n; j++) {
            double temp1 = T.get(k, j);
            double temp2 = T.get(k + 1, j);
            T.set(k, j, cs * temp1 + sn * temp2);
            T.set(k + 1, j, -sn * temp1 + cs * temp2);
        }
        for (int i = 0; i < n; i++) {
            double temp1 = U.get(i, k);
            double temp2 = U.get(i, k + 1);
            U.set(i, k, cs * temp1 + sn * temp2);
            U.set(i, k + 1, -sn * temp1 + cs * temp2);
        }
    }

    private static double normInf(Matrix A) {
        double maxSum = 0.0;
        for (int i = 0; i < A.getNumRows(); i++) {
            double rowSum = 0.0;
            for (int j = 0; j < A.getNumCols(); j++) {
                rowSum += Math.abs(A.get(i, j));
            }
            maxSum = Math.max(maxSum, rowSum);
        }
        return maxSum;
    }
}
