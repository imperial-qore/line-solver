package jline.lib.qmam;

import java.util.List;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lib.smc.Stat;
import jline.util.matrix.Matrix;

/**
 * Input validation of the Q-MAM entry points, ported from MATLAB QMAM's *_ParsePara.m. The tolerances follow MATLAB
 * exactly, relative where MATLAB is relative (the CT MAP row sum) and absolute elsewhere. A violation raises
 * {@code LINE:input:Argument}. MATLAB's numeric/real checks have no Java counterpart, since a Matrix is always real.
 */
final class Q_ParsePara {

    private static final double TOL = 1e-14;

    private Q_ParsePara() {
    }

    private static LineInputException invalid(String msg) {
        return new LineInputException(ErrorId.input("Argument"), msg);
    }

    private static void square(Matrix A, String name) {
        if (A.getNumRows() != A.getNumCols()) {
            throw invalid(name + " is not a square matrix");
        }
    }

    private static double maxDiag(Matrix A) {
        double v = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < A.getNumRows(); i++) {
            v = Math.max(v, A.get(i, i));
        }
        return v;
    }

    private static double minOffDiag(Matrix A) {
        double v = Double.POSITIVE_INFINITY;
        for (int i = 0; i < A.getNumRows(); i++) {
            for (int j = 0; j < A.getNumCols(); j++) {
                v = Math.min(v, i == j ? 0.0 : A.get(i, j)); // A - diag(diag(A)) keeps a zero diagonal
            }
        }
        return v;
    }

    private static double rowSum(Matrix A, int i) {
        double s = 0.0;
        for (int j = 0; j < A.getNumCols(); j++) {
            s += A.get(i, j);
        }
        return s;
    }

    /** Q_CT_MAP_ParsePara: (C,D) is a continuous-time MAP. */
    static void ctMap(Matrix C, String cName, Matrix D, String dName) {
        square(C, cName);
        square(D, dName);
        if (C.getNumRows() != D.getNumRows()) {
            throw invalid("The matrices " + cName + " and " + dName + " do not have the same dimension");
        }
        if (maxDiag(C) > -TOL) {
            throw invalid("Some diagonal entries of matrix " + cName + " are not negative");
        }
        if (minOffDiag(C) < -TOL) {
            throw invalid("Some off-diagonal entries of matrix " + cName + " are negative");
        }
        if (D.elementMin() < -TOL) {
            throw invalid("The matrix " + dName + " contains negative data");
        }
        // relative to max(1,|C(i,i)|), as MATLAB since 2026-10-19: an absolute 1e-14 refuses fast MAPs over rounding
        for (int i = 0; i < C.getNumRows(); i++) {
            double rowScale = Math.max(1.0, Math.abs(C.get(i, i)));
            if (Math.abs(rowSum(C, i) + rowSum(D, i)) / rowScale > TOL) {
                throw invalid("The matrix " + cName + "+" + dName + " must have zero row sum");
            }
        }
    }

    /** Q_CT_MMAPK_ParsePara: (D0,D{1..K}) is a continuous-time MMAP[K]. */
    static void ctMmapk(Matrix D0, String d0Name, List<Matrix> D, String dName) {
        int K = D.size();
        square(D0, d0Name);
        for (int i = 0; i < K; i++) {
            if (D.get(i).getNumRows() != D.get(i).getNumCols()) {
                throw invalid(dName + "_" + (i + 1) + " is not a square matrices");
            }
        }
        if (K > 0 && D0.getNumRows() != D.get(0).getNumRows()) {
            throw invalid("The matrices " + d0Name + " and " + dName + "_1 do not have the same dimension");
        }
        for (int i = 0; i < K - 1; i++) {
            if (D.get(i).getNumRows() != D.get(i + 1).getNumRows()) {
                throw invalid("The matrices " + dName + "_" + (i + 1) + " and " + dName + "_" + (i + 2)
                        + " do not have the same dimension");
            }
        }
        if (maxDiag(D0) > TOL) {
            throw invalid("Some diagonal entries of the matrix " + d0Name + " are not negative");
        }
        if (minOffDiag(D0) < -TOL) {
            throw invalid("Some off-diagonal entries of the matrix " + d0Name + " are negative");
        }
        for (int i = 0; i < K; i++) {
            if (D.get(i).elementMin() < -TOL) {
                throw invalid("The matrix " + dName + "_" + (i + 1) + " contains negative data");
            }
        }
        Matrix Dsum = D0.copy();
        for (int i = 0; i < K; i++) {
            Dsum = Dsum.add(D.get(i));
        }
        for (int i = 0; i < Dsum.getNumRows(); i++) {
            double s = rowSum(Dsum, i);
            if (s > TOL || s < -TOL) {
                throw invalid("The matrix " + d0Name + "+" + dName + "_1+...+" + dName + "_K must have zero row sum");
            }
        }
    }

    /** Q_CT_PH_ParsePara: (alpha,A) is a continuous-time PH law. */
    static void ctPh(Matrix alpha, String alphaName, Matrix A, String aName) {
        if (alpha.getNumRows() != 1) {
            throw invalid(alphaName + " is not a row vector");
        }
        square(A, aName);
        if (alpha.getNumCols() != A.getNumRows()) {
            throw invalid("The vector " + alphaName + " and the matrix " + aName
                    + " do not have the same number of columns");
        }
        if (alpha.elementMin() < -TOL) {
            throw invalid("The vector " + alphaName + " contains negative data");
        }
        if (maxDiag(A) > -TOL) {
            throw invalid("Some diagonal entries of matrix " + aName + " are not negative");
        }
        if (minOffDiag(A) < -TOL) {
            throw invalid("Some off-diagonal entries of matrix " + aName + " are negative");
        }
        if (alpha.elementSum() > 1 + TOL) {
            throw invalid("The vector " + alphaName + " has to be (sub)stochastic");
        }
        for (int i = 0; i < A.getNumRows(); i++) {
            if (rowSum(A, i) > TOL) {
                throw invalid("The matrix " + aName + " must have negative row sum");
            }
        }
    }

    /** Q_DT_MAP_ParsePara: (C,D) is a discrete-time MAP. */
    static void dtMap(Matrix C, String cName, Matrix D, String dName) {
        square(C, cName);
        square(D, dName);
        if (C.getNumRows() != D.getNumRows()) {
            throw invalid("The matrices " + cName + " and " + dName + " do not have the same dimension");
        }
        if (C.elementMin() < -TOL) {
            throw invalid("The matrix " + cName + " contains negative data");
        }
        if (D.elementMin() < -TOL) {
            throw invalid("The matrix " + dName + " contains negative data");
        }
        for (int i = 0; i < C.getNumRows(); i++) {
            if (rowSum(C, i) > 1 + TOL) {
                throw invalid("The matrix " + cName + " has to be substochastic");
            }
        }
        for (int i = 0; i < C.getNumRows(); i++) {
            double s = rowSum(C, i) + rowSum(D, i);
            if (s > 1 + TOL || s < 1 - TOL) {
                throw invalid("The matrix " + cName + "+" + dName + " has to be stochastic");
            }
        }
    }

    /** Q_DT_MMAPK_ParsePara: (D0,D_1..D_K) is a discrete-time MMAP[K]. */
    static void dtMmapk(Matrix D0, String d0Name, List<Matrix> D, String dName) {
        int K = D.size();
        square(D0, d0Name);
        for (int i = 0; i < K; i++) {
            if (D.get(i).getNumRows() != D.get(i).getNumCols()) {
                throw invalid(dName + "_" + (i + 1) + " is not a square matrices");
            }
        }
        if (K > 0 && D0.getNumRows() != D.get(0).getNumRows()) {
            throw invalid("The matrices " + d0Name + " and " + dName + "_1 do not have the same dimension");
        }
        for (int i = 0; i < K - 1; i++) {
            if (D.get(i).getNumRows() != D.get(i + 1).getNumRows()) {
                throw invalid("The matrices " + dName + "_" + (i + 1) + " and " + dName + "_" + (i + 2)
                        + " do not have the same dimension");
            }
        }
        if (D0.elementMin() < -TOL) {
            throw invalid("The matrix " + d0Name + " contains negative data");
        }
        for (int i = 0; i < K; i++) {
            if (D.get(i).elementMin() < -TOL) {
                throw invalid("The matrix " + dName + "_" + (i + 1) + " contains negative data");
            }
        }
        for (int i = 0; i < D0.getNumRows(); i++) {
            if (rowSum(D0, i) > 1 + TOL) {
                throw invalid("The matrix " + d0Name + " has to be substochastic");
            }
        }
        for (int i = 0; i < D0.getNumRows(); i++) {
            double s = rowSum(D0, i);
            for (int k = 0; k < K; k++) {
                s += rowSum(D.get(k), i);
            }
            if (s > 1 + TOL || s < 1 - TOL) {
                throw invalid("The matrix " + d0Name + "+" + dName + "_1+...+" + dName + "_K has to be stochastic");
            }
        }
    }

    /**
     * Q_DT_SMK_ParsePara: C is a discrete-time marked semi-Markov process, C_k = [C_k(1) ... C_k(tmax_k)].
     * processType 0 is a SERVICE process (every sum_t C_k(t) stochastic and identical across k), 1 an
     * ARRIVAL process (the sum over k and t of C_k(t) stochastic).
     */
    static void dtSmk(List<Matrix> C, String cName, int processType) {
        int K = C.size();
        for (int i = 0; i < K; i++) {
            if (C.get(i).getNumCols() % C.get(i).getNumRows() != 0) {
                throw invalid(cName + "_" + (i + 1) + " is not a set of square matrices");
            }
        }
        for (int i = 0; i < K - 1; i++) {
            if (C.get(i).getNumRows() != C.get(i + 1).getNumRows()) {
                throw invalid("The matrices " + cName + "_" + (i + 1) + " and " + cName + "_" + (i + 2)
                        + " do not have the same number of rows");
            }
        }
        for (int i = 0; i < K; i++) {
            if (C.get(i).elementMin() < -TOL) {
                throw invalid("The matrix " + cName + "_" + (i + 1) + " contains negative data");
            }
        }
        int m = C.get(0).getNumRows();
        if (processType == 0) {
            double[][][] csum = new double[K][m][m];
            for (int i = 0; i < K; i++) {
                int tmax = C.get(i).getNumCols() / m;
                for (int t = 0; t < tmax; t++) {
                    for (int a = 0; a < m; a++) {
                        for (int b = 0; b < m; b++) {
                            csum[i][a][b] += C.get(i).get(a, t * m + b);
                        }
                    }
                }
                for (int a = 0; a < m; a++) {
                    double rs = 0.0;
                    for (int b = 0; b < m; b++) {
                        rs += csum[i][a][b];
                    }
                    if (rs > 1 + TOL || rs < 1 - TOL) {
                        throw invalid("The matrix " + cName + "_" + (i + 1) + "(1)+...+" + cName + "_" + (i + 1)
                                + "(" + tmax + ") has to be stochastic");
                    }
                }
            }
            for (int i = 0; i < K - 1; i++) {
                for (int a = 0; a < m; a++) {
                    for (int b = 0; b < m; b++) {
                        if (Math.abs(csum[i + 1][a][b] - csum[i][a][b]) > TOL) {
                            throw invalid("The matrices " + cName + "_" + (i + 1) + "(1)+... and " + cName + "_"
                                    + (i + 2) + "(1)+... have to be identical");
                        }
                    }
                }
            }
        } else {
            for (int a = 0; a < m; a++) {
                double rs = 0.0;
                for (int i = 0; i < K; i++) {
                    rs += rowSum(C.get(i), a);
                }
                if (rs > 1 + TOL || rs < 1 - TOL) {
                    throw invalid("The transition matrix of the embedded Markov chain of the semi-Markov process "
                            + "has to be stochastic");
                }
            }
        }
    }

    /** Q_DT_PH_ParsePara: (alpha,A) is a discrete-time PH law. */
    static void dtPh(Matrix alpha, String alphaName, Matrix A, String aName) {
        if (alpha.getNumRows() != 1) {
            throw invalid(alphaName + " is not a row vector");
        }
        square(A, aName);
        if (alpha.getNumCols() != A.getNumRows()) {
            throw invalid("The vector " + alphaName + " and the matrix " + aName
                    + " do not have the same number of columns");
        }
        if (alpha.elementMin() < -TOL) {
            throw invalid("The vector " + alphaName + " contains negative data");
        }
        if (A.elementMin() < -TOL) {
            throw invalid("The matrix " + aName + " contains negative data");
        }
        if (alpha.elementSum() > 1 + TOL) {
            throw invalid("The vector " + alphaName + " has to be (sub)stochastic");
        }
        double maxRow = Double.NEGATIVE_INFINITY;
        double minRow = Double.POSITIVE_INFINITY;
        for (int i = 0; i < A.getNumRows(); i++) {
            maxRow = Math.max(maxRow, rowSum(A, i));
            minRow = Math.min(minRow, rowSum(A, i));
        }
        // MATLAB tests min(sum(A,2)) > 1-1e-14: a block whose every row is stochastic never absorbs
        if (maxRow > 1 + TOL || minRow > 1 - TOL) {
            throw invalid("The matrix " + aName + " has to be substochastic");
        }
    }

    /** Q_RAP_ParsePara: (C,D) is a RAP with a non-negative stationary inter-event density and joint density. */
    static void rap(Matrix C, String cName, Matrix D, String dName) {
        square(C, cName);
        square(D, dName);
        if (C.getNumRows() != D.getNumRows()) {
            throw invalid("The matrices " + cName + " and " + dName + " do not have the same dimension");
        }
        int m = C.getNumRows();
        Matrix CD = C.add(D);
        for (int i = 0; i < m; i++) {
            double s = rowSum(CD, i);
            if (s > TOL || s < -TOL) {
                throw invalid("The matrix " + cName + "+" + dName + " must have zero row sum");
            }
        }
        if (maxRealEig(C) > -TOL) {
            throw invalid("The dominant eigenvalue of the matrix " + cName + " must have negative real part");
        }
        double dom = maxRealEig(CD);
        if (dom > TOL || dom < -TOL) {
            throw invalid("The dominant eigenvalue of the matrix " + cName + "+" + dName + " must have zero real part");
        }
        Matrix ones = Matrix.ones(m, 1);
        Matrix invC = C.inv();
        Matrix P = invC.mult(D).scale(-1.0);
        Matrix pi = Stat.stat(P);
        double m1 = -pi.mult(invC).mult(ones).get(0, 0);
        if (m1 < -TOL) {
            throw invalid("The first moment of the stationary inter-event distribution of the RAP must be non-negative");
        }
        double m2 = 2 * pi.mult(invC).mult(invC).mult(ones).get(0, 0);
        if (m2 < -TOL) {
            throw invalid("The second moment of the stationary inter-event distribution of the RAP must be non-negative");
        }
        double var = m2 - m1 * m1;
        if (var < -TOL) {
            throw invalid("The variance of the stationary inter-event distribution of the RAP(" + cName + "," + dName
                    + ") must be non-negative");
        }
        double m11 = pi.mult(invC).mult(P).mult(invC).mult(ones).get(0, 0);
        if (m11 < -TOL) {
            throw invalid("The first joint moment of two succesive inter-events of the stationary RAP(" + cName + ","
                    + dName + ") must be non-negative");
        }
        double stdev = Math.sqrt(var);
        double limSup = m1 + 10 * stdev;
        double quantile = pi.mult(C.scale(limSup).expm()).mult(ones).get(0, 0);
        while (quantile > 1e-6) {
            limSup = limSup + stdev;
            quantile = pi.mult(C.scale(limSup).expm()).mult(ones).get(0, 0);
        }
        Matrix Cones = C.mult(ones);
        int numPoints = 200;
        for (int x = 1; x <= numPoints; x++) {
            if (-pi.mult(C.scale((double) x / numPoints * limSup).expm()).mult(Cones).get(0, 0) < -TOL) {
                throw invalid("The stationaty inter-event density function of the RAP(" + cName + "," + dName
                        + ") is negative");
            }
        }
        limSup = m1 + 5 * stdev;
        quantile = jointMass(pi, C, D, limSup, limSup, ones);
        while (quantile > 1e-6) {
            limSup = limSup + stdev;
            quantile = jointMass(pi, C, D, limSup, limSup, ones);
        }
        // pi*expm(C*x)*D*expm(C*y)*D*e on the grid, factored as (pi*expm(C*x)*D) . (expm(C*y)*D*e)
        numPoints = 100;
        Matrix De = D.mult(ones);
        Matrix[] left = new Matrix[numPoints];
        Matrix[] right = new Matrix[numPoints];
        for (int k = 1; k <= numPoints; k++) {
            Matrix E = C.scale((double) k / numPoints * limSup).expm();
            left[k - 1] = pi.mult(E).mult(D);
            right[k - 1] = E.mult(De);
        }
        for (int x = 0; x < numPoints; x++) {
            for (int y = 0; y < numPoints; y++) {
                if (left[x].mult(right[y]).get(0, 0) < -TOL) {
                    throw invalid("The stationary joint inter-event density function of the RAP(" + cName + "," + dName
                            + ") is negative");
                }
            }
        }
    }

    private static double jointMass(Matrix pi, Matrix C, Matrix D, double x, double y, Matrix ones) {
        return pi.mult(C.scale(x).expm()).mult(D).mult(C.scale(y).expm()).mult(ones).get(0, 0);
    }

    private static double maxRealEig(Matrix A) {
        double v = Double.NEGATIVE_INFINITY;
        for (org.apache.commons.math3.complex.Complex z : A.eig()) {
            v = Math.max(v, z.getReal());
        }
        return v;
    }
}
