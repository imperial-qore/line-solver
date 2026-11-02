/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import static jline.GlobalConstants.Inf;
import static jline.GlobalConstants.NegInf;

import jline.util.Pair;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/**
 * Empirical CDF for a distribution.
 *
 * <p>The law is the PIECEWISE-LINEAR CDF through the points (x_i, F_i), sorted by F, with an atom of mass F_1 at x_1
 * when the first point does not start at zero. evalCDF, sample, the moments and the LST all read that one law, which
 * is the MATLAB {@code EmpiricalCDF} reading (midpoint moments over the bins) with the F_1 atom it used to drop.</p>
 *
 * <p>JAVA ARGUMENT ORDER: the two-argument constructor takes {@code (cdfdata, xdata)}, i.e. (F, x), the reverse of
 * MATLAB/Python/C++ {@code EmpiricalCDF(x, F)}. A swapped call is refused by the F-column checks rather than read.</p>
 */
public class EmpiricalCDF extends Distribution {
    /** Rows (F_i, x_i), sorted by F then x. */
    protected Matrix data;

    /**
     * Creates an EmpiricalCDF from a two-column matrix.
     * @param xdata the data matrix, column 0 the CDF values F and column 1 the points x
     */
    public EmpiricalCDF(Matrix xdata) {
        super("EmpiricalCdf", 2, new Pair<Double, Double>(NegInf, Inf));
        // Internal path (e.g. SolverLN moment fitting of a numerical CDF that may end a hair below 1): not validated.
        this.data = xdata;
    }

    /**
     * Creates an EmpiricalCDF with separate CDF and value data.
     * @param cdfdata the CDF values F, nondecreasing in [0,1] and ending at 1
     * @param xdata the corresponding points x
     */
    public EmpiricalCDF(Matrix cdfdata, Matrix xdata) {
        super("EmpiricalCdf", 2, new Pair<Double, Double>(NegInf, Inf));
        if (cdfdata.getNumElements() != xdata.getNumElements()) {
            throw new IllegalArgumentException("EmpiricalCDF: cdfdata and xdata must have the same length ("
                    + cdfdata.getNumElements() + " vs " + xdata.getNumElements() + ")");
        }
        this.data = combineAndUnique(cdfdata, xdata);
        validate();
    }

    /** Unique (F, x) rows sorted by F then x, as MATLAB {@code unique([cdfdata,xdata],'rows')}. */
    private static Matrix combineAndUnique(Matrix cdfdata, Matrix xdata) {
        List<double[]> combined = new ArrayList<double[]>();
        for (int i = 0; i < cdfdata.getNumElements(); i++) {
            combined.add(new double[]{cdfdata.get(i), xdata.get(i)});
        }
        combined.sort((a, b) -> a[0] != b[0] ? Double.compare(a[0], b[0]) : Double.compare(a[1], b[1]));
        List<double[]> unique = new ArrayList<double[]>();
        for (double[] row : combined) {
            double[] last = unique.isEmpty() ? null : unique.get(unique.size() - 1);
            if (last == null || last[0] != row[0] || last[1] != row[1]) {
                unique.add(row);
            }
        }
        Matrix result = new Matrix(unique.size(), 2);
        for (int i = 0; i < unique.size(); i++) {
            result.set(i, 0, unique.get(i)[0]);
            result.set(i, 1, unique.get(i)[1]);
        }
        return result;
    }

    /** F must be a CDF in [0,1] ending at 1, and x nondecreasing along it; anything else is a misuse, not a law. */
    private void validate() {
        int n = data.getNumRows();
        if (n < 1 || data.getNumCols() < 2) {
            throw new IllegalArgumentException("EmpiricalCDF: need at least one (F, x) row with two columns");
        }
        for (int i = 0; i < n; i++) {
            double f = data.get(i, 0);
            if (!(f >= 0.0 && f <= 1.0 + jline.GlobalConstants.FineTol)) {
                throw new IllegalArgumentException("EmpiricalCDF: CDF value " + f + " lies outside [0,1]; "
                        + "note the Java constructor order is EmpiricalCDF(cdfdata, xdata)");
            }
            if (i > 0 && (f < data.get(i - 1, 0) || data.get(i, 1) < data.get(i - 1, 1))) {
                throw new IllegalArgumentException("EmpiricalCDF: x must be nondecreasing in F");
            }
        }
        if (Math.abs(data.get(n - 1, 0) - 1.0) > jline.GlobalConstants.FineTol) {
            throw new IllegalArgumentException("EmpiricalCDF: the last CDF value is " + data.get(n - 1, 0)
                    + ", not 1");
        }
    }

    private double F(int i) {
        return data.get(i, 0);
    }

    private double x(int i) {
        return data.get(i, 1);
    }

    /** Inverse transform of the piecewise-linear law: u <= F_1 is the atom at x_1, else linear within its bin. */
    private double quantile(double u) {
        int n = data.getNumRows();
        if (u <= F(0)) {
            return x(0);
        }
        for (int i = 1; i < n; i++) {
            if (u <= F(i)) {
                double dF = F(i) - F(i - 1);
                return dF > 0 ? x(i - 1) + (x(i) - x(i - 1)) * (u - F(i - 1)) / dF : x(i);
            }
        }
        return x(n - 1);
    }

    @Override
    public double[] sample(int n, Random random) {
        double[] result = new double[n];
        for (int i = 0; i < n; i++) {
            result[i] = quantile(random.nextDouble());
        }
        return result;
    }

    @Override
    public double evalCDF(double t) {
        int n = data.getNumRows();
        if (t < x(0)) {
            return 0.0;
        }
        double Ft = F(0);
        for (int i = 1; i < n; i++) {
            if (t >= x(i)) {
                Ft = F(i);
            } else {
                double dx = x(i) - x(i - 1);
                return dx > 0 ? F(i - 1) + (F(i) - F(i - 1)) * (t - x(i - 1)) / dx : Ft;
            }
        }
        return Ft;
    }

    @Override
    public double getMean() {
        double[] moments = getMoments();
        return moments[0];
    }

    @Override
    public double getSCV() {
        double[] moments = getMoments();
        return moments[3];
    }

    @Override
    public double getSkewness() {
        double[] moments = getMoments();
        return moments[4];
    }

    /**
     * Raw moments m1..m3 plus SCV and skewness: the F_1 atom at x_1, then each bin's midpoint weighted by its CDF
     * increment (MATLAB {@code EmpiricalCDF.getMoments}).
     */
    public double[] getMoments() {
        double m1 = F(0) * x(0);
        double m2 = F(0) * x(0) * x(0);
        double m3 = F(0) * x(0) * x(0) * x(0);
        for (int i = 0; i < data.getNumRows() - 1; i++) {
            double x = (x(i + 1) - x(i)) / 2.0 + x(i);
            double bin = F(i + 1) - F(i);
            m1 += x * bin;
            m2 += x * x * bin;
            m3 += x * x * x * bin;
        }
        double scv = (m2 / (m1 * m1)) - 1.0;
        double variance = m2 - m1 * m1;
        double skew = (m3 - 3 * m1 * variance - m1 * m1 * m1) / Math.pow(variance, 1.5);
        return new double[]{m1, m2, m3, scv, skew};
    }

    /** Laplace-Stieltjes transform under the same midpoint rule, including the F_1 atom. */
    public double evalLST(double s) {
        double L = F(0) * Math.exp(-s * x(0));
        for (int i = 0; i < data.getNumRows() - 1; i++) {
            double x = (x(i + 1) - x(i)) / 2.0 + x(i);
            L += Math.exp(-s * x) * (F(i + 1) - F(i));
        }
        return L;
    }

    public Matrix getData() {
        return data;
    }
}
