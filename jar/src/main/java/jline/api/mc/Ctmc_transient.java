/**
 * @file Continuous-time Markov chain transient analysis
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.apache.commons.math3.exception.DimensionMismatchException;
import org.apache.commons.math3.exception.MaxCountExceededException;
import org.apache.commons.math3.ode.FirstOrderDifferentialEquations;

import odesolver.LSODA;

import jline.util.Pair;
import jline.util.matrix.Matrix;

public final class Ctmc_transient {
    private Ctmc_transient() {}

    public static Pair<double[], List<double[]>> ctmc_transient(Matrix Q, Matrix pi0, double t0, double t1) {
        return ctmc_transient(Q, pi0, t0, t1, null);
    }

    public static Pair<double[], List<double[]>> ctmc_transient(final Matrix Q,
                                                                final Matrix pi0,
                                                                double t0,
                                                                double t1,
                                                                Double timestep) {
        LSODA lsoda = new LSODA(0.0, 0.0, 1.0e-6, 1.0e-6, 12, 5);
        FirstOrderDifferentialEquations ode = new FirstOrderDifferentialEquations() {
            @Override
            public int getDimension() {
                return pi0.length();
            }

            @Override
            public void computeDerivatives(double t, double[] y, double[] ydot)
                    throws MaxCountExceededException, DimensionMismatchException {
                for (int i = 0; i < Q.getNumCols(); i++) {
                    for (int j = 0; j < Q.getNumRows(); j++) {
                        ydot[i] += y[j] * Q.get(j, i);
                    }
                }
            }
        };
        double[] y = new double[pi0.length()];

        if (timestep != null && timestep > 0) {
            // grid built on an index, never by accumulating the step: repeated addition
            // drifts and made the loop bound miss or duplicate the endpoint
            List<Double> timePoints = new ArrayList<Double>();
            int nsteps = (int) Math.floor((t1 - t0) / timestep + 1e-9);
            for (int i = 0; i <= nsteps; i++) {
                timePoints.add(t0 + i * timestep);
            }
            if (timePoints.get(timePoints.size() - 1) < t1) {
                timePoints.add(t1);
            }

            // t0 carries pi0 itself; integrating over a zero-length first interval is
            // what threw inside LSODA
            List<double[]> piResults = new ArrayList<double[]>();
            double[] cur = pi0.toArray1D();
            piResults.add(cur.clone());
            for (int i = 1; i < timePoints.size(); i++) {
                lsoda.integrate(ode, timePoints.get(i - 1), cur, timePoints.get(i), y);
                cur = y.clone();
                piResults.add(cur);
            }

            double[] tArr = new double[timePoints.size()];
            for (int i = 0; i < tArr.length; i++) {
                tArr[i] = timePoints.get(i);
            }
            return new Pair<double[], List<double[]>>(tArr, piResults);
        } else {
            lsoda.integrate(ode, t0, pi0.toArray1D(), t1, y);
            List<double[]> pi = new ArrayList<double[]>();
            for (Double[] doubleArray : lsoda.getYvec()) {
                double[] arr = new double[doubleArray.length];
                for (int k = 0; k < doubleArray.length; k++) {
                    arr[k] = doubleArray[k].doubleValue();
                }
                pi.add(arr);
            }
            double[] tArr = new double[lsoda.getTvec().size()];
            for (int k = 0; k < tArr.length; k++) {
                tArr[k] = lsoda.getTvec().get(k).doubleValue();
            }
            return new Pair<double[], List<double[]>>(tArr, pi);
        }
    }

    /**
     * The reference's full signature, {@code ctmc_transient(Q,pi0,t0,t1,useStiff,[],timestep)}.
     *
     * <p>{@code stiff} true keeps the LSODA integration above (MATLAB uses ode15s
     * there, so the two agree only to the looser tolerance). {@code stiff} false is
     * MATLAB's ode23 branch, reproduced step for step: the Bogacki-Shampine 3(2)
     * pair with MATLAB's initial-step rule, step controller and default tolerances
     * (RelTol 1e-3, AbsTol 1e-6, MaxStep a tenth of the horizon), reported on the
     * integrator's own accepted steps, or on {@code t0:timestep:t1} through ode23's
     * dense output (the cubic Hermite interpolant with the exact derivative pi Q)
     * when a timestep is given. Same algorithm as the C++ {@code detail::ode23}.
     * A horizon ending at Inf is cut at 100 events of the slowest rate, as the
     * reference does.
     *
     * @param Q        generator
     * @param pi0      initial distribution (row vector)
     * @param t0       initial time
     * @param t1       final time
     * @param timestep output step, or null for the integrator's own steps
     * @param stiff    the reference's useStiff
     * @return the time points and pi at each
     */
    public static Pair<double[], List<double[]>> ctmc_transient(final Matrix Q,
                                                                final Matrix pi0,
                                                                double t0,
                                                                double t1,
                                                                Double timestep,
                                                                boolean stiff) {
        if (stiff) {
            return ctmc_transient(Q, pi0, t0, t1, timestep);
        }
        final int n = Q.getNumRows();
        final double[][] q = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                q[i][j] = Q.get(i, j);
            }
        }
        if (Double.isInfinite(t1)) {
            double minRate = Double.POSITIVE_INFINITY;
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    double a = Math.abs(q[i][j]);
                    if (a > 0 && a < minRate) {
                        minRate = a;
                    }
                }
            }
            t1 = Math.abs(100.0 / minRate);
        }
        List<Double> tout = new ArrayList<Double>();
        List<double[]> yout = new ArrayList<double[]>();
        ode23(q, pi0.toArray1D(), t0, t1, 1e-3, 1e-6, tout, yout);
        if (timestep != null && timestep > 0) {
            List<Double> grid = new ArrayList<Double>();
            for (double x = t0; x <= t1 + 1e-12 * (t1 - t0); x += timestep) {
                grid.add(x);
            }
            if (grid.isEmpty() || grid.get(grid.size() - 1) < t1) {
                grid.add(t1);
            }
            List<double[]> pg = new ArrayList<double[]>();
            int k = 0;
            for (Double xg : grid) {
                double x = xg;
                while (k < tout.size() - 2 && tout.get(k + 1) <= x) {
                    k++;
                }
                if (tout.size() == 1) {
                    pg.add(yout.get(0).clone());
                    continue;
                }
                double ta = tout.get(k);
                double h = tout.get(k + 1) - ta;
                double s = (x - ta) / h;
                double h00 = 2 * s * s * s - 3 * s * s + 1;
                double h10 = s * s * s - 2 * s * s + s;
                double h01 = -2 * s * s * s + 3 * s * s;
                double h11 = s * s * s - s * s;
                double[] ya = yout.get(k);
                double[] yb = yout.get(k + 1);
                double[] da = rhs(q, ya);
                double[] db = rhs(q, yb);
                double[] y = new double[n];
                for (int j = 0; j < n; j++) {
                    y[j] = h00 * ya[j] + h10 * h * da[j] + h01 * yb[j] + h11 * h * db[j];
                }
                pg.add(y);
            }
            double[] tArr = new double[grid.size()];
            for (int i = 0; i < tArr.length; i++) {
                tArr[i] = grid.get(i);
            }
            return new Pair<double[], List<double[]>>(tArr, pg);
        }
        double[] tArr = new double[tout.size()];
        for (int i = 0; i < tArr.length; i++) {
            tArr[i] = tout.get(i);
        }
        return new Pair<double[], List<double[]>>(tArr, yout);
    }

    private static double[] rhs(double[][] q, double[] y) {
        int n = y.length;
        double[] dy = new double[n];
        for (int i = 0; i < n; i++) {
            double yi = y[i];
            if (yi == 0.0) {
                continue;
            }
            double[] qi = q[i];
            for (int j = 0; j < n; j++) {
                dy[j] += yi * qi[j];
            }
        }
        return dy;
    }

    /**
     * Bogacki-Shampine 3(2) integration of y' = y Q with MATLAB's ode23 step
     * control (first-same-as-last, initial step, growth at most five, MaxStep a
     * tenth of the horizon).
     */
    private static void ode23(double[][] q, double[] y0, double t0, double t1, double rtol, double atol,
                              List<Double> tout, List<double[]> yout) {
        final int n = y0.length;
        final double third = 1.0 / 3.0;
        final double threshold = atol / rtol;
        final double eps = Math.ulp(1.0);
        final double span = t1 - t0;
        if (!(span > 0)) {
            throw new IllegalArgumentException("ode23: the time interval must have positive length");
        }
        final double hmax = span / 10.0;
        double[] y = y0.clone();
        double[] f1 = rhs(q, y);
        double h = hmax;
        double rh = 0.0;
        for (int i = 0; i < n; i++) {
            double v = Math.abs(f1[i] / Math.max(Math.abs(y[i]), threshold));
            if (v > rh) {
                rh = v;
            }
        }
        rh /= 0.8 * Math.pow(rtol, third);
        if (h * rh > 1.0) {
            h = 1.0 / rh;
        }
        double t = t0;
        tout.add(t0);
        yout.add(y.clone());
        boolean done = false;
        double[] ytmp = new double[n];
        while (!done) {
            double hmin = 16.0 * eps * (Math.abs(t) + 1.0);
            h = Math.min(h, hmax);
            h = Math.max(h, hmin);
            if (1.1 * h >= t1 - t) {
                h = t1 - t;
                done = true;
            }
            boolean nofailed = true;
            double err;
            double[] ynew;
            double[] f4;
            while (true) {
                for (int i = 0; i < n; i++) {
                    ytmp[i] = y[i] + h * f1[i] / 2.0;
                }
                double[] f2 = rhs(q, ytmp);
                for (int i = 0; i < n; i++) {
                    ytmp[i] = y[i] + h * 0.75 * f2[i];
                }
                double[] f3 = rhs(q, ytmp);
                ynew = new double[n];
                for (int i = 0; i < n; i++) {
                    ynew[i] = y[i] + h * (2.0 * f1[i] + 3.0 * f2[i] + 4.0 * f3[i]) / 9.0;
                }
                f4 = rhs(q, ynew);
                err = 0.0;
                for (int i = 0; i < n; i++) {
                    double d = Math.max(Math.max(Math.abs(y[i]), Math.abs(ynew[i])), threshold);
                    double e = (-5.0 * f1[i] + 6.0 * f2[i] + 8.0 * f3[i] - 9.0 * f4[i]) / 72.0;
                    double v = Math.abs(e / d);
                    if (v > err) {
                        err = v;
                    }
                }
                err *= Math.abs(h);
                if (!(err > rtol)) {
                    break;
                }
                if (h <= hmin) {
                    throw new ArithmeticException("ode23: step size underflow, the system is too stiff for ode23");
                }
                double fac = Math.max(0.5, 0.8 * Math.pow(rtol / err, third));
                h = Math.max(h * fac, hmin);
                nofailed = false;
                done = false;
            }
            t += h;
            y = ynew;
            f1 = f4; // first-same-as-last
            tout.add(t);
            yout.add(y.clone());
            if (done) {
                break;
            }
            if (nofailed) {
                if (err == 0.0) {
                    h *= 5.0;
                } else {
                    double temp = 1.25 * Math.pow(err / rtol, third);
                    h = temp > 0.2 ? h / temp : h * 5.0;
                }
            }
        }
    }

    public static Pair<double[], List<double[]>> ctmc_transient(Matrix Q, Matrix pi0, double t1) {
        return ctmc_transient(Q, pi0, 0.0, t1);
    }

    public static Pair<double[], List<double[]>> ctmc_transient(Matrix Q, double t1) {
        double[] pi0 = new double[Q.length()];
        Arrays.fill(pi0, 1.0 / Q.length());
        return ctmc_transient(Q, new Matrix(pi0), 0.0, t1);
    }
}
