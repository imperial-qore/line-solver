/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.fluid.analyzers;

import jline.io.ErrorId;
import jline.GlobalConstants;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

import java.util.Random;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Diffusion approximation for closed multiclass BCMP networks.
 *
 * <p>Euler-Maruyama simulation of the diffusion limit. Every routing arc a -&gt; b
 * carries the flux phi_a(x) P(a,b), with phi = mu*x at an INF station and
 * mu*x/max(1,n_i) at a single server (n_i the station total), plus its own
 * Brownian noise sqrt(phi_a P(a,b) dt) Z moved from a to b, so each step conserves
 * the chain populations exactly. A transfer that would drive a coordinate below
 * zero is scaled down until it lands there, which keeps the population exact
 * without re-projecting the state.
 *
 * <p>QN is the time average over the second half of the trajectory (the first is
 * discarded as warm-up). TN is X_c * V(i,r) per chain, with X_c the mean departure
 * rate E[phi]/V at the chain's reference coordinate (the one holding the most mean
 * mass), so the throughputs are flow-balanced by construction; UN is TN/mu at a
 * single server and QN at an INF station. {@code options.timestep} is the step
 * (default 0.01); a finite {@code options.timespan} end sets the horizon, otherwise
 * 100000 steps are taken. {@code options.iter_max} is the closing-iteration count
 * every FLD run carries a default for, so it is not read.
 *
 * <p>Supported models: closed multiclass networks, scheduling PS / FCFS / INF /
 * SIRO, single-server or infinite-server stations only.
 *
 * <p>IT IS A STOCHASTIC METHOD. Like SSA and LDES it draws from a seeded stream,
 * so a run is reproducible for a fixed {@code options.seed} but agrees with MATLAB,
 * Python and C++ in distribution only.
 *
 * <p>Port of {@code matlab/src/solvers/FLD/solver_fluid_diffusion.m}.
 */
public class DiffusionAnalyzer implements FluidAnalyzer {

    private Matrix xvecIt;

    /** Default number of Euler-Maruyama steps when the timespan is unbounded. */
    private static final int DEFAULT_STEPS = 100000;
    /** Default integration step, as in the reference. */
    private static final double DEFAULT_DT = 0.01;

    @Override
    public void analyze(NetworkStruct sn, SolverOptions options, SolverResult result) {
        int M = sn.nstations;
        int K = sn.nclasses;

        // -- model validation: diffusion supports closed networks only ---------
        for (int r = 0; r < K; r++) {
            if (Double.isInfinite(sn.njobs.get(0, r))) {
                line_error(ErrorId.unsupported("OpenClass"), mfilename(new Object() {
                }), "Diffusion method only supports closed queueing networks (no open classes).");
            }
        }
        for (int i = 0; i < M; i++) {
            SchedStrategy sched = sn.sched.get(sn.stations.get(i));
            if (sched == SchedStrategy.EXT) {
                line_error(ErrorId.unsupported("Source"), mfilename(new Object() {
                }), "Diffusion method does not support Source nodes. Use closed networks only.");
            }
            if (sched != SchedStrategy.PS && sched != SchedStrategy.FCFS
                    && sched != SchedStrategy.INF && sched != SchedStrategy.SIRO) {
                line_error(ErrorId.unsupported("SchedStrategy_" + sched.name()), mfilename(new Object() {
                }), String.format("Diffusion method does not support scheduling strategy %s at station %d.",
                        sched, i + 1));
            }
            double c = sn.nservers.get(i, 0);
            if (c > 1 && !Double.isInfinite(c)) {
                line_error(ErrorId.unsupported("MultiServer"), mfilename(new Object() {
                }), String.format("Diffusion method only supports single-server (c=1) or infinite-server "
                        + "stations. Station %d has %g servers.", i + 1, c));
            }
        }

        double dt = (options.timestep != null && options.timestep > 0) ? options.timestep : DEFAULT_DT;
        double tend = (options.timespan != null && options.timespan.length > 0)
                ? options.timespan[options.timespan.length - 1] : Double.POSITIVE_INFINITY;
        int steps = Double.isFinite(tend) ? Math.max(2, (int) FastMath.ceil(tend / dt)) : DEFAULT_STEPS;

        double[] cap = new double[M];
        double[][] mu = new double[M][K];
        boolean[][] served = new boolean[M][K];
        for (int i = 0; i < M; i++) {
            cap[i] = sn.nservers.get(i, 0);
            for (int r = 0; r < K; r++) {
                double rate = sn.rates.get(i, r);
                served[i][r] = rate > 0 && !Double.isNaN(rate);
                mu[i][r] = served[i][r] ? rate : 0.0;
            }
        }

        // -- routing arcs between (station, class) coordinates; a self-loop moves no job
        int MK = M * K;
        int narc = 0;
        int[] asrc = new int[MK * MK];
        int[] adst = new int[MK * MK];
        double[] aprob = new double[MK * MK];
        for (int i = 0; i < M; i++) {
            int isf = (int) sn.stationToStateful.get(i);
            for (int r = 0; r < K; r++) {
                for (int j = 0; j < M; j++) {
                    int jsf = (int) sn.stationToStateful.get(j);
                    for (int s = 0; s < K; s++) {
                        double p = sn.rt.get(isf * K + r, jsf * K + s);
                        if (p > 0 && (i * K + r) != (j * K + s)) {
                            asrc[narc] = i * K + r;
                            adst[narc] = j * K + s;
                            aprob[narc] = p;
                            narc++;
                        }
                    }
                }
            }
        }

        // -- Euler-Maruyama ----------------------------------------------------
        Random rng = new Random(options.seed);
        double[] x = new double[MK];
        for (int r = 0; r < K; r++) {
            // each class starts spread evenly over the stations that serve it
            int nsv = 0;
            for (int i = 0; i < M; i++) {
                if (served[i][r]) {
                    nsv++;
                }
            }
            for (int i = 0; i < M; i++) {
                if (served[i][r]) {
                    x[i * K + r] = sn.njobs.get(0, r) / nsv;
                }
            }
        }
        int burn = steps / 2;
        double[][] xt = new double[steps][];
        double[][] ft = new double[steps][];
        xt[0] = x.clone();
        ft[0] = phi(x, mu, cap, M, K);
        double[] qsum = new double[MK];
        double[] fsum = new double[MK];
        int[] loser = new int[narc];
        int[] gainer = new int[narc];
        double[] amt = new double[narc];
        double[] gain = new double[MK];
        double[] loss = new double[MK];
        double[] xn = new double[MK];
        for (int step = 1; step < steps; step++) {
            double[] f = ft[step - 1];
            for (int e = 0; e < narc; e++) {
                double fl = f[asrc[e]] * aprob[e] * dt;
                double inc = fl + FastMath.sqrt(fl) * rng.nextGaussian();
                // a transfer drains its source when positive and its destination when negative
                loser[e] = inc > 0 ? asrc[e] : adst[e];
                gainer[e] = inc > 0 ? adst[e] : asrc[e];
                amt[e] = FastMath.abs(inc);
            }
            for (int it = 0; it < 100; it++) {
                java.util.Arrays.fill(gain, 0.0);
                java.util.Arrays.fill(loss, 0.0);
                for (int e = 0; e < narc; e++) {
                    gain[gainer[e]] += amt[e];
                    loss[loser[e]] += amt[e];
                }
                boolean neg = false;
                double[] theta = new double[MK];
                for (int a = 0; a < MK; a++) {
                    xn[a] = x[a] + gain[a] - loss[a];
                    theta[a] = 1.0;
                    if (xn[a] < -GlobalConstants.FineTol) {
                        theta[a] = (x[a] + gain[a]) / loss[a];
                        neg = true;
                    }
                }
                if (!neg) {
                    break;
                }
                for (int e = 0; e < narc; e++) {
                    amt[e] *= theta[loser[e]];
                }
            }
            for (int a = 0; a < MK; a++) {
                x[a] = FastMath.max(xn[a], 0.0);
            }
            xt[step] = x.clone();
            ft[step] = phi(x, mu, cap, M, K);
            if (step >= burn) {
                for (int a = 0; a < MK; a++) {
                    qsum[a] += x[a];
                    fsum[a] += ft[step][a];
                }
            }
        }
        int navg = steps - Math.max(burn, 1);

        // -- metrics -----------------------------------------------------------
        result.QN = new Matrix(M, K);
        result.UN = new Matrix(M, K);
        result.RN = new Matrix(M, K);
        result.TN = new Matrix(M, K);
        result.WN = new Matrix(0, 0);
        result.AN = new Matrix(0, 0);
        result.QNt = new Matrix[M][K];
        result.UNt = new Matrix[M][K];
        result.TNt = new Matrix[M][K];
        double[] tt = new double[steps];
        for (int step = 0; step < steps; step++) {
            tt[step] = step * dt;
        }
        result.t = column(tt);
        for (int a = 0; a < MK; a++) {
            result.QN.set(a / K, a % K, qsum[a] / navg);
        }

        // per chain: the mean rate at its bottleneck, spread over the visits
        for (int c = 0; c < sn.nchains; c++) {
            Matrix V = sn.visits.get(c);
            int bi = -1, br = -1;
            double bD = -1.0;
            for (int i = 0; i < M; i++) {
                int isf = (int) sn.stationToStateful.get(i);
                for (int r = 0; r < K; r++) {
                    double v = V.get(isf, r);
                    if (sn.chains.get(c, r) > 0 && served[i][r] && v > 0) {
                        // the reference is the coordinate holding the MOST MEAN MASS: clipping at
                        // the boundary inflates the mean of a coordinate near zero, so E[phi] is not
                        // flow-balanced across stations and is read where clipping bites least; an
                        // INF station read this way keeps R = 1/mu exactly (phi is linear there)
                        double D = qsum[i * K + r] / navg;
                        if (bi < 0 || D > bD) {
                            bi = i;
                            br = r;
                            bD = D;
                        }
                    }
                }
            }
            if (bi < 0) {
                continue;
            }
            double Xc = (fsum[bi * K + br] / navg) / V.get((int) sn.stationToStateful.get(bi), br);
            for (int i = 0; i < M; i++) {
                int isf = (int) sn.stationToStateful.get(i);
                for (int r = 0; r < K; r++) {
                    if (sn.chains.get(c, r) > 0 && served[i][r]) {
                        result.TN.set(i, r, Xc * V.get(isf, r));
                    }
                }
            }
        }

        for (int i = 0; i < M; i++) {
            boolean inf = Double.isInfinite(cap[i]);
            for (int r = 0; r < K; r++) {
                double q = result.QN.get(i, r);
                double tn = result.TN.get(i, r);
                result.UN.set(i, r, inf ? q : (served[i][r] ? tn / mu[i][r] : 0.0));
                // See SolverFluid: TN is zero only to the integrator's accuracy.
                result.RN.set(i, r, tn > GlobalConstants.Zero ? q / tn : 0.0);

                int a = i * K + r;
                // built as one row and transposed: Matrix.set and Matrix(double[]) are quadratic over 1e5 steps
                double[] qa = new double[steps];
                double[] ua = new double[steps];
                double[] ta = new double[steps];
                for (int step = 0; step < steps; step++) {
                    qa[step] = xt[step][a];
                    ta[step] = ft[step][a];
                    ua[step] = inf ? qa[step] : (served[i][r] ? ta[step] / mu[i][r] : 0.0);
                }
                result.QNt[i][r] = column(qa);
                result.UNt[i][r] = column(ua);
                result.TNt[i][r] = column(ta);
            }
        }

        xvecIt = new Matrix(1, MK);
        for (int a = 0; a < MK; a++) {
            xvecIt.set(0, a, result.QN.get(a / K, a % K));
        }
        result.iter = 1;
    }

    @Override
    public Matrix getXVecIt() {
        return xvecIt;
    }

    /** A steps x 1 column, filled in one pass through the triplet constructor. */
    private static Matrix column(double[] a) {
        return new Matrix(new double[][]{a}).transpose();
    }

    /** Departure rate of each (station, class) coordinate: mu*x at INF, mu*x/max(1,n_i) at a single server. */
    private static double[] phi(double[] x, double[][] mu, double[] cap, int M, int K) {
        double[] f = new double[M * K];
        for (int i = 0; i < M; i++) {
            double n = 0;
            for (int r = 0; r < K; r++) {
                n += x[i * K + r];
            }
            double den = Double.isInfinite(cap[i]) ? 1.0 : FastMath.max(1.0, n);
            for (int r = 0; r < K; r++) {
                f[i * K + r] = mu[i][r] * x[i * K + r] / den;
            }
        }
        return f;
    }
}
