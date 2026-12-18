/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mva.handlers;

import jline.io.LineUnsupportedException;
import jline.io.ErrorId;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.apache.commons.math3.util.FastMath;

import jline.GlobalConstants;
import jline.api.npfqn.Npfqn_traffic_split_rr;
import jline.api.sn.SnRtStations;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.solvers.mva.SolverMVA;
import jline.api.da.Da_fpi;
import jline.util.matrix.Matrix;

public final class Solver_qna {
    private Solver_qna() {}

    public static MVAResult solver_qna(NetworkStruct sn, SolverOptions callerOptions) {
        // The fixed space_max is this method's own, set on a copy as MATLAB's value semantics give,
        // so it neither leaks into the caller's options nor survives into the next solve
        final SolverOptions options = callerOptions.copy();
        SolverOptions.Config config = options.config;
        config.space_max = 1;

        int K = sn.nclasses;
        // sn.rt and sn.visits are indexed by stateful node: project them onto stations
        jline.util.Pair<Matrix, Matrix> rtst = SnRtStations.snRtStations(sn);
        Matrix rt = rtst.getLeft();
        Matrix scv = sn.scv.copy();
        scv.removeNaN();

        int I = sn.nnodes;
        int M = sn.nstations;
        int C = sn.nchains;
        Matrix V = rtst.getRight();
        Matrix Q = new Matrix(M, K, M * K);

        Matrix U = new Matrix(M, K, M * K);
        Matrix R = new Matrix(M, K, M * K);
        Matrix T = new Matrix(M, K, M * K);
        Matrix X = new Matrix(1, K, K);

        // One predicate for the gate and the run: SolverMVA.methodFeatureSet
        // withholds "qna" for a discipline the station update below has no arm for,
        // and the update refuses it by name rather than leaving that station's row
        // of Q, U, R and T at zero and returning the table as a solution.
        String qnaReason = SolverMVA.qnaSchedulingReason(sn);
        if (!qnaReason.isEmpty()) {
            throw new RuntimeException(qnaReason);
        }

        // Chain bookkeeping. A closed chain's throughput is not an input: it is
        // the rate at which the decomposed stations hold exactly the chain's
        // population (see Qna.closedRate). Self-looping chains never leave their
        // reference station and are written in closed form after the iteration.
        final Qna qs = new Qna(sn, rt, V, scv, options);
        for (int i = 0; i < I; i++) {
            if (sn.isstation.get(i) != 1.0 && sn.nodetype.get(i) == NodeType.Fork) {
                throw new LineUnsupportedException(ErrorId.unsupported("Fork"), "Fork nodes not supported yet by QNA solver.");
            }
        }

        // flow fixed point on the queue lengths, driven by the generic DA
        // successive-substitution driver
        Da_fpi.Options<double[][]> fpopts = new Da_fpi.Options<double[][]>(
                options.iter_max + 1, options.iter_tol, new Da_fpi.Norm<double[][]>() {
            @Override
            public double eval(double[][] xnew, double[][] xref) {
                double delta = 0.0;
                for (int i = 0; i < xnew.length; i++) {
                    for (int k = 0; k < xnew[i].length; k++) {
                        double d = Math.abs(xnew[i][k] - xref[i][k]);
                        if (Double.isNaN(d)) {
                            return Double.NaN;
                        }
                        delta = Math.max(delta, d);
                    }
                }
                return delta;
            }
        });
        // a saturated open station gives an Inf queue, hence a NaN measure
        fpopts.nanstop = true;
        Da_fpi.Result<double[][]> fpres = Da_fpi.run(new Da_fpi.Sweep<double[][]>() {
            @Override
            public Da_fpi.SweepResult<double[][]> sweep(double[][] x, int itn) {
                return new Da_fpi.SweepResult<double[][]>(qs.sweep(), x);
            }
        }, new double[M][K], fpopts);
        int it = fpres.it;

        for (int k = 0; k < K; k++) {
            double[][] Qa = qs.Q, Ua = qs.U, Ra = qs.R, Ta = qs.T;
            if (sn.isslc != null && sn.isslc.length() > k && sn.isslc.get(k) > 0) {
                for (int i = 0; i < M; i++) {
                    Qa[i][k] = 0.0;
                }
                int ist = (int) sn.refstat.get(k);
                Qa[ist][k] = sn.njobs.get(k);
                Ta[ist][k] = sn.njobs.get(k) * sn.rates.get(ist, k);
                Ra[ist][k] = Qa[ist][k] / Ta[ist][k];
                Ua[ist][k] = qs.S[ist][k] * Ta[ist][k];
            }
        }
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                Q.set(i, k, qs.Q[i][k]);
                U.set(i, k, qs.U[i][k]);
                R.set(i, k, qs.R[i][k]);
                T.set(i, k, qs.T[i][k]);
            }
        }
        MVAResult result = new MVAResult();
        Matrix CN = R.sumCols();
        Q.absEq();
        Q.removeNaN();
        U.removeNaN();
        R.removeNaN();
        CN.removeNaN();
        X.removeNaN();
        result.XN = X;
        result.QN = Q;
        result.CN = CN;
        result.UN = U;
        result.RN = R;
        result.TN = T;
        result.iter = it;
        result.logNormConstAggr = 0.0;
        return result;
    }

    /** Decomposition state of one QNA solve (Gautam, Sec. 7.2.3). */
    private static final class Qna {
        private static final int SCHED_OTHER = 0;
        private static final int SCHED_INF = 1;
        private static final int SCHED_PS = 2;
        private static final int SCHED_FCFS = 3;

        final int M;
        final int K;
        final int C;
        final double[][] rt;
        final double[][] V;
        final double[][] S;
        final double[][] rates;
        final double[][] scv;
        final double[] njobs;
        final double[] nservers;
        final double[][] kRR;
        final int[] sched;
        final boolean[] skip;     // Join stations carry no service
        final boolean[] toSource; // flows into a Source carry no SCV
        final int[] chainOf;
        final int[][] inchain;
        final double[] chainPop;
        final List<Integer> closedIdx = new ArrayList<Integer>();
        final double tol;
        final int iterMax;

        final double[] lambda;
        double[] d2;
        final double[][] f2;
        double[][] Q;
        double[][] U;
        double[][] R;
        double[][] T;

        Qna(NetworkStruct sn, Matrix rtm, Matrix Vm, Matrix scvm, SolverOptions options) {
            M = sn.nstations;
            K = sn.nclasses;
            C = sn.nchains;
            tol = options.tol;
            iterMax = options.iter_max;
            rt = rtm.toArray2D();
            V = Vm.toArray2D();
            rates = sn.rates.toArray2D();
            scv = scvm.toArray2D();
            S = new double[M][K];
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    S[i][k] = 1.0 / rates[i][k];
                }
            }
            njobs = new double[K];
            for (int k = 0; k < K; k++) {
                njobs[k] = sn.njobs.get(k);
            }
            nservers = new double[M];
            sched = new int[M];
            skip = new boolean[M];
            toSource = new boolean[M];
            for (int i = 0; i < M; i++) {
                nservers[i] = sn.nservers.get(i);
                int ind = (int) sn.stationToNode.get(i);
                skip[i] = sn.nodetype.get(ind) == NodeType.Join;
                toSource[i] = sn.nodetype.get(ind) == NodeType.Source;
                SchedStrategy ss = sn.sched.get(sn.stations.get(i));
                if (ss == SchedStrategy.INF) {
                    sched[i] = SCHED_INF;
                } else if (ss == SchedStrategy.PS) {
                    sched[i] = SCHED_PS;
                } else if (ss == SchedStrategy.FCFS) {
                    sched[i] = SCHED_FCFS;
                } else {
                    sched[i] = SCHED_OTHER;
                }
            }
            kRR = Npfqn_traffic_split_rr.npfqn_traffic_split_rr(sn).toArray2D();

            chainOf = new int[K];
            Arrays.fill(chainOf, -1);
            inchain = new int[C][];
            chainPop = new double[C];
            boolean[] isClosed = new boolean[C];
            lambda = new double[C];
            double[] d2c = new double[C];
            for (int c = 0; c < C; c++) {
                Matrix ic = sn.inchain.get(c);
                inchain[c] = new int[ic.length()];
                boolean closed = true;
                boolean slc = false;
                double pop = 0.0;
                for (int t = 0; t < ic.length(); t++) {
                    int k = (int) ic.get(t);
                    inchain[c][t] = k;
                    chainOf[k] = c;
                    closed = closed && Double.isFinite(njobs[k]);
                    slc = slc || (sn.isslc != null && sn.isslc.length() > k && sn.isslc.get(k) > 0);
                    pop += njobs[k];
                }
                isClosed[c] = closed;
                chainPop[c] = closed ? pop : Double.POSITIVE_INFINITY;
                if (closed && !slc) {
                    closedIdx.add(Integer.valueOf(c));
                }
            }

            // departure process at the source: the rate-weighted superposition
            // of the open chains' arrival streams
            d2 = new double[M];
            Arrays.fill(d2, 1.0);
            double lamOpen = 0.0;
            double d2Open = 0.0;
            // the source of an open chain is its anchor, see SnGetRefstatChain
            Matrix refstatchain = jline.api.sn.SnGetRefstatChain.snGetRefstatChain(sn);
            for (int c = 0; c < C; c++) {
                if (!isClosed[c]) {
                    int ref = (int) refstatchain.get(c, 0);
                    Matrix lic = new Matrix(1, inchain[c].length);
                    Matrix sic = new Matrix(1, inchain[c].length);
                    double lsum = 0.0;
                    for (int t = 0; t < inchain[c].length; t++) {
                        double l = rates[ref][inchain[c][t]];
                        lic.set(0, t, l);
                        sic.set(0, t, scv[ref][inchain[c][t]]);
                        if (Double.isFinite(l)) {
                            lsum += l;
                        }
                    }
                    lambda[c] = lsum;
                    d2c[c] = qna_superpos(lic, sic);
                    lamOpen += lambda[c];
                    d2Open += d2c[c] * lambda[c];
                }
            }
            if (lamOpen > 0) {
                for (int c = 0; c < C; c++) {
                    if (!isClosed[c]) {
                        d2[(int) refstatchain.get(c, 0)] = d2Open / lamOpen;
                    }
                }
            }
            // scv of each flow pair (i,r) -> (j,s), from the departure SCVs, so
            // the Source SCV enters the very first sweep
            f2 = new double[M * K][M * K];
            split();
            Q = new double[M][K];
            U = new double[M][K];
            R = new double[M][K];
            T = new double[M][K];
        }

        double[][] sweep() {
            // closed chains: Gauss-Seidel over the chains, each one's throughput
            // solved for its population given the others' current throughputs
            if (!closedIdx.isEmpty()) {
                for (int pass = 0; pass < iterMax; pass++) {
                    for (Integer cc : closedIdx) {
                        lambda[cc] = closedRate(cc);
                    }
                    Eval ep = eval(lambda);
                    double poperr = 0.0;
                    for (Integer cc : closedIdx) {
                        double s = 0.0;
                        for (int i = 0; i < M; i++) {
                            for (int k : inchain[cc]) {
                                s += ep.Q[i][k];
                            }
                        }
                        poperr = Math.max(poperr, Math.abs(s - chainPop[cc]) / chainPop[cc]);
                    }
                    if (closedIdx.size() == 1 || poperr < GlobalConstants.FineTol) {
                        break;
                    }
                }
            }
            Eval e = eval(lambda);
            Q = e.Q;
            U = e.U;
            R = e.R;
            T = e.T;
            d2 = e.d2;
            split();
            double[][] Qc = new double[M][];
            for (int i = 0; i < M; i++) {
                Qc[i] = Q[i].clone();
            }
            return Qc;
        }

        void split() {
            for (int i = 0; i < M; i++) {
                for (int j = 0; j < M; j++) {
                    if (!toSource[j]) {
                        for (int r = 0; r < K; r++) {
                            for (int s = 0; s < K; s++) {
                                double p = rt[i * K + r][j * K + s];
                                if (p > 0) {
                                    // k-fold convolution then Bernoulli thinning at q=k*p: C^2 = (q/k)*d2+1-q
                                    f2[i * K + r][j * K + s] = 1 + p * (d2[i] - kRR[i][r]);
                                }
                            }
                        }
                    }
                }
            }
        }

        /**
         * Throughput of closed chain c at which the stations, solved in
         * isolation with the current flow SCVs, hold exactly N_c jobs. The
         * population is increasing in the rate and diverges as a station the
         * chain visits saturates, so it is bracketed by the first saturation
         * and found by bisection.
         */
        double closedRate(int c) {
            double Nc = chainPop[c];
            double hi = Double.POSITIVE_INFINITY;
            for (int j = 0; j < M; j++) {
                if (sched[j] == SCHED_FCFS || sched[j] == SCHED_PS) {
                    double Dj = 0.0;
                    for (int k : inchain[c]) {
                        if (V[j][k] > 0 && Double.isFinite(S[j][k])) {
                            Dj += V[j][k] * S[j][k];
                        }
                    }
                    if (Dj > 0) {
                        hi = Math.min(hi, (sched[j] == SCHED_PS ? 1.0 : nservers[j]) / Dj);
                    }
                }
            }
            if (Double.isInfinite(hi)) { // only infinite servers: the population is linear in the rate
                hi = 1.0;
                while (chainPopAt(c, hi) < Nc) {
                    hi = 2 * hi;
                }
            }
            double lo = 0.0;
            for (int b = 0; b < 200; b++) {
                double mid = (lo + hi) / 2;
                if (chainPopAt(c, mid) < Nc) {
                    lo = mid;
                } else {
                    hi = mid;
                }
                if (hi - lo <= 4 * Math.ulp(hi)) {
                    break;
                }
            }
            return lo;
        }

        double chainPopAt(int c, double x) {
            double[] lamtry = lambda.clone();
            lamtry[c] = x;
            Eval e = eval(lamtry);
            double pop = 0.0;
            for (int i = 0; i < M; i++) {
                boolean visited = false;
                for (int k : inchain[c]) {
                    visited = visited || V[i][k] > 0;
                    pop += e.Q[i][k];
                }
                if (visited && e.sat[i]) {
                    return Double.POSITIVE_INFINITY;
                }
            }
            return pop;
        }

        /** One decomposition at chain throughputs lam: superpose the flows into
         *  every station, then solve each station in isolation. */
        Eval eval(double[] lam) {
            Eval e = new Eval(M, K);
            e.d2 = d2.clone();
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    if (chainOf[k] >= 0) {
                        e.T[i][k] = V[i][k] * lam[chainOf[k]];
                    }
                }
            }
            // superposition
            double[][] a1 = new double[M][K];
            double[][] a2 = new double[M][K];
            for (int j = 0; j < M; j++) {
                for (int s = 0; s < K; s++) {
                    double tjs = e.T[j][s];
                    if (tjs == 0) {
                        continue;
                    }
                    double[] row = rt[j * K + s];
                    double[] frow = f2[j * K + s];
                    for (int i = 0; i < M; i++) {
                        for (int r = 0; r < K; r++) {
                            double p = row[i * K + r];
                            if (p != 0) {
                                a1[i][r] += tjs * p;
                                a2[i][r] += tjs * frow[i * K + r] * p;
                            }
                        }
                    }
                }
            }
            for (int i = 0; i < M; i++) {
                double lambda_i = 0.0;
                for (int k = 0; k < K; k++) {
                    lambda_i += e.T[i][k];
                }
                for (int k = 0; k < K; k++) {
                    a2[i][k] = lambda_i > 0 ? a2[i][k] / lambda_i : 0.0;
                }
            }

            // update flow through queueing stations
            for (int ist = 0; ist < M; ist++) {
                if (skip[ist]) {
                    continue;
                }
                double a2sum = 0.0;
                double lambda_ist = 0.0;
                for (int k = 0; k < K; k++) {
                    a2sum += a2[ist][k];
                    lambda_ist += a1[ist][k];
                }
                if (sched[ist] == SCHED_INF) {
                    // an infinite server passes its input SCV through
                    e.d2[ist] = a2sum;
                    for (int k = 0; k < K; k++) {
                        if (a1[ist][k] > 0) {
                            e.T[ist][k] = a1[ist][k];
                            e.Q[ist][k] = e.T[ist][k] * S[ist][k];
                            e.U[ist][k] = e.Q[ist][k];
                            e.R[ist][k] = S[ist][k];
                        } else {
                            e.T[ist][k] = 0.0;
                        }
                    }
                } else if (sched[ist] == SCHED_PS) {
                    double usum = 0.0;
                    for (int k = 0; k < K; k++) {
                        if (a1[ist][k] > 0) {
                            e.T[ist][k] = a1[ist][k];
                            e.U[ist][k] = S[ist][k] * e.T[ist][k];
                        } else {
                            e.T[ist][k] = 0.0;
                        }
                        usum += e.U[ist][k];
                    }
                    e.sat[ist] = usum >= 1 - tol;
                    double Uden = Math.min(1 - tol, usum);
                    for (int k = 0; k < K; k++) {
                        if (e.T[ist][k] > 0) {
                            double Nk = chainPop[chainOf[k]]; // chain population, Inf if open
                            double u = e.U[ist][k];
                            e.Q[ist][k] = (u - Math.pow(u, Nk + 1)) / (1 - Uden); // geometric bound type approximation
                            e.R[ist][k] = e.Q[ist][k] / e.T[ist][k];
                        }
                    }
                    // PS is quasi-reversible and insensitive to the service law,
                    // so the departure SCV interpolates between the input SCV
                    // and the Poisson value 1
                    e.d2[ist] = e.sat[ist] ? 1.0 : 1 + (1 - usum * usum) * (a2sum - 1);
                } else if (sched[ist] == SCHED_FCFS) {
                    double[] mu_ist = new double[K];
                    double rhosum = 0.0;
                    for (int k = 0; k < K; k++) {
                        mu_ist[k] = Double.isNaN(rates[ist][k]) ? 0.0 : rates[ist][k];
                        double rc = a1[ist][k] / (GlobalConstants.FineTol + rates[ist][k]);
                        if (!Double.isNaN(rc)) {
                            rhosum += rc;
                        }
                    }
                    int mi = (int) nservers[ist];
                    double rho_ist = rhosum / mi;
                    if (lambda_ist <= 0) {
                        e.d2[ist] = 1.0;
                    } else if (rho_ist < 1 - tol) {
                        double alpha_mi;
                        if (rho_ist > 0.7) {
                            alpha_mi = (Math.pow(rho_ist, (double) mi) + rho_ist) / 2;
                        } else {
                            alpha_mi = FastMath.pow(rho_ist, (mi + 1) / 2.0);
                        }
                        double mubar = lambda_ist / rho_ist;
                        double c2 = -1.0;
                        for (int r = 0; r < K; r++) {
                            if (mu_ist[r] > 0) {
                                c2 += a1[ist][r] / lambda_ist * Math.pow(mubar / mi / mu_ist[r], 2.0) * (scv[ist][r] + 1);
                            }
                        }
                        double Wiq = (alpha_mi / mubar) * 1 / (1 - rho_ist) * (a2sum + c2) / 2;
                        for (int k = 0; k < K; k++) {
                            if (a1[ist][k] > 0 && mu_ist[k] > 0) {
                                e.Q[ist][k] = a1[ist][k] / mu_ist[k] + a1[ist][k] * Wiq;
                            }
                        }
                        e.d2[ist] = 1 + rho_ist * rho_ist * (c2 - 1) / Math.sqrt((double) mi)
                                + (1 - rho_ist * rho_ist) * (a2sum - 1);
                    } else {
                        e.sat[ist] = true;
                        for (int k = 0; k < K; k++) {
                            e.Q[ist][k] = njobs[k];
                        }
                        e.d2[ist] = 1.0;
                    }
                    for (int k = 0; k < K; k++) {
                        e.T[ist][k] = a1[ist][k];
                        if (e.T[ist][k] > 0) {
                            e.U[ist][k] = e.T[ist][k] * S[ist][k] / nservers[ist];
                            e.R[ist][k] = e.Q[ist][k] / e.T[ist][k];
                        }
                    }
                }
            }
            return e;
        }
    }

    private static final class Eval {
        final double[][] Q;
        final double[][] U;
        final double[][] R;
        final double[][] T;
        final boolean[] sat;
        double[] d2;

        Eval(int M, int K) {
            Q = new double[M][K];
            U = new double[M][K];
            R = new double[M][K];
            T = new double[M][K];
            sat = new boolean[M];
        }
    }

    public static double qna_superpos(Matrix lambda, Matrix a2) {
        return jline.api.da.Da_traffic_superpos.da_traffic_superpos(lambda, a2);
    }
}
