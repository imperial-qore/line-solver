/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.fluid.analyzers;

import jline.GlobalConstants;
import jline.io.ErrorId;
import jline.io.LineNumericalException;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.solvers.fluid.moments.FluidLyapunov;
import jline.solvers.fluid.moments.FluidNonHyperbolicException;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.util.FastMath;

import java.util.List;

import static jline.api.mam.Map_pie.map_pie;
import static jline.api.sn.SnHasOpenClasses.snHasOpenClasses;
import static jline.api.sn.SnRtStations.snRtStations;

/**
 * Refined mean-field (O(1/N)) steady state of the matrix fluid drift,
 * {@code options.method="ddpp"} (alias {@code "fld.ddpp"}).
 *
 * <p>The model is read as a density-dependent population process whose size N
 * is the total closed population: the state is the job count of every
 * (station, class, phase) coordinate and a jump moving a job from a to b has
 * rate theta_a(x)*W(a,b), with theta_a = x_a*min(1, c_i/X_i) (x_a at an
 * infinite server). The family scales every population and finite server count
 * together, so the fixed point x* and the correction V are N-independent in job
 * counts. Gast and Van Houdt (POMACS 1(2), 2017) give E[X] = x* + V + O(1/N),
 * with J*W + W*J' + Q = 0 and V = -J^{-1}*(1/2)*H:W, both solved on an
 * orthonormal basis of the jump span. The rates are refined to the same order,
 * so the corrected throughputs satisfy flow balance exactly.</p>
 *
 * <p>The correction is nonzero only at a saturated MULTICLASS PS/FCFS share: a
 * single-class network gives V = 0 (piecewise-linear drift for exponential
 * service, vanishing Hessian contraction for phase-type service, so the result
 * is insensitive beyond the mean). MATLAB twin: {@code solver_fluid_ddpp.m} and
 * {@code fluid_ddpp_admits.m}; the fixed point is found by the same
 * pseudo-transient continuation, so the codebases agree.</p>
 */
public class DdppAnalyzer implements FluidAnalyzer {

    private static final double EPS = 2.220446049250313e-16;

    /** Stop once the fixed point has passed the hyperbolicity checks (see {@link #hyperbolic}). */
    private boolean probe = false;

    private Matrix xvecIt;
    /** The fluid fixed point x* (before the correction). */
    public double[] xFluid;
    /** The O(1/N) correction V in job counts. */
    public double[] V;
    /** Fluid metrics at x*, for comparison with the refined result. */
    public Matrix QNfluid, UNfluid, TNfluid;
    /** Total closed population N. */
    public double N;

    /** A refusal: the identifier and the message, or null when admitted. */
    public static final class Refusal {
        public final ErrorId errorId;
        public final String reason;

        Refusal(ErrorId errorId, String reason) {
            this.errorId = errorId;
            this.reason = reason;
        }

        /** Throws the refusal as the exception class its category names. */
        public RuntimeException toException() {
            if (errorId.is(ErrorId.NUMERICAL)) {
                return new LineNumericalException(errorId, reason);
            }
            return new LineUnsupportedException(errorId, reason);
        }
    }

    /**
     * The model class of 'ddpp', decided statically. Mirrors
     * {@code fluid_ddpp_admits.m}: closed classes only, INF/PS/FCFS stations
     * (FCFS with exponential service at one rate for every class), renewal PH
     * service, steady state, no load dependence, and the moment_maxstate cap.
     *
     * @return null when admitted, otherwise the refusal
     */
    public static Refusal admits(NetworkStruct sn, SolverOptions options) {
        if (sn.nodetype != null) {
            for (NodeType nt : sn.nodetype) {
                if (nt == NodeType.Transition || nt == NodeType.Place) {
                    return new Refusal(ErrorId.unsupported("Transition"),
                            "The 'ddpp' method has no drift for a stochastic Petri net. Use options.method=\"dae\".");
                }
            }
            for (NodeType nt : sn.nodetype) {
                if (nt == NodeType.Cache) {
                    return new Refusal(ErrorId.unsupported("Cache"),
                            "The 'ddpp' method does not support caching stations. Use options.method=\"rmf\".");
                }
            }
            for (NodeType nt : sn.nodetype) {
                if (nt == NodeType.Fork || nt == NodeType.Join) {
                    return new Refusal(ErrorId.unsupported("Fork"),
                            "The 'ddpp' method does not support fork-join models.");
                }
            }
        }
        if (snHasOpenClasses(sn)) {
            return new Refusal(ErrorId.unsupported("OpenClass"),
                    "The 'ddpp' method supports closed models only: its system size N is the total closed "
                    + "population. Use options.method=\"minnormal\" for open or mixed models.");
        }
        if (options.timespan != null && options.timespan.length > 1 && Double.isFinite(options.timespan[1])) {
            return new Refusal(ErrorId.unsupported("Analysis"),
                    "The 'ddpp' method corrects the STATIONARY mean only, so it has no transient. Leave "
                    + "options.timespan[1] infinite, or use options.method=\"matrix\" for a trajectory.");
        }
        if (options.config != null && (options.config.rate_traj_mmat != null
                || options.config.nhpp_sched != null || options.config.rate_sched != null)) {
            return new Refusal(ErrorId.unsupported("Analysis"),
                    "The 'ddpp' method needs an autonomous drift, but options.config makes the rates time-varying.");
        }
        if (sn.lldscaling != null && !sn.lldscaling.isEmpty()) {
            for (int i = 0; i < sn.lldscaling.getNumRows(); i++) {
                for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                    if (FastMath.abs(sn.lldscaling.get(i, j) - 1) > GlobalConstants.Zero) {
                        return new Refusal(ErrorId.unsupported("LoadDependence"),
                                "The 'ddpp' method does not evaluate load dependence. Use options.method=\"closing\".");
                    }
                }
            }
        }
        int M = sn.nstations;
        int K = sn.nclasses;
        int nstate = 0;
        for (int i = 0; i < M; i++) {
            Station station = sn.stations.get(i);
            SchedStrategy sched = sn.sched.get(station);
            if (!(sched == SchedStrategy.INF || sched == SchedStrategy.PS || sched == SchedStrategy.FCFS)) {
                return new Refusal(ErrorId.unsupported(SchedStrategy.toFeature(sched)),
                        String.format("The 'ddpp' method supports INF, PS and FCFS stations only, and station %d uses %s.",
                                i + 1, SchedStrategy.toText(sched)));
            }
            double fcfsRate = Double.NaN;
            for (int r = 0; r < K; r++) {
                JobClass jc = sn.jobclasses.get(r);
                MatrixCell proc = procOf(sn, station, jc);
                if (Double.isNaN(sn.rates.get(i, r)) || sn.phases.get(i, r) == 0 || proc == null || proc.size() < 2) {
                    continue;
                }
                ProcessType pt = (sn.procid == null || sn.procid.get(station) == null)
                        ? null : sn.procid.get(station).get(jc);
                if (pt == ProcessType.MAP || pt == ProcessType.MMPP2 || pt == ProcessType.NHPP
                        || pt == ProcessType.MAPT || pt == ProcessType.PHT) {
                    return new Refusal(ErrorId.unsupported("Distribution"),
                            String.format("The 'ddpp' method needs a renewal phase-type service, and class %d at "
                                    + "station %d has a %s process.", r + 1, i + 1, ProcessType.toText(pt)));
                }
                int nph = proc.get(0).getNumRows();
                nstate += nph;
                if (sched == SchedStrategy.FCFS) {
                    if (nph > 1) {
                        return new Refusal(ErrorId.unsupported("SchedStrategy_FCFS"),
                                String.format("The 'ddpp' method takes an FCFS station only with exponential service, "
                                        + "where its stationary counts are those of PS, and class %d at station %d "
                                        + "has a %d-phase service.", r + 1, i + 1, nph));
                    }
                    double rate = sn.rates.get(i, r);
                    if (Double.isNaN(fcfsRate)) {
                        fcfsRate = rate;
                    } else if (FastMath.abs(rate - fcfsRate) > 1e-10 * FastMath.max(1, fcfsRate)) {
                        return new Refusal(ErrorId.unsupported("SchedStrategy_FCFS"),
                                String.format("The 'ddpp' method takes an FCFS station only with one service rate for "
                                        + "every class, where its stationary counts are those of PS, and station %d "
                                        + "serves at rates %g and %g.", i + 1, fcfsRate, rate));
                    }
                }
            }
        }
        int maxstate = (options.config == null || options.config.moment_maxstate <= 0)
                ? 200 : options.config.moment_maxstate;
        if (nstate > maxstate) {
            return new Refusal(ErrorId.numerical("StateSpace"),
                    String.format("The phase-resolved state has %d coordinates, above the moment_maxstate limit of %d "
                            + "that bounds the Lyapunov solve.", nstate, maxstate));
        }
        return null;
    }

    private static MatrixCell procOf(NetworkStruct sn, Station station, JobClass jc) {
        if (sn.proc == null || sn.proc.get(station) == null) {
            return null;
        }
        return sn.proc.get(station).get(jc);
    }

    /** A (station, class) pair carries coordinates when it has a PH service process. */
    private static boolean active(NetworkStruct sn, int i, int r) {
        Station station = sn.stations.get(i);
        if (sn.sched.get(station) == SchedStrategy.EXT || Double.isNaN(sn.rates.get(i, r))
                || sn.phases.get(i, r) == 0) {
            return false;
        }
        MatrixCell proc = procOf(sn, station, sn.jobclasses.get(r));
        if (proc == null || proc.size() < 2 || proc.get(0) == null || proc.get(1) == null) {
            return false;
        }
        return !proc.get(0).hasNaN() && !proc.get(1).hasNaN();
    }

    private static double[] pieOf(NetworkStruct sn, int i, int r, MatrixCell proc) {
        Station station = sn.stations.get(i);
        JobClass jc = sn.jobclasses.get(r);
        Matrix pie = null;
        if (sn.pie != null && sn.pie.get(station) != null) {
            pie = sn.pie.get(station).get(jc);
        }
        if (pie == null || pie.isEmpty()) {
            pie = map_pie(proc.get(0), proc.get(1));
        }
        double[] out = new double[pie.length()];
        for (int k = 0; k < out.length; k++) {
            out[k] = pie.get(k);
        }
        return out;
    }

    /**
     * Does the fluid fixed point admit the 1/N expansion? {@link #admits} is
     * static, but smoothness and exponential stability of the fixed point are a
     * property of the numbers: a closed Delay -> FCFS repairman with N = 3,
     * think rate 1 and service rate 2 puts exactly one job at the single server,
     * on the kink of min(1, c/X). The support gate asks this after the static
     * predicate, so findSolver does not offer a run that would refuse. Runs the
     * analysis up to its hyperbolicity checks. Call it only once {@link #admits}
     * has accepted the model. MATLAB twin: {@code fluid_ddpp_hyperbolic.m}.
     *
     * @return null when the fixed point is hyperbolic, otherwise the refusal
     */
    public static Refusal hyperbolic(NetworkStruct sn, SolverOptions options) {
        DdppAnalyzer a = new DdppAnalyzer();
        a.probe = true;
        try {
            a.analyze(sn, options, null);
        } catch (LineNumericalException e) {
            return new Refusal(e.getErrorId(), e.getMessage());
        }
        return null;
    }

    @Override
    public void analyze(NetworkStruct sn, SolverOptions options, SolverResult result) {
        long t0 = System.nanoTime();
        int M = sn.nstations;
        int K = sn.nclasses;

        Refusal ref = admits(sn, options);
        if (ref != null) {
            throw ref.toException();
        }

        // state encoding: one coordinate per (station, class, phase)
        int[][] start = new int[M][K];
        int[][] len = new int[M][K];
        int n = 0;
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                start[i][r] = n;
                if (active(sn, i, r)) {
                    len[i][r] = procOf(sn, sn.stations.get(i), sn.jobclasses.get(r)).get(1).getNumRows();
                    n += len[i][r];
                }
            }
        }
        int[] st = new int[n];
        int[] cl = new int[n];
        double[] exitRate = new double[n];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                if (len[i][r] == 0) {
                    continue;
                }
                Matrix D1 = procOf(sn, sn.stations.get(i), sn.jobclasses.get(r)).get(1);
                for (int k = 0; k < len[i][r]; k++) {
                    int a = start[i][r] + k;
                    st[a] = i;
                    cl[a] = r;
                    double s = 0;
                    for (int kk = 0; kk < D1.getNumCols(); kk++) {
                        s += D1.get(k, kk);
                    }
                    exitRate[a] = s;
                }
            }
        }

        // jump rates per unit theta, self-loops dropped
        Matrix P = snRtStations(sn).getLeft();
        double[][] Woff = new double[n][n];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                if (len[i][r] == 0) {
                    continue;
                }
                Matrix D0 = procOf(sn, sn.stations.get(i), sn.jobclasses.get(r)).get(0);
                for (int k = 0; k < len[i][r]; k++) {
                    int a = start[i][r] + k;
                    for (int kk = 0; kk < len[i][r]; kk++) {
                        if (kk != k && D0.get(k, kk) > 0) {
                            Woff[a][start[i][r] + kk] += D0.get(k, kk);
                        }
                    }
                    if (exitRate[a] <= 0) {
                        continue;
                    }
                    for (int j = 0; j < M; j++) {
                        for (int s = 0; s < K; s++) {
                            double p = P.get(i * K + r, j * K + s);
                            if (p <= 0 || len[j][s] == 0) {
                                continue;
                            }
                            double[] pie = pieOf(sn, j, s, procOf(sn, sn.stations.get(j), sn.jobclasses.get(s)));
                            for (int kk = 0; kk < len[j][s]; kk++) {
                                int b = start[j][s] + kk;
                                if (b != a && pie[kk] > 0) {
                                    Woff[a][b] += exitRate[a] * p * pie[kk];
                                }
                            }
                        }
                    }
                }
            }
        }
        double[][] Wd = new double[n][n];
        double rateScale = 1e-12;
        for (int a = 0; a < n; a++) {
            double rs = 0;
            for (int b = 0; b < n; b++) {
                Wd[a][b] = Woff[a][b];
                rs += Woff[a][b];
            }
            Wd[a][a] -= rs;
            for (int b = 0; b < n; b++) {
                rateScale = FastMath.max(rateScale, FastMath.abs(Wd[a][b]));
            }
        }

        double[] c = new double[M];
        int[][] members = new int[M][];
        for (int i = 0; i < M; i++) {
            c[i] = sn.nservers.get(i, 0);
            int cnt = 0;
            for (int a = 0; a < n; a++) {
                if (st[a] == i) {
                    cnt++;
                }
            }
            members[i] = new int[cnt];
            cnt = 0;
            for (int a = 0; a < n; a++) {
                if (st[a] == i) {
                    members[i][cnt++] = a;
                }
            }
        }

        // reduced basis: orthonormal span of the jump directions (column-major find order)
        int nj = 0;
        for (int b = 0; b < n; b++) {
            for (int a = 0; a < n; a++) {
                if (Woff[a][b] > 0) {
                    nj++;
                }
            }
        }
        Matrix Djump = new Matrix(n, nj);
        int e = 0;
        for (int b = 0; b < n; b++) {
            for (int a = 0; a < n; a++) {
                if (Woff[a][b] > 0) {
                    Djump.set(a, e, -1);
                    Djump.set(b, e, Djump.get(b, e) + 1);
                    e++;
                }
            }
        }
        Matrix Pb = FluidLyapunov.orth(Djump);
        int d = Pb.getNumCols();
        Matrix PbT = Pb.transpose();
        Matrix WdT = toMatrix(Wd).transpose();

        // initial state: each class population on its reference station, entry phases
        double[] x = new double[n];
        double Ntot = 0;
        for (int r = 0; r < K; r++) {
            double Nr = sn.njobs.get(0, r);
            if (!(Double.isFinite(Nr) && Nr > 0)) {
                continue;
            }
            int refst = (int) sn.refstat.get(r, 0);
            if (len[refst][r] == 0) {
                throw new LineUnsupportedException(ErrorId.input("Model"), String.format(
                        "Class %d has no service process at its reference station, so its population has no "
                        + "coordinate to start from.", r + 1));
            }
            double[] pie = pieOf(sn, refst, r, procOf(sn, sn.stations.get(refst), sn.jobclasses.get(r)));
            for (int k = 0; k < len[refst][r]; k++) {
                x[start[refst][r] + k] += Nr * pie[k];
            }
            Ntot += Nr;
        }

        // fixed point: pseudo-transient continuation, then Newton on the reduced system
        int iterMax = FastMath.max(100, options.iter_max);
        double tolF = 1e-12 * rateScale * FastMath.max(1, Ntot);
        double h = 1 / rateScale;
        double hmax = 1e10 / rateScale;
        double[] F = matvec(WdT, theta(x, members, c));
        double nF = normInf(F);
        int iters = 0;
        while (nF > tolF && iters < iterMax) {
            iters++;
            Matrix J = WdT.mult(dtheta(x, members, c));
            Matrix A = J.copy();
            A.scaleEq(-1);
            for (int a = 0; a < n; a++) {
                A.set(a, a, A.get(a, a) + 1 / h);
            }
            double[] dx = solve(A, F);
            double alpha = stepLimit(x, dx);
            for (int a = 0; a < n; a++) {
                x[a] = FastMath.max(0, x[a] + alpha * dx[a]);
            }
            double[] Fnew = matvec(WdT, theta(x, members, c));
            double nFnew = normInf(Fnew);
            double ratio = nF / FastMath.max(nFnew, Double.MIN_NORMAL);
            h = FastMath.min(hmax, h * FastMath.min(10, FastMath.max(0.5, ratio)));
            F = Fnew;
            nF = nFnew;
        }
        for (int polish = 0; polish < 3 && d > 0; polish++) {
            Matrix Jr = PbT.mult(WdT.mult(dtheta(x, members, c))).mult(Pb);
            if (rcondEst(Jr) < EPS) {
                break;
            }
            double[] rdx = solve(Jr, matvec(PbT, F));
            double[] dx = matvec(Pb, rdx);
            for (int a = 0; a < n; a++) {
                dx[a] = -dx[a];
            }
            double alpha = stepLimit(x, dx);
            for (int a = 0; a < n; a++) {
                x[a] = FastMath.max(0, x[a] + alpha * dx[a]);
            }
            F = matvec(WdT, theta(x, members, c));
        }
        nF = normInf(F);
        if (!(nF <= 1e3 * tolF)) {
            throw new LineNumericalException(ErrorId.numerical("NonConvergence"), String.format(
                    "The fluid fixed point was not found in %d continuation steps (drift residual %.3g against a "
                    + "tolerance of %.3g).", iters, nF, 1e3 * tolF));
        }

        // the expansion needs a smooth, hyperbolic fixed point
        for (int i = 0; i < M; i++) {
            if (Double.isFinite(c[i]) && members[i].length > 0) {
                double Xi = 0;
                for (int a : members[i]) {
                    Xi += x[a];
                }
                if (FastMath.abs(Xi - c[i]) <= 1e-6 * FastMath.max(1, c[i])) {
                    throw new FluidNonHyperbolicException(String.format(
                            "The fluid fixed point puts %.6g jobs at station %d, which has %d servers: the drift has a "
                            + "kink there, so the 1/N expansion has no Jacobian to expand around. Use "
                            + "options.method=\"minnormal\" or an exact solver.", Xi, i + 1, (int) c[i]));
                }
            }
        }
        Matrix Dth = dtheta(x, members, c);
        Matrix J = WdT.mult(Dth);
        Matrix Jr = d > 0 ? PbT.mult(J).mult(Pb) : new Matrix(0, 0);
        if (d > 0) {
            double maxRe = Double.NEGATIVE_INFINITY;
            List<Complex> ev = Jr.eig();
            for (Complex z : ev) {
                maxRe = FastMath.max(maxRe, z.getReal());
            }
            if (maxRe >= -FastMath.sqrt(EPS) * rateScale) {
                throw new FluidNonHyperbolicException(String.format(
                        "The fluid fixed point is not exponentially stable on the reachable subspace (largest "
                        + "Jacobian eigenvalue has real part %g), so the stationary covariance and the 1/N "
                        + "correction do not exist.", maxRe));
            }
        }
        if (probe) {
            return;
        }

        // noise covariance and its Lyapunov solve on the jump span
        double[] th0 = theta(x, members, c);
        Matrix Qn = new Matrix(n, n);
        for (int a = 0; a < n; a++) {
            for (int b = 0; b < n; b++) {
                double rj = th0[a] * Woff[a][b];
                if (rj == 0) {
                    continue;
                }
                Qn.set(a, a, Qn.get(a, a) + rj);
                Qn.set(b, b, Qn.get(b, b) + rj);
                Qn.set(a, b, Qn.get(a, b) - rj);
                Qn.set(b, a, Qn.get(b, a) - rj);
            }
        }
        Matrix Sigma = new Matrix(n, n);
        if (d > 0) {
            Matrix Qr = PbT.mult(Qn).mult(Pb);
            symmetrise(Qr);
            // Matrix.sylv(A,B,C) solves A*X + X*B = -C
            Matrix Wr = Matrix.sylv(Jr, Jr.transpose(), Qr);
            symmetrise(Wr);
            Sigma = Pb.mult(Wr).mult(PbT);
            symmetrise(Sigma);
        }

        // Hessian contraction and the correction
        double[] bh = hessContract(x, members, c, Sigma);
        double[] bvec = matvec(WdT, bh);
        double[] Vc = new double[n];
        if (d > 0) {
            double[] rv = solve(Jr, matvec(PbT, bvec));
            double[] pv = matvec(Pb, rv);
            for (int a = 0; a < n; a++) {
                Vc[a] = -pv[a];
            }
        }
        double normV = norm2(Vc);
        double normX = norm2(x);
        if (normV > 0.5 * FastMath.max(normX, FastMath.sqrt(EPS))) {
            throw new LineNumericalException(ErrorId.numerical("Accuracy"), String.format(
                    "The 1/N correction (norm %.3g) is not small against the fluid fixed point (norm %.3g), so the "
                    + "expansion is outside its range of validity at this population.", normV, normX));
        }
        double[] dthV = matvec(Dth, Vc);
        double[] thR = new double[n];
        double[] xR = new double[n];
        for (int a = 0; a < n; a++) {
            thR[a] = th0[a] + dthV[a] + bh[a];
            xR[a] = x[a] + Vc[a];
        }

        // metrics
        Matrix[] refined = metrics(xR, thR, st, cl, exitRate, c, M, K, sn);
        Matrix[] fluid = metrics(x, th0, st, cl, exitRate, c, M, K, sn);
        result.QN = refined[0];
        result.UN = refined[1];
        result.TN = refined[2];
        result.RN = new Matrix(M, K);
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                if (result.TN.get(i, r) > 0) {
                    result.RN.set(i, r, result.QN.get(i, r) / result.TN.get(i, r));
                }
            }
        }
        this.QNfluid = fluid[0];
        this.UNfluid = fluid[1];
        this.TNfluid = fluid[2];
        this.xFluid = x;
        this.V = Vc;
        this.N = Ntot;

        this.xvecIt = new Matrix(1, n);
        for (int a = 0; a < n; a++) {
            this.xvecIt.set(0, a, xR[a]);
        }
        double tEnd = 1 / rateScale;
        result.t = new Matrix(2, 1);
        result.t.set(1, 0, tEnd);
        result.QNt = new Matrix[M][K];
        result.UNt = new Matrix[M][K];
        result.TNt = new Matrix[M][K];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                result.QNt[i][r] = new Matrix(2, 1);
                result.UNt[i][r] = new Matrix(2, 1);
                result.TNt[i][r] = new Matrix(2, 1);
                for (int s = 0; s < 2; s++) {
                    result.QNt[i][r].set(s, 0, result.QN.get(i, r));
                    result.UNt[i][r].set(s, 0, result.UN.get(i, r));
                    result.TNt[i][r].set(s, 0, result.TN.get(i, r));
                }
            }
        }
        result.method = "ddpp";
        result.runtime = (System.nanoTime() - t0) / 1.0e9;
    }

    @Override
    public Matrix getXVecIt() {
        return xvecIt;
    }

    private static Matrix[] metrics(double[] x, double[] th, int[] st, int[] cl, double[] exitRate, double[] c,
                                    int M, int K, NetworkStruct sn) {
        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        for (int a = 0; a < x.length; a++) {
            int i = st[a];
            int r = cl[a];
            QN.set(i, r, QN.get(i, r) + x[a]);
            TN.set(i, r, TN.get(i, r) + exitRate[a] * th[a]);
            if (Double.isFinite(c[i])) {
                UN.set(i, r, UN.get(i, r) + th[a] / c[i]);
            }
        }
        for (int i = 0; i < M; i++) {
            if (sn.sched.get(sn.stations.get(i)) == SchedStrategy.INF) {
                for (int r = 0; r < K; r++) {
                    UN.set(i, r, QN.get(i, r));
                }
            }
        }
        return new Matrix[]{QN, UN, TN};
    }

    private static double[] theta(double[] x, int[][] members, double[] c) {
        double[] th = x.clone();
        for (int i = 0; i < members.length; i++) {
            if (members[i].length == 0 || !Double.isFinite(c[i])) {
                continue;
            }
            double X = 0;
            for (int a : members[i]) {
                X += x[a];
            }
            if (X > c[i]) {
                for (int a : members[i]) {
                    th[a] = c[i] * x[a] / X;
                }
            }
        }
        return th;
    }

    private static Matrix dtheta(double[] x, int[][] members, double[] c) {
        int n = x.length;
        Matrix D = Matrix.eye(n);
        for (int i = 0; i < members.length; i++) {
            if (members[i].length == 0 || !Double.isFinite(c[i])) {
                continue;
            }
            double X = 0;
            for (int a : members[i]) {
                X += x[a];
            }
            if (X > c[i]) {
                for (int a : members[i]) {
                    for (int b : members[i]) {
                        D.set(a, b, c[i] * ((a == b ? 1.0 / X : 0.0) - x[a] / (X * X)));
                    }
                }
            }
        }
        return D;
    }

    private static double[] hessContract(double[] x, int[][] members, double[] c, Matrix Sigma) {
        double[] bh = new double[x.length];
        for (int i = 0; i < members.length; i++) {
            if (members[i].length == 0 || !Double.isFinite(c[i])) {
                continue;
            }
            double X = 0;
            for (int a : members[i]) {
                X += x[a];
            }
            if (X > c[i]) {
                double tot = 0;
                double[] row = new double[members[i].length];
                for (int p = 0; p < members[i].length; p++) {
                    for (int b : members[i]) {
                        row[p] += Sigma.get(members[i][p], b);
                    }
                    tot += row[p];
                }
                for (int p = 0; p < members[i].length; p++) {
                    int a = members[i][p];
                    bh[a] = c[i] * (-row[p] / (X * X) + x[a] * tot / (X * X * X));
                }
            }
        }
        return bh;
    }

    private static double stepLimit(double[] x, double[] dx) {
        double alpha = 1;
        double m = Double.POSITIVE_INFINITY;
        for (int a = 0; a < x.length; a++) {
            if (dx[a] < 0 && x[a] + dx[a] < 0) {
                m = FastMath.min(m, -x[a] / dx[a]);
            }
        }
        if (m < Double.POSITIVE_INFINITY) {
            alpha = FastMath.min(1, 0.9 * m);
        }
        return alpha;
    }

    private static double rcondEst(Matrix A) {
        // 1-norm condition reciprocal; a singular matrix gives 0
        try {
            Matrix Ai = A.inv();
            double na = norm1(A);
            double ni = norm1(Ai);
            if (!Double.isFinite(ni) || na == 0) {
                return 0;
            }
            return 1 / (na * ni);
        } catch (RuntimeException ex) {
            return 0;
        }
    }

    private static double norm1(Matrix A) {
        double m = 0;
        for (int j = 0; j < A.getNumCols(); j++) {
            double s = 0;
            for (int i = 0; i < A.getNumRows(); i++) {
                s += FastMath.abs(A.get(i, j));
            }
            m = FastMath.max(m, s);
        }
        return m;
    }

    private static Matrix toMatrix(double[][] a) {
        int n = a.length;
        Matrix m = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (a[i][j] != 0) {
                    m.set(i, j, a[i][j]);
                }
            }
        }
        return m;
    }

    private static double[] matvec(Matrix A, double[] v) {
        double[] out = new double[A.getNumRows()];
        for (int i = 0; i < A.getNumRows(); i++) {
            double s = 0;
            for (int j = 0; j < A.getNumCols(); j++) {
                s += A.get(i, j) * v[j];
            }
            out[i] = s;
        }
        return out;
    }

    private static double[] solve(Matrix A, double[] b) {
        Matrix bm = new Matrix(b.length, 1);
        for (int i = 0; i < b.length; i++) {
            bm.set(i, 0, b[i]);
        }
        Matrix xm = A.leftMatrixDivide(bm);
        double[] out = new double[b.length];
        for (int i = 0; i < b.length; i++) {
            out[i] = xm.get(i, 0);
        }
        return out;
    }

    private static double normInf(double[] v) {
        double m = 0;
        for (double z : v) {
            m = FastMath.max(m, FastMath.abs(z));
        }
        return m;
    }

    private static double norm2(double[] v) {
        double s = 0;
        for (double z : v) {
            s += z * z;
        }
        return FastMath.sqrt(s);
    }

    private static void symmetrise(Matrix A) {
        int n = A.getNumRows();
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double v = 0.5 * (A.get(i, j) + A.get(j, i));
                A.set(i, j, v);
                A.set(j, i, v);
            }
        }
    }
}
