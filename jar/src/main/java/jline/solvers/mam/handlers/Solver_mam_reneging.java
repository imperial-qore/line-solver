/**
 * @file MAM MAP/M/s+G reneging queue solver (Gursoy, Mehr, Akar)
 *
 * @since LINE 3.0
 */
package jline.solvers.mam.handlers;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import jline.api.mam.Map_cdf;
import jline.api.mam.Map_lambda;
import jline.api.mam.Map_mean;
import jline.api.mam.Map_pie;
import jline.api.mam.Mfq_multiregime;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ImpatienceType;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.mam.MAMResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * The reneging arm of MATLAB {@code solver_mam_retrial}: the MAP/M/s+G queue
 * whose waiting jobs abandon after a generally distributed patience, solved as
 * the multi-regime Markov fluid queue of O. Gursoy, K. A. Mehr and N. Akar,
 * "The MAP/M/s + G Call Center Model with Generally Distributed Patience Times".
 *
 * <p>THE FLUID IS THE VIRTUAL WAITING TIME. The background chain is (busy
 * servers, MAP phase), s+1 blocks of MAP phases; the last block has drift +1
 * and stands for the work an admitted arrival adds, every other block drift -1.
 * The patience CDF is quantized into {@code mapmsg_quantization} regimes spanning
 * [0, T], T the 1-1e-4 quantile of the patience; an arrival that finds virtual
 * wait in regime k balks with the patience CDF at the regime's representative
 * wait (midpoint, T for the tail [T, inf)), which is the abandonment of a FCFS
 * queue since the virtual wait IS the wait that arrival would see.
 *
 * <p>MATLAB solves the fluid queue with the MAPMsG library's {@code MRMFQSolver};
 * this port solves the same queue with {@link Mfq_multiregime} (Kankaya and Akar,
 * the method MRMFQSolver implements) and reads the per-regime state masses off
 * its distribution function. The two agree to round-off: on M/M/3+M,
 * MAP/M/3+M and M/M/4+Erlang-2 the native-python MRMFQ port and this
 * construction coincide to 1e-14.
 *
 * <p>The struct field read is {@code sn.impatienceProc}, the (D0,D1) pair
 * MATLAB also exposes as {@code sn.patienceProc}. Network.refreshImpatience fills
 * it for a Markovian patience only, so a Det, Gamma, Lognormal, Pareto, Uniform
 * or Weibull patience reaches no regime grid and is refused by name.
 */
public final class Solver_mam_reneging {
    private Solver_mam_reneging() {}

    /** Default regime count, MATLAB {@code convertPatienceToRegimes}. */
    public static final int DEFAULT_QUANTIZATION = 81;

    /** What {@code mam_reneging_applicable} returns: indices, or why the shape is not met. */
    public static final class RenegingInfo {
        public boolean ok = false;
        public int sourceIdx = -1;
        public int queueIdx = -1;
        public int classIdx = -1;
        public int nServers = 0;
        public double serviceRate = 0.0;
        public String errorMsg = "";
    }

    /** The (D0,D1) patience law at (station ist, class r), or null when none is carried. */
    public static MatrixCell patienceProc(NetworkStruct sn, int ist, int r) {
        if (sn.impatienceProc == null) {
            return null;
        }
        Map<JobClass, MatrixCell> byClass = sn.impatienceProc.get(sn.stations.get(ist));
        if (byClass == null) {
            return null;
        }
        MatrixCell p = byClass.get(sn.jobclasses.get(r));
        if (p == null || p.size() < 2 || p.get(0) == null || p.get(1) == null) {
            return null;
        }
        return p;
    }

    private static ImpatienceType impatienceClass(NetworkStruct sn, int ist, int r) {
        if (sn.impatienceClass == null) {
            return null;
        }
        Map<JobClass, ImpatienceType> byClass = sn.impatienceClass.get(sn.stations.get(ist));
        return byClass == null ? null : byClass.get(sn.jobclasses.get(r));
    }

    /**
     * True when some station-class pair declares RENEGING impatience together
     * with a patience law. Mirrors MATLAB {@code mam_has_reneging_patience}.
     */
    public static boolean hasRenegingPatience(NetworkStruct sn) {
        if (sn == null || sn.impatienceClass == null) {
            return false;
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            for (int r = 0; r < sn.nclasses; r++) {
                if (impatienceClass(sn, ist, r) == ImpatienceType.RENEGING && patienceProc(sn, ist, r) != null) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * True when some station-class pair declares RENEGING impatience, with or
     * without a patience law the struct can carry. A RENEGING pair whose law is
     * not Markovian has no impatienceProc entry, and the gates must still see it:
     * read off hasRenegingPatience alone, such a model would fall through to
     * dec.source and be solved with the patience ignored.
     */
    public static boolean declaresReneging(NetworkStruct sn) {
        if (sn == null || sn.impatienceClass == null) {
            return false;
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            for (int r = 0; r < sn.nclasses; r++) {
                if (impatienceClass(sn, ist, r) == ImpatienceType.RENEGING) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Is this model the MAP/M/s+G shape the analyzer solves? Mirrors MATLAB
     * {@code mam_reneging_applicable}; the error messages are its own.
     */
    public static RenegingInfo renegingApplicable(NetworkStruct sn) {
        RenegingInfo info = new RenegingInfo();
        for (int k = 0; k < sn.nclasses; k++) {
            if (Double.isFinite(sn.njobs.get(k))) {
                info.errorMsg = "MAPMsG requires open queueing model.";
                return info;
            }
        }
        if (sn.nclasses > 1) {
            info.errorMsg = "MAPMsG currently supports single class only.";
            return info;
        }
        info.classIdx = 0;
        int sourceIdx = -1;
        int queueIdx = -1;
        for (int ist = 0; ist < sn.nstations; ist++) {
            NodeType nt = sn.nodetype.get((int) sn.stationToNode.get(ist));
            if (nt == NodeType.Source) {
                sourceIdx = ist;
            } else if (nt == NodeType.Queue) {
                if (queueIdx < 0) {
                    queueIdx = ist;
                } else {
                    info.errorMsg = "MAPMsG requires single queue station.";
                    return info;
                }
            }
        }
        if (sourceIdx < 0) {
            info.errorMsg = "No Source node found.";
            return info;
        }
        if (queueIdx < 0) {
            info.errorMsg = "No Queue node found.";
            return info;
        }
        info.sourceIdx = sourceIdx;
        info.queueIdx = queueIdx;
        if (sn.impatienceClass == null) {
            info.errorMsg = "No patience/impatience configuration found.";
            return info;
        }
        if (impatienceClass(sn, queueIdx, info.classIdx) != ImpatienceType.RENEGING) {
            info.errorMsg = "Queue does not have reneging configured.";
            return info;
        }
        if (patienceProc(sn, queueIdx, info.classIdx) == null) {
            // a declared law that is not Markovian is named, so the refusal says what to change
            Map<JobClass, jline.lang.constant.ProcessType> types =
                    sn.impatienceType == null ? null : sn.impatienceType.get(sn.stations.get(queueIdx));
            jline.lang.constant.ProcessType pt = types == null ? null : types.get(sn.jobclasses.get(info.classIdx));
            if (pt != null) {
                info.errorMsg = "The patience of this class is " + jline.lang.constant.ProcessType.toText(pt)
                        + ", not a Markovian law (the patience must be a Markovian law: "
                        + "Exp, Erlang, HyperExp, Coxian, APH or PH).";
            } else {
                info.errorMsg = "No patience distribution for this class (the patience must be a Markovian law: "
                        + "Exp, Erlang, HyperExp, Coxian, APH or PH).";
            }
            return info;
        }
        Station q = sn.stations.get(queueIdx);
        if (sn.sched.get(q) != SchedStrategy.FCFS) {
            info.errorMsg = "MAPMsG requires FCFS scheduling.";
            return info;
        }
        JobClass jc = sn.jobclasses.get(info.classIdx);
        MatrixCell svc = sn.proc.get(q) == null ? null : sn.proc.get(q).get(jc);
        if (svc == null || svc.size() < 2 || svc.get(0) == null) {
            info.errorMsg = "Invalid service process.";
            return info;
        }
        if (svc.get(0).getNumRows() != 1) {
            info.errorMsg = "MAPMsG requires exponential service (single-phase).";
            return info;
        }
        info.serviceRate = -svc.get(0).get(0, 0);
        info.nServers = (int) sn.nservers.get(queueIdx);
        Station s = sn.stations.get(sourceIdx);
        MatrixCell arv = sn.proc.get(s) == null ? null : sn.proc.get(s).get(jc);
        if (arv == null || arv.size() < 2 || arv.get(0) == null || arv.get(1) == null) {
            info.errorMsg = "Invalid arrival process.";
            return info;
        }
        info.ok = true;
        return info;
    }

    /** Smallest T = mean * 1.25^k with P(patience > T) <= 1e-4. */
    static double patienceHorizon(Matrix P0, Matrix P1) {
        double T = Map_mean.map_mean(P0, P1);
        while (Map_cdf.map_cdf(P0, P1, Matrix.singleton(T)).get(0, 0) < 1 - 1e-4) {
            T = T * 1.25;
        }
        return T;
    }

    /** Virtual wait standing for each regime: the midpoints of [B(k), B(k+1)], then T for the tail. */
    static double[] regimeRepresentatives(double[] B) {
        int n = B.length;
        double[] v = new double[n];
        for (int k = 0; k < n - 1; k++) {
            v[k] = (B[k] + B[k + 1]) / 2;
        }
        v[n - 1] = B[n - 1];
        return v;
    }

    /** E[min(v, P)] = alpha (-S)^-1 (I - expm(S v)) e for a phase-type patience P = (alpha, S = D0). */
    static double[] patienceMeanMin(Matrix P0, Matrix P1, double[] v) {
        int n = P0.getNumRows();
        Matrix alpha = Map_pie.map_pie(P0, P1);
        Matrix e = Matrix.ones(n, 1);
        Matrix negS = P0.scale(-1.0);
        double[] m = new double[v.length];
        for (int k = 0; k < v.length; k++) {
            Matrix rhs = Matrix.eye(n).sub(P0.scale(v[k]).expm()).mult(e);
            m[k] = alpha.mult(negS.leftMatrixDivide(rhs)).get(0, 0);
        }
        return m;
    }

    private static void setBlock(Matrix A, int r0, int c0, Matrix B, double scale) {
        for (int i = 0; i < B.getNumRows(); i++) {
            for (int j = 0; j < B.getNumCols(); j++) {
                A.set(r0 + i, c0 + j, A.get(r0 + i, c0 + j) + scale * B.get(i, j));
            }
        }
    }

    /** Solve the MAP/M/s+G queue. */
    public static MAMResult solver_mam_reneging(NetworkStruct sn, SolverOptions options, RenegingInfo info) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix RN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        Matrix CN = new Matrix(1, K);
        Matrix XN = new Matrix(1, K);

        int src = info.sourceIdx, q = info.queueIdx, r = info.classIdx;
        JobClass jc = sn.jobclasses.get(r);
        MatrixCell arv = sn.proc.get(sn.stations.get(src)).get(jc);
        Matrix C = arv.get(0);
        Matrix D = arv.get(1);
        int m = C.getNumRows();
        double mu = info.serviceRate;
        int s = info.nServers;

        MatrixCell pat = patienceProc(sn, q, r);
        Matrix P0 = pat.get(0);
        Matrix P1 = pat.get(1);

        int Qz = DEFAULT_QUANTIZATION;
        if (options != null && options.config != null && options.config.mapmsg_quantization > 0) {
            Qz = options.config.mapmsg_quantization;
        }
        if (Qz < 2) {
            // one regime leaves no grid between 0 and T: linspace(0, T, 1) is T alone, and the
            // abandonment would be read at T for every wait
            throw new IllegalArgumentException("options.config.mapmsg_quantization must be at least 2, got " + Qz);
        }
        // regimes of the patience CDF, MATLAB convertPatienceToRegimes
        double T = patienceHorizon(P0, P1);
        double[] BL = new double[Qz];
        for (int k = 0; k < Qz; k++) {
            BL[k] = T * k / (Qz - 1);  // linspace(0, T, Qz)
        }
        BL[Qz - 1] = T;
        double[] vrep = regimeRepresentatives(BL);
        Matrix cdf = Map_cdf.map_cdf(P0, P1, new Matrix(new double[][]{vrep}));
        double[] ga = new double[Qz];  // ga[k] is MATLAB ga(k+2)
        for (int k = 0; k < Qz; k++) {
            ga[k] = cdf.get(0, k);
        }

        int n = (s + 1) * m;
        Matrix I = Matrix.eye(m);
        // boundary generator at level 0
        Matrix Qy0 = new Matrix(n, n);
        for (int row = 1; row <= s + 1; row++) {
            int rs = (row - 1) * m;
            if (row == 1) {
                setBlock(Qy0, rs, rs, C, 1.0);
                setBlock(Qy0, rs, rs + m, D, 1.0);
            } else if (row == s + 1) {
                setBlock(Qy0, rs, rs, I, -(row - 1) * mu);
                setBlock(Qy0, rs, rs - m, I, (row - 1) * mu);
            } else {
                setBlock(Qy0, rs, rs, C, 1.0);
                setBlock(Qy0, rs, rs, I, -(row - 1) * mu);
                setBlock(Qy0, rs, rs - m, I, (row - 1) * mu);
                setBlock(Qy0, rs, rs + m, D, 1.0);
            }
        }
        // per-regime generators, with abandonment on arrival
        List<Matrix> Qy = new ArrayList<Matrix>();
        for (int k = 0; k < Qz; k++) {
            Matrix Qk = new Matrix(n, n);
            int rs = (s - 1) * m;
            setBlock(Qk, rs, rs, D, ga[k]);
            setBlock(Qk, rs, rs, C, 1.0);
            setBlock(Qk, rs, rs + m, D, 1.0 - ga[k]);
            int rs2 = s * m;
            setBlock(Qk, rs2, rs2, I, -s * mu);
            setBlock(Qk, rs2, rs2 - m, I, s * mu);
            Qy.add(Qk);
        }
        double[] Rd = new double[n];
        for (int i = 0; i < n; i++) {
            Rd[i] = (i >= n - m) ? 1.0 : -1.0;
        }
        List<double[]> R = new ArrayList<double[]>();
        List<double[]> Rt = new ArrayList<double[]>();
        List<Matrix> Qt = new ArrayList<Matrix>();
        Qt.add(Qy0);
        Rt.add(Rd);
        for (int k = 0; k < Qz; k++) {
            R.add(Rd);
            Rt.add(Rd);
            Qt.add(Qy.get(k));
        }
        // thresholds: B(1) dropped, 1e7 appended, as MATLAB solveReneging
        double[] B = new double[Qz];
        for (int k = 0; k < Qz - 1; k++) {
            B[k] = BL[k + 1];
        }
        B[Qz - 1] = 10000000;
        double[] cdfpts = new double[Qz + 1];
        cdfpts[0] = 0.0;
        for (int k = 0; k < Qz; k++) {
            cdfpts[k + 1] = B[k];
        }
        Matrix[] res = Mfq_multiregime.mfq_multiregime(Qy, R, Qt, Rt, B, new double[0], cdfpts);
        Matrix F = res[2];   // P(X < p)
        Matrix Fm = res[3];  // P(X <= p)

        // Per-state mass on regime d is P(X < B(d)) - P(X <= B(d-1)); the atom at 0 is P(X <= 0).
        double[] lmap = new double[m];
        for (int i = 0; i < m; i++) {
            double acc = 0.0;
            for (int j = 0; j < m; j++) {
                acc += D.get(i, j);
            }
            lmap[i] = acc;
        }
        double[] meanMin = patienceMeanMin(P0, P1, vrep);
        int norm = s * m;
        double totalMass = 0.0, abandon = 0.0, queued = 0.0;
        for (int i = 0; i < n; i++) {
            totalMass += Fm.get(0, i) * lmap[i % m];
        }
        for (int d = 0; d < Qz; d++) {
            for (int i = 0; i < norm; i++) {
                double mass = (F.get(d + 1, i) - Fm.get(d, i)) * lmap[i % m];
                totalMass += mass;
                abandon += ga[d] * mass;
                queued += meanMin[d] * mass;
            }
        }
        double abandonProb = abandon / totalMass;
        double expectedQueued = queued / totalMass;

        // pi*D1*e, the stationary arrival rate
        double lambda = Map_lambda.map_lambda(C, D);
        // Abandoning customers occupy the waiting room too, so QLen = busy servers + lambda * E[min(V, P)]
        // (Little on the waiting room) and RespT = QLen / Tput, as SolverCTMC reports a reneging station.
        double tput = lambda * (1 - abandonProb);
        TN.set(q, r, tput);
        UN.set(q, r, tput / (mu * s));
        QN.set(q, r, tput / mu + lambda * expectedQueued);
        RN.set(q, r, QN.get(q, r) / tput);
        XN.set(0, r, tput);
        CN.set(0, r, RN.get(q, r));

        MAMResult result = new MAMResult();
        result.QN = QN;
        result.UN = UN;
        result.RN = RN;
        result.TN = TN;
        result.CN = CN;
        result.XN = XN;
        result.iter = Qz;
        result.method = "reneging";
        return result;
    }
}
