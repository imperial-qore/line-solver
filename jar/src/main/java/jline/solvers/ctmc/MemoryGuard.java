package jline.solvers.ctmc;

import java.io.File;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.BufferedReader;
import java.lang.management.ManagementFactory;
import java.lang.reflect.Method;
import java.util.Map;
import java.util.Properties;

import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.util.matrix.Matrix;
import jline.util.Maths;

import org.ejml.data.DMatrixSparseCSC;
import org.ejml.data.DMatrixSparseTriplet;
import org.ejml.ops.DConvertMatrixStruct;
import org.ejml.sparse.FillReducing;
import org.ejml.sparse.csc.factory.DecompositionFactory_DSCC;
import org.ejml.interfaces.decomposition.LUSparseDecomposition_F64;

/**
 * Hardware-aware, profiling-calibrated memory guard for {@link SolverCTMC}.
 *
 * Replaces the historical hard-coded state-space size threshold with a model
 * that (a) probes the memory actually available to this process and (b)
 * calibrates the per-state cost of a sparse steady-state solve by profiling
 * EJML's sparse LU once, caching the fitted power law per machine in the
 * temp directory. Mirrors the MATLAB (ctmc_memory_gate.m / lineGetAvailableMemory.m)
 * and Python-native (memory_guard.py) implementations, sharing the same model.
 *
 * Java 8 compatible: no var, no List.of, no switch expressions.
 */
public final class MemoryGuard {

    private MemoryGuard() {}

    /** Bytes charged per stored factor nonzero (8 value + 8 index, amortized). */
    private static final double BYTES_PER_NZ = 16.0;
    /** Default fraction of available memory the solver may target. */
    public static final double DEFAULT_SAFETY_FRACTION = 0.6;
    /** Lattice sides (n = g*g states) used to fit the fill power law. */
    private static final int CALIB_G1 = 40;
    private static final int CALIB_G2 = 80;
    /** Fallback power law if calibration cannot run. */
    private static final double FALLBACK_ALPHA = BYTES_PER_NZ * 8.0;
    private static final double FALLBACK_BETA = 1.3;
    /** Conservative available memory (bytes) when the probe fails. */
    private static final double FALLBACK_AVAIL_BYTES = 1.0 * 1024 * 1024 * 1024;

    /** Result of a gate decision. */
    public static final class GateResult {
        public final boolean ok;
        public final String message;
        public GateResult(boolean ok, String message) {
            this.ok = ok;
            this.message = message;
        }
    }

    /** Calibrated power-law coefficients. */
    private static final class Calibration {
        double alphaMem;
        double betaMem;
        double alphaT;
        double betaT;
        String sig;
    }

    // in-JVM memo so repeated solves in one session skip disk I/O
    private static Calibration cachedCalibration = null;

    /**
     * Portable memory budget probe (bytes). Because CTMC data is allocated on
     * the JVM heap, the binding constraint is the heap headroom, further capped
     * by free physical memory (queried via the OperatingSystemMXBean, which is
     * implemented on all platforms). Never throws; returns a conservative
     * constant if nothing can be determined.
     */
    public static double getAvailableMemoryBytes() {
        Runtime rt = Runtime.getRuntime();
        double heapHeadroom = (double) rt.maxMemory()
                - (double) (rt.totalMemory() - rt.freeMemory());
        if (heapHeadroom <= 0) {
            heapHeadroom = FALLBACK_AVAIL_BYTES;
        }
        double freePhysical = queryFreePhysicalBytes();
        if (freePhysical > 0) {
            return Math.min(heapHeadroom, freePhysical);
        }
        return heapHeadroom;
    }

    private static double queryFreePhysicalBytes() {
        try {
            java.lang.management.OperatingSystemMXBean bean =
                    ManagementFactory.getOperatingSystemMXBean();
            // see _kb/06-solver-catalog.md for rationale
            String[] candidates = {"getFreeMemorySize", "getFreePhysicalMemorySize"};
            for (int i = 0; i < candidates.length; i++) {
                try {
                    Method m = bean.getClass().getMethod(candidates[i]);
                    m.setAccessible(true);
                    Object v = m.invoke(bean);
                    if (v instanceof Long) {
                        long lv = ((Long) v).longValue();
                        if (lv > 0) {
                            return (double) lv;
                        }
                    }
                } catch (ReflectiveOperationException | RuntimeException ignore) {
                    // getter absent on this JVM, or module-inaccessible (InaccessibleObjectException): try the next one
                }
            }
        } catch (SecurityException ignore) {
            // no management bean under this security manager: -1 means "unknown"
        }
        return -1;
    }

    private static String machineSignature() {
        String arch = System.getProperty("os.arch", "unknown");
        String os = System.getProperty("os.name", "unknown");
        int cores = Runtime.getRuntime().availableProcessors();
        return arch + "|" + cores + "|" + os;
    }

    private static File cacheFile() {
        String tmp = System.getProperty("java.io.tmpdir", ".");
        return new File(tmp, "line_ctmc_calib_java.properties");
    }

    /**
     * Worst-case log-size of the CTMC state space induced by sn: stars-and-bars
     * job placements per class over the stations that keep no ordered buffer
     * (open classes truncated at the cutoff), times the class-sequence
     * multiplicity of every order-preserving buffer (taken per priority level at
     * FCFSPRIO and LCFSPRIO, whose buffers are priority-canonical), times the service-phase
     * multiplicity at each station, times one routing pointer per (node,class)
     * doing RROBIN (over the outlinks) or WRROBIN (over the positions of the
     * weighted cycle). Mirrors MATLAB ctmc_state_space_logsize.m and
     * Python state_space_log_size.
     *
     * @param sn      the network structure, after PH conversion
     * @param options solver options carrying the cutoff
     * @return the natural log of the worst-case number of states
     */
    public static double stateSpaceLogSize(NetworkStruct sn, SolverOptions options) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix NK = sn.njobs;

        double cutoffScalar = 0;
        Matrix cutoffMat = options.getCutoffMatrix(M, K);
        for (int ci = 0; ci < cutoffMat.getNumRows(); ci++) {
            for (int cj = 0; cj < cutoffMat.getNumCols(); cj++) {
                double cv = cutoffMat.get(ci, cj);
                if (!Double.isInfinite(cv) && cv > cutoffScalar) {
                    cutoffScalar = cv;
                }
            }
        }
        if (cutoffScalar <= 0) {
            // Same default the CTMC analyzer installs for open/mixed models.
            cutoffScalar = Math.ceil(Math.pow(6000, 1.0 / (M * K)));
        }

        // ORDERED BUFFERS, computed EXACTLY. A station outside the share family
        // keeps the class SEQUENCE of the jobs it holds. Omitting the factor
        // priced gallery_mmap1_multiclass at 726 states against 225840
        // enumerated; BOUNDING it instead of computing it double counts (the
        // sequence term already places the jobs it orders) and refused a working
        // model. The joint sum counts placement and ordering together. A
        // G-network signal never occupies a buffer slot.
        boolean[] isBuffered = new boolean[K];
        int Kb = 0;
        for (int k = 0; k < K; k++) {
            boolean sig = sn.issignal != null && k < sn.issignal.getNumElements()
                    && sn.issignal.get(k) != 0;
            isBuffered[k] = !sig;
            if (isBuffered[k]) {
                Kb++;
            }
        }
        // PREEMPT FAMILY. A preempt-family station stores the phase of EVERY job it
        // holds, the buffered ones as [class, phase] pairs (State.fromMarginal), so a
        // class-k job there is phasessz(i,k) states on its own. Pricing only the jobs
        // in service let a FCFSPRPRIO queue with an Erlang-2 class be read as 6862
        // states at cutoff 6 against 148863 enumerated. Such a station enters the
        // ordered DP even with a single buffered class, carrying the per-job phase
        // weight there.
        int nOrd = 0;
        for (int i = 0; i < M; i++) {
            if (isOrderedStation(sn, i, Kb)) {
                nOrd++;
            }
        }

        double logNstates = 0;
        boolean[][] never = neverOccupies(sn, M, K);
        // MATCHING (FCFM). The local state is the ordered word of WAITING jobs,
        // and the waiting classes are always pairwise incompatible, since an
        // arrival compatible with a waiting job leaves with it. Pricing the
        // station as an ordered FCFS buffer counted every word over all K
        // classes: a complete graph on 3 classes at capacity 12 read 7.97e5
        // states against the 37 the generator enumerates, 21 GB under the byte
        // model. The station is therefore taken out of the placement and
        // ordering terms and priced by its words.
        double logMatch = 0.0;
        for (int i = 0; i < M; i++) {
            if (schedOf(sn, i) == SchedStrategy.FCFM) {
                for (int k = 0; k < K; k++) {
                    never[i][k] = true;
                }
                logMatch += matchingLogWords(sn, i, K);
            }
        }
        double[] nkEff = new double[K];
        for (int k = 0; k < K; k++) {
            nkEff[k] = Double.isInfinite(NK.get(k)) ? cutoffScalar : NK.get(k);
            // A class no station admits holds no job anywhere, so its population
            // is zero rather than the cutoff. Leaving it at the cutoff made the
            // class occupy ordered buffers it can never enter; see neverOccupies.
            if (nkEff[k] > 0 && admittingStations(sn, never, k, 0, M) == 0) {
                nkEff[k] = 0;
            }
        }

        // CLOSED CHAINS THAT SWITCH CLASS. Their population is conserved per CHAIN, not per class: LINE gives the reference
        // class all N jobs and the switch targets none, so per-class terms placed N jobs over the reference class's stations
        // and NONE over the targets' (closed cache loop 2880 against 4320, switching tandem N=3 4 against 10). Such a chain
        // is ONE population unit: its N jobs spread over every (station, class) pair it can occupy, and at an ordered station
        // the DP sums over the chain's class mixes there. Each class of the chain may hold up to N jobs, which also bounds
        // its phase and capacity terms (python memory_guard, MATLAB ctmc_state_space_logsize; rule in _kb/06).
        int[] unitOf = new int[K];
        java.util.Arrays.fill(unitOf, -1);
        java.util.List<int[]> unitCls = new java.util.ArrayList<int[]>();
        if (sn.chains != null && !sn.chains.isEmpty()) {
            for (int c = 0; c < sn.chains.getNumRows(); c++) {
                java.util.List<Integer> cl = new java.util.ArrayList<Integer>();
                for (int k = 0; k < Math.min(K, sn.chains.getNumCols()); k++) {
                    if (sn.chains.get(c, k) != 0 && Double.isFinite(NK.get(k))
                            && admittingStations(sn, never, k, 0, M) > 0) {
                        cl.add(k);
                    }
                }
                if (cl.size() > 1) {
                    double tot = 0;
                    int[] arr = new int[cl.size()];
                    for (int j = 0; j < arr.length; j++) {
                        arr[j] = cl.get(j);
                        tot += NK.get(arr[j]);
                    }
                    for (int k : arr) {
                        nkEff[k] = tot;
                        unitOf[k] = unitCls.size();
                    }
                    unitCls.add(arr);
                }
            }
        }
        for (int k = 0; k < K; k++) {
            if (unitOf[k] < 0) {
                unitOf[k] = unitCls.size();
                unitCls.add(new int[]{k});
            }
        }
        PlacementCtx x = new PlacementCtx();
        x.sn = sn;
        x.never = never;
        x.M = M;
        x.K = K;
        x.NK = NK;
        x.isBuffered = isBuffered;
        x.Kb = Kb;
        x.nOrd = nOrd;
        x.unitOf = unitOf;
        x.unitCls = unitCls;
        x.LW = phaseLogWeights(sn, never, M, K, nkEff);

        // A CACHE'S IN-TRANSIT SLOT holds no job or one job of any class visiting the cache. A closed job held there is NOT
        // at a station, so it is taken out of its chain's population; multiplying the placements by (1 + nin) counted that
        // job twice and read the closed cache loop at 2x truth. An open job's truncated population is not reduced.
        java.util.List<int[]> transit = cacheTransitClasses(sn, K);
        int nt = transit.size();
        int[][] optUnit = new int[nt][];
        double[][] optWeight = new double[nt][];
        double combos = 1;
        for (int t = 0; t < nt; t++) {
            java.util.List<Integer> us = new java.util.ArrayList<Integer>();
            java.util.List<Double> ws = new java.util.ArrayList<Double>();
            us.add(-1); // the empty slot
            ws.add(1.0);
            for (int k : transit.get(t)) {
                int u = unitOf[k];
                int at = us.indexOf(u);
                if (at < 0) {
                    us.add(u);
                    ws.add(1.0);
                } else {
                    ws.set(at, ws.get(at) + 1.0);
                }
            }
            optUnit[t] = new int[us.size()];
            optWeight[t] = new double[us.size()];
            for (int j = 0; j < us.size(); j++) {
                optUnit[t][j] = us.get(j);
                optWeight[t][j] = ws.get(j);
            }
            combos *= us.size();
        }
        if (nt == 0 || combos > 4096) {
            logNstates += placementBlock(x, nkEff);
            for (int t = 0; t < nt; t++) {
                logNstates += Math.log(1 + transit.get(t).length);
            }
        } else {
            java.util.List<Double> vals = new java.util.ArrayList<Double>();
            int[] pick = new int[nt];
            while (true) {
                double[] nk = nkEff.clone();
                double lw = 0;
                boolean ok = true;
                for (int t = 0; t < nt; t++) {
                    int u = optUnit[t][pick[t]];
                    if (u < 0) {
                        continue;
                    }
                    lw += Math.log(optWeight[t][pick[t]]);
                    int[] cls = unitCls.get(u);
                    if (Double.isFinite(NK.get(cls[0]))) {
                        for (int k : cls) {
                            nk[k] -= 1;
                        }
                        if (nk[cls[0]] < 0) {
                            ok = false;
                        }
                    }
                }
                if (ok) {
                    vals.add(lw + placementBlock(x, nk));
                }
                int pos = 0;
                while (pos < nt && pick[pos] == optUnit[pos].length - 1) {
                    pick[pos] = 0;
                    pos++;
                }
                if (pos == nt) {
                    break;
                }
                pick[pos]++;
            }
            double top = Double.NEGATIVE_INFINITY;
            for (double v : vals) {
                top = Math.max(top, v);
            }
            double acc = 0;
            for (double v : vals) {
                acc += Math.exp(v - top);
            }
            logNstates += top + Math.log(acc);
        }

        if (sn.phasessz != null && !sn.phasessz.isEmpty()) {
            for (int i = 0; i < Math.min(M, sn.phasessz.getNumRows()); i++) {
                SchedStrategy sched = null;
                if (sn.stations != null && i < sn.stations.size() && sn.sched != null) {
                    sched = sn.sched.get(sn.stations.get(i));
                }
                if (sched != SchedStrategy.EXT) {
                    continue; // priced with the placements, see phaseLogWeights
                }
                for (int k = 0; k < Math.min(K, sn.phasessz.getNumCols()); k++) {
                    double p = sn.phasessz.get(i, k);
                    if (!Double.isFinite(p) || p <= 1 || !admits(sn, never, i, k)) {
                        continue; // a pair the class never occupies has no phase to keep
                    }
                    double m;
                    if (sched == SchedStrategy.EXT) {
                        m = 1;
                    } else if (isShareScheduling(sched)) {
                        m = nkEff[k];
                    } else {
                        // nservers may be stored as a row or a column: index linearly.
                        double c = (sn.nservers != null && i < sn.nservers.getNumElements())
                                ? sn.nservers.get(i) : 1;
                        m = Math.min(nkEff[k], c);
                    }
                    if (!Double.isFinite(m)) {
                        m = nkEff[k];
                    }
                    logNstates += Maths.factln(m + p - 1) - Maths.factln(p - 1) - Maths.factln(m);
                }
            }
        }

        if (sn.routing != null && sn.connmatrix != null && !sn.connmatrix.isEmpty()) {
            for (int ind = 0; ind < Math.min(sn.nnodes, sn.connmatrix.getNumRows()); ind++) {
                int nout = 0;
                for (int j = 0; j < sn.connmatrix.getNumCols(); j++) {
                    if (sn.connmatrix.get(ind, j) != 0) {
                        nout++;
                    }
                }
                if (sn.nodes == null || ind >= sn.nodes.size()) {
                    continue;
                }
                Map<JobClass, RoutingStrategy> perClass = sn.routing.get(sn.nodes.get(ind));
                if (perClass == null) {
                    continue;
                }
                int nrr = 0;
                for (Map.Entry<JobClass, RoutingStrategy> e : perClass.entrySet()) {
                    RoutingStrategy rs = e.getValue();
                    if (rs == RoutingStrategy.RROBIN) {
                        nrr++;
                    } else if (rs == RoutingStrategy.WRROBIN) {
                        // A WRROBIN pointer is a POSITION in the weighted cycle (each
                        // outlink repeated by its rounded weight, State.spaceLocalVars),
                        // so it takes as many values as the cycle is long: weights [3 1]
                        // give 4 positions over 2 links. Pricing it at log(nout)
                        // under-counted the space whenever a weight exceeded 1.
                        int ncyc = nout;
                        NodeParam np = sn.nodeparam == null ? null : sn.nodeparam.get(sn.nodes.get(ind));
                        if (np != null && np.weightedOutlinks != null) {
                            Matrix wol = np.weightedOutlinks.get(e.getKey());
                            if (wol != null && wol.length() > 0) {
                                ncyc = (int) wol.length();
                            }
                        }
                        if (ncyc > 1) {
                            logNstates += Math.log(ncyc);
                        }
                    }
                }
                if (nrr > 0 && nout > 1) {
                    logNstates += nrr * Math.log(nout);
                }
            }
        }
        logNstates += cacheContentLogSize(sn, K);
        // TRUNCATED FORK-JOIN. An open chain through a Fork, or a quorum join, is
        // solved over T = cutoff sibling tags (ModelAdapter.fjtag), and every tag can
        // sit at every station of its branch: the reachable space carries the set
        // (sharing station) or the sequence (ordered station) of tags held there,
        // which the placement count above never sees.
        logNstates += fjTagLogSize(sn, cutoffScalar);
        return logNstates + logMatch;
    }

    /**
     * Log of an upper bound on the words a Matching (FCFM) station can hold.
     *
     * A word is a sequence of at most W (class, patience phase) pairs whose
     * classes are pairwise incompatible. Every letter after the first is
     * therefore of the first letter's class or of a class incompatible with it,
     * so with p_k patience phases for class k and b_k = p_k + the sum of p_j
     * over the j incompatible with k, words &lt;= 1 + sum_k p_k * sum_{n&lt;W} b_k^n.
     * Equality holds when incompatibility is transitive, a complete
     * compatibility graph included. An uncapped station has only the empty
     * word, as MatchingStation.space enumerates it.
     */
    static double matchingLogWords(NetworkStruct sn, int i, int K) {
        int W = jline.lang.state.MatchingStation.capacity(sn, i);
        if (W < 1) {
            return 0.0;
        }
        int ind = (int) sn.stationToNode.get(i);
        boolean[][] G = jline.lang.state.MatchingStation.compatibility(sn, ind);
        double[] ph = new double[K];
        for (int k = 0; k < K; k++) {
            ph[k] = Math.max(1, jline.lang.state.MatchingStation.phases(sn, i, k, false).length);
        }
        double[] terms = new double[K + 1];
        double top = 0.0;
        for (int k = 0; k < K; k++) {
            double b = ph[k];
            for (int j = 0; j < K; j++) {
                if (j != k && !G[k][j]) {
                    b += ph[j];
                }
            }
            double lb = Math.log(b);
            double mx = (W - 1) * lb;
            double acc = 0.0;
            for (int n = 0; n < W; n++) {
                acc += Math.exp(n * lb - mx);
            }
            terms[k + 1] = Math.log(ph[k]) + mx + Math.log(acc);
            top = Math.max(top, terms[k + 1]);
        }
        double acc = 0.0;
        for (int k = 0; k <= K; k++) {
            acc += Math.exp(terms[k] - top);
        }
        return top + Math.log(acc);
    }

    /** Log of the tag configurations of the truncated fork-join sections of {@code sn} (Python _fj_tag_log_size). */
    static double fjTagLogSize(NetworkStruct sn, double cutoff) {
        if (sn.fj == null || sn.fj.isEmpty() || sn.rtnodes == null || sn.rtnodes.isEmpty()
                || Double.isInfinite(cutoff)) {
            return 0.0;
        }
        int K = sn.nclasses;
        int I = sn.nnodes;
        double total = 0.0;
        for (int f = 0; f < Math.min(I, sn.fj.getNumRows()); f++) {
            int j = -1;
            for (int c = 0; c < sn.fj.getNumCols(); c++) {
                if (sn.fj.get(f, c) != 0) {
                    j = c;
                    break;
                }
            }
            if (j < 0) continue;
            for (int r = 0; r < K; r++) {
                java.util.List<Integer> heads = new java.util.ArrayList<Integer>();
                for (int n = 0; n < I; n++) {
                    if (sn.rtnodes.get(f * K + r, n * K + r) > 0) heads.add(n);
                }
                if (heads.size() < 2) continue;
                boolean quorum = jline.api.sn.SnJoinQuorum.snJoinQuorum(sn, sn.nodes.get(j), sn.jobclasses.get(r),
                        heads.size()) < heads.size();
                double nr = sn.njobs.get(r);
                boolean open = Double.isInfinite(nr);
                if (!open && !quorum) continue;
                int T = (int) Math.max(cutoff, open ? 0 : nr);
                java.util.Set<Integer> seen = new java.util.HashSet<Integer>();
                java.util.Deque<Integer> frontier = new java.util.ArrayDeque<Integer>(heads);
                while (!frontier.isEmpty()) {
                    int n = frontier.pop();
                    if (seen.contains(n) || n == j) continue;
                    seen.add(n);
                    for (int m = 0; m < I; m++) {
                        if (sn.rtnodes.get(n * K + r, m * K + r) > 0) frontier.push(m);
                    }
                }
                for (int n : seen) {
                    if (sn.isstation.get(n, 0) != 1.0) continue;
                    SchedStrategy sched = sn.sched.get(sn.stations.get((int) sn.nodeToStation.get(n)));
                    if (isShareScheduling(sched)) {
                        total += T * Math.log(2.0);
                    } else {
                        // sequences of distinct tags: sum_k T!/(T-k)!
                        double acc = 0.0;
                        double term = 1.0;
                        for (int k = 0; k <= T; k++) {
                            if (k > 0) term *= (T - k + 1);
                            acc += term;
                        }
                        total += Math.log(acc);
                    }
                }
            }
        }
        return total;
    }

    /** Model-level context of {@link #placementBlock}: the struct, admission flags, ordered-station count and population units. */
    private static final class PlacementCtx {
        NetworkStruct sn;
        boolean[][] never;
        int M;
        int K;
        Matrix NK;
        boolean[] isBuffered;
        int Kb;
        int nOrd;
        int[] unitOf;
        java.util.List<int[]> unitCls;
        double[][][] LW;
    }

    /**
     * Largest population whose phase-weighted placements are convolved exactly; past it each slot is priced at its
     * largest phase weight, still an upper bound (python memory_guard.PHASE_SERIES_MAX).
     */
    private static final int PHASE_SERIES_MAX = 512;

    /**
     * PHASES ARE PRICED PER PLACEMENT, NOT AT FULL OCCUPANCY. LW[i][k][m] is the log of the phase configurations of m
     * class-k jobs at station i: C(s+P-1, P-1) with s = m at a sharing station and min(m, c) elsewhere. Multiplying every
     * station's factor at its own maximum occupancy, as a separate term, priced configurations in which every station
     * holds the whole population at once: sdroute_twoclasses_closed read 9504 against the 1980 the generator enumerates.
     * A MAP (or MMPP2) class at a FCFS station also keeps its carried phase (the memory local variable): P values while
     * no class-k job is served, determined by the served phase at a single server, and P values beside the pair form
     * (at most P^2 pairs) at a multiserver station. A Source and a preempt-family station weigh 0 here: the source's
     * arrival phase stays a separate factor and the preempt family prices every job's phase in the ordered DP.
     * Twin of MATLAB ctmc_state_space_logsize (LW) and python memory_guard._log_weight.
     */
    private static double[][][] phaseLogWeights(NetworkStruct sn, boolean[][] never, int M, int K, double[] nkEff) {
        int nmax = 0;
        for (int k = 0; k < K; k++) {
            if (Double.isFinite(nkEff[k])) {
                nmax = Math.max(nmax, (int) Math.floor(nkEff[k]));
            }
        }
        double[][][] lw = new double[M][K][nmax + 1];
        for (int i = 0; i < M; i++) {
            SchedStrategy sched = schedOf(sn, i);
            if (sched == SchedStrategy.EXT || isPreemptFamily(sched)) {
                continue;
            }
            // nservers may be stored as a row or a column: index linearly.
            double c = (sn.nservers != null && i < sn.nservers.getNumElements()) ? sn.nservers.get(i) : 1;
            boolean share = isShareScheduling(sched);
            for (int k = 0; k < K; k++) {
                if (!admits(sn, never, i, k)) {
                    continue;
                }
                double p = 1;
                if (sn.phasessz != null && !sn.phasessz.isEmpty() && i < sn.phasessz.getNumRows()
                        && k < sn.phasessz.getNumCols()) {
                    p = sn.phasessz.get(i, k);
                    if (!Double.isFinite(p) || p < 1) {
                        p = 1;
                    }
                }
                boolean isMap = false;
                if (sched == SchedStrategy.FCFS && sn.procid != null && sn.stations != null && sn.jobclasses != null
                        && i < sn.stations.size() && k < sn.jobclasses.size()) {
                    Map<JobClass, ProcessType> row = sn.procid.get(sn.stations.get(i));
                    ProcessType pt = row == null ? null : row.get(sn.jobclasses.get(k));
                    isMap = pt == ProcessType.MAP || pt == ProcessType.MMPP2;
                }
                for (int m = 0; m <= nmax; m++) {
                    double srv = (share || !Double.isFinite(c)) ? m : Math.min(m, c);
                    double v;
                    if (isMap) {
                        if (m == 0) {
                            v = Math.log(p);
                        } else if (Double.isFinite(c) && c <= 1) {
                            v = Maths.factln(srv + p - 1) - Maths.factln(p - 1) - Maths.factln(srv);
                        } else {
                            double pq = p * p;
                            v = Maths.factln(srv + pq - 1) - Maths.factln(pq - 1) - Maths.factln(srv) + Math.log(p);
                        }
                    } else if (p > 1) {
                        v = Maths.factln(srv + p - 1) - Maths.factln(p - 1) - Maths.factln(srv);
                    } else {
                        v = 0;
                    }
                    lw[i][k][m] = v;
                }
            }
        }
        return lw;
    }

    /** Log of C(t+u-1, t), t = 0..n: placements of t jobs over u unit-weight slots. */
    private static double[] logUnitSeries(int u, int n) {
        double[] ser = new double[n + 1];
        if (u <= 0) {
            java.util.Arrays.fill(ser, Double.NEGATIVE_INFINITY);
            ser[0] = 0.0;
            return ser;
        }
        for (int t = 0; t <= n; t++) {
            ser[t] = Maths.factln((double) (t + u - 1)) - Maths.factln((double) (u - 1)) - Maths.factln((double) t);
        }
        return ser;
    }

    /** Log-space convolution of two log series, truncated to degrees 0..n. */
    private static double[] logConv(double[] a, double[] b, int n) {
        double[] out = new double[n + 1];
        for (int t = 0; t <= n; t++) {
            double top = Double.NEGATIVE_INFINITY;
            for (int q = 0; q <= t; q++) {
                if (q < a.length && t - q < b.length) {
                    double v = a[q] + b[t - q];
                    if (v > top) {
                        top = v;
                    }
                }
            }
            if (Double.isInfinite(top)) {
                out[t] = Double.NEGATIVE_INFINITY;
                continue;
            }
            double acc = 0;
            for (int q = 0; q <= t; q++) {
                if (q < a.length && t - q < b.length) {
                    double v = a[q] + b[t - q];
                    if (!Double.isInfinite(v)) {
                        acc += Math.exp(v - top);
                    }
                }
            }
            out[t] = top + Math.log(acc);
        }
        return out;
    }

    /**
     * Log series, t = 0..n, of the weighted placements of t jobs over the (station, class) slots, or null when every
     * slot has unit weight up to n, where the caller's plain binomial applies (python memory_guard._weighted_series).
     */
    private static double[] weightedSeries(PlacementCtx x, java.util.List<int[]> slots, double nD) {
        int n = (int) Math.floor(nD);
        boolean[] isw = new boolean[slots.size()];
        int nw = 0;
        for (int s = 0; s < slots.size(); s++) {
            double[] w = x.LW[slots.get(s)[0]][slots.get(s)[1]];
            for (int m = 0; m <= n && m < w.length; m++) {
                if (w[m] != 0.0) {
                    isw[s] = true;
                    break;
                }
            }
            if (isw[s]) {
                nw++;
            }
        }
        if (nw == 0) {
            return null;
        }
        if (n > PHASE_SERIES_MAX) {
            // every slot at its largest weight (the weight never decreases with m), an upper bound
            double top = 0;
            for (int s = 0; s < slots.size(); s++) {
                if (isw[s]) {
                    top += x.LW[slots.get(s)[0]][slots.get(s)[1]][n];
                }
            }
            double[] ser = logUnitSeries(slots.size(), n);
            for (int t = 0; t <= n; t++) {
                ser[t] += top;
            }
            return ser;
        }
        double[] ser = logUnitSeries(slots.size() - nw, n);
        for (int s = 0; s < slots.size(); s++) {
            if (isw[s]) {
                ser = logConv(ser, x.LW[slots.get(s)[0]][slots.get(s)[1]], n);
            }
        }
        return ser;
    }

    /** The (station, class) slots of class k at the stations admitting it; which stations is chosen by mode. */
    private static java.util.List<int[]> classSlots(PlacementCtx x, int k, int mode) {
        java.util.List<int[]> slots = new java.util.ArrayList<int[]>();
        for (int i = 0; i < x.M; i++) {
            if (!stationInMode(x, i, mode) || !admits(x.sn, x.never, i, k)) {
                continue;
            }
            slots.add(new int[]{i, k});
        }
        return slots;
    }

    /** The (station, class) slots admitted by population unit u, station-major. */
    private static java.util.List<int[]> unitSlots(PlacementCtx x, int u, int mode) {
        java.util.List<int[]> slots = new java.util.ArrayList<int[]>();
        for (int i = 0; i < x.M; i++) {
            if (!stationInMode(x, i, mode)) {
                continue;
            }
            for (int k : x.unitCls.get(u)) {
                if (admits(x.sn, x.never, i, k)) {
                    slots.add(new int[]{i, k});
                }
            }
        }
        return slots;
    }

    private static final int SLOTS_ALL = 0;
    private static final int SLOTS_NON_SOURCE = 1;
    private static final int SLOTS_REMAINING = 2;

    private static boolean stationInMode(PlacementCtx x, int i, int mode) {
        if (mode == SLOTS_NON_SOURCE) {
            return schedOf(x.sn, i) != SchedStrategy.EXT;
        }
        if (mode == SLOTS_REMAINING) {
            return !isOrderedStation(x.sn, i, x.Kb);
        }
        return true;
    }

    /**
     * Log placements of the class-k jobs of a single-class unit: {@link #placementTerm} when every slot has unit phase
     * weight, else the weighted series (AT MOST n open jobs over the non-Source stations, EXACTLY n closed jobs over all).
     */
    private static double classPlacement(PlacementCtx x, int k, double[] nk) {
        boolean isOpen = Double.isInfinite(x.NK.get(k));
        double[] ser = weightedSeries(x, classSlots(x, k, isOpen ? SLOTS_NON_SOURCE : SLOTS_ALL), nk[k]);
        if (ser != null) {
            if (!isOpen) {
                return ser[(int) Math.floor(nk[k])];
            }
            double top = Double.NEGATIVE_INFINITY;
            for (double v : ser) {
                top = Math.max(top, v);
            }
            double acc = 0;
            for (double v : ser) {
                if (!Double.isInfinite(v)) {
                    acc += Math.exp(v - top);
                }
            }
            return top + Math.log(acc);
        }
        return placementTerm(x.sn, x.never, k, x.M, nk[k], isOpen);
    }

    /**
     * Log count of the job placements (and buffer orderings) with per-class populations nkEff (MATLAB ctmc_placement_block).
     * A class of a switching closed chain carries the chain's population, and the chain is placed as one unit.
     */
    private static double placementBlock(PlacementCtx x, double[] nkEff) {
        NetworkStruct sn = x.sn;
        boolean[][] never = x.never;
        int M = x.M;
        int K = x.K;
        Matrix NK = x.NK;
        boolean[] isBuffered = x.isBuffered;
        int Kb = x.Kb;
        int nOrd = x.nOrd;
        double logNstates = 0;
        if (nOrd == 0) {
            for (int u = 0; u < x.unitCls.size(); u++) {
                logNstates += unitPlacement(x, u, nkEff);
            }
        } else {
            for (int k = 0; k < K; k++) {
                if (!isBuffered[k]) {
                    logNstates += classPlacement(x, k, nkEff);
                }
            }
            int[] caps = new int[Kb];
            int[] bufIdx = new int[Kb];
            int ci = 0;
            for (int k = 0; k < K; k++) {
                if (isBuffered[k]) {
                    bufIdx[ci] = k;
                    caps[ci++] = (int) Math.floor(nkEff[k]);
                }
            }
            // population units of the buffered classes; each spreads its leftovers over the share (station, class) pairs it
            // can occupy, a switching chain over all its classes'
            java.util.List<Integer> bunits = new java.util.ArrayList<Integer>();
            int[] bUnitOf = new int[Kb];
            for (int bi = 0; bi < Kb; bi++) {
                int u = x.unitOf[bufIdx[bi]];
                int at = bunits.indexOf(u);
                if (at < 0) {
                    at = bunits.size();
                    bunits.add(u);
                }
                bUnitOf[bi] = at;
            }
            int nU = bunits.size();
            int[] njU = new int[nU];
            int[] mRemU = new int[nU];
            double grid = 1.0;
            for (int j = 0; j < nU; j++) {
                int[] cls = x.unitCls.get(bunits.get(j));
                njU[j] = (int) Math.floor(nkEff[cls[0]]);
                for (int k : cls) {
                    mRemU[j] += admittingRemaining(sn, never, k, M, Kb);
                }
                grid *= njU[j] + 1;
            }
            if (grid <= ORDER_GRID_MAX) {
                java.util.List<int[]> capsList = new java.util.ArrayList<int[]>();
                java.util.List<Double> capTotList = new java.util.ArrayList<Double>();
                java.util.List<double[]> logPhList = new java.util.ArrayList<double[]>();
                java.util.List<int[]> levelList = new java.util.ArrayList<int[]>();
                for (int i2 = 0; i2 < M; i2++) {
                    if (!isOrderedStation(sn, i2, Kb)) {
                        continue;
                    }
                    levelList.add(isPriorityOrdered(schedOf(sn, i2)) ? priorityLevels(sn, isBuffered, caps.length) : null);
                    double[] lph = new double[caps.length];
                    if (isPreemptFamily(schedOf(sn, i2))) {
                        int bp = 0;
                        for (int k = 0; k < K && bp < caps.length; k++) {
                            if (isBuffered[k]) {
                                lph[bp++] = logPhases(sn, i2, k);
                            }
                        }
                    }
                    logPhList.add(lph);
                    int[] per = new int[caps.length];
                    int bk = 0;
                    for (int k = 0; k < K && bk < caps.length; k++) {
                        if (!isBuffered[k]) {
                            continue;
                        }
                        int c = caps[bk];
                        if (sn.classcap != null && i2 < sn.classcap.getNumRows()
                                && k < sn.classcap.getNumCols()
                                && Double.isFinite(sn.classcap.get(i2, k))) {
                            c = Math.min(c, (int) Math.floor(sn.classcap.get(i2, k)));
                        }
                        if (!admits(sn, never, i2, k)) {
                            c = 0;
                        }
                        per[bk++] = c;
                    }
                    capsList.add(per);
                    double ct = Double.POSITIVE_INFINITY;
                    if (sn.cap != null && i2 < sn.cap.getNumElements()
                            && Double.isFinite(sn.cap.get(i2)) && sn.cap.get(i2) >= 0) {
                        ct = Math.floor(sn.cap.get(i2));
                    }
                    capTotList.add(ct);
                }
                int[][] capsPer = new int[capsList.size()][];
                double[] capTot = new double[capTotList.size()];
                double[][] logPhPer = new double[capsList.size()][];
                int[][] levelPer = new int[capsList.size()][];
                int[] serversPer = new int[capsList.size()];
                for (int a2 = 0, i3 = 0; i3 < M; i3++) {
                    if (isOrderedStation(sn, i3, Kb)) {
                        double c = (sn.nservers != null && i3 < sn.nservers.getNumElements()) ? sn.nservers.get(i3) : 1;
                        serversPer[a2++] = Double.isFinite(c) ? (int) c : Integer.MAX_VALUE;
                    }
                }
                for (int a2 = 0; a2 < capsList.size(); a2++) {
                    capsPer[a2] = capsList.get(a2);
                    capTot[a2] = capTotList.get(a2);
                    logPhPer[a2] = logPhList.get(a2);
                    levelPer[a2] = levelList.get(a2);
                }
                // phase weights at the ordered stations, and the weighted placements of each unit over its remaining
                // slots (null where every slot has unit weight)
                double[][][] wp = new double[capsList.size()][][];
                for (int a2 = 0, i3 = 0; i3 < M; i3++) {
                    if (isOrderedStation(sn, i3, Kb)) {
                        wp[a2] = new double[Kb][];
                        for (int bi = 0; bi < Kb; bi++) {
                            wp[a2][bi] = x.LW[i3][bufIdx[bi]];
                        }
                        a2++;
                    }
                }
                double[][] closeLog = new double[nU][];
                for (int j = 0; j < nU; j++) {
                    closeLog[j] = weightedSeries(x, unitSlots(x, bunits.get(j), SLOTS_REMAINING), njU[j]);
                }
                logNstates += logOrderedJoint(capsPer, capTot, njU, bUnitOf, mRemU, logPhPer, levelPer, serversPer,
                        wp, closeLog);
            } else {
                double total = 0;
                for (int c : caps) {
                    total += c;
                }
                for (int i2 = 0; i2 < M; i2++) {
                    if (!isOrderedStation(sn, i2, Kb)) {
                        continue;
                    }
                    // a priority-ordered station orders each level on its own: one geometric
                    // sequence term per level of 2+ buffered classes
                    int[] lev = isPriorityOrdered(schedOf(sn, i2)) ? priorityLevels(sn, isBuffered, Kb) : null;
                    int nlev = lev == null ? 1 : 0;
                    if (lev != null) {
                        for (int l : lev) {
                            nlev = Math.max(nlev, l + 1);
                        }
                    }
                    for (int l = 0; l < nlev; l++) {
                        int kbl = 0;
                        for (int k = 0; k < Kb; k++) {
                            if (lev == null || lev[k] == l) {
                                kbl++;
                            }
                        }
                        if (kbl > 1) { // one class has a single sequence; only a preempt station gets here with it
                            double logKb = Math.log(kbl);
                            logNstates += (total + 1) * logKb - Math.log(kbl - 1)
                                    + Math.log1p(-Math.exp(-(total + 1) * logKb));
                        }
                    }
                }
                for (int k = 0; k < K; k++) {
                    if (isBuffered[k]) {
                        double mk = admittingRemaining(sn, never, k, M, Kb);
                        if (mk >= 1) {
                            double[] ser = weightedSeries(x, classSlots(x, k, SLOTS_REMAINING), nkEff[k]);
                            if (ser != null) {
                                logNstates += ser[(int) Math.floor(nkEff[k])];
                            } else {
                                logNstates += Maths.factln(nkEff[k] + mk - 1)
                                        - Maths.factln(mk - 1) - Maths.factln(nkEff[k]);
                            }
                        }
                    }
                }
                // an ordered station's phases at its largest occupancy (the weight never decreases with m)
                for (int i2 = 0; i2 < M; i2++) {
                    if (isOrderedStation(sn, i2, Kb)) {
                        for (int k = 0; k < K; k++) {
                            if (isBuffered[k]) {
                                logNstates += x.LW[i2][k][(int) Math.floor(nkEff[k])];
                            }
                        }
                    }
                }
                for (int i2 = 0; i2 < M; i2++) {
                    if (isPreemptFamily(schedOf(sn, i2))) {
                        for (int k = 0; k < K; k++) {
                            if (isBuffered[k]) {
                                logNstates += nkEff[k] * logPhases(sn, i2, k);
                            }
                        }
                    }
                }
            }
        }

        return logNstates;
    }

    /**
     * Log placements of population unit u: one class as {@link #placementTerm}, or a switching closed chain's N jobs over
     * its P admitted (station, class) pairs, C(N+P-1, P-1).
     */
    private static double unitPlacement(PlacementCtx x, int u, double[] nk) {
        int[] cls = x.unitCls.get(u);
        if (cls.length == 1) {
            return classPlacement(x, cls[0], nk);
        }
        double n = nk[cls[0]];
        double[] ser = weightedSeries(x, unitSlots(x, u, SLOTS_ALL), n);
        if (ser != null) {
            return ser[(int) Math.floor(n)];
        }
        double P = 0;
        for (int k : cls) {
            P += admittingStations(x.sn, x.never, k, 0, x.M);
        }
        P = Math.max(P, 1);
        return Maths.factln(n + P - 1) - Maths.factln(P - 1) - Maths.factln(n);
    }

    /**
     * Per Cache node with an item count, the classes that visit it, i.e. the classes its in-transit job slot can hold
     * (State.spaceCache).
     */
    private static java.util.List<int[]> cacheTransitClasses(NetworkStruct sn, int K) {
        java.util.List<int[]> transit = new java.util.ArrayList<int[]>();
        if (sn.nodetype == null || sn.nodeparam == null || sn.nodes == null) {
            return transit;
        }
        for (int ind = 0; ind < sn.nodetype.size(); ind++) {
            if (sn.nodetype.get(ind) != NodeType.Cache || ind >= sn.nodes.size()
                    || !(sn.nodeparam.get(sn.nodes.get(ind)) instanceof CacheNodeParam)) {
                continue;
            }
            java.util.List<Integer> cl = new java.util.ArrayList<Integer>();
            if (sn.visits != null && sn.nodeToStateful != null && sn.chains != null) {
                int isf = (int) sn.nodeToStateful.get(ind);
                for (int k = 0; k < K; k++) {
                    int c = -1;
                    for (int ch = 0; ch < sn.chains.getNumRows(); ch++) {
                        if (sn.chains.get(ch, k) > 0) {
                            c = ch;
                            break;
                        }
                    }
                    Matrix v = c >= 0 ? sn.visits.get(c) : null;
                    if (v != null && isf >= 0 && isf < v.getNumRows() && v.get(isf, k) > 1e-12) {
                        cl.add(k);
                    }
                }
            }
            int[] arr = new int[cl.size()];
            for (int j = 0; j < arr.length; j++) {
                arr[j] = cl.get(j);
            }
            transit.add(arr);
        }
        return transit;
    }

    /**
     * Log stars-and-bars placements of one class: AT MOST n open jobs over the non-Source stations admitting it, or
     * EXACTLY n closed jobs over max(admitting, 1) stations (MATLAB ctmc_placement_term).
     */
    private static double placementTerm(NetworkStruct sn, boolean[][] never, int k, int M, double n, boolean isOpen) {
        if (isOpen) {
            int mOpen = 0;
            for (int i = 0; i < M; i++) {
                if (schedOf(sn, i) != SchedStrategy.EXT && admits(sn, never, i, k)) {
                    mOpen++;
                }
            }
            return Maths.factln(n + mOpen) - Maths.factln(mOpen) - Maths.factln(n);
        }
        double mk = Math.max(admittingStations(sn, never, k, 0, M), 1);
        return Maths.factln(n + mk - 1) - Maths.factln(mk - 1) - Maths.factln(n);
    }

    /**
     * Cache content: a Cache keeps the ORDERED placement of C = sum(itemcap) distinct items out of n (State.spaceCache),
     * n!/(n-C)! local states (its in-transit job slot is summed with the placements in stateSpaceLogSize), times the
     * subsets of at most retrievalSystemCapacity of the other n-C items. Leaving it out priced an open LRU cache
     * (10 items, capacity 3) as one local state (MATLAB ctmc_state_space_logsize, factor 5).
     */
    private static double cacheContentLogSize(NetworkStruct sn, int K) {
        double lg = 0;
        if (sn.nodetype == null || sn.nodeparam == null || sn.nodes == null) {
            return lg;
        }
        for (int ind = 0; ind < sn.nodetype.size(); ind++) {
            if (sn.nodetype.get(ind) != NodeType.Cache || ind >= sn.nodes.size()) {
                continue;
            }
            Object np = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(np instanceof CacheNodeParam)) {
                continue;
            }
            CacheNodeParam cp = (CacheNodeParam) np;
            int n = cp.nitems;
            double capSum = cp.itemcap == null ? 0 : cp.itemcap.elementSum();
            int C = (int) Math.min(capSum, n);
            lg += Maths.factln(n) - Maths.factln(n - C);
            // the job in transit is priced with the placements, see cacheTransitClasses
            if (cp.retrievalSystemCapacity > 0) {
                int rest = n - C;
                int smax = Math.min(cp.retrievalSystemCapacity, rest);
                double[] lt = new double[smax + 1];
                double top = Double.NEGATIVE_INFINITY;
                for (int sz = 0; sz <= smax; sz++) {
                    lt[sz] = Maths.factln(rest) - Maths.factln(sz) - Maths.factln(rest - sz);
                    top = Math.max(top, lt[sz]);
                }
                double acc = 0;
                for (double x : lt) {
                    acc += Math.exp(x - top);
                }
                lg += top + Math.log(acc);
            }
        }
        return lg;
    }

    /**
     * How many of stations {@code [from, to)} can hold a job of class k at all.
     *
     * <p>A ZERO per-class capacity means the class is DISABLED there, so it never
     * occupies a slot and the placement term must spread it over the stations that
     * admit it rather than over all M. ld_whittle_bandwidth disables each of its
     * three PS routes for the other two classes; counting all M=4 priced it at
     * C(9,6)^3 = 592704 states, 7852 GB under the quadratic byte model, and the
     * gate refused a model whose true space is 7^3 = 343 and solves at once.
     */
    private static int admittingStations(NetworkStruct sn, boolean[][] never,
                                         int k, int from, int to) {
        int n = 0;
        for (int i = from; i < to; i++) {
            if (!admits(sn, never, i, k)) {
                continue;
            }
            n++;
        }
        return n;
    }

    /** As {@link #admittingStations}, restricted to the NON-ordered stations. */
    private static int admittingRemaining(NetworkStruct sn, boolean[][] never, int k, int M, int Kb) {
        int n = 0;
        for (int i = 0; i < M; i++) {
            if (isOrderedStation(sn, i, Kb)) {
                continue;
            }
            if (!admits(sn, never, i, k)) {
                continue;
            }
            n++;
        }
        return n;
    }

    /** Whether station i can hold a class-k job at all. */
    private static boolean admits(NetworkStruct sn, boolean[][] never, int i, int k) {
        if (sn.classcap != null && i < sn.classcap.getNumRows()
                && k < sn.classcap.getNumCols() && sn.classcap.get(i, k) == 0) {
            return false;
        }
        return !(never != null && i < never.length && k < never[i].length && never[i][k]);
    }

    /**
     * Below this the chain visit ratio of a (station, class) pair is read as zero.
     * A pair the chain never enters carries floating-point noise (~1e-17) rather
     * than an exact 0, and the state space generator uses the same tolerance.
     */
    private static final double VISIT_ZERO_TOL = 1.0e-12;

    /**
     * (M,K) flags: station i provably never holds a class-k job.
     *
     * THE STATE SPACE GENERATOR ALREADY KNOWS THIS, and this class claims to bound
     * what the generator enumerates, so it has to read the same field. The
     * generator sets its per-(node,class) capacity to 0 whenever the chain visit
     * ratio {@code sn.visits.get(c).get(isf, r)} is zero, because a class the
     * routing never delivers to a station cannot be there. Only an SPN PLACE
     * escapes, keeping its declared initial marking, so a Place is left alone here.
     *
     * Reading only {@code sn.classcap} missed all of it: refreshCapacity zeroes a
     * (station,class) pair when its SERVICE RATE is NaN, which says the class is
     * disabled at the station, not that nothing routes to it as that class. A
     * class that exists only as a switch target on some departure arc has a
     * perfectly good service rate everywhere and a visit ratio of zero everywhere:
     * a Source -> FCFS Queue -> Sink model with such a class was priced at 184755
     * states against the 11 the generator enumerates, predicted 17.62 GB, and had
     * the gate refuse a model that solves in 0.05 s.
     *
     * VISIT ROWS ARE STATEFUL-NODE INDEXED, not station indexed, so the station
     * index is mapped through {@code stationToStateful} first. Anything this
     * cannot resolve leaves the pair admitted, which keeps the estimate an upper
     * bound.
     */
    private static boolean[][] neverOccupies(NetworkStruct sn, int M, int K) {
        boolean[][] never = new boolean[M][K];
        if (sn.visits == null || sn.visits.isEmpty() || sn.chains == null || sn.chains.isEmpty()) {
            return never;
        }
        if (sn.stationToStateful == null || sn.stationToStateful.getNumElements() < M) {
            return never;
        }
        for (int i = 0; i < M; i++) {
            if (sn.nodetype != null && sn.stationToNode != null
                    && i < sn.stationToNode.getNumElements()) {
                int nd = (int) sn.stationToNode.get(i);
                if (nd >= 0 && nd < sn.nodetype.size()
                        && sn.nodetype.get(nd) == NodeType.Place) {
                    continue;
                }
            }
            int isf = (int) sn.stationToStateful.get(i);
            for (int k = 0; k < K; k++) {
                int c = -1;
                for (int ci = 0; ci < sn.chains.getNumRows(); ci++) {
                    if (k < sn.chains.getNumCols() && sn.chains.get(ci, k) != 0) {
                        c = ci;
                        break;
                    }
                }
                if (c < 0) {
                    continue;
                }
                Matrix V = sn.visits.get(c);
                if (V == null || V.isEmpty() || isf < 0 || isf >= V.getNumRows()
                        || k >= V.getNumCols()) {
                    continue;
                }
                double v = V.get(isf, k);
                if (!Double.isNaN(v) && !Double.isInfinite(v) && Math.abs(v) < VISIT_ZERO_TOL) {
                    never[i][k] = true;
                }
            }
        }
        return never;
    }

    /** Largest (m_1..m_K) box the exact ordered-buffer DP will walk. */
    private static final double ORDER_GRID_MAX = 1.0e6;

    /**
     * Log count of (placement, ordering) configurations over ALL order-preserving
     * stations at once, POPULATION CONSERVED. capsPer[a][k] bounds class k at
     * ordered station a; capTot[a] bounds the buffer TOTAL there, because a finite
     * station capacity is a slot count and not a per-class bound; njU is the per-unit
     * population to share out and unit u leaves its rest on mRemU[u] share pairs.
     *
     * Cutoff truncates an OPEN class's population IN THE NETWORK, exactly as the
     * plain stars-and-bars term treats it, so open classes are conserved too.
     */
    /**
     * Log number of priority-canonical layouts of occupancy m at an LCFSPRIO station with nsrv servers: the servers hold
     * any split s with sum(s) = min(nsrv, sum(m)), and the buffer m - s is ordered only within each priority level.
     */
    private static double lcfsprioLogOrderings(int[] m, int[] lev, int nsrv) {
        int kb = m.length;
        int t = 0;
        for (int x : m) {
            t += x;
        }
        int ns = Math.min(nsrv, t);
        java.util.List<Double> terms = new java.util.ArrayList<Double>();
        int[] sp = new int[kb];
        while (true) {
            int ssum = 0;
            for (int x : sp) {
                ssum += x;
            }
            if (ssum == ns) {
                double[] tl = new double[kb];
                double lt = 0;
                for (int k = 0; k < kb; k++) {
                    int b = m[k] - sp[k];
                    tl[lev[k]] += b;
                    lt -= Maths.factln(b);
                }
                for (int l = 0; l < kb; l++) {
                    lt += Maths.factln(tl[l]);
                }
                terms.add(lt);
            }
            int pos = 0;
            while (pos < kb && sp[pos] == m[pos]) {
                sp[pos] = 0;
                pos++;
            }
            if (pos == kb) {
                break;
            }
            sp[pos]++;
        }
        double top = Double.NEGATIVE_INFINITY;
        for (double x : terms) {
            top = Math.max(top, x);
        }
        double acc = 0;
        for (double x : terms) {
            acc += Math.exp(x - top);
        }
        return top + Math.log(acc);
    }

    private static double logOrderedJoint(int[][] capsPer, double[] capTot, int[] njU, int[] bUnitOf, int[] mRemU,
                                          double[][] logPhPer, int[][] levelPer, int[] serversPer,
                                          double[][][] wp, double[][] closeLog) {
        // the DP state is the per-UNIT population still to place (a switching closed chain is one unit), the stations
        // enumerate per-CLASS occupancy: bUnitOf[k] is the unit of buffered class k, unit u leaves its rest on mRemU[u] pairs
        int kb = bUnitOf.length;
        int nU = njU.length;
        int[] dims = new int[nU];
        int nstate = 1;
        for (int u = 0; u < nU; u++) {
            dims[u] = njU[u] + 1;
            nstate *= dims[u];
        }
        double[] L = new double[nstate];
        java.util.Arrays.fill(L, Double.NEGATIVE_INFINITY);
        L[idxOf(njU, dims)] = 0.0;
        for (int a = 0; a < capsPer.length; a++) {
            double[] ln = new double[nstate];
            java.util.Arrays.fill(ln, Double.NEGATIVE_INFINITY);
            for (int si = 0; si < nstate; si++) {
                if (Double.isInfinite(L[si]) && L[si] < 0) {
                    continue;
                }
                int[] rem = subOf(si, dims);
                int[] av = new int[kb];
                for (int k = 0; k < kb; k++) {
                    av[k] = Math.min(capsPer[a][k], rem[bUnitOf[k]]);
                }
                int[] m = new int[kb];
                while (true) {
                    int t = 0;
                    for (int k = 0; k < kb; k++) {
                        t += m[k];
                    }
                    int[] used = new int[nU];
                    for (int k = 0; k < kb; k++) {
                        used[bUnitOf[k]] += m[k];
                    }
                    boolean fits = true;
                    for (int u = 0; u < nU; u++) {
                        if (used[u] > rem[u]) {
                            fits = false;
                        }
                    }
                    if (fits && !(capTot[a] < Double.POSITIVE_INFINITY && t > capTot[a])) {
                        double v = L[si];
                        if (levelPer[a] == null) {
                            v += Maths.factln(t);
                            for (int k = 0; k < kb; k++) {
                                v -= Maths.factln(m[k]);
                            }
                        } else {
                            // LCFSPRIO keeps the order only WITHIN each priority level of the WAITING jobs, and its servers may
                            // hold any class mix: sum over the in-service splits of the per-level multinomials of the buffer
                            // (MATLAB/python memory guard; counting the whole occupancy as buffer read 676 against 1301 states)
                            v += lcfsprioLogOrderings(m, levelPer[a], serversPer[a]);
                        }
                        for (int k = 0; k < kb; k++) {
                            v += m[k] * logPhPer[a][k] + wp[a][k][m[k]];
                        }
                        int[] nx = new int[nU];
                        for (int u = 0; u < nU; u++) {
                            nx[u] = rem[u] - used[u];
                        }
                        int di = idxOf(nx, dims);
                        if (Double.isInfinite(ln[di]) && ln[di] < 0) {
                            ln[di] = v;
                        } else {
                            double mx = Math.max(ln[di], v);
                            ln[di] = mx + Math.log(Math.exp(ln[di] - mx) + Math.exp(v - mx));
                        }
                    }
                    int pos = 0;
                    while (pos < kb && m[pos] == av[pos]) {
                        m[pos] = 0;
                        pos++;
                    }
                    if (pos == kb) {
                        break;
                    }
                    m[pos]++;
                }
            }
            L = ln;
        }
        double top = Double.NEGATIVE_INFINITY;
        java.util.List<Double> terms = new java.util.ArrayList<Double>();
        for (int si = 0; si < nstate; si++) {
            if (Double.isInfinite(L[si]) && L[si] < 0) {
                continue;
            }
            int[] rem = subOf(si, dims);
            double v = L[si];
            boolean leftover = false;
            for (int u = 0; u < nU; u++) {
                if (closeLog[u] != null) {
                    v += closeLog[u][rem[u]];
                } else if (mRemU[u] >= 1) {
                    v += Maths.factln(rem[u] + mRemU[u] - 1) - Maths.factln(rem[u]) - Maths.factln(mRemU[u] - 1);
                } else if (rem[u] > 0) {
                    leftover = true;
                }
            }
            if (leftover) {
                continue;
            }
            terms.add(v);
            if (v > top) {
                top = v;
            }
        }
        if (terms.isEmpty()) {
            return Double.NEGATIVE_INFINITY;
        }
        double acc = 0;
        for (int i = 0; i < terms.size(); i++) {
            acc += Math.exp(terms.get(i) - top);
        }
        return top + Math.log(acc);
    }

    private static int idxOf(int[] v, int[] dims) {
        int ix = 0;
        int mult = 1;
        for (int k = 0; k < dims.length; k++) {
            ix += v[k] * mult;
            mult *= dims[k];
        }
        return ix;
    }

    private static int[] subOf(int ix, int[] dims) {
        int[] v = new int[dims.length];
        int r = ix;
        for (int k = 0; k < dims.length; k++) {
            v[k] = r % dims[k];
            r /= dims[k];
        }
        return v;
    }

    private static SchedStrategy schedOf(NetworkStruct sn, int i) {
        if (sn.stations != null && i < sn.stations.size() && sn.sched != null) {
            return sn.sched.get(sn.stations.get(i));
        }
        return null;
    }

    /** The preempt family, whose state carries the phase of every job held (FCFS/LCFS x PR/PI, +PRIO). */
    private static boolean isPreemptFamily(SchedStrategy sched) {
        return sched == SchedStrategy.FCFSPR || sched == SchedStrategy.FCFSPI
                || sched == SchedStrategy.LCFSPR || sched == SchedStrategy.LCFSPI
                || sched == SchedStrategy.FCFSPRPRIO || sched == SchedStrategy.FCFSPIPRIO
                || sched == SchedStrategy.LCFSPRPRIO || sched == SchedStrategy.LCFSPIPRIO
                || sched == SchedStrategy.RR;
    }

    /** FCFSPRIO and LCFSPRIO keep the buffer priority-canonical (FromMarginal.priorityCanonicalBuffers). */
    private static boolean isPriorityOrdered(SchedStrategy sched) {
        return sched == SchedStrategy.FCFSPRIO || sched == SchedStrategy.LCFSPRIO;
    }

    /** Dense priority-level index (0..) of each buffered class, in buffered-class order. */
    private static int[] priorityLevels(NetworkStruct sn, boolean[] isBuffered, int kb) {
        java.util.List<Double> seen = new java.util.ArrayList<Double>();
        int[] lev = new int[kb];
        int b = 0;
        for (int k = 0; k < isBuffered.length && b < kb; k++) {
            if (!isBuffered[k]) {
                continue;
            }
            double p = (sn.classprio != null && k < sn.classprio.getNumElements()) ? sn.classprio.get(k) : 0;
            if (!seen.contains(p)) {
                seen.add(p);
            }
            lev[b++] = seen.indexOf(p);
        }
        return lev;
    }

    /** Whether station i enters the ordered-buffer DP: always for the preempt family, else with 2+ buffered classes. */
    private static boolean isOrderedStation(NetworkStruct sn, int i, int Kb) {
        SchedStrategy sc = schedOf(sn, i);
        if (sc == SchedStrategy.FCFM) {
            return false; // a Matching station is priced by matchingLogWords
        }
        if (isPreemptFamily(sc)) {
            return true;
        }
        return Kb > 1 && !(sc == SchedStrategy.EXT || isShareScheduling(sc));
    }

    private static double logPhases(NetworkStruct sn, int i, int k) {
        if (sn.phasessz == null || sn.phasessz.isEmpty() || i >= sn.phasessz.getNumRows()
                || k >= sn.phasessz.getNumCols()) {
            return 0.0;
        }
        double p = sn.phasessz.get(i, k);
        return (Double.isFinite(p) && p > 1) ? Math.log(p) : 0.0;
    }

    private static boolean isShareScheduling(SchedStrategy sched) {
        return sched == SchedStrategy.INF || sched == SchedStrategy.PS
                || sched == SchedStrategy.DPS || sched == SchedStrategy.GPS
                || sched == SchedStrategy.PSPRIO || sched == SchedStrategy.DPSPRIO
                || sched == SchedStrategy.GPSPRIO || sched == SchedStrategy.LPS;
    }

    /**
     * Hardware-aware, calibrated pre-gate.
     *
     * @param logNstates natural log of the worst-case state-space size
     * @param force      bypass the hard stop (still warns)
     * @param verbose    print the estimate
     * @param safetyFraction fraction of available memory allowed as budget
     * @return a {@link GateResult}; ok is false only when the predicted
     *         footprint exceeds the budget and force is not set.
     */
    public static GateResult gate(double logNstates, boolean force,
                                  boolean verbose, double safetyFraction) {
        double avail = getAvailableMemoryBytes();
        double budget = safetyFraction * avail;
        Calibration calib = getCalibration(verbose);

        double logPred = Math.log(calib.alphaMem) + calib.betaMem * logNstates;
        double logBudget = Math.log(Math.max(budget, 1.0));
        double predGB = Math.exp(Math.min(logPred, 700.0)) / (1024.0 * 1024 * 1024);
        double budgetGB = budget / (1024.0 * 1024 * 1024);

        if (logPred > logBudget) {
            String msg = String.format(
                    "CTMC predicted peak memory ~%.2f GB exceeds the safe budget "
                    + "~%.2f GB (%.0f%% of %.2f GB available). Reduce the state "
                    + "space (e.g. lower 'cutoff'), use the 'mdd' method, "
                    + "use another solver (MVA/NC/FLD), or set force=true to override.",
                    predGB, budgetGB, 100 * safetyFraction,
                    avail / (1024.0 * 1024 * 1024));
            if (!force) {
                return new GateResult(false, msg);
            }
            if (verbose) {
                System.out.println("Warning (forced): " + msg);
            }
            return new GateResult(true, msg);
        }
        if (verbose && logPred > Math.log(Math.max(0.5 * budget, 1.0))) {
            System.out.println(String.format(
                    "CTMC predicted peak memory ~%.2f GB (budget ~%.2f GB).",
                    predGB, budgetGB));
        }
        return new GateResult(true, "");
    }

    private static Calibration getCalibration(boolean verbose) {
        String sig = machineSignature();
        if (cachedCalibration != null && sig.equals(cachedCalibration.sig)) {
            return cachedCalibration;
        }
        Calibration disk = loadCache(sig);
        if (disk != null) {
            cachedCalibration = disk;
            return disk;
        }
        Calibration calib = new Calibration();
        calib.sig = sig;
        try {
            double[] p1 = profilePoint(CALIB_G1);
            double[] p2 = profilePoint(CALIB_G2);
            double[] mem = fitPowerLaw(p1[0], p1[1], p2[0], p2[1]);
            double[] tim = fitPowerLaw(p1[0], Math.max(p1[2], 1e-9),
                    p2[0], Math.max(p2[2], 1e-9));
            if (mem == null) {
                throw new IllegalStateException("degenerate memory fit");
            }
            calib.alphaMem = mem[0];
            calib.betaMem = mem[1];
            calib.alphaT = (tim != null) ? tim[0] : 0.0;
            calib.betaT = (tim != null) ? tim[1] : 1.0;
            storeCache(calib);
            if (verbose) {
                System.out.println(String.format(
                        "CTMC calibration: bytes ~ %.3g*N^%.3f",
                        calib.alphaMem, calib.betaMem));
            }
        } catch (Throwable exc) {
            if (verbose) {
                System.out.println("CTMC calibration failed (" + exc.getMessage()
                        + "); using fallback model");
            }
            calib.alphaMem = FALLBACK_ALPHA;
            calib.betaMem = FALLBACK_BETA;
            calib.alphaT = 0.0;
            calib.betaT = 1.0;
        }
        cachedCalibration = calib;
        return calib;
    }

    /**
     * Factorize the nonsingular block of a g-by-g nearest-neighbour lattice
     * generator (n = g*g states) with EJML's sparse LU. The QBD-like structure
     * is representative of multi-station queueing generators and is cheap and
     * safe to factorize (unlike a random matrix, whose factor is near dense).
     *
     * @return {n, factorBytes, seconds}
     */
    private static double[] profilePoint(int g) {
        DMatrixSparseCSC a = latticeGenerator(g);
        int n = a.getNumRows();
        long t0 = System.nanoTime();
        LUSparseDecomposition_F64<DMatrixSparseCSC> lu =
                DecompositionFactory_DSCC.lu(FillReducing.NONE);
        if (!lu.decompose(a)) {
            throw new IllegalStateException("LU decomposition failed at g=" + g);
        }
        DMatrixSparseCSC lower = lu.getLower(null);
        DMatrixSparseCSC upper = lu.getUpper(null);
        double secs = (System.nanoTime() - t0) / 1.0e9;
        double factnnz = (double) lower.nz_length + (double) upper.nz_length;
        return new double[]{(double) n, BYTES_PER_NZ * factnnz, secs};
    }

    private static DMatrixSparseCSC latticeGenerator(int g) {
        int n = g * g;
        DMatrixSparseTriplet triplet = new DMatrixSparseTriplet(n, n, 5 * n);
        double[] rowsum = new double[n];
        for (int r = 0; r < g; r++) {
            for (int c = 0; c < g; c++) {
                int s = r * g + c;
                // right, left, down, up neighbours (unit rates), no wrap-around
                if (c + 1 < g) { addEdge(triplet, rowsum, s, r * g + (c + 1)); }
                if (c - 1 >= 0) { addEdge(triplet, rowsum, s, r * g + (c - 1)); }
                if (r + 1 < g) { addEdge(triplet, rowsum, s, (r + 1) * g + c); }
                if (r - 1 >= 0) { addEdge(triplet, rowsum, s, (r - 1) * g + c); }
            }
        }
        // diagonal = -rowsum (infinitesimal generator)
        for (int s = 0; s < n; s++) {
            triplet.addItem(s, s, -rowsum[s]);
        }
        DMatrixSparseCSC full = DConvertMatrixStruct.convert(triplet, (DMatrixSparseCSC) null);
        // drop the last state -> nonsingular block (as ctmc_solve does)
        DMatrixSparseCSC a = new DMatrixSparseCSC(n - 1, n - 1, 0);
        org.ejml.sparse.csc.CommonOps_DSCC.extract(
                full, 0, n - 1, 0, n - 1, a, 0, 0);
        return a;
    }

    private static void addEdge(DMatrixSparseTriplet triplet, double[] rowsum,
                                int from, int to) {
        triplet.addItem(from, to, 1.0);
        rowsum[from] += 1.0;
    }

    private static double[] fitPowerLaw(double x1, double y1, double x2, double y2) {
        if (x1 <= 0 || x2 <= 0 || y1 <= 0 || y2 <= 0 || x1 == x2) {
            return null;
        }
        double beta = Math.log(y2 / y1) / Math.log(x2 / x1);
        double alpha = y1 / Math.pow(x1, beta);
        return new double[]{alpha, beta};
    }

    private static Calibration loadCache(String sig) {
        File f = cacheFile();
        if (!f.exists()) {
            return null;
        }
        BufferedReader br = null;
        try {
            Properties props = new Properties();
            br = new BufferedReader(new FileReader(f));
            props.load(br);
            if (!sig.equals(props.getProperty("sig"))) {
                return null;
            }
            Calibration c = new Calibration();
            c.sig = sig;
            c.alphaMem = Double.parseDouble(props.getProperty("alpha_mem"));
            c.betaMem = Double.parseDouble(props.getProperty("beta_mem"));
            c.alphaT = Double.parseDouble(props.getProperty("alpha_t", "0"));
            c.betaT = Double.parseDouble(props.getProperty("beta_t", "1"));
            return c;
        } catch (java.io.IOException | NumberFormatException | NullPointerException ignore) {
            // unreadable or stale cache file (parseDouble(null) is an NPE): recalibrate instead
            return null;
        } finally {
            if (br != null) {
                try { br.close(); } catch (java.io.IOException ignore) { /* read already finished */ }
            }
        }
    }

    private static void storeCache(Calibration c) {
        FileWriter fw = null;
        try {
            Properties props = new Properties();
            props.setProperty("sig", c.sig);
            props.setProperty("alpha_mem", Double.toString(c.alphaMem));
            props.setProperty("beta_mem", Double.toString(c.betaMem));
            props.setProperty("alpha_t", Double.toString(c.alphaT));
            props.setProperty("beta_t", Double.toString(c.betaT));
            props.setProperty("timestamp", Long.toString(System.currentTimeMillis()));
            fw = new FileWriter(cacheFile());
            props.store(fw, "LINE CTMC memory-guard calibration");
        } catch (java.io.IOException ignore) {
            // caching is best-effort: an unwritable cache only costs a recalibration next run
        } finally {
            if (fw != null) {
                try { fw.close(); } catch (java.io.IOException ignore) { /* same best-effort cache write */ }
            }
        }
    }
}
