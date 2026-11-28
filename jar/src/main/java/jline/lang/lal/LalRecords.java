package jline.lang.lal;

import jline.api.mam.Mmap_max;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.lang.processes.MAP;
import jline.lang.processes.MMPP2;
import jline.lang.processes.MarkedMAP;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Private record constructors of LAL agents, NOT part of the public API (Python
 * {@code lal._records._Records}).
 *
 * <p>LAL agents are declared action by action, or obtained by embedding LINE
 * model objects. These constructors build the same finite agents for LAL's own
 * internal use: SolverMAM's lowering of embedded Queue and Source nodes into the
 * level and source agents its recognizers read ({@link LalMamLowering}), and the
 * synthetic marked stream that its traffic fitting substitutes for a source
 * ({@code jline.solvers.mam.lal.LalTraffic}). They were public {@link Agent}
 * factories until 2026-11-15. The class is public only so that the solver
 * packages ({@code jline.solvers.mam.lal}) and the LAL tests in other packages
 * ({@code jline.solvers.mam}, {@code jline.solvers.ag}, which port the Python
 * tests that still use {@code _Records}) can reach it; it is internal and
 * applications must not use it.
 */
public final class LalRecords {
    private LalRecords() {}

    // ---------------------------------------------------------------- queue

    /** Builder for {@link #queue}; mirrors the Python keyword arguments. */
    public static final class QueueBuilder {
        private final String name;
        private Integer capacity;
        private boolean capacitySet;
        private Double serviceRate;
        private boolean serviceRateSet;
        private List<String> arrivals = new ArrayList<String>();
        private Map<String, Double> departures;
        private int servers = 1;
        private int initial = 0;
        private String serviceInput;
        private List<String> serviceInputs;
        private String servicePhase;

        QueueBuilder(String name) { this.name = name; }

        /** Finite capacity, or {@code null} for an unbounded queue. */
        public QueueBuilder capacity(Integer capacity) { this.capacity = capacity; this.capacitySet = true; return this; }
        public QueueBuilder unbounded() { return capacity(null); }
        /** Service rate, or {@code null} for an externally clocked service. */
        public QueueBuilder serviceRate(Double rate) { this.serviceRate = rate; this.serviceRateSet = true; return this; }
        public QueueBuilder arrivals(String... labels) { this.arrivals = new ArrayList<String>(Arrays.asList(labels)); return this; }
        public QueueBuilder arrivals(List<String> labels) { this.arrivals = new ArrayList<String>(labels); return this; }
        public QueueBuilder departures(Map<String, Double> routes) {
            this.departures = routes == null ? null : new LinkedHashMap<String, Double>(routes);
            return this;
        }
        public QueueBuilder departure(String label, double probability) {
            if (departures == null) departures = new LinkedHashMap<String, Double>();
            departures.put(label, probability);
            return this;
        }
        public QueueBuilder servers(int servers) { this.servers = servers; return this; }
        public QueueBuilder initial(int initial) { this.initial = initial; return this; }
        public QueueBuilder serviceInput(String label) { this.serviceInput = label; return this; }
        public QueueBuilder serviceInputs(List<String> labels) { this.serviceInputs = labels == null ? null : new ArrayList<String>(labels); return this; }
        public QueueBuilder servicePhase(String label) { this.servicePhase = label; return this; }

        public Agent build() {
            if (!capacitySet || !serviceRateSet) {
                throw new IllegalArgumentException("Queue requires capacity and service_rate");
            }
            return LalRecords.queue(name, capacity, serviceRate, arrivals, departures, servers, initial,
                    serviceInput, serviceInputs, servicePhase);
        }
    }

    public static QueueBuilder queueBuilder(String name) { return new QueueBuilder(name); }

    /** Single-server queue with one {@code departure} output. */
    public static Agent queue(String name, Integer capacity, double serviceRate, List<String> arrivals) {
        return queue(name, capacity, serviceRate, arrivals, null, 1, 0, null, null, null);
    }

    /**
     * Create a single-class queue; {@code capacity == null} is unbounded.
     *
     * <p>{@code arrivals} names separate passive inputs. {@code departures} maps
     * active output names to fixed routing probabilities summing to one. A full
     * queue disables its inputs, and a blocked output blocks that routed
     * departure. For an external service clock set {@code serviceRate == null}
     * and give {@code serviceInput(s)} and optionally {@code servicePhase}.
     */
    public static Agent queue(String name, Integer capacity, Double serviceRate, List<String> arrivals,
                              Map<String, Double> departures, int servers, int initial,
                              String serviceInput, List<String> serviceInputs, String servicePhase) {
        boolean unbounded = capacity == null;
        Integer unboundedInitial = null;
        int cap;
        if (unbounded) {
            if (servers < 1) throw new IllegalArgumentException("servers must be an integer >= 1");
            if (servers > 1000) throw new IllegalArgumentException("an unbounded queue supports at most 1000 servers");
            cap = servers + 1;
            if (initial < 0) throw new IllegalArgumentException("initial must be an integer >= 0");
            unboundedInitial = initial;
            initial = Math.min(unboundedInitial, cap);
        } else {
            cap = capacity;
        }
        if (cap < 1) throw new IllegalArgumentException("capacity must be an integer >= 1");
        if (servers < 1) throw new IllegalArgumentException("servers must be an integer >= 1");
        if (initial < 0) throw new IllegalArgumentException("initial must be an integer >= 0");
        if (initial > cap) throw new IllegalArgumentException("initial cannot exceed capacity");
        if (serviceInputs != null && serviceInput != null) {
            throw new IllegalArgumentException("specify service_input or service_inputs, not both");
        }
        List<String> inputs;
        if (serviceInputs != null) {
            inputs = new ArrayList<String>(serviceInputs);
            if (inputs.isEmpty()) throw new IllegalArgumentException("service_inputs must be nonempty");
        } else {
            inputs = new ArrayList<String>();
            if (serviceInput != null) inputs.add(serviceInput);
        }
        double mu = 0;
        if (inputs.isEmpty()) {
            if (servicePhase != null) throw new IllegalArgumentException("service_phase requires service_input");
            if (serviceRate == null || Double.isNaN(serviceRate) || Double.isInfinite(serviceRate) || serviceRate <= 0) {
                throw new IllegalArgumentException("service_rate must be finite and positive");
            }
            mu = serviceRate;
        } else if (serviceRate != null || departures != null || servers != 1) {
            throw new IllegalArgumentException("passive service requires service_rate=None, no departures and one server");
        }
        if (arrivals == null) throw new IllegalArgumentException("arrivals must be a collection of distinct action names");
        List<String> arr = new ArrayList<String>(arrivals);
        if (new HashSet<String>(arr).size() != arr.size()) {
            throw new IllegalArgumentException("arrivals must contain distinct action names");
        }
        for (String label : arr) Agent.identifier(label, "arrival action");
        if (departures == null && inputs.isEmpty()) {
            departures = new LinkedHashMap<String, Double>();
            departures.put("departure", 1.0);
        }
        if (inputs.isEmpty() && departures.isEmpty()) {
            throw new IllegalArgumentException("departures must map action names to routing probabilities");
        }
        LinkedHashMap<String, Double> routes = new LinkedHashMap<String, Double>();
        if (departures != null) {
            for (Map.Entry<String, Double> e : departures.entrySet()) {
                Agent.identifier(e.getKey(), "departure action");
                Double p = e.getValue();
                if (p == null || Double.isNaN(p) || Double.isInfinite(p) || p <= 0) {
                    throw new IllegalArgumentException("routing probabilities must be finite and positive");
                }
                routes.put(e.getKey(), p);
            }
        }
        List<String> passiveService = new ArrayList<String>(inputs);
        if (servicePhase != null) passiveService.add(servicePhase);
        for (String label : passiveService) Agent.identifier(label, "service action");
        Set<String> other = new HashSet<String>(routes.keySet());
        other.addAll(passiveService);
        boolean clash = false;
        for (String a : arr) if (other.contains(a)) clash = true;
        if (new HashSet<String>(passiveService).size() != passiveService.size() || clash) {
            throw new IllegalArgumentException("arrival and departure action names must be distinct");
        }
        if (inputs.isEmpty()) {
            double s = 0;
            for (double p : routes.values()) s += p;
            if (!(Math.abs(s - 1.0) <= 1e-12)) throw new IllegalArgumentException("routing probabilities must sum to one");
        }
        List<String> st = new ArrayList<String>();
        for (int n = 0; n <= cap; n++) st.add("n_" + n);
        Agent agent = new Agent(name, st, st.get(initial));
        for (int n = 0; n < cap; n++) {
            for (String label : arr) agent.passive(st.get(n), label, st.get(n + 1));
        }
        for (int n = 1; n <= cap; n++) {
            if (!inputs.isEmpty()) {
                for (String action : inputs) agent.passive(st.get(n), action, st.get(n - 1));
                if (servicePhase != null) agent.passive(st.get(n), servicePhase, st.get(n));
            }
            for (Map.Entry<String, Double> e : routes.entrySet()) {
                agent.active(st.get(n), e.getKey(), Math.min(n, servers) * mu * e.getValue(), st.get(n - 1));
            }
        }
        agent.queueInfo = new QueueInfo(unbounded ? null : cap, servers, arr, new ArrayList<String>(routes.keySet()),
                serviceInput, inputs, servicePhase, inputs.isEmpty() ? Double.valueOf(mu) : null, routes);
        agent.queueTemplate = new Agent.Template(agent);
        if (unbounded) {
            agent.unboundedQueue = true;
            agent.unboundedInitial = unboundedInitial;
            agent.unboundedTemplate = new Agent.Template(agent);
        }
        return agent;
    }

    // ---------------------------------------------------------------- MMAP family

    static double[][] dense(Matrix m) {
        double[][] out = new double[m.getNumRows()][m.getNumCols()];
        for (int i = 0; i < out.length; i++) {
            for (int j = 0; j < out[i].length; j++) out[i][j] = m.get(i, j);
        }
        return out;
    }

    private static boolean finite(double[][] a) {
        for (double[] r : a) for (double x : r) if (Double.isNaN(x) || Double.isInfinite(x)) return false;
        return true;
    }

    private static boolean validDistribution(double[] p, int n) {
        if (p.length != n) return false;
        double s = 0;
        for (double x : p) {
            if (Double.isNaN(x) || Double.isInfinite(x) || x < 0) return false;
            s += x;
        }
        return Math.abs(s - 1.0) <= 1e-12;
    }

    /** MMAP agent with initial phase 0. */
    public static Agent mmap(String name, Matrix d0, Map<String, Matrix> marks) {
        return mmap(name, dense(d0), denseMap(marks), 0, null);
    }

    /** MMAP agent started in the given zero-based phase. */
    public static Agent mmap(String name, Matrix d0, Map<String, Matrix> marks, int initial) {
        return mmap(name, dense(d0), denseMap(marks), initial, null);
    }

    /** MMAP agent started from an initial phase distribution. */
    public static Agent mmap(String name, Matrix d0, Map<String, Matrix> marks, double[] initial) {
        return mmap(name, dense(d0), denseMap(marks), -1, initial);
    }

    static Map<String, double[][]> denseMap(Map<String, Matrix> marks) {
        if (marks == null) return null;
        LinkedHashMap<String, double[][]> out = new LinkedHashMap<String, double[][]>();
        for (Map.Entry<String, Matrix> e : marks.entrySet()) out.put(e.getKey(), dense(e.getValue()));
        return out;
    }

    /**
     * Create a finite agent from an MMAP and its named mark matrices. The phase
     * process is shared by every mark; internal D0 off-diagonals become the
     * active action {@code _phase}.
     *
     * @param initialIndex  zero-based initial phase (ignored when {@code initialVector} is given)
     * @param initialVector initial phase distribution, or {@code null}
     */
    public static Agent mmap(String name, double[][] d0, Map<String, double[][]> marks, int initialIndex, double[] initialVector) {
        if (d0 == null || d0.length == 0 || d0[0].length != d0.length) {
            throw new IllegalArgumentException("D0 must be a nonempty square matrix");
        }
        for (double[] r : d0) {
            if (r.length != d0.length) throw new IllegalArgumentException("D0 must be a nonempty square matrix");
        }
        if (!finite(d0)) throw new IllegalArgumentException("D0 must be finite");
        int n = d0.length;
        double[] initialDistribution = null;
        int initialPhase;
        if (initialVector == null) {
            if (initialIndex < 0 || initialIndex >= n) {
                throw new IllegalArgumentException("initial must be a valid zero-based phase index");
            }
            initialPhase = initialIndex;
        } else {
            if (!validDistribution(initialVector, n)) throw new IllegalArgumentException("initial must be a valid probability vector");
            initialDistribution = initialVector.clone();
            initialPhase = 0;
            while (!(initialDistribution[initialPhase] > 0)) initialPhase++;
        }
        if (marks == null || marks.isEmpty()) {
            throw new IllegalArgumentException("marks must be a nonempty mapping of names to matrices");
        }
        double[][] off = new double[n][n];
        boolean bad = false;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                off[i][j] = i == j ? 0 : d0[i][j];
                if (off[i][j] < 0) bad = true;
            }
            if (d0[i][i] > 0) bad = true;
        }
        if (bad) throw new IllegalArgumentException("D0 requires nonnegative off-diagonals and nonpositive diagonals");
        LinkedHashMap<String, double[][]> matrices = new LinkedHashMap<String, double[][]>();
        for (Map.Entry<String, double[][]> e : marks.entrySet()) {
            String label = e.getKey();
            Agent.identifier(label, "mark name");
            if ("_phase".equals(label)) {
                throw new IllegalArgumentException("mark name _phase is reserved for internal phase changes");
            }
            double[][] block = e.getValue();
            boolean ok = block != null && block.length == n;
            if (ok) {
                for (double[] r : block) {
                    if (r.length != n) { ok = false; break; }
                    for (double x : r) if (Double.isNaN(x) || Double.isInfinite(x) || x < 0) ok = false;
                }
            }
            if (!ok) throw new IllegalArgumentException("mark " + label + " must be a finite nonnegative matrix of D0 order");
            matrices.put(label, block);
        }
        double[][] total = new double[n][n];
        double maxTotal = 0, maxD0 = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double s = 0;
                for (double[][] b : matrices.values()) s += b[i][j];
                total[i][j] = d0[i][j] + s;
                maxTotal = Math.max(maxTotal, Math.abs(total[i][j]));
                maxD0 = Math.max(maxD0, Math.abs(d0[i][j]));
            }
        }
        double scale = Math.max(Double.MIN_NORMAL, Math.max(maxTotal, maxD0));
        for (int i = 0; i < n; i++) {
            double rs = 0;
            for (int j = 0; j < n; j++) rs += total[i][j];
            if (!(Math.abs(rs) <= 1e-12 * scale)) {
                throw new IllegalArgumentException("D0 plus mark matrices must have zero row sums");
            }
        }
        List<String> st = new ArrayList<String>();
        for (int i = 0; i < n; i++) st.add("phase_" + i);
        Agent agent = new Agent(name, st, st.get(initialPhase));
        agent.initialDistribution = initialDistribution;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (off[i][j] != 0) agent.active(st.get(i), "_phase", off[i][j], st.get(j));
            }
        }
        for (Map.Entry<String, double[][]> e : matrices.entrySet()) {
            double[][] block = e.getValue();
            boolean any = false;
            for (double[] r : block) for (double x : r) if (x != 0) any = true;
            if (!any) {
                agent.transitions.add(new Transition(st.get(0), e.getKey(), Transition.ACTIVE, 0.0, st.get(0)));
            }
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (block[i][j] != 0) agent.active(st.get(i), e.getKey(), block[i][j], st.get(j));
                }
            }
        }
        return agent;
    }

    /** Two independent Poisson inputs paired through bounded unmatched buffers. */
    public static Agent bufferedJoin(String name, double leftRate, double rightRate, int capacity) {
        return bufferedJoin(name, leftRate, rightRate, capacity, "complete");
    }

    /**
     * Two independent Poisson inputs paired through bounded unmatched buffers.
     * A matching arrival consumes one unmatched item and emits {@code output}.
     */
    public static Agent bufferedJoin(String name, double leftRate, double rightRate, int capacity, String output) {
        if (Double.isNaN(leftRate) || Double.isInfinite(leftRate) || Double.isNaN(rightRate)
                || Double.isInfinite(rightRate) || leftRate <= 0 || rightRate <= 0) {
            throw new IllegalArgumentException("input rates must be finite and positive");
        }
        return bufferedMapJoin(name, new Matrix[]{scalar(-leftRate), scalar(leftRate)},
                new Matrix[]{scalar(-rightRate), scalar(rightRate)}, capacity, output);
    }

    private static Matrix scalar(double v) {
        Matrix m = new Matrix(1, 1);
        m.set(0, 0, v);
        return m;
    }

    public static Agent bufferedMapJoin(String name, Matrix[] left, Matrix[] right, int capacity) {
        return bufferedMapJoin(name, left, right, capacity, "complete");
    }

    /**
     * Pair two MAP streams {@code (D0, D1)}, freezing a whole input at its full
     * buffer (the policy of {@code mmap_max}).
     */
    public static Agent bufferedMapJoin(String name, Matrix[] left, Matrix[] right, int capacity, String output) {
        if (capacity < 1) throw new IllegalArgumentException("capacity must be a positive integer");
        if (left == null || left.length != 2 || right == null || right.length != 2) {
            throw new IllegalArgumentException("left and right must be (D0, D1) MAP pairs");
        }
        long order = (long) left[0].getNumRows() * right[0].getNumRows() * (2L * capacity + 1);
        if (order > 512) throw new IllegalArgumentException("buffered MAP join exceeds 512 phases");
        mmap("_LeftValidation", dense(left[0]), single("arrival", dense(left[1])), 0, null);
        mmap("_RightValidation", dense(right[0]), single("arrival", dense(right[1])), 0, null);
        MatrixCell blocks = Mmap_max.mmap_max(new MatrixCell(left[0], left[1]), new MatrixCell(right[0], right[1]), capacity);
        return mmap(name, dense(blocks.get(0)), single(output, dense(blocks.get(1))), 0, null);
    }

    private static Map<String, double[][]> single(String label, double[][] block) {
        LinkedHashMap<String, double[][]> m = new LinkedHashMap<String, double[][]>();
        m.put(label, block);
        return m;
    }

    /**
     * Pair two MMAP streams given in M3A layout {@code [D0, D1, D1_1, ...]} and
     * mark each completion by its later arrival.
     */
    public static Agent bufferedMmapJoin(String name, MatrixCell left, MatrixCell right, int capacity, List<String> labels) {
        if (capacity < 1) throw new IllegalArgumentException("capacity must be a positive integer");
        if (left == null || right == null || left.size() < 3 || left.size() != right.size()) {
            throw new IllegalArgumentException("inputs must be M3A lists with matching mark counts");
        }
        if (labels == null) throw new IllegalArgumentException("labels must be a collection of distinct mark names");
        if (labels.size() != left.size() - 2 || new HashSet<String>(labels).size() != labels.size()) {
            throw new IllegalArgumentException("labels must contain one distinct name per mark");
        }
        long order = (long) left.get(0).getNumRows() * right.get(0).getNumRows() * (2L * capacity + 1);
        if (order > 512) throw new IllegalArgumentException("buffered MMAP join exceeds 512 phases");
        for (MatrixCell value : new MatrixCell[]{left, right}) {
            LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
            for (int k = 0; k < labels.size(); k++) marks.put(labels.get(k), dense(value.get(k + 2)));
            mmap("_JoinValidation", dense(value.get(0)), marks, 0, null);
            if (!aggregateMatches(value)) {
                throw new IllegalArgumentException("the aggregate mark matrix must equal the sum of the mark matrices");
            }
        }
        MatrixCell blocks = Mmap_max.mmap_max(left, right, capacity);
        LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
        for (int k = 0; k < labels.size(); k++) marks.put(labels.get(k), dense(blocks.get(k + 2)));
        return mmap(name, dense(blocks.get(0)), marks, 0, null);
    }

    /** numpy allclose(D1, sum(D1k), rtol=1e-12, atol=1e-12). */
    static boolean aggregateMatches(MatrixCell value) {
        Matrix d1 = value.get(1);
        for (int i = 0; i < d1.getNumRows(); i++) {
            for (int j = 0; j < d1.getNumCols(); j++) {
                double s = 0;
                for (int k = 2; k < value.size(); k++) s += value.get(k).get(i, j);
                if (!(Math.abs(d1.get(i, j) - s) <= 1e-12 + 1e-12 * Math.abs(s))) return false;
            }
        }
        return true;
    }

    /** PH service clock with a single completion action. */
    public static Agent phService(String name, double[] alpha, Matrix T, String completion) {
        LinkedHashMap<String, Double> routes = new LinkedHashMap<String, Double>();
        routes.put(completion, 1.0);
        return phService(name, alpha, T, routes);
    }

    public static Agent phService(String name, double[] alpha, Matrix T) {
        return phService(name, alpha, T, "complete");
    }

    /**
     * Build a PH service clock; synchronize its completion actions with a queue's
     * service inputs and {@code _phase} with its service phase.
     */
    public static Agent phService(String name, double[] alpha, Matrix T, Map<String, Double> completion) {
        int n = alpha == null ? 0 : alpha.length;
        double[][] sub = T == null ? new double[0][0] : dense(T);
        boolean ok = n > 0 && sub.length == n && finite(sub);
        if (ok) for (double[] r : sub) if (r.length != n) ok = false;
        if (ok) ok = validDistribution(alpha, n);
        if (!ok) throw new IllegalArgumentException("alpha and T must define a finite PH distribution");
        double[] exit = new double[n];
        boolean bad = false;
        double subScale = Double.MIN_NORMAL;
        for (double[] r : sub) for (double v : r) subScale = Math.max(subScale, Math.abs(v));
        for (int i = 0; i < n; i++) {
            double s = 0;
            for (int j = 0; j < n; j++) {
                s += sub[i][j];
                if (i != j && sub[i][j] < 0) bad = true;
            }
            exit[i] = -s;
            if (sub[i][i] >= 0 || exit[i] < -1e-12 * subScale) bad = true;
        }
        if (!bad) {
            double maxRe = Double.NEGATIVE_INFINITY;
            double[][] normalized = new double[n][n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) normalized[i][j] = sub[i][j] / subScale;
            org.apache.commons.math3.linear.EigenDecomposition eig = new org.apache.commons.math3.linear.EigenDecomposition(
                    new org.apache.commons.math3.linear.Array2DRowRealMatrix(normalized));
            for (double re : eig.getRealEigenvalues()) maxRe = Math.max(maxRe, re);
            if (maxRe >= -1e-12) bad = true;
        }
        if (bad) throw new IllegalArgumentException("T must be a transient PH subgenerator");
        for (int i = 0; i < n; i++) exit[i] = Math.max(exit[i], 0);
        if (completion == null || completion.isEmpty()) {
            throw new IllegalArgumentException("completion must be an action name or routing-probability mapping");
        }
        LinkedHashMap<String, Double> probabilities = new LinkedHashMap<String, Double>();
        double sum = 0;
        for (Map.Entry<String, Double> e : completion.entrySet()) {
            Agent.identifier(e.getKey(), "completion action");
            Double p = e.getValue();
            if (p == null || Double.isNaN(p) || Double.isInfinite(p) || p <= 0) {
                throw new IllegalArgumentException("completion routing probabilities must be finite and positive");
            }
            probabilities.put(e.getKey(), p);
            sum += p;
        }
        if (!(Math.abs(sum - 1.0) <= 1e-12)) {
            throw new IllegalArgumentException("completion routing probabilities must sum to one");
        }
        LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
        for (Map.Entry<String, Double> e : probabilities.entrySet()) {
            double[][] b = new double[n][n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) b[i][j] = exit[i] * alpha[j] * e.getValue();
            marks.put(e.getKey(), b);
        }
        return mmap(name, sub, marks, -1, alpha);
    }

    /** Construct from LINE's stationary MarkedMAP; only the per-mark matrices are used. */
    public static Agent fromMarkedMap(String name, MarkedMAP process, List<String> labels) {
        return fromMarkedMap(name, process, labels, 0);
    }

    public static Agent fromMarkedMap(String name, MarkedMAP process, List<String> labels, int initial) {
        if (process == null) throw new IllegalArgumentException("process must be a stationary LINE MarkedMAP");
        if (labels == null) throw new IllegalArgumentException("labels must contain one name per mark");
        MatrixCell blocks = process.getProcess();
        if (labels.size() != blocks.size() - 2 || new HashSet<String>(labels).size() != labels.size()) {
            throw new IllegalArgumentException("labels must contain one distinct name per mark");
        }
        LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
        for (int k = 0; k < labels.size(); k++) marks.put(labels.get(k), dense(blocks.get(k + 2)));
        return mmap(name, dense(blocks.get(0)), marks, initial, null);
    }

    /** Construct from a stationary LINE MAP with action {@code arrival}. */
    public static Agent fromMap(String name, MAP process) {
        return fromMap(name, process, "arrival", 0);
    }

    public static Agent fromMap(String name, MAP process, String action, int initial) {
        if (process == null) throw new IllegalArgumentException("process must be a stationary LINE MAP or MMPP2");
        return mmap(name, dense(process.D(0)), single(action, dense(process.D(1))), initial, null);
    }

    /** Construct from a stationary LINE MMPP2 with action {@code arrival}. */
    public static Agent fromMap(String name, MMPP2 process) {
        return fromMap(name, process, "arrival", 0);
    }

    public static Agent fromMap(String name, MMPP2 process, String action, int initial) {
        if (process == null) throw new IllegalArgumentException("process must be a stationary LINE MAP or MMPP2");
        return mmap(name, dense(process.D(0)), single(action, dense(process.D(1))), initial, null);
    }

    /**
     * Import one stationary MAP/MMAP process from a LINE network struct.
     * {@code station} and {@code jobclass} are zero-based. A marked source must
     * be imported from its first-mark carrier with one label per mark.
     */
    public static Agent fromNetworkProcess(String name, NetworkStruct sn, int station, int jobclass,
                                           List<String> labels, int initial) {
        if (station < 0) throw new IllegalArgumentException("station must be a zero-based integer");
        if (jobclass < 0) throw new IllegalArgumentException("jobclass must be a zero-based integer");
        ProcessType declared;
        MatrixCell matrices;
        try {
            Station st = sn.stations.get(station);
            JobClass jc = sn.jobclasses.get(jobclass);
            declared = sn.procid.get(st).get(jc);
            matrices = sn.proc.get(st).get(jc);
        } catch (IndexOutOfBoundsException | NullPointerException exc) {
            throw new IllegalArgumentException("station or jobclass is absent from the network struct", exc);
        }
        if (declared == null) throw new IllegalArgumentException("unknown network process type");
        String kind = declared.name();
        if (!kind.equals("MAP") && !kind.equals("MMPP2") && !kind.equals("MMAP") && !kind.equals("MPH")) {
            throw new IllegalArgumentException("unsupported network process type " + kind + "; expected stationary MAP or MMAP");
        }
        if (matrices == null || matrices.size() < 2) {
            throw new IllegalArgumentException("network process has no stationary matrix representation");
        }
        if (kind.equals("MMAP") || kind.equals("MPH")) {
            if (sn.markidx != null && !sn.markidx.isEmpty()) {
                int mark = (int) sn.markidx.get(station, jobclass);
                if (mark > 1) throw new IllegalArgumentException("import a marked source from its first-mark carrier");
            }
            if (matrices.size() < 3 || !aggregateMatches(matrices)) {
                throw new IllegalArgumentException("invalid M3A aggregate or missing mark matrices");
            }
            if (labels == null || labels.size() != matrices.size() - 2 || new HashSet<String>(labels).size() != labels.size()) {
                throw new IllegalArgumentException("labels must contain one distinct name per mark");
            }
            LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
            for (int k = 0; k < labels.size(); k++) marks.put(labels.get(k), dense(matrices.get(k + 2)));
            return mmap(name, dense(matrices.get(0)), marks, initial, null);
        }
        List<String> l = labels == null ? Collections.singletonList("arrival") : labels;
        if (l.size() != 1) throw new IllegalArgumentException("a MAP requires exactly one action label");
        return mmap(name, dense(matrices.get(0)), single(l.get(0), dense(matrices.get(1))), initial, null);
    }

    /** Construct one agent from a CTMC generator with no event filters, started in state 0. */
    public static Agent fromGenerator(String name, Matrix generator) {
        return fromGenerator(name, generator, null, 0, null);
    }

    /**
     * Construct one finite agent from a CTMC generator and optional event filters.
     * Unlabelled off-diagonal rates become {@code _internal}.
     */
    public static Agent fromGenerator(String name, Matrix generator, Map<String, Matrix> events,
                                      int initialIndex, double[] initialVector) {
        double[][] q = generator == null ? new double[0][0] : dense(generator);
        if (q.length == 0 || q[0].length != q.length || !finite(q)) {
            throw new IllegalArgumentException("generator must be a finite nonempty square matrix");
        }
        int n = q.length;
        double maxAbs = 0;
        for (double[] r : q) for (double x : r) maxAbs = Math.max(maxAbs, Math.abs(x));
        double tol = 1e-12 * Math.max(Double.MIN_NORMAL, maxAbs);
        double[][] off = new double[n][n];
        boolean bad = false;
        for (int i = 0; i < n; i++) {
            double rs = 0;
            for (int j = 0; j < n; j++) {
                rs += q[i][j];
                off[i][j] = i == j ? 0 : q[i][j];
                if (off[i][j] < -tol) bad = true;
            }
            if (q[i][i] > tol || Math.abs(rs) > tol) bad = true;
        }
        if (bad) throw new IllegalArgumentException("generator must have nonnegative off-diagonals and zero row sums");
        for (double[] r : off) for (int j = 0; j < n; j++) r[j] = Math.max(r[j], 0.0);
        LinkedHashMap<String, double[][]> blocks = new LinkedHashMap<String, double[][]>();
        if (events != null) {
            for (Map.Entry<String, Matrix> e : events.entrySet()) {
                Agent.identifier(e.getKey(), "action name");
                if ("_internal".equals(e.getKey())) throw new IllegalArgumentException("action name _internal is reserved");
                double[][] b = e.getValue() == null ? null : dense(e.getValue());
                boolean ok = b != null && b.length == n && finite(b);
                if (ok) {
                    for (double[] r : b) {
                        if (r.length != n) ok = false;
                        else for (double x : r) if (x < 0) ok = false;
                    }
                }
                if (!ok) throw new IllegalArgumentException("event " + e.getKey() + " must be a finite nonnegative matrix of generator order");
                blocks.put(e.getKey(), b);
            }
        }
        double[][] remainder = new double[n][n];
        boolean any = false;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double lab = 0;
                if (i != j) for (double[][] b : blocks.values()) lab += b[i][j];
                double r = off[i][j] - lab;
                if (r < -tol) throw new IllegalArgumentException("event filters exceed the generator; filters may overlap");
                remainder[i][j] = Math.max(r, 0.0);
                if (remainder[i][j] != 0) any = true;
            }
        }
        List<String> st = new ArrayList<String>();
        for (int i = 0; i < n; i++) st.add("state_" + i);
        int initialState;
        double[] dist = null;
        if (initialVector == null) {
            if (initialIndex < 0 || initialIndex >= n) throw new IllegalArgumentException("initial must be a valid zero-based state index");
            initialState = initialIndex;
        } else {
            if (!validDistribution(initialVector, n)) throw new IllegalArgumentException("initial must be a valid probability vector");
            dist = initialVector.clone();
            initialState = 0;
            while (!(dist[initialState] > 0)) initialState++;
        }
        Agent agent = new Agent(name, st, st.get(initialState));
        agent.initialDistribution = dist;
        if (any) blocks.put("_internal", remainder);
        for (Map.Entry<String, double[][]> e : blocks.entrySet()) {
            double[][] b = e.getValue();
            boolean nz = false;
            for (double[] r : b) for (double x : r) if (x != 0) nz = true;
            if (!nz) agent.transitions.add(new Transition(st.get(0), e.getKey(), Transition.ACTIVE, 0.0, st.get(0)));
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (b[i][j] != 0) agent.active(st.get(i), e.getKey(), b[i][j], st.get(j));
                }
            }
        }
        return agent;
    }
}
