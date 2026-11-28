package jline.lang.lal;

import jline.api.mam.Map_pie;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.lang.Environment;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.EventType;
import jline.lang.constant.NodeType;
import jline.lang.processes.Disabled;
import jline.lang.processes.Distribution;
import jline.lang.processes.Markovian;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * A LINE {@code Environment} embedded as a stage agent plus its stage models
 * (Python {@code embed.EmbeddedEnvironment}).
 *
 * <p>The joint state is {@code (clock, x)}: {@code clock} is the stage together
 * with the phases of its running stage clocks, {@code x} a global state of
 * that stage's network. In stage e the network evolves with stage e's own arcs
 * (the embedded network of that stage, so the semantics is SolverCTMC's); a
 * stage clock ringing moves to the destination stage, starts its clocks afresh,
 * and carries the network state across under the arc's reset policy:
 * {@code keep} matches every node's state row in the destination stage's space;
 * a queue-length reset maps the station-by-class queue lengths, keeping the
 * service phases where such a state exists; a state reset gives the entry law
 * of the exit state as the image of its unit vector. Competing arcs are racing
 * phase-type clocks; kernel arcs draw the destination on entry and then run
 * that arc's sojourn clock. Stage changes carry the key {@code Env.STAGE[from->to]}.
 */
public final class EmbeddedEnvironment implements EmbeddedPart {
    private final Environment env;
    private final String prefix;
    private final Integer cutoff;

    private List<EmbeddedNetwork> nets;
    private boolean built;
    // per stage: kernel flag and arcs {destination, D0, D1, alpha, kernel probability}
    private boolean[] kernel;
    private List<List<StageArc>> stageArcs;
    private List<int[]> clocks;            // {stage, phases...}
    private Map<String, Integer> clockIndex;
    private Map<Integer, List<Object[]>> entry;   // stage -> {clock key, weight}
    private Map<String, Object[]> resets;        // "e,h" -> reset kind
    private List<NodeEvent> labels;
    private int initial;
    private List<int[]> stateList;
    private Map<String, Integer> stateIndex;
    private final Map<String, Object[]> qmemo = new HashMap<String, Object[]>();

    private static final class StageArc {
        final int dest;
        final double[][] d0;
        final double[][] d1;
        final double[] alpha;
        final double prob;

        StageArc(int dest, double[][] d0, double[][] d1, double[] alpha, double prob) {
            this.dest = dest;
            this.d0 = d0;
            this.d1 = d1;
            this.alpha = alpha;
            this.prob = prob;
        }
    }

    /**
     * @param env    the Markovian environment (checked by {@link LalMarkov#checkEnvironment})
     * @param prefix embedding prefix, or empty to use the environment name
     * @param cutoff open-class cutoff of the stage networks, or {@code null}
     */
    public EmbeddedEnvironment(Environment env, String prefix, Integer cutoff) {
        this.env = env;
        this.prefix = prefix != null && !prefix.isEmpty() ? prefix : LalEmbed.identifierFrom(env.getName(), "Env");
        this.cutoff = cutoff;
    }

    /** The embedded environment. */
    public Environment getEnvironment() { return env; }
    public String getName() { return prefix; }
    public String getPrefix() { return prefix; }

    private List<EmbeddedNetwork> stageNets() {
        if (nets == null) {
            List<EmbeddedNetwork> out = new ArrayList<EmbeddedNetwork>();
            for (Network m : env.getEnsemble()) out.add(new EmbeddedNetwork(m, prefix, cutoff));
            nets = out;
        }
        return nets;
    }

    private void ensureBuilt() {
        if (!built) build();
    }

    private static double[][] dense(Matrix m) {
        double[][] out = new double[m.getNumRows()][m.getNumCols()];
        for (int i = 0; i < out.length; i++) for (int j = 0; j < out[i].length; j++) out[i][j] = m.get(i, j);
        return out;
    }

    private static String clockKey(int[] c) { return Arrays.toString(c); }

    private void build() {
        List<EmbeddedNetwork> ns = stageNets();
        int E = ns.size();
        kernel = new boolean[E];
        stageArcs = new ArrayList<List<StageArc>>();
        for (int e = 0; e < E; e++) {
            List<StageArc> arcs = new ArrayList<StageArc>();
            kernel[e] = env.isKernelStage(e);
            for (int h = 0; h < E; h++) {
                Distribution d = env.env[e][h];
                if (d == null || d instanceof Disabled) continue;
                Markovian mk = (Markovian) d;
                Matrix D0 = mk.D(0), D1 = mk.D(1);
                Matrix pie = Map_pie.map_pie(D0, D1);
                double[] alpha = new double[pie.getNumElements()];
                for (int i = 0; i < alpha.length; i++) alpha[i] = pie.get(i);
                double prob = kernel[e] ? env.kernelProb[e][h] : Double.NaN;
                arcs.add(new StageArc(h, dense(D0), dense(D1), alpha, prob));
            }
            stageArcs.add(arcs);
        }
        clocks = new ArrayList<int[]>();
        entry = new HashMap<Integer, List<Object[]>>();
        for (int e = 0; e < E; e++) {
            List<StageArc> arcs = stageArcs.get(e);
            List<Object[]> laws = new ArrayList<Object[]>();
            if (arcs.isEmpty()) {
                int[] c = new int[]{e};
                clocks.add(c);
                laws.add(new Object[]{clockKey(c), 1.0});
                entry.put(e, laws);
                continue;
            }
            if (kernel[e]) {
                for (int k = 0; k < arcs.size(); k++) {
                    StageArc a = arcs.get(k);
                    for (int ph = 0; ph < a.d0.length; ph++) {
                        int[] c = new int[]{e, k, ph};
                        clocks.add(c);
                        if (a.alpha[ph] > 0) laws.add(new Object[]{clockKey(c), a.prob * a.alpha[ph]});
                    }
                }
            } else {
                int K = arcs.size();
                int[] dims = new int[K];
                for (int k = 0; k < K; k++) dims[k] = arcs.get(k).d0.length;
                int[] phases = new int[K];
                while (true) {
                    int[] c = new int[K + 1];
                    c[0] = e;
                    double w = 1;
                    for (int k = 0; k < K; k++) {
                        c[k + 1] = phases[k];
                        w *= arcs.get(k).alpha[phases[k]];
                    }
                    clocks.add(c);
                    if (w > 0) laws.add(new Object[]{clockKey(c), w});
                    int k = K - 1;
                    while (k >= 0) {
                        phases[k]++;
                        if (phases[k] < dims[k]) break;
                        phases[k] = 0;
                        k--;
                    }
                    if (k < 0) break;
                }
            }
            entry.put(e, laws);
        }
        clockIndex = new HashMap<String, Integer>();
        for (int i = 0; i < clocks.size(); i++) clockIndex.put(clockKey(clocks.get(i)), i);
        resets = new HashMap<String, Object[]>();
        List<NodeEvent> labs = new ArrayList<NodeEvent>();
        for (EmbeddedNetwork net : ns) for (NodeEvent k : net.getLabels()) if (!labs.contains(k)) labs.add(k);
        for (int e = 0; e < E; e++) {
            for (StageArc a : stageArcs.get(e)) {
                NodeEvent k = stageKey(e, a.dest);
                if (!labs.contains(k)) labs.add(k);
                resets.put(e + "," + a.dest, resetKind(e, a.dest));
            }
        }
        labels = Collections.unmodifiableList(labs);
        stateList = new ArrayList<int[]>();
        stateIndex = new HashMap<String, Integer>();
        Object[] start = entry.get(0).get(0);
        for (Object[] law : entry.get(0)) if ((Double) law[1] > (Double) start[1]) start = law;
        built = true;
        initial = state(clockIndex.get((String) start[0]), ns.get(0).getInitial());
    }

    private NodeEvent stageKey(int e, int h) {
        return new NodeEvent(prefix, "Env", EventType.STAGE, e + "->" + h);
    }

    private int state(int clock, int x) {
        String key = clock + ":" + x;
        Integer i = stateIndex.get(key);
        if (i == null) {
            i = stateList.size();
            stateIndex.put(key, i);
            stateList.add(new int[]{clock, x});
        }
        return i;
    }

    /**
     * Classify the reset of arc e-&gt;h (Python {@code _reset_kind}): {@code {"keep"}},
     * {@code {"queues", f}} or {@code {"states", f}}.
     */
    private Object[] resetKind(int e, int h) {
        Environment.ResetStateFunction stateFun = env.resetStateFun != null ? env.resetStateFun[e][h] : null;
        // the default identity is no declared resetStateFun (Python None), so
        // the queue-length reset of the arc decides, as in Python
        if (stateFun != null && stateFun != Environment.IDENTITY_STATE_RESET) return new Object[]{"states", stateFun};
        Environment.ResetQueueLengthsFunction fun = env.resetQLFun != null ? env.resetQLFun[e][h] : null;
        if (fun == null) return new Object[]{"keep"};
        NetworkStruct sn = stageNets().get(e).getStruct();
        int M = sn.nstations, K = sn.nclasses;
        // the probe has the shape of a queue-length map: distinct entries, and
        // 0 on a Source row, as queueLengths reports it
        Matrix probe = new Matrix(M, K);
        for (int i = 0; i < M; i++) {
            if (isSourceStation(sn, i)) continue;
            for (int r = 0; r < K; r++) probe.set(i, r, i * K + r + 1);
        }
        Matrix out = applyQueueReset(fun, probe);
        boolean same = true;
        for (int i = 0; i < M; i++) for (int r = 0; r < K; r++) if (out.get(i, r) != probe.get(i, r)) same = false;
        if (same) return new Object[]{"keep"};
        return new Object[]{"queues", fun};
    }

    /** Apply {@code q -> f(q)} to an (M, K) matrix, accepting the column-major vector form too. */
    private static Matrix applyQueueReset(Environment.ResetQueueLengthsFunction fun, Matrix q) {
        int M = q.getNumRows(), K = q.getNumCols();
        try {
            Matrix out = fun.reset(q.copy());
            if (out != null && out.getNumElements() == M * K) {
                // numpy out.reshape(q.shape): row-major over the returned array
                if (out.getNumRows() == M && out.getNumCols() == K) return out;
                Matrix r = new Matrix(M, K);
                int k = 0;
                for (int i = 0; i < out.getNumRows(); i++) {
                    for (int j = 0; j < out.getNumCols(); j++, k++) r.set(k / K, k % K, out.get(i, j));
                }
                return r;
            }
        } catch (RuntimeException exc) {
            // fall back to the vector form below
        }
        Matrix vec = new Matrix(M * K, 1);
        for (int r = 0; r < K; r++) for (int i = 0; i < M; i++) vec.set(r * M + i, 0, q.get(i, r));
        return reshapeColumnMajor(fun.reset(vec), M, K);
    }

    private static Matrix reshapeColumnMajor(Matrix v, int M, int K) {
        Matrix out = new Matrix(M, K);
        for (int r = 0; r < K; r++) for (int i = 0; i < M; i++) out.set(i, r, v.get(r * M + i));
        return out;
    }

    private static boolean isSourceStation(NetworkStruct sn, int ist) {
        return sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source;
    }

    /**
     * Station-by-class queue lengths and per-station phase vectors of global state x of a stage network.
     *
     * <p>A Source station's queue length is 0, as LINE's QN table reports it and
     * as SolverENV passes q to the reset function of an Environment, not the
     * infinite population the marginal of its state row carries. So the map a
     * queue-length reset sees on an open stage is the one SolverENV gives it,
     * and the named {@code clear} policy empties every queue and keeps the Source.
     */
    private Object[] queueLengths(EmbeddedNetwork net, int x) {
        String key = System.identityHashCode(net) + ":" + x;
        Object[] hit = qmemo.get(key);
        if (hit != null) return hit;
        NetworkStruct sn = net.getStruct();
        double[][] q = new double[sn.nstations][sn.nclasses];
        Map<Integer, double[]> kir = new HashMap<Integer, double[]>();
        int[] hashed = net.hashedState(x);
        for (int ist = 0; ist < sn.nstations; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            int isf = (int) sn.nodeToStateful.get(ind);
            Matrix row = sn.space.get(sn.stateful.get(isf)).getRow(hashed[isf]);
            jline.lang.state.State.StateMarginalStatistics st =
                    jline.lang.state.ToMarginal.toMarginal(sn, ind, row, null, null, null, null, null);
            if (!isSourceStation(sn, ist)) {
                for (int r = 0; r < sn.nclasses; r++) q[ist][r] = st.nir.get(0, r);
            }
            List<Double> flat = new ArrayList<Double>();
            if (st.kir != null) {
                for (Matrix m : st.kir) for (int j = 0; j < m.getNumCols(); j++) flat.add(m.get(0, j));
            }
            double[] k = new double[flat.size()];
            for (int j = 0; j < k.length; j++) k[j] = flat.get(j);
            kir.put(ist, k);
        }
        Object[] res = new Object[]{q, kir};
        qmemo.put(key, res);
        return res;
    }

    /** Entry law {@code [y, p]} in stage h of exit state x of stage e under the reset (Python {@code _carry}). */
    private List<Object[]> carry(int x, int e, int h, Object[] kind) {
        EmbeddedNetwork src = stageNets().get(e), dst = stageNets().get(h);
        List<Object[]> out = new ArrayList<Object[]>();
        if ("keep".equals(kind[0])) {
            NetworkStruct ssn = src.getStruct(), dsn = dst.getStruct();
            int[] hx = src.hashedState(x);
            int[] target = new int[ssn.nstateful];
            boolean ok = true;
            for (int isf = 0; isf < ssn.nstateful; isf++) {
                Matrix row = ssn.space.get(ssn.stateful.get(isf)).getRow(hx[isf]);
                if (isf >= dsn.nstateful) {
                    ok = false;
                    break;
                }
                Matrix dspace = dsn.space.get(dsn.stateful.get(isf));
                int idx = dspace.getNumCols() == row.getNumCols() ? Matrix.matchrow(dspace, row) : -1;
                if (idx < 0) {
                    ok = false;
                    break;
                }
                target[isf] = idx;
            }
            if (ok) {
                Integer y = dst.lookup(target);
                if (y != null) {
                    out.add(new Object[]{y, 1.0});
                    return out;
                }
            }
            throw new LineUnsupportedException(ErrorId.unsupported("Model"), "Environment stage " + e + "->" + h
                    + ": the network state of stage " + e + " has no counterpart in the state space of stage " + h
                    + ", so the keep policy cannot carry it.");
        }
        if ("states".equals(kind[0])) {
            Environment.ResetStateFunction fun = (Environment.ResetStateFunction) kind[1];
            // the vectors are indexed by the TANGIBLE states, in LINE's order,
            // as SolverENV's statevec analyzer reads them
            List<Integer> srcT = new ArrayList<Integer>(), dstT = new ArrayList<Integer>();
            for (int i = 0; i < src.getNumStates(); i++) if (!src.isVanishing(i)) srcT.add(i);
            for (int i = 0; i < dst.getNumStates(); i++) if (!dst.isVanishing(i)) dstT.add(i);
            int pos = srcT.indexOf(x);
            if (pos < 0) {
                throw new LineUnsupportedException(ErrorId.unsupported("Model"), "Environment arc " + e + "->" + h
                        + ": a resetStateFun cannot be applied in a vanishing state.");
            }
            Matrix pex = new Matrix(1, srcT.size());
            pex.set(0, pos, 1.0);
            Matrix pin = fun.reset(pex);
            boolean bad = pin == null || pin.getNumElements() != dstT.size();
            double sum = 0;
            if (!bad) {
                for (int i = 0; i < pin.getNumElements(); i++) {
                    if (pin.get(i) < -1e-12) bad = true;
                    sum += pin.get(i);
                }
            }
            if (bad || sum <= 0) {
                throw new LineInputException(ErrorId.input("Model"), "Environment arc " + e + "->" + h
                        + ": resetStateFun must return a nonnegative vector over the " + dstT.size()
                        + " states of stage " + h + ".");
            }
            // numpy: np.clip(pin, 0, None) / pin.sum(), the sum of the unclipped vector
            double total = sum;
            double[] p = new double[dstT.size()];
            for (int i = 0; i < p.length; i++) p[i] = Math.max(pin.get(i), 0.0);
            for (int i = 0; i < p.length; i++) if (p[i] / total > 0) out.add(new Object[]{dstT.get(i), p[i] / total});
            return out;
        }
        // queue-length reset q -> f(q): the destination state with those queue
        // lengths, keeping the service phases of the exit state where it can
        Environment.ResetQueueLengthsFunction fun = (Environment.ResetQueueLengthsFunction) kind[1];
        Object[] qk = queueLengths(src, x);
        double[][] q = (double[][]) qk[0];
        @SuppressWarnings("unchecked")
        Map<Integer, double[]> kir = (Map<Integer, double[]>) qk[1];
        Matrix qm = new Matrix(q);
        Matrix target = applyQueueReset(fun, qm);
        int M = q.length, K = M == 0 ? 0 : q[0].length;
        double[][] t = new double[M][K];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                double v = target.get(i, r);
                if (Math.abs(v - Math.rint(v)) > 1e-9 || v < 0) {
                    throw new LineInputException(ErrorId.input("Model"), "Environment arc " + e + "->" + h
                            + ": the reset function must return nonnegative integer queue lengths.");
                }
                t[i][r] = Math.rint(v);
            }
        }
        Integer fallback = null;
        for (int y = 0; y < dst.getNumStates(); y++) {
            Object[] qy = queueLengths(dst, y);
            if (!Arrays.deepEquals((double[][]) qy[0], t)) continue;
            @SuppressWarnings("unchecked")
            Map<Integer, double[]> ky = (Map<Integer, double[]>) qy[1];
            boolean all = true;
            for (Map.Entry<Integer, double[]> en : ky.entrySet()) {
                if (!Arrays.equals(en.getValue(), kir.get(en.getKey()))) all = false;
            }
            if (all) {
                out.add(new Object[]{y, 1.0});
                return out;
            }
            if (fallback == null) fallback = y;
        }
        if (fallback != null) {
            out.add(new Object[]{fallback, 1.0});
            return out;
        }
        throw new LineUnsupportedException(ErrorId.unsupported("Model"), "Environment arc " + e + "->" + h + ": stage " + h
                + " has no state with the queue lengths the reset produces (closed populations are conserved, "
                + "and open classes are bounded by the cutoff).");
    }

    // names shared with EmbeddedNetwork, so the composition treats both alike

    public NodeEvent resolve(Object node, EventType event, Object jobclass, String mode) {
        if (event == EventType.STAGE) {
            return new NodeEvent(prefix, "Env", EventType.STAGE, jobclass == null ? null : String.valueOf(jobclass));
        }
        return stageNets().get(0).resolve(node, event, jobclass, mode);
    }

    public void checkInjection(NodeEvent key) {
        throw new LineUnsupportedException(ErrorId.unsupported("Synchronization"),
                "injection into an embedded Environment is not supported: its stage models are re-entered with reset "
                        + "policies that an external arrival stream does not carry.");
    }

    public void setInjected(Set<String> classes) {
        // injection into an environment is refused by checkInjection
    }

    public void refresh() {
        built = false;
        nets = null;
        qmemo.clear();
        stateList = null;
        stateIndex = null;
    }

    public int getInitial() {
        ensureBuilt();
        return initial;
    }

    public List<NodeEvent> getLabels() {
        ensureBuilt();
        return labels;
    }

    public boolean hasVanishing() {
        for (EmbeddedNetwork net : stageNets()) if (net.hasVanishing()) return true;
        return false;
    }

    public boolean isVanishing(int s) {
        ensureBuilt();
        int[] cx = stateList.get(s);
        int e = clocks.get(cx[0])[0];
        return stageNets().get(e).isVanishing(cx[1]);
    }

    public List<Arc> outgoing(int s) {
        ensureBuilt();
        int[] cx = stateList.get(s);
        final int c = cx[0], x = cx[1];
        int[] clock = clocks.get(c);
        final int e = clock[0];
        EmbeddedNetwork net = stageNets().get(e);
        List<Arc> out = new ArrayList<Arc>();
        for (Arc a : net.outgoing(x)) out.add(new Arc(state(c, a.target), a.keys, a.rate, a.immediate));
        List<StageArc> arcs = stageArcs.get(e);
        if (arcs.isEmpty()) return out;
        List<NodeEvent> none = Collections.emptyList();
        if (kernel[e]) {
            int k = clock[1], ph = clock[2];
            StageArc a = arcs.get(k);
            for (int j = 0; j < a.d0.length; j++) {
                if (j != ph && a.d0[ph][j] > 0) {
                    out.add(new Arc(state(clockIndex.get(clockKey(new int[]{e, k, j})), x), none, a.d0[ph][j], false));
                }
            }
            double done = 0;
            for (double v : a.d1[ph]) done += v;
            if (done > 0) fire(out, x, e, a.dest, done);
            return out;
        }
        for (int k = 0; k < arcs.size(); k++) {
            StageArc a = arcs.get(k);
            int ph = clock[k + 1];
            for (int j = 0; j < a.d0.length; j++) {
                if (j != ph && a.d0[ph][j] > 0) {
                    int[] nxt = clock.clone();
                    nxt[k + 1] = j;
                    out.add(new Arc(state(clockIndex.get(clockKey(nxt)), x), none, a.d0[ph][j], false));
                }
            }
            double done = 0;
            for (double v : a.d1[ph]) done += v;
            if (done > 0) fire(out, x, e, a.dest, done);
        }
        return out;
    }

    private void fire(List<Arc> out, int x, int e, int h, double rate) {
        double total = 0;
        for (Object[] law : entry.get(h)) total += (Double) law[1];
        List<NodeEvent> key = Collections.singletonList(stageKey(e, h));
        for (Object[] yp : carry(x, e, h, resets.get(e + "," + h))) {
            int y = (Integer) yp[0];
            double py = (Double) yp[1];
            for (Object[] law : entry.get(h)) {
                out.add(new Arc(state(clockIndex.get((String) law[0]), y), key, rate * py * (Double) law[1] / total, false));
            }
        }
    }

    public List<Response> inject(int s, NodeEvent key) {
        checkInjection(key);
        return Collections.emptyList();
    }

    public List<NodeAgent> nodeStates() {
        return stageNets().get(0).nodeStates();
    }

    public NodeRow nodeRow(int s, Object node) {
        ensureBuilt();
        int[] cx = stateList.get(s);
        return stageNets().get(clocks.get(cx[0])[0]).nodeRow(cx[1], node);
    }

    public String nodeStateLabel(int s, int isf) {
        ensureBuilt();
        int[] cx = stateList.get(s);
        return stageNets().get(clocks.get(cx[0])[0]).nodeStateLabel(cx[1], isf);
    }

    public int stageOf(int s) {
        ensureBuilt();
        return clocks.get(stateList.get(s)[0])[0];
    }

    public List<String> stageNames() {
        List<String> out = new ArrayList<String>();
        List<Network> models = env.getEnsemble();
        for (int e = 0; e < models.size(); e++) {
            String n = models.get(e).getName();
            out.add(n != null && !n.isEmpty() ? n : "stage" + e);
        }
        return out;
    }
}
