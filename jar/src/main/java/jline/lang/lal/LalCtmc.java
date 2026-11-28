package jline.lang.lal;

import jline.api.mc.Ctmc_solve;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import java.util.function.ToDoubleFunction;

/**
 * Shared finite CTMC analysis for LAL compositions (Python {@code lal.ctmc}).
 * This explicitly enumerated method is not an RCAT or product-form solution.
 * The reachable state space is decomposed into closed classes, weighted by
 * absorption probabilities from the initial distribution.
 */
public final class LalCtmc {
    public static final long DEFAULT_MAX_DENSE_BYTES = 256L * 1024 * 1024;

    private LalCtmc() {}

    /** Result of {@link #solveComposition} (Python {@code LALCTMCResult}). */
    public static final class Result {
        public final List<String[]> states;
        public final double[] probabilities;
        public final LalTable stateTable;
        public final LalTable actionTable;
        public final LalCompiled compiled;
        public final String method;
        /** Stationary expectation of every declared reward, by name. */
        public final Map<String, Double> rewards;

        Result(List<String[]> states, double[] probabilities, LalTable stateTable, LalTable actionTable,
               LalCompiled compiled, Map<String, Double> rewards) {
            this.states = states;
            this.probabilities = probabilities;
            this.stateTable = stateTable;
            this.actionTable = actionTable;
            this.compiled = compiled;
            this.method = "ctmc";
            this.rewards = rewards;
        }
    }

    /** Stationary expectation of every declared reward (Python {@code reward_values}). */
    public static Map<String, Double> rewardValues(LalModel snapshot, List<int[]> states, double[] probs) {
        LinkedHashMap<String, Double> out = new LinkedHashMap<String, Double>();
        if (snapshot.getRewards().isEmpty()) return out;
        Map<String, Integer> index = new HashMap<String, Integer>();
        List<String> names = snapshot.agentNames();
        for (int i = 0; i < names.size(); i++) index.put(names.get(i), i);
        for (Map.Entry<String, ToDoubleFunction<StateView>> e : snapshot.getRewards().entrySet()) {
            double sum = 0;
            for (int i = 0; i < states.size(); i++) {
                if (probs[i] == 0) continue;
                sum += probs[i] * e.getValue().applyAsDouble(new StateView(index, states.get(i), snapshot));
            }
            out.put(e.getKey(), sum);
        }
        return out;
    }

    /**
     * Marginal state probabilities of every agent as {@code (Agent, State,
     * Probability)} rows (Python {@code agent_state_rows}). An embedded LINE
     * model contributes one agent per stateful node, whose state is the node's
     * row of LINE's state space, plus the stage agent of an embedded Environment.
     */
    public static LalTable agentStateRows(LalModel snapshot, List<int[]> states, double[] probs) {
        LalTable table = new LalTable("Agent", "State", "Probability");
        int index = 0;
        for (AgentRecord agent : snapshot.getAgents().values()) {
            EmbeddedPart emb = agent.getEmbedded();
            if (emb == null) {
                for (int local = 0; local < agent.getStates().size(); local++) {
                    double p = 0;
                    for (int i = 0; i < states.size(); i++) if (states.get(i)[index] == local) p += probs[i];
                    table.addRow(agent.getName(), agent.getStates().get(local), p);
                }
                index++;
                continue;
            }
            String prefix = emb.getPrefix().isEmpty() ? "" : emb.getPrefix() + ".";
            if (!emb.stageNames().isEmpty()) {
                java.util.TreeMap<Integer, Double> marg = new java.util.TreeMap<Integer, Double>();
                for (int i = 0; i < states.size(); i++) {
                    int stage = emb.stageOf(states.get(i)[index]);
                    Double old = marg.get(stage);
                    marg.put(stage, (old == null ? 0.0 : old) + probs[i]);
                }
                List<String> stageNames = emb.stageNames();
                for (Map.Entry<Integer, Double> m : marg.entrySet()) {
                    table.addRow(prefix + "Env", stageNames.get(m.getKey()), m.getValue());
                }
            }
            for (EmbeddedPart.NodeAgent node : emb.nodeStates()) {
                LinkedHashMap<String, Double> marg = new LinkedHashMap<String, Double>();
                for (int i = 0; i < states.size(); i++) {
                    String label = emb.nodeStateLabel(states.get(i)[index], node.isf);
                    Double old = marg.get(label);
                    marg.put(label, (old == null ? 0.0 : old) + probs[i]);
                }
                for (Map.Entry<String, Double> m : marg.entrySet()) table.addRow(prefix + node.name, m.getKey(), m.getValue());
            }
            index++;
        }
        return table;
    }

    public static Result solveComposition(Composition model) {
        return solveComposition(model.getModel(), null, DEFAULT_MAX_DENSE_BYTES);
    }

    public static Result solveComposition(Composition model, Long maxStates) {
        return solveComposition(model.getModel(), maxStates, DEFAULT_MAX_DENSE_BYTES);
    }

    /**
     * Solve a finite composition snapshot, respecting its initial state if
     * reducible. {@code maxStates} bounds the reachable states; {@code null}
     * leaves only the dense-storage bound.
     */
    public static Result solveComposition(LalModel snapshot, Long maxStates, Long maxDenseBytes) {
        LalCompiled compiled;
        try {
            compiled = LalCore.compileModel(snapshot, true, maxStates, maxDenseBytes);
        } catch (StateSpaceLimitException exc) {
            throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"), "LAL CTMC: " + exc.getMessage() + ".");
        }
        double[][] q = compiled.generatorArray();
        double[] init = compiled.initialDistributionArray();
        int n = q.length;
        TreeSet<Integer> seen = new TreeSet<Integer>();
        for (int i = 0; i < n; i++) if (init[i] > 0) seen.add(i);
        List<Integer> pending = new ArrayList<Integer>(seen);
        for (int p = 0; p < pending.size(); p++) {
            int i = pending.get(p);
            for (int j = 0; j < n; j++) {
                if (q[i][j] > 0 && !seen.contains(j)) {
                    seen.add(j);
                    pending.add(j);
                }
            }
        }
        int[] reachable = new int[seen.size()];
        int idx = 0;
        for (int s : seen) reachable[idx++] = s;
        int m = reachable.length;
        double[][] qr = new double[m][m];
        for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) qr[a][b] = q[reachable[a]][reachable[b]];
        List<int[]> closed = closedClasses(qr);
        boolean[] recurrent = new boolean[m];
        for (int[] c : closed) for (int k : c) recurrent[k] = true;
        List<Integer> transientList = new ArrayList<Integer>();
        for (int k = 0; k < m; k++) if (!recurrent[k]) transientList.add(k);
        int t = transientList.size();
        double[] weights = new double[closed.size()];
        double[][] negTT = new double[t][t];
        for (int a = 0; a < t; a++) for (int b = 0; b < t; b++) negTT[a][b] = -qr[transientList.get(a)][transientList.get(b)];
        for (int k = 0; k < closed.size(); k++) {
            int[] members = closed.get(k);
            double w = 0;
            for (int x : members) w += init[reachable[x]];
            if (t > 0) {
                double[] flow = new double[t];
                for (int a = 0; a < t; a++) {
                    double s = 0;
                    for (int x : members) s += qr[transientList.get(a)][x];
                    flow[a] = s;
                }
                double[] absorption = LalLinalg.solve(negTT, flow);
                for (int a = 0; a < t; a++) w += init[reachable[transientList.get(a)]] * absorption[a];
            }
            weights[k] = w;
        }
        double[] probs = new double[n];
        for (int k = 0; k < closed.size(); k++) {
            int[] members = closed.get(k);
            int r = members.length;
            Matrix block = new Matrix(r, r);
            for (int a = 0; a < r; a++) for (int b = 0; b < r; b++) block.set(a, b, q[reachable[members[a]]][reachable[members[b]]]);
            Matrix pi = Ctmc_solve.ctmc_solve(block);
            for (int a = 0; a < r; a++) probs[reachable[members[a]]] = weights[k] * pi.get(0, a);
        }
        LalTable stateTable = agentStateRows(snapshot, compiled.getStateIndices(), probs);
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (Map.Entry<String, double[][]> e : compiled.eventArrays().entrySet()) {
            if (snapshot.isHidden(e.getKey())) continue;
            double s = 0;
            double[][] mtx = e.getValue();
            for (int i = 0; i < n; i++) {
                double row = 0;
                for (int j = 0; j < n; j++) row += mtx[i][j];
                s += probs[i] * row;
            }
            actionTable.addRow(e.getKey(), s);
        }
        Map<String, Double> rewards = rewardValues(snapshot, compiled.getStateIndices(), probs);
        if (snapshot.hasDiscreteAgent()) {
            actionTable.setAttr("time", "discrete");   // throughputs are per-step frequencies
        }
        stateTable.setAttr("method", "ctmc");
        actionTable.setAttr("method", "ctmc");
        return new Result(compiled.getStates(), probs, stateTable, actionTable, compiled, rewards);
    }

    /**
     * Closed strongly connected classes of the off-diagonal graph of {@code q}
     * (positive entries), each listed in ascending order.
     */
    public static List<int[]> closedClasses(double[][] q) {
        int n = q.length;
        int[] comp = stronglyConnected(q);
        int count = 0;
        for (int c : comp) count = Math.max(count, c + 1);
        List<int[]> closed = new ArrayList<int[]>();
        for (int label = 0; label < count; label++) {
            List<Integer> members = new ArrayList<Integer>();
            for (int i = 0; i < n; i++) if (comp[i] == label) members.add(i);
            boolean leaves = false;
            for (int i : members) {
                for (int j = 0; j < n && !leaves; j++) if (i != j && comp[j] != label && q[i][j] > 0) leaves = true;
            }
            if (!leaves) {
                int[] arr = new int[members.size()];
                for (int k = 0; k < arr.length; k++) arr[k] = members.get(k);
                closed.add(arr);
            }
        }
        return closed;
    }

    /** Iterative Tarjan SCC labelling over positive off-diagonal entries. */
    public static int[] stronglyConnected(double[][] q) {
        int n = q.length;
        int[] index = new int[n], low = new int[n], comp = new int[n];
        Arrays.fill(index, -1);
        Arrays.fill(comp, -1);
        boolean[] onStack = new boolean[n];
        int[] stack = new int[n];
        int sp = 0, counter = 0, label = 0;
        int[] callNode = new int[n], callNext = new int[n];
        for (int root = 0; root < n; root++) {
            if (index[root] >= 0) continue;
            int depth = 0;
            callNode[0] = root;
            callNext[0] = 0;
            index[root] = low[root] = counter++;
            stack[sp++] = root;
            onStack[root] = true;
            while (depth >= 0) {
                int v = callNode[depth];
                boolean descended = false;
                while (callNext[depth] < n) {
                    int w = callNext[depth]++;
                    if (w == v || !(q[v][w] > 0)) continue;
                    if (index[w] < 0) {
                        index[w] = low[w] = counter++;
                        stack[sp++] = w;
                        onStack[w] = true;
                        depth++;
                        callNode[depth] = w;
                        callNext[depth] = 0;
                        descended = true;
                        break;
                    } else if (onStack[w]) {
                        low[v] = Math.min(low[v], index[w]);
                    }
                }
                if (descended) continue;
                if (low[v] == index[v]) {
                    int w;
                    do {
                        w = stack[--sp];
                        onStack[w] = false;
                        comp[w] = label;
                    } while (w != v);
                    label++;
                }
                depth--;
                if (depth >= 0) {
                    int parent = callNode[depth];
                    low[parent] = Math.min(low[parent], low[v]);
                }
            }
        }
        return comp;
    }
}
