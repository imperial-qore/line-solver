package jline.lang.lal;

import jline.api.mdd.MDD;
import jline.api.mdd.MddDescriptor;
import jline.api.mdd.MddEvent;
import jline.api.mdd.MddLocalMatrix;
import jline.api.mdd.MddMcdResult;
import jline.api.mdd.MddNextState;
import jline.api.mdd.Mdd_mcd;
import jline.api.mdd.Mdd_reachset;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/**
 * MDD aggregation for finite LAL active/passive compositions (Python
 * {@code lal.mdd}).
 *
 * <p>The explicit-frontier reachability and the irreducibility check store
 * states and edges, but never allocate a global generator or probability
 * vector. MCD aggregation is approximate unless its structural certificate
 * ({@link MddMcdResult#noAggregation}) says otherwise. Reducible chains are
 * refused because MCD's initialization does not implement initial-distribution
 * absorption weights.
 */
public final class LalMdd {
    /** Default reachability cap of {@link #solve(LalModel)}. */
    public static final long DEFAULT_MAX_STATES = 100000L;
    /** Edge cap of the irreducibility check. */
    public static final int MAX_EDGES = 1000000;

    private LalMdd() {}

    /** Result of {@link #solve}: the (Agent, State, Probability) table and the raw MCD result. */
    public static final class Result {
        public final LalTable table;
        public final MddMcdResult mcd;

        Result(LalTable table, MddMcdResult mcd) {
            this.table = table;
            this.mcd = mcd;
        }

        /** True when the MCD structural certificate says no aggregation took place. */
        public boolean isNoAggregation() { return mcd.noAggregation; }
    }

    private static final class Event {
        final int[] lev;
        final double[][][] w;
        final String label;

        Event(int[] lev, double[][][] w, String label) {
            this.lev = lev;
            this.w = w;
            this.label = label;
        }
    }

    public static Result solve(Composition model) {
        return solve(model.getModel(), DEFAULT_MAX_STATES);
    }

    public static Result solve(LalModel snapshot) {
        return solve(snapshot, DEFAULT_MAX_STATES);
    }

    /**
     * Build a local-event descriptor, exact reachability and MDD marginals
     * (Python {@code solve_mdd}).
     *
     * @param maxStates reachability expansion cap
     */
    public static Result solve(LalModel snapshot, final long maxStates) {
        LalCore.validateModel(snapshot);
        if (!snapshot.getMinSyncs().isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Synchronization"),
                    "MDD has no descriptor for minimum-rate synchronization.");
        }
        final List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        final int nAgents = agents.size();
        Map<String, Integer> names = new HashMap<String, Integer>();
        List<Map<String, Integer>> indexes = new ArrayList<Map<String, Integer>>();
        for (int i = 0; i < nAgents; i++) {
            AgentRecord a = agents.get(i);
            names.put(a.getName(), i);
            Map<String, Integer> idx = new HashMap<String, Integer>();
            for (int s = 0; s < a.getStates().size(); s++) idx.put(a.getStates().get(s), s);
            indexes.add(idx);
        }
        for (AgentRecord a : agents) {
            double[] d = a.getInitialDistribution();
            if (d != null && countNonzero(d) != 1) {
                throw new LineUnsupportedException(ErrorId.unsupported("Initial"),
                        "LAL MDD requires deterministic initial states.");
            }
        }
        int[] init = new int[nAgents];
        for (int i = 0; i < nAgents; i++) {
            AgentRecord a = agents.get(i);
            double[] d = a.getInitialDistribution();
            if (d == null) {
                init[i] = a.getStates().indexOf(a.getInitial());
            } else {
                for (int k = 0; k < d.length; k++) {
                    if (d[k] != 0) {
                        init[i] = k;
                        break;
                    }
                }
            }
        }
        Map<Endpoint, List<Endpoint>> sync = new HashMap<Endpoint, List<Endpoint>>();
        for (Sync s : snapshot.getSyncs()) sync.put(s.getActive(), s.getPassives());

        final List<Event> events = new ArrayList<Event>();
        for (int i = 0; i < nAgents; i++) {
            AgentRecord agent = agents.get(i);
            int n = agent.getStates().size();
            LinkedHashSet<String> actions = new LinkedHashSet<String>();
            for (Transition t : agent.getTransitions()) if (t.isActive()) actions.add(t.getAction());
            for (String action : actions) {
                double[][] active = new double[n][n];
                for (Transition t : agent.getTransitions()) {
                    if (t.isActive() && t.getAction().equals(action)) {
                        active[indexes.get(i).get(t.getSource())][indexes.get(i).get(t.getTarget())] += t.getValue();
                    }
                }
                List<Integer> levels = new ArrayList<Integer>();
                List<double[][]> matrices = new ArrayList<double[][]>();
                levels.add(i);
                matrices.add(active);
                List<Endpoint> partners = sync.get(new Endpoint(agent.getName(), action));
                if (partners != null) {
                    for (Endpoint other : partners) {
                        int j = names.get(other.getAgent());
                        int nj = agents.get(j).getStates().size();
                        double[][] block = new double[nj][nj];
                        for (Transition t : agents.get(j).getTransitions()) {
                            if (t.isPassive() && t.getAction().equals(other.getAction())) {
                                block[indexes.get(j).get(t.getSource())][indexes.get(j).get(t.getTarget())] += t.getValue();
                            }
                        }
                        for (int r = 0; r < nj; r++) {
                            double sum = 0;
                            for (int c = 0; c < nj; c++) sum += block[r][c];
                            for (int c = 0; c < nj; c++) block[r][c] = sum > 0 ? block[r][c] / sum : 0.0;
                        }
                        levels.add(j);
                        matrices.add(block);
                    }
                }
                int[] lev = new int[levels.size()];
                for (int k = 0; k < lev.length; k++) lev[k] = levels.get(k);
                events.add(new Event(lev, matrices.toArray(new double[matrices.size()][][]),
                        agent.getName() + "." + action));
            }
        }
        if (events.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "LAL MDD requires at least one active event.");
        }

        final long[] expanded = {0L};
        MddNextState counted = new MddNextState() {
            public int[][] next(int[] state) {
                expanded[0]++;
                if (expanded[0] > maxStates) {
                    throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                            "LAL MDD reachability exceeds " + maxStates + " states.");
                }
                return successors(events, state);
            }
        };

        int[] domain = new int[nAgents];
        for (int i = 0; i < nAgents; i++) domain[i] = agents.get(i).getStates().size();
        MDD mdd = Mdd_reachset.mdd_reachset(domain, init, counted);
        int[][] states = mdd.enumerate();

        // Irreducibility without constructing the rate generator.
        Map<LalCore.StateKey, Integer> lookup = new HashMap<LalCore.StateKey, Integer>();
        for (int i = 0; i < states.length; i++) lookup.put(new LalCore.StateKey(states[i]), i);
        int[][] adj = new int[states.length][];
        long edges = 0;
        for (int i = 0; i < states.length; i++) {
            int[][] succ = successors(events, states[i]);
            adj[i] = new int[succ.length];
            for (int k = 0; k < succ.length; k++) {
                adj[i][k] = lookup.get(new LalCore.StateKey(succ[k]));
                edges++;
                if (edges > MAX_EDGES) {
                    throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                            "LAL MDD irreducibility check exceeds 1000000 edges.");
                }
            }
        }
        if (countComponents(adj) != 1) {
            throw new LineUnsupportedException(ErrorId.unsupported("ReducibleCTMC"),
                    "LAL MDD currently requires an irreducible reachable chain.");
        }

        MddDescriptor desc = new MddDescriptor();
        desc.K = nAgents;
        desc.N = 0;
        desc.domain = domain;
        desc.events = new ArrayList<MddEvent>();
        for (Event e : events) {
            MddLocalMatrix[] w = new MddLocalMatrix[e.w.length];
            for (int t = 0; t < w.length; t++) {
                double[][] m = e.w[t];
                MddLocalMatrix.Builder b = new MddLocalMatrix.Builder(m.length);
                for (int r = 0; r < m.length; r++) for (int c = 0; c < m.length; c++) b.add(r, c, m[r][c]);
                w[t] = b.build();
            }
            desc.events.add(new MddEvent(-1, -1, e.lev, w));
        }
        MddMcdResult result = Mdd_mcd.mdd_mcd(mdd.toStruct(), desc, null);

        LalTable table = new LalTable("Agent", "State", "Probability");
        for (int i = 0; i < nAgents; i++) {
            AgentRecord agent = agents.get(i);
            int k = nAgents - 1 - i;
            double[] marginal = new double[agent.getStates().size()];
            int[][] rows = result.Mrows[k];
            for (int r = 0; r < rows.length; r++) marginal[rows[r][1]] += result.pik[k][r];
            for (int j = 0; j < marginal.length; j++) table.addRow(agent.getName(), agent.getStates().get(j), marginal[j]);
        }
        return new Result(table, result);
    }

    private static int countNonzero(double[] d) {
        int c = 0;
        for (double v : d) if (v != 0) c++;
        return c;
    }

    /** Distinct successors over all events, positive local entries only. */
    private static int[][] successors(List<Event> events, int[] state) {
        LinkedHashSet<LalCore.StateKey> result = new LinkedHashSet<LalCore.StateKey>();
        for (Event event : events) {
            int L = event.lev.length;
            int[][] local = new int[L][];
            boolean empty = false;
            for (int t = 0; t < L; t++) {
                double[] row = event.w[t][state[event.lev[t]]];
                int cnt = 0;
                for (double v : row) if (v > 0) cnt++;
                local[t] = new int[cnt];
                int p = 0;
                for (int c = 0; c < row.length; c++) if (row[c] > 0) local[t][p++] = c;
                if (cnt == 0) empty = true;
            }
            if (empty) continue;
            int[] pos = new int[L];
            while (true) {
                int[] target = state.clone();
                for (int t = 0; t < L; t++) target[event.lev[t]] = local[t][pos[t]];
                result.add(new LalCore.StateKey(target));
                int t = L - 1;
                while (t >= 0) {
                    pos[t]++;
                    if (pos[t] < local[t].length) break;
                    pos[t] = 0;
                    t--;
                }
                if (t < 0) break;
            }
        }
        int[][] out = new int[result.size()][];
        int k = 0;
        for (LalCore.StateKey key : result) out[k++] = key.get();
        return out;
    }

    /** Number of strongly connected components, by iterative Tarjan over adjacency lists. */
    static int countComponents(int[][] adj) {
        int n = adj.length;
        int[] index = new int[n], low = new int[n];
        Arrays.fill(index, -1);
        boolean[] onStack = new boolean[n];
        int[] stack = new int[n];
        int[] callNode = new int[n], callNext = new int[n];
        int sp = 0, counter = 0, comps = 0;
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
                while (callNext[depth] < adj[v].length) {
                    int w = adj[v][callNext[depth]++];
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
                    } while (w != v);
                    comps++;
                }
                depth--;
                if (depth >= 0) {
                    int u = callNode[depth];
                    low[u] = Math.min(low[u], low[v]);
                }
            }
        }
        return comps;
    }
}
