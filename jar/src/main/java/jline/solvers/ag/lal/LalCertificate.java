package jline.solvers.ag.lal;

import jline.lang.lal.AgentRecord;
import jline.lang.lal.Endpoint;
import jline.lang.lal.EventKernel;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Conservative exact-arithmetic RCAT certificate for finite LAL agents
 * (Python {@code solver_ag.lal_certificate}).
 *
 * <p>All computations use exact rational values of the supplied binary
 * doubles. Global uniqueness is checked by autonomous irreducibility or, for
 * small models, full Cartesian reachability. Local equations are checked
 * exactly. A failure is not a counterexample.</p>
 */
public final class LalCertificate {
    private LalCertificate() {}

    /** Successful certificate: exact rates, exact marginals and the irreducibility argument. */
    public static final class Proof {
        public final LalRational[] rates;
        public final List<LalRational[]> marginals;
        public final String irreducibility;

        Proof(LalRational[] rates, List<LalRational[]> marginals, String irreducibility) {
            this.rates = rates;
            this.marginals = marginals;
            this.irreducibility = irreducibility;
        }
    }

    /** A proof, or the reason none was found. */
    public static final class Outcome {
        public final Proof proof;
        public final String reason;

        Outcome(Proof proof, String reason) {
            this.proof = proof;
            this.reason = reason;
        }
    }

    /** Check whether one initial state reaches the entire Cartesian space; {@code null} when it does. */
    public static String fullReachability(LalModel snapshot, long limit) {
        List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        long count = 1;
        for (AgentRecord a : agents) {
            count *= a.getStates().size();
            if (count > limit) break;
        }
        if (count > limit) {
            return "Full Cartesian reachability exceeds the " + limit + "-state certificate limit.";
        }
        EventKernel kernel = LalCore.eventKernel(snapshot);
        int[] initial = new int[agents.size()];
        for (int i = 0; i < agents.size(); i++) initial[i] = kernel.localIndex(i, agents.get(i).getInitial());
        Set<List<Integer>> seen = new HashSet<List<Integer>>();
        List<int[]> frontier = new ArrayList<int[]>();
        seen.add(key(initial));
        frontier.add(initial);
        for (int f = 0; f < frontier.size(); f++) {
            for (EventKernel.Move m : kernel.outgoing(frontier.get(f))) {
                if (m.rate > 0 && seen.add(key(m.target))) frontier.add(m.target);
            }
        }
        if (seen.size() != count) {
            return "Only " + seen.size() + " of " + count + " Cartesian states are reachable; "
                    + "global irreducibility was not established.";
        }
        return null;
    }

    private static List<Integer> key(int[] s) {
        List<Integer> out = new ArrayList<Integer>(s.length);
        for (int x : s) out.add(x);
        return out;
    }

    /**
     * Exact stationary vector of generator {@code q} by Gauss-Jordan
     * elimination on its transpose with a normalization row; {@code null} when
     * singular, when any entry exceeds 4096 bits, or when not positive.
     */
    static LalRational[] stationary(LalRational[][] q) {
        int n = q.length;
        LalRational[][] matrix = new LalRational[n][n + 1];
        for (int i = 0; i < n - 1; i++) {
            for (int j = 0; j < n; j++) matrix[i][j] = q[j][i];
            matrix[i][n] = LalRational.ZERO;
        }
        for (int j = 0; j <= n; j++) matrix[n - 1][j] = LalRational.ONE;
        for (int column = 0; column < n; column++) {
            int pivot = -1;
            for (int i = column; i < n; i++) {
                if (!matrix[i][column].isZero()) {
                    pivot = i;
                    break;
                }
            }
            if (pivot < 0) return null;
            LalRational[] tmp = matrix[column];
            matrix[column] = matrix[pivot];
            matrix[pivot] = tmp;
            LalRational scale = matrix[column][column];
            for (int j = 0; j <= n; j++) matrix[column][j] = matrix[column][j].divide(scale);
            for (int row = 0; row < n; row++) {
                if (row == column) continue;
                LalRational s = matrix[row][column];
                if (!s.isZero()) {
                    for (int j = 0; j <= n; j++) matrix[row][j] = matrix[row][j].subtract(s.multiply(matrix[column][j]));
                }
            }
            for (LalRational[] row : matrix) {
                for (LalRational v : row) {
                    if (v.numerator().bitLength() > 4096 || v.denominator().bitLength() > 4096) return null;
                }
            }
        }
        LalRational[] result = new LalRational[n];
        for (int i = 0; i < n; i++) {
            result[i] = matrix[i][n];
            if (result[i].signum() <= 0) return null;
        }
        return result;
    }

    private static final class Action {
        final int active;
        final LalRational[][] activeBlock;
        final List<Integer> passiveAgents = new ArrayList<Integer>();
        final List<LalRational[][]> passiveBlocks = new ArrayList<LalRational[][]>();

        Action(int active, LalRational[][] activeBlock) {
            this.active = active;
            this.activeBlock = activeBlock;
        }
    }

    private static LalRational[][] zeros(int n) {
        LalRational[][] m = new LalRational[n][n];
        for (LalRational[] row : m) java.util.Arrays.fill(row, LalRational.ZERO);
        return m;
    }

    /** Try a bounded exact certificate (Python {@code certify}). */
    public static Outcome certify(LalModel snapshot, double[] estimatedRates, double tol) {
        List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        boolean tooBig = !snapshot.getMinSyncs().isEmpty() || snapshot.getSyncs().size() > 12;
        for (AgentRecord a : agents) if (a.getStates().size() > 12) tooBig = true;
        if (tooBig) return new Outcome(null, "Certificate supports at most 12 actions and 12 states per finite agent.");
        List<Map<String, Integer>> index = new ArrayList<Map<String, Integer>>();
        java.util.Map<String, Integer> names = new java.util.HashMap<String, Integer>();
        for (int k = 0; k < agents.size(); k++) {
            index.add(LalAgUtil.stateIndex(agents.get(k)));
            names.put(agents.get(k).getName(), k);
        }
        Set<Endpoint> activeSynced = LalAgUtil.activeSynced(snapshot);
        List<LalRational[][]> local = new ArrayList<LalRational[][]>();
        boolean autonomous = true;
        for (int k = 0; k < agents.size(); k++) {
            AgentRecord agent = agents.get(k);
            int n = agent.getStates().size();
            LalRational[][] m = zeros(n);
            for (Transition t : agent.getTransitions()) {
                if (t.isActive() && !activeSynced.contains(new Endpoint(agent.getName(), t.getAction()))) {
                    int i = index.get(k).get(t.getSource()), j = index.get(k).get(t.getTarget());
                    m[i][j] = m[i][j].add(LalRational.fromDouble(t.getValue()));
                }
            }
            double[][] graph = new double[n][n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) graph[i][j] = (i != j && m[i][j].signum() > 0) ? 1 : 0;
            if (LalAgUtil.sccCount(graph) != 1) autonomous = false;
            local.add(m);
        }
        List<Action> actions = new ArrayList<Action>();
        for (Sync sync : snapshot.getSyncs()) {
            int ai = names.get(sync.getActive().getAgent());
            Action action = new Action(ai, block(agents.get(ai), index.get(ai), sync.getActive().getAction(), Transition.ACTIVE));
            for (Endpoint p : sync.getPassives()) {
                int pk = names.get(p.getAgent());
                LalRational[][] b = block(agents.get(pk), index.get(pk), p.getAction(), Transition.PASSIVE);
                for (LalRational[] row : b) {
                    LalRational total = LalRational.ZERO;
                    for (LalRational v : row) total = total.add(v);
                    if (total.signum() <= 0) return new Outcome(null, "A passive action is disabled.");
                    for (int j = 0; j < row.length; j++) row[j] = row[j].divide(total);
                }
                action.passiveAgents.add(pk);
                action.passiveBlocks.add(b);
            }
            actions.add(action);
        }
        List<List<LalRational>> candidates = new ArrayList<List<LalRational>>();
        long[] denominators = {1, 10, 100, 1000, 10000, 100000, 1000000};
        for (double value : estimatedRates) {
            if (Double.isNaN(value) || Double.isInfinite(value) || value <= 0) {
                return new Outcome(null, "A positive finite reversed rate is required.");
            }
            List<LalRational> values = new ArrayList<LalRational>();
            LalRational exact = LalRational.fromDouble(value);
            for (long d : denominators) {
                LalRational x = exact.limitDenominator(d);
                if (x.signum() > 0 && Math.abs(x.doubleValue() - value) <= Math.max(10 * tol, 1e-12) && !values.contains(x)) {
                    values.add(x);
                }
            }
            if (values.isEmpty()) return new Outcome(null, "No bounded rational rate candidate matches the fixed point.");
            candidates.add(values);
        }
        int[] choice = new int[candidates.size()];
        int attempt = 0;
        boolean more = true;
        while (more) {
            if (attempt >= 128) return new Outcome(null, "Rational-rate candidate search exceeds its limit.");
            attempt++;
            LalRational[] rates = new LalRational[choice.length];
            for (int c = 0; c < choice.length; c++) rates[c] = candidates.get(c).get(choice[c]);
            Object outcome = tryCandidate(snapshot, agents, local, actions, rates, autonomous);
            if (outcome instanceof String) return new Outcome(null, (String) outcome);
            if (outcome != null) return new Outcome((Proof) outcome, null);
            // advance the itertools.product odometer (last position fastest)
            int pos = choice.length - 1;
            while (pos >= 0) {
                choice[pos]++;
                if (choice[pos] < candidates.get(pos).size()) break;
                choice[pos] = 0;
                pos--;
            }
            if (pos < 0) more = false;
        }
        return new Outcome(null, "No candidate satisfies the exact reversed-rate and multi-party balance conditions.");
    }

    /**
     * One rational-rate candidate: a {@link Proof}, {@code null} to try the next
     * candidate, or a String reason that ends the search (failed reachability).
     */
    private static Object tryCandidate(LalModel snapshot, List<AgentRecord> agents, List<LalRational[][]> local,
                                      List<Action> actions, LalRational[] rates, boolean autonomous) {
        List<LalRational[]> marginals = new ArrayList<LalRational[]>();
        for (int k = 0; k < agents.size(); k++) {
            int n = agents.get(k).getStates().size();
            LalRational[][] off = new LalRational[n][];
            for (int i = 0; i < n; i++) off[i] = local.get(k)[i].clone();
            for (int a = 0; a < actions.size(); a++) {
                Action action = actions.get(a);
                if (action.active == k) {
                    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) off[i][j] = off[i][j].add(action.activeBlock[i][j]);
                }
                for (int p = 0; p < action.passiveAgents.size(); p++) {
                    if (action.passiveAgents.get(p) == k) {
                        LalRational[][] pb = action.passiveBlocks.get(p);
                        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) off[i][j] = off[i][j].add(rates[a].multiply(pb[i][j]));
                    }
                }
            }
            for (int i = 0; i < n; i++) {
                off[i][i] = LalRational.ZERO;
                LalRational s = LalRational.ZERO;
                for (int j = 0; j < n; j++) s = s.add(off[i][j]);
                off[i][i] = s.negate();
            }
            LalRational[] pi = stationary(off);
            if (pi == null) return null;
            marginals.add(pi);
        }
        for (int a = 0; a < actions.size(); a++) {
            Action action = actions.get(a);
            LalRational[] m = marginals.get(action.active);
            int n = action.activeBlock.length;
            for (int j = 0; j < n; j++) {
                LalRational s = LalRational.ZERO;
                for (int i = 0; i < n; i++) s = s.add(m[i].multiply(action.activeBlock[i][j]));
                if (!s.equals(rates[a].multiply(m[j]))) return null;
            }
        }
        // Multi-way product balance has cross terms for passive marginals.
        // Requiring all but at most one passive kernel to preserve its local
        // marginal makes every such cross term vanish exactly.
        for (Action action : actions) {
            int noninvariant = 0;
            for (int p = 0; p < action.passiveAgents.size(); p++) {
                LalRational[] marginal = marginals.get(action.passiveAgents.get(p));
                LalRational[][] passive = action.passiveBlocks.get(p);
                int n = passive.length;
                boolean invariant = true;
                for (int j = 0; j < n && invariant; j++) {
                    LalRational s = LalRational.ZERO;
                    for (int i = 0; i < n; i++) s = s.add(marginal[i].multiply(passive[i][j]));
                    if (!s.equals(marginal[j])) invariant = false;
                }
                if (!invariant) noninvariant++;
            }
            if (noninvariant > 1) return null;
        }
        if (!autonomous) {
            String reason = fullReachability(snapshot, 10000);
            if (reason != null) return reason;
        }
        // Positive product-form stationary mass and full reachability from one
        // state imply that the finite global chain is irreducible.
        return new Proof(rates, marginals, autonomous ? "autonomous" : "full_reachability");
    }

    private static LalRational[][] block(AgentRecord agent, Map<String, Integer> index, String label, String role) {
        int n = agent.getStates().size();
        LalRational[][] b = zeros(n);
        for (Transition t : agent.getTransitions()) {
            if (t.getRole().equals(role) && t.getAction().equals(label)) {
                int i = index.get(t.getSource()), j = index.get(t.getTarget());
                b[i][j] = b[i][j].add(LalRational.fromDouble(t.getValue()));
            }
        }
        return b;
    }
}
