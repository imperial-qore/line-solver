package jline.solvers.ag.lal;

import jline.api.mc.Ctmc_solve;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCtmc;
import jline.lang.lal.LalModel;
import jline.lang.lal.MinSync;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/**
 * Shared helpers of the SolverAG LAL decompositions: strong connectivity,
 * local stationary vectors, the dominated-minimum lowering of
 * {@code lal_rcat._lower_minimum}, and label bookkeeping.
 */
public final class LalAgUtil {
    private LalAgUtil() {}

    /** Number of strongly connected components of the positive off-diagonal graph. */
    public static int sccCount(double[][] g) {
        int[] comp = LalCtmc.stronglyConnected(g);
        int count = 0;
        for (int c : comp) count = Math.max(count, c + 1);
        return count;
    }

    /**
     * Stationary vector of the generator built from off-diagonal rates
     * {@code off} (the diagonal is ignored), via {@code ctmc_solve}.
     */
    public static double[] stationary(double[][] off) {
        int n = off.length;
        Matrix q = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            double s = 0;
            for (int j = 0; j < n; j++) {
                if (i == j) continue;
                q.set(i, j, off[i][j]);
                s += off[i][j];
            }
            q.set(i, i, -s);
        }
        Matrix pi = Ctmc_solve.ctmc_solve(q);
        double[] out = new double[n];
        for (int i = 0; i < n; i++) out[i] = pi.get(0, i);
        return out;
    }

    /** Copy of {@code m} with a zeroed diagonal. */
    public static double[][] offDiagonal(double[][] m) {
        double[][] out = new double[m.length][];
        for (int i = 0; i < m.length; i++) {
            out[i] = m[i].clone();
            out[i][i] = 0.0;
        }
        return out;
    }

    /** Active action names of an agent, unique, in declaration order. */
    public static List<String> activeActions(AgentRecord agent) {
        LinkedHashSet<String> out = new LinkedHashSet<String>();
        for (Transition t : agent.getTransitions()) if (t.isActive()) out.add(t.getAction());
        return new ArrayList<String>(out);
    }

    /** Local state index map of an agent. */
    public static Map<String, Integer> stateIndex(AgentRecord agent) {
        Map<String, Integer> out = new LinkedHashMap<String, Integer>();
        for (int i = 0; i < agent.getStates().size(); i++) out.put(agent.getStates().get(i), i);
        return out;
    }

    /** Endpoints whose active side is synchronized by an ordinary sync. */
    public static java.util.Set<Endpoint> activeSynced(LalModel model) {
        java.util.Set<Endpoint> out = new java.util.HashSet<Endpoint>();
        for (Sync s : model.getSyncs()) out.add(s.getActive());
        return out;
    }

    /** Outcome of {@link #lowerMinimum}: a lowered model, or a refusal reason. */
    public static final class Lowered {
        public final LalModel model;
        public final List<Map<String, Object>> transformations;
        public final String reason;

        Lowered(LalModel model, List<Map<String, Object>> transformations, String reason) {
            this.model = model;
            this.transformations = transformations;
            this.reason = reason;
        }
    }

    /**
     * Lower a provably dominated minimum without changing its event law
     * (Python {@code _lower_minimum}). The bottleneck supplier keeps its active
     * role; the other suppliers become passive partners of its event.
     */
    public static Lowered lowerMinimum(LalModel snapshot) {
        Map<String, AgentRecord> agents = new LinkedHashMap<String, AgentRecord>(snapshot.getAgents());
        List<Sync> syncs = new ArrayList<Sync>(snapshot.getSyncs());
        List<Map<String, Object>> transformations = new ArrayList<Map<String, Object>>();
        for (MinSync ms : snapshot.getMinSyncs()) {
            List<Endpoint> active = ms.getActives();
            List<LalRational[]> rates = new ArrayList<LalRational[]>();
            for (Endpoint ep : active) {
                AgentRecord agent = snapshot.agent(ep.getAgent());
                List<String> states = agent.getStates();
                LalRational[] totals = new LalRational[states.size()];
                for (int s = 0; s < states.size(); s++) {
                    LalRational sum = LalRational.ZERO;
                    for (Transition t : agent.getTransitions()) {
                        if (t.isActive() && t.getAction().equals(ep.getAction()) && t.getSource().equals(states.get(s))) {
                            sum = sum.add(LalRational.fromDouble(t.getValue()));
                        }
                    }
                    if (sum.signum() <= 0) {
                        return new Lowered(null, null,
                                "AG minimum-rate lowering requires each supplier to be enabled in every state.");
                    }
                    totals[s] = sum;
                }
                rates.add(totals);
            }
            int bottleneck = -1;
            for (int i = 0; i < rates.size() && bottleneck < 0; i++) {
                LalRational mx = max(rates.get(i));
                boolean ok = true;
                for (int j = 0; j < rates.size() && ok; j++) {
                    if (j != i && mx.compareTo(min(rates.get(j))) > 0) ok = false;
                }
                if (ok) bottleneck = i;
            }
            if (bottleneck < 0) {
                return new Lowered(null, null, "AG minimum-rate lowering requires one supplier to be the bottleneck "
                        + "in every combination of local states.");
            }
            Endpoint trigger = active.get(bottleneck);
            List<Endpoint> others = new ArrayList<Endpoint>();
            for (int i = 0; i < active.size(); i++) if (i != bottleneck) others.add(active.get(i));
            for (Endpoint ep : others) {
                AgentRecord agent = agents.get(ep.getAgent());
                List<Transition> ts = new ArrayList<Transition>();
                for (Transition t : agent.getTransitions()) {
                    boolean match = t.getAction().equals(ep.getAction()) && t.isActive();
                    if (match && t.getValue() == 0) continue;
                    ts.add(match ? new Transition(t.getSource(), t.getAction(), Transition.PASSIVE, t.getValue(), t.getTarget()) : t);
                }
                agents.put(agent.getName(), new AgentRecord(agent.getName(), agent.getStates(), agent.getInitial(), ts,
                        agent.getInitialDistribution(), agent.isUnboundedQueue(), agent.getUnboundedInitial(),
                        agent.getQueueInfo()));
            }
            List<Endpoint> partners = new ArrayList<Endpoint>(others);
            partners.addAll(ms.getPassives());
            syncs.add(new Sync(trigger, partners));
            Map<String, Object> tr = new LinkedHashMap<String, Object>();
            tr.put("type", "dominated_minimum");
            tr.put("active", trigger);
            tr.put("event_label", active.get(0));
            tr.put("other_suppliers", Collections.unmodifiableList(others));
            transformations.add(tr);
        }
        return new Lowered(new LalModel(agents, syncs, new ArrayList<MinSync>()), transformations, null);
    }

    /** Label renames {@code trigger -> first supplier} recorded by the lowering. */
    public static Map<String, String> renames(List<Map<String, Object>> transformations) {
        Map<String, String> out = new LinkedHashMap<String, String>();
        if (transformations == null) return out;
        for (Map<String, Object> t : transformations) {
            out.put(((Endpoint) t.get("active")).label(), ((Endpoint) t.get("event_label")).label());
        }
        return out;
    }

    private static LalRational max(LalRational[] v) {
        LalRational m = v[0];
        for (LalRational x : v) if (x.compareTo(m) > 0) m = x;
        return m;
    }

    private static LalRational min(LalRational[] v) {
        LalRational m = v[0];
        for (LalRational x : v) if (x.compareTo(m) < 0) m = x;
        return m;
    }

    static String rename(Map<String, String> renames, String label) {
        String r = renames.get(label);
        return r == null ? label : r;
    }
}
