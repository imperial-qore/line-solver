package jline.lang.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Validation and finite CTMC compilation of LAL models (Python {@code lal/core.py}).
 *
 * <p>A synchronized active transition is blocked when any passive partner has no
 * matching transition. Passive alternatives use positive weights, normalized
 * within each partner's current state. Unsynchronized active actions are local.
 *
 * <p>Immediate actions fire in zero time with maximal progress: in a state where
 * any immediate event is enabled only the immediate events of the highest
 * priority fire, chosen in proportion to their weights, and such vanishing
 * states are eliminated by stochastic complementation in {@link #compileModel}.
 */
public final class LalCore {
    private LalCore() {}

    /** Validate with unbounded queues refused. */
    public static void validateModel(LalModel model) {
        validateModel(model, false);
    }

    /** Validate the common agent model used by both frontends (Python {@code validate_model}). */
    public static void validateModel(LalModel model, boolean allowUnbounded) {
        Map<String, AgentRecord> agents = model.getAgents();
        if (agents.isEmpty()) throw new IllegalArgumentException("At least one agent is required");
        for (Map.Entry<String, AgentRecord> entry : agents.entrySet()) {
            String name = entry.getKey();
            AgentRecord agent = entry.getValue();
            if (agent.getEmbedded() != null) {
                if (!name.equals(agent.getName())) throw new IllegalArgumentException("Invalid embedded agent name " + name);
                continue;
            }
            if (agent.isUnboundedQueue() && !allowUnbounded) {
                throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                        "This method requires finite agents; the composition contains an unbounded queue.");
            }
            if (!name.equals(agent.getName()) || agent.getStates().isEmpty()
                    || new HashSet<String>(agent.getStates()).size() != agent.getStates().size()
                    || !agent.getStates().contains(agent.getInitial())) {
                throw new IllegalArgumentException("Invalid states or initial state in " + name);
            }
            double[] p = agent.getInitialDistribution();
            if (p != null) {
                boolean bad = p.length != agent.getStates().size();
                double sum = 0;
                if (!bad) {
                    for (double x : p) {
                        if (Double.isNaN(x) || Double.isInfinite(x) || x < 0) bad = true;
                        sum += x;
                    }
                }
                if (bad || !(Math.abs(sum - 1.0) <= 1e-12)) {
                    throw new IllegalArgumentException("Invalid initial distribution in " + name);
                }
            }
            for (Transition t : agent.getTransitions()) {
                if (!agent.getStates().contains(t.getSource()) || !agent.getStates().contains(t.getTarget())) {
                    throw new IllegalArgumentException("Unknown state in " + name);
                }
                if (!t.isActive() && !t.isPassive() && !t.isImmediate()) {
                    throw new IllegalArgumentException("Unknown action role '" + t.getRole() + "'");
                }
                if (t.isFunctional()) continue;
                double v = t.getValue();
                if (Double.isNaN(v) || Double.isInfinite(v) || v < 0 || ((t.isPassive() || t.isImmediate()) && v == 0)) {
                    throw new IllegalArgumentException(
                            "Rates must be finite and nonnegative; passive and immediate weights must be positive");
                }
            }
        }
        if (model.hasDiscreteAgent()) {
            if (agents.size() != 1 || !model.getSyncs().isEmpty() || !model.getMinSyncs().isEmpty()
                    || !model.getExtSyncs().isEmpty()) {
                throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                        "a discrete-time agent (MarkovChain) must be the only part of its composition: "
                                + "LINE has no composition of DTMCs.");
            }
        }
        Set<Endpoint> usedActive = new HashSet<Endpoint>();
        Set<Endpoint> usedPassive = new HashSet<Endpoint>();
        for (Sync sync : model.getSyncs()) {
            Endpoint a = sync.getActive();
            List<Endpoint> partners = sync.getPassives();
            List<Endpoint> endpoints = new ArrayList<Endpoint>();
            endpoints.add(a);
            endpoints.addAll(partners);
            if (partners.isEmpty() || !allKnownDistinct(endpoints, agents)) {
                throw new IllegalArgumentException("Synchronization requires distinct known agents");
            }
            boolean dup = usedActive.contains(a) || usedPassive.contains(a);
            for (Endpoint p : partners) if (usedActive.contains(p)) dup = true;
            if (dup) throw new IllegalArgumentException("An endpoint can participate in only one synchronization");
            usedActive.add(a);
            usedPassive.addAll(partners);
            Set<String> r = roles(agents, a);
            if (r == null) {
                throw new IllegalArgumentException(a.label() + ": an embedded node action cannot drive a hand-agent "
                        + "synchronization; synchronize the node key with hand passives instead");
            }
            if (r.isEmpty() || r.size() != 1 || !(r.contains(Transition.ACTIVE) || r.contains(Transition.IMMEDIATE))) {
                throw new IllegalArgumentException(a + " must have only active transitions");
            }
            for (Endpoint b : partners) {
                Set<String> rb = roles(agents, b);
                if (rb == null) {
                    if (!b.isNodeEvent()) {
                        throw new IllegalArgumentException(b + " is not an action of the embedded agent " + b.getAgent());
                    }
                    agents.get(b.getAgent()).getEmbedded().checkInjection(b.getNodeEvent());
                    continue;
                }
                if (rb.size() != 1 || !rb.contains(Transition.PASSIVE)) {
                    throw new IllegalArgumentException(b + " must have only passive transitions");
                }
            }
        }
        for (MinSync ms : model.getMinSyncs()) {
            List<Endpoint> endpoints = ms.endpoints();
            if (ms.getActives().size() < 2) {
                throw new IllegalArgumentException("minimum synchronization requires at least two active endpoints");
            }
            boolean dup = new HashSet<Endpoint>(endpoints).size() != endpoints.size();
            for (Endpoint ep : endpoints) if (usedActive.contains(ep) || usedPassive.contains(ep)) dup = true;
            if (dup) throw new IllegalArgumentException("An endpoint can participate in only one synchronization");
            if (!allKnownDistinct(endpoints, agents)) {
                throw new IllegalArgumentException("Synchronization requires distinct known agents");
            }
            for (Endpoint ep : endpoints) {
                if (agents.get(ep.getAgent()).getEmbedded() != null) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Synchronization"),
                            "synchronize_min cannot take an embedded node action: it would retime LINE's own event.");
                }
            }
            usedActive.addAll(ms.getActives());
            usedPassive.addAll(ms.getPassives());
            for (Endpoint a : ms.getActives()) checkRole(agents, a, Transition.ACTIVE);
            for (Endpoint p : ms.getPassives()) checkRole(agents, p, Transition.PASSIVE);
        }
        for (ExtSync es : model.getExtSyncs()) {
            AgentRecord owner = agents.get(es.getAgent());
            if (owner == null || owner.getEmbedded() == null) {
                throw new IllegalArgumentException(es.getAgent() + " is not an embedded agent");
            }
            Set<String> names = new HashSet<String>();
            names.add(es.getAgent());
            boolean bad = es.getPartners().isEmpty();
            for (Endpoint p : es.getPartners()) {
                if (!agents.containsKey(p.getAgent())) bad = true;
                names.add(p.getAgent());
            }
            if (bad || names.size() != es.getPartners().size() + 1) {
                throw new IllegalArgumentException("Synchronization requires distinct known agents");
            }
            for (Endpoint b : es.getPartners()) {
                Set<String> rb = roles(agents, b);
                if (rb == null || rb.size() != 1 || !rb.contains(Transition.PASSIVE)) {
                    throw new IllegalArgumentException(b + " must have only passive transitions");
                }
            }
            usedPassive.addAll(es.getPartners());
        }
        for (AgentRecord agent : agents.values()) {
            if (agent.getEmbedded() != null) continue;
            for (Transition t : agent.getTransitions()) {
                if (t.isPassive() && !usedPassive.contains(new Endpoint(agent.getName(), t.getAction()))) {
                    throw new IllegalArgumentException("Unconnected passive action " + agent.getName() + "." + t.getAction());
                }
            }
        }
    }

    /** Roles of an endpoint's transitions, or {@code null} for an embedded agent. */
    private static Set<String> roles(Map<String, AgentRecord> agents, Endpoint ep) {
        AgentRecord agent = agents.get(ep.getAgent());
        if (agent.getEmbedded() != null) return null;
        Set<String> r = new HashSet<String>();
        if (ep.isNodeEvent()) return r;
        for (Transition t : agent.getTransitions()) if (t.getAction().equals(ep.getAction())) r.add(t.getRole());
        return r;
    }

    private static boolean allKnownDistinct(List<Endpoint> endpoints, Map<String, AgentRecord> agents) {
        Set<String> names = new HashSet<String>();
        for (Endpoint ep : endpoints) {
            if (!agents.containsKey(ep.getAgent())) return false;
            names.add(ep.getAgent());
        }
        return names.size() == endpoints.size();
    }

    static void checkRole(Map<String, AgentRecord> agents, Endpoint ep, String role) {
        AgentRecord agent = agents.get(ep.getAgent());
        boolean any = false;
        if (agent.getEmbedded() == null && !ep.isNodeEvent()) {
            for (Transition t : agent.getTransitions()) {
                if (t.getAction().equals(ep.getAction())) {
                    any = true;
                    if (!t.getRole().equals(role)) {
                        throw new IllegalArgumentException(ep + " must have only " + role + " transitions");
                    }
                }
            }
        }
        if (!any) throw new IllegalArgumentException(ep + " must have only " + role + " transitions");
    }

    /** Parse LAL source, throwing {@link IllegalArgumentException} on invalid input. */
    public static LalModel parse(String source) {
        return new LalParser(source).parse();
    }

    /**
     * Features of a model that only the extended kernel interprets (Python
     * {@code model_features}): {@code embedded}, {@code immediate},
     * {@code functional} and {@code multilabel}, in sorted order.
     */
    public static java.util.SortedSet<String> modelFeatures(LalModel model) {
        java.util.TreeSet<String> features = new java.util.TreeSet<String>();
        for (AgentRecord agent : model.getAgents().values()) {
            if (agent.getEmbedded() != null) {
                features.add("embedded");
                continue;
            }
            for (Transition t : agent.getTransitions()) {
                if (t.isImmediate()) features.add("immediate");
                if (t.isFunctional()) features.add("functional");
                if (t.isMultiLabel()) features.add("multilabel");
            }
        }
        if (!model.getExtSyncs().isEmpty()) features.add("embedded");
        return features;
    }

    /** Comma-joined sorted feature names, as Python joins them in refusal messages. */
    public static String joinFeatures(java.util.Collection<String> features) {
        StringBuilder sb = new StringBuilder();
        for (String f : new java.util.TreeSet<String>(features)) {
            if (sb.length() > 0) sb.append(", ");
            sb.append(f);
        }
        return sb.toString();
    }

    /** Return the extended event kernel of a validated model (Python {@code events}). */
    public static EventKernel events(LalModel model) {
        validateModel(model);
        return new EventKernel(model);
    }

    /**
     * Return the legacy timed kernel of a validated model (Python
     * {@code event_kernel}). Models with immediate actions, embedded LINE
     * objects or multi-label events need the extended interface and are
     * refused, so a solver path built on this kernel cannot misread them.
     */
    public static EventKernel eventKernel(LalModel model) {
        java.util.SortedSet<String> features = modelFeatures(model);
        features.retainAll(java.util.Arrays.asList("immediate", "embedded", "multilabel"));
        if (!features.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "this LAL method supports only timed hand-declared agents; the composition uses "
                            + joinFeatures(features) + " actions.");
        }
        validateModel(model);
        return new EventKernel(model);
    }

    /** Compile the full Cartesian state space. */
    public static LalCompiled compileModel(LalModel model) {
        return compileModel(model, false, null, null);
    }

    /**
     * Compile the finite state space and labelled event matrices (Python {@code compile_model}).
     *
     * <p>Matrices contain nonnegative event rates, including observable
     * self-events. The generator excludes those self-events. Vanishing states
     * (an immediate event enabled, or a vanishing state of an embedded LINE
     * model) are eliminated by stochastic complementation: the generator and the
     * label matrices are returned over the tangible states, and each label
     * matrix credits the firings made inside vanishing excursions to the
     * tangible state the excursion started from and the one it ends in. A model
     * embedding a LINE object is always enumerated from its initial support.
     *
     * @param reachableOnly  enumerate only states reachable from the initial support
     * @param maxStates      reachable-state cap, or {@code null}
     * @param maxDenseBytes  dense storage cap in bytes, or {@code null}
     */
    public static LalCompiled compileModel(LalModel model, boolean reachableOnly, Long maxStates, Long maxDenseBytes) {
        validateModel(model);
        EventKernel kernel = new EventKernel(model);
        List<String> labels = kernel.getLabels();
        if (modelFeatures(model).contains("embedded")) reachableOnly = true;
        String limitNote = "";
        if (reachableOnly && maxDenseBytes != null) {
            long denseCap = Math.max(1L, isqrt(maxDenseBytes / (8L * (labels.size() + 4))));
            if (maxStates == null || denseCap < maxStates) {
                maxStates = denseCap;
                limitNote = " (set by the dense matrix storage limit of " + maxDenseBytes + " bytes)";
            }
        }
        List<String> names = kernel.getAgentNames();
        int nAgents = names.size();
        List<List<int[]>> choiceIdx = new ArrayList<List<int[]>>();
        List<List<Double>> choiceProb = new ArrayList<List<Double>>();
        double supportSize = 1;
        List<Integer> vanishingParts = new ArrayList<Integer>();
        for (int ai = 0; ai < nAgents; ai++) {
            AgentRecord agent = model.agent(names.get(ai));
            List<int[]> idx = new ArrayList<int[]>();
            List<Double> prob = new ArrayList<Double>();
            double[] dist = agent.getInitialDistribution();
            if (agent.getEmbedded() != null) {
                idx.add(new int[]{agent.getEmbedded().getInitial()});
                prob.add(1.0);
                if (agent.getEmbedded().hasVanishing()) vanishingParts.add(ai);
            } else if (dist == null) {
                idx.add(new int[]{agent.stateIndex(agent.getInitial())});
                prob.add(1.0);
            } else {
                for (int s = 0; s < dist.length; s++) {
                    if (dist[s] > 0) {
                        idx.add(new int[]{s});
                        prob.add(dist[s]);
                    }
                }
            }
            choiceIdx.add(idx);
            choiceProb.add(prob);
            supportSize *= idx.size();
        }
        if (reachableOnly && maxStates != null && supportSize > maxStates) {
            throw new StateSpaceLimitException("initial support exceeds reachable state space limit " + maxStates + limitNote);
        }
        // itertools.product order: last agent varies fastest
        List<int[]> initialStates = new ArrayList<int[]>();
        List<Double> initialProbs = new ArrayList<Double>();
        int[] counter = new int[nAgents];
        while (true) {
            int[] st = new int[nAgents];
            double p = 1;
            for (int a = 0; a < nAgents; a++) {
                st[a] = choiceIdx.get(a).get(counter[a])[0];
                p *= choiceProb.get(a).get(counter[a]);
            }
            initialStates.add(st);
            initialProbs.add(p);
            int a = nAgents - 1;
            while (a >= 0) {
                counter[a]++;
                if (counter[a] < choiceIdx.get(a).size()) break;
                counter[a] = 0;
                a--;
            }
            if (a < 0) break;
        }
        List<int[]> states;
        Map<StateKey, Integer> lookup = new HashMap<StateKey, Integer>();
        List<List<LalEvent>> out = new ArrayList<List<LalEvent>>();
        List<Boolean> vanish = new ArrayList<Boolean>();
        if (reachableOnly) {
            if (maxStates != null && initialStates.size() > maxStates) {
                throw new StateSpaceLimitException("reachable state space exceeds limit " + maxStates + limitNote);
            }
            states = new ArrayList<int[]>();
            for (int[] st : initialStates) {
                StateKey key = new StateKey(st);
                if (!lookup.containsKey(key)) {
                    lookup.put(key, states.size());
                    states.add(st);
                }
            }
            for (int i = 0; i < states.size(); i++) {
                boolean[] isV = new boolean[1];
                List<LalEvent> evs = enabled(kernel, states.get(i), vanishingParts, isV);
                out.add(evs);
                vanish.add(isV[0]);
                for (LalEvent e : evs) {
                    StateKey key = new StateKey(e.target);
                    if (!lookup.containsKey(key)) {
                        if (maxStates != null && states.size() >= maxStates) {
                            throw new StateSpaceLimitException("reachable state space exceeds limit " + maxStates + limitNote);
                        }
                        lookup.put(key, states.size());
                        states.add(e.target);
                    }
                }
            }
        } else {
            states = kernel.cartesianStates();
            for (int i = 0; i < states.size(); i++) lookup.put(new StateKey(states.get(i)), i);
            for (int i = 0; i < states.size(); i++) {
                boolean[] isV = new boolean[1];
                out.add(enabled(kernel, states.get(i), vanishingParts, isV));
                vanish.add(isV[0]);
            }
        }
        int n = states.size();
        if (maxDenseBytes != null) {
            java.math.BigInteger estimate = java.math.BigInteger.valueOf(n).multiply(java.math.BigInteger.valueOf(n))
                    .multiply(java.math.BigInteger.valueOf(8L * (labels.size() + 4)));
            if (estimate.compareTo(java.math.BigInteger.valueOf(maxDenseBytes)) > 0) {
                throw new StateSpaceLimitException("estimated dense matrix storage is " + estimate
                        + " bytes; limit is " + maxDenseBytes);
            }
        }
        double[] initialDistribution = new double[n];
        for (int k = 0; k < initialStates.size(); k++) {
            initialDistribution[lookup.get(new StateKey(initialStates.get(k)))] += initialProbs.get(k);
        }
        // Retain declared labels even when an action is disabled in every state.
        LinkedHashMap<String, double[][]> events = new LinkedHashMap<String, double[][]>();
        for (String label : labels) events.put(label, new double[n][n]);
        double[][] allrates = new double[n][n];
        boolean anyVanishing = false;
        for (int i = 0; i < n; i++) {
            if (vanish.get(i)) anyVanishing = true;
            for (LalEvent e : out.get(i)) {
                int j = lookup.get(new StateKey(e.target));
                allrates[i][j] += e.rate;
                for (String label : e.labels) {
                    double[][] m = events.get(label);
                    if (m == null) {
                        m = new double[n][n];
                        events.put(label, m);
                    }
                    m[i][j] += e.rate;
                }
            }
        }
        List<String[]> named = new ArrayList<String[]>();
        for (int[] st : states) named.add(kernel.stateNames(st));
        if (!anyVanishing) {
            double[][] q = new double[n][n];
            for (int i = 0; i < n; i++) {
                double s = 0;
                for (int j = 0; j < n; j++) {
                    if (i != j) {
                        q[i][j] = allrates[i][j];
                        s += q[i][j];
                    }
                }
                q[i][i] = -s;
            }
            int initial = lookup.get(new StateKey(initialStates.get(0)));
            return new LalCompiled(named, states, initial, q, events, initialDistribution);
        }
        return complement(named, states, events, allrates, vanish, initialDistribution);
    }

    private static List<LalEvent> enabled(EventKernel kernel, int[] state, List<Integer> vanishingParts, boolean[] isV) {
        List<LalEvent> evs = new ArrayList<LalEvent>();
        boolean imm = false;
        for (LalEvent e : kernel.events(state)) {
            if (e.rate > 0) {
                evs.add(e);
                if (e.immediate) imm = true;
            }
        }
        boolean v = imm;
        for (int i : vanishingParts) {
            if (kernel.agent(i).getEmbedded().isVanishing(state[i])) v = true;
        }
        isV[0] = v;
        return v ? EventKernel.selected(evs) : evs;
    }

    /** Eliminate the vanishing states by stochastic complementation (Python {@code _complement}). */
    private static LalCompiled complement(List<String[]> named, List<int[]> states,
                                          LinkedHashMap<String, double[][]> ev, double[][] allrates,
                                          List<Boolean> vanish, double[] initialDistribution) {
        int n = states.size();
        List<Integer> tl = new ArrayList<Integer>();
        List<Integer> vl = new ArrayList<Integer>();
        for (int i = 0; i < n; i++) {
            if (vanish.get(i)) vl.add(i);
            else tl.add(i);
        }
        if (tl.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "every reachable state is vanishing: the immediate actions never let time advance.");
        }
        int nt = tl.size(), nv = vl.size();
        double[][] off = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) off[i][j] = i == j ? 0.0 : allrates[i][j];
        double[][] negQvv = new double[nv][nv];
        for (int a = 0; a < nv; a++) {
            double rowsum = 0;
            for (int j = 0; j < n; j++) rowsum += off[vl.get(a)][j];
            for (int b = 0; b < nv; b++) negQvv[a][b] = -off[vl.get(a)][vl.get(b)];
            negQvv[a][a] += rowsum;
        }
        double[][] qvt = sub(off, vl, tl);
        double[][] absorb;
        double[][] entry;
        try {
            absorb = LalLinalg.solve(negQvv, qvt);                     // N Q_VT: exit law into T
            double[][] negQvvT = transpose(negQvv);
            double[][] qtvT = transpose(sub(off, tl, vl));
            entry = transpose(LalLinalg.solve(negQvvT, qtvT));         // Q_TV N
        } catch (ArithmeticException exc) {
            absorb = null;
            entry = null;
        }
        boolean ok = absorb != null;
        if (ok) {
            for (double[] row : absorb) {
                double s = 0;
                for (double x : row) {
                    if (Double.isNaN(x) || Double.isInfinite(x)) ok = false;
                    s += x;
                }
                if (!(Math.abs(s - 1.0) <= 1e-8 + 1e-5)) ok = false;
            }
        }
        if (!ok) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "the immediate actions form a cycle that never returns to a tangible state.");
        }
        double[][] q = add(sub(off, tl, tl), mul(sub(off, tl, vl), absorb));
        for (int i = 0; i < nt; i++) {
            q[i][i] = 0.0;
            double s = 0;
            for (int j = 0; j < nt; j++) s += q[i][j];
            q[i][i] = -s;
        }
        LinkedHashMap<String, double[][]> events = new LinkedHashMap<String, double[][]>();
        for (Map.Entry<String, double[][]> e : ev.entrySet()) {
            double[][] r = e.getValue();
            double[][] m = sub(r, tl, tl);
            m = add(m, mul(sub(r, tl, vl), absorb));
            m = add(m, mul(entry, sub(r, vl, tl)));
            m = add(m, mul(mul(entry, sub(r, vl, vl)), absorb));
            events.put(e.getKey(), m);
        }
        double[] p0 = new double[nt];
        for (int a = 0; a < nt; a++) p0[a] = initialDistribution[tl.get(a)];
        for (int b = 0; b < nv; b++) {
            double w = initialDistribution[vl.get(b)];
            if (w == 0) continue;
            for (int a = 0; a < nt; a++) p0[a] += w * absorb[b][a];
        }
        List<String[]> tangible = new ArrayList<String[]>();
        List<int[]> tangibleIdx = new ArrayList<int[]>();
        for (int i : tl) {
            tangible.add(named.get(i));
            tangibleIdx.add(states.get(i));
        }
        int initial = 0;
        while (initial < nt && !(p0[initial] > 0)) initial++;
        if (initial == nt) initial = 0;
        return new LalCompiled(tangible, tangibleIdx, initial, q, events, p0, nv);
    }

    private static double[][] sub(double[][] m, List<Integer> rows, List<Integer> cols) {
        double[][] out = new double[rows.size()][cols.size()];
        for (int a = 0; a < rows.size(); a++) {
            double[] src = m[rows.get(a)];
            for (int b = 0; b < cols.size(); b++) out[a][b] = src[cols.get(b)];
        }
        return out;
    }

    private static double[][] transpose(double[][] m) {
        int r = m.length, c = r == 0 ? 0 : m[0].length;
        double[][] out = new double[c][r];
        for (int i = 0; i < r; i++) for (int j = 0; j < c; j++) out[j][i] = m[i][j];
        return out;
    }

    private static double[][] mul(double[][] a, double[][] b) {
        int r = a.length, k = b.length, c = k == 0 ? 0 : b[0].length;
        double[][] out = new double[r][c];
        for (int i = 0; i < r; i++) {
            for (int p = 0; p < k; p++) {
                double x = a[i][p];
                if (x == 0) continue;
                for (int j = 0; j < c; j++) out[i][j] += x * b[p][j];
            }
        }
        return out;
    }

    private static double[][] add(double[][] a, double[][] b) {
        double[][] out = new double[a.length][];
        for (int i = 0; i < a.length; i++) {
            out[i] = a[i].clone();
            for (int j = 0; j < out[i].length; j++) out[i][j] += b[i][j];
        }
        return out;
    }

    static long isqrt(long v) {
        if (v <= 0) return 0;
        long r = (long) Math.sqrt((double) v);
        while (r * r > v) r--;
        while ((r + 1) * (r + 1) <= v) r++;
        return r;
    }

    /** Hashable wrapper of a joint state given as local state indices. */
    public static final class StateKey {
        private final int[] s;
        private final int h;

        public StateKey(int[] s) {
            this.s = s;
            this.h = java.util.Arrays.hashCode(s);
        }

        public int[] get() { return s; }

        @Override
        public boolean equals(Object o) {
            return o instanceof StateKey && java.util.Arrays.equals(s, ((StateKey) o).s);
        }

        @Override
        public int hashCode() { return h; }
    }

    /** Ordered unique labels helper. */
    static List<String> unique(List<String> items) {
        return new ArrayList<String>(new LinkedHashSet<String>(items));
    }
}
