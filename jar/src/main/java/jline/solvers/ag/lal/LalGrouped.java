package jline.solvers.ag.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalCtmc;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.MinSync;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * Grouped finite LAL decomposition: exact within groups, mean-field across
 * them (Python {@code solver_ag.lal_grouped}).
 */
public final class LalGrouped {
    private LalGrouped() {}

    private static List<?> asList(Object o) {
        if (o instanceof List) return (List<?>) o;
        if (o instanceof Object[]) return Arrays.asList((Object[]) o);
        return null;
    }

    /**
     * Validate and complete a user-provided partition without enumeration
     * (Python {@code group_partition}). {@code groups} is a list (or array) of
     * lists (or arrays) of agent names; agents not named become singletons.
     */
    public static List<List<String>> groupPartition(LalModel snapshot, Object groups, Object maxStates) {
        if (!(maxStates instanceof Integer) || (Integer) maxStates <= 0) {
            throw new IllegalArgumentException("group_max_states must be a positive integer");
        }
        List<?> list = asList(groups);
        if (list == null || list.isEmpty()) {
            throw new IllegalArgumentException("groups must contain one or more lists of agent names");
        }
        Set<String> seen = new HashSet<String>();
        List<List<String>> partition = new ArrayList<List<String>>();
        for (Object g : list) {
            List<?> group = asList(g);
            boolean ok = group != null && !group.isEmpty();
            if (ok) for (Object name : group) if (!(name instanceof String)) ok = false;
            if (!ok) throw new IllegalArgumentException("each group must be a nonempty list of agent names");
            List<String> names = new ArrayList<String>();
            for (Object name : group) names.add((String) name);
            for (String name : names) {
                if (snapshot.agent(name) == null) throw new IllegalArgumentException("group contains an unknown agent");
            }
            Set<String> unique = new HashSet<String>(names);
            boolean overlap = false;
            for (String name : names) if (seen.contains(name)) overlap = true;
            if (unique.size() != names.size() || overlap) {
                throw new IllegalArgumentException("an agent may belong to only one group");
            }
            seen.addAll(names);
            partition.add(Collections.unmodifiableList(names));
        }
        for (String name : snapshot.agentNames()) {
            if (!seen.contains(name)) partition.add(Collections.singletonList(name));
        }
        return partition;
    }

    private static final class Participant {
        final String name;
        final String action;
        final boolean active;

        Participant(String name, String action, boolean active) {
            this.name = name;
            this.action = action;
            this.active = active;
        }
    }

    private static final class Choice {
        final List<String> target;
        final double probability;

        Choice(List<String> target, double probability) {
            this.target = target;
            this.probability = probability;
        }
    }

    private static final class Moves {
        final double cap;
        final List<Choice> choices;

        Moves(double cap, List<Choice> choices) {
            this.cap = cap;
            this.choices = choices;
        }
    }

    private static final class Option {
        final double total;
        final List<String> targets = new ArrayList<String>();
        final List<Double> weights = new ArrayList<Double>();

        Option(double total) {
            this.total = total;
        }
    }

    private static Option options(LalModel snapshot, String name, String action, boolean active, String state) {
        List<Transition> ts = new ArrayList<Transition>();
        double total = 0;
        for (Transition t : snapshot.agent(name).getTransitions()) {
            if ((active ? t.isActive() : t.isPassive()) && t.getAction().equals(action)
                    && t.getSource().equals(state) && t.getValue() > 0) {
                ts.add(t);
                total += t.getValue();
            }
        }
        Option o = new Option(total);
        if (total != 0) {
            for (Transition t : ts) {
                o.targets.add(t.getTarget());
                o.weights.add(t.getValue() / total);
            }
        }
        return o;
    }

    private static Moves transitions(LalModel snapshot, Map<String, Integer> positions, List<String> state,
                                     List<Participant> participants) {
        List<Double> caps = new ArrayList<Double>();
        List<Integer> pos = new ArrayList<Integer>();
        List<Option> branches = new ArrayList<Option>();
        for (Participant p : participants) {
            int at = positions.get(p.name);
            Option o = options(snapshot, p.name, p.action, p.active, state.get(at));
            if (o.total <= 0) return new Moves(0.0, new ArrayList<Choice>());
            if (p.active) caps.add(o.total);
            pos.add(at);
            branches.add(o);
        }
        double cap = Double.POSITIVE_INFINITY;
        if (!caps.isEmpty()) {
            cap = caps.get(0);
            for (double c : caps) cap = Math.min(cap, c);
        }
        double combos = 1;
        for (Option o : branches) combos *= o.targets.size();
        if (combos > 1000000) {
            throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                    "Grouped event has more than 1000000 local branch combinations.");
        }
        List<Choice> choices = new ArrayList<Choice>();
        int m = branches.size();
        int[] sel = new int[m];
        while (true) {
            List<String> target = new ArrayList<String>(state);
            double probability = 1.0;
            for (int b = 0; b < m; b++) {
                target.set(pos.get(b), branches.get(b).targets.get(sel[b]));
                probability *= branches.get(b).weights.get(sel[b]);
            }
            choices.add(new Choice(target, probability));
            int b = m - 1;
            while (b >= 0) {
                sel[b]++;
                if (sel[b] < branches.get(b).targets.size()) break;
                sel[b] = 0;
                b--;
            }
            if (b < 0) break;
        }
        return new Moves(cap, choices);
    }

    private static double expectation(List<LalMeanField.Dist> distributions, Double cutoff) {
        // A passive-only group has capacity infinity when enabled. Ignore
        // infinity as a breakpoint, but retain it in the survival probabilities.
        if (cutoff != null && cutoff <= 0) return 0.0;
        TreeSet<Double> points = new TreeSet<Double>();
        for (LalMeanField.Dist d : distributions) {
            for (double x : d.rates) if (x > 0 && x < Double.POSITIVE_INFINITY) points.add(x);
        }
        if (cutoff != null && !Double.isInfinite(cutoff) && !Double.isNaN(cutoff)) {
            TreeSet<Double> kept = new TreeSet<Double>();
            for (double x : points) if (x < cutoff) kept.add(x);
            kept.add(cutoff);
            points = kept;
        }
        if (points.isEmpty()) {
            for (LalMeanField.Dist d : distributions) {
                for (double x : d.rates) if (!Double.isInfinite(x) && !Double.isNaN(x)) return 0.0;
            }
            throw new IllegalArgumentException("event has no active rate");
        }
        double result = 0.0, last = 0.0;
        for (double point : points) {
            double prod = 1.0;
            for (LalMeanField.Dist d : distributions) {
                double s = 0;
                for (int j = 0; j < d.rates.length; j++) if (d.rates[j] >= point) s += d.pi[j];
                prod *= s;
            }
            result += (point - last) * prod;
            last = point;
        }
        return result;
    }

    /** Python {@code solve_composition(model, groups, max_states=256, tol=1e-4, max_iter=100, damping=.5)}. */
    public static LalAGResult solveComposition(Composition model, Object groups, int maxStates, double tol, int maxIter) {
        return solveComposition(model, groups, maxStates, tol, maxIter, 0.5);
    }

    public static LalAGResult solveComposition(Composition model, Object groups, int maxStates, double tol,
                                               int maxIter, double damping) {
        LalModel snapshot = model.getModel();
        LalCore.validateModel(snapshot);
        if (Double.isNaN(tol) || Double.isInfinite(tol) || tol <= 0 || maxIter <= 0) {
            throw new IllegalArgumentException("Grouped tolerance and maximum iterations must be positive");
        }
        List<String> names = snapshot.agentNames();
        List<List<String>> partition = groupPartition(snapshot, groups, maxStates);
        if (partition.size() == 1) {
            // One group is the original finite CTMC, including reducible chains and
            // the declared initial distribution. Do not infer a product form.
            LalCtmc.Result exactResult = LalCtmc.solveComposition(snapshot, Long.valueOf(maxStates),
                    Long.valueOf(LalCtmc.DEFAULT_MAX_DENSE_BYTES));
            boolean exact = !Boolean.TRUE.equals(model.getSourceTruncated());
            LalAGResult result = LalAGResult.withDiagnostics();
            result.diagnostics.put("groups", partition);
            result.diagnostics.put("group_states", Collections.singletonList(exactResult.states.size()));
            Map<String, Object> dist = new LinkedHashMap<String, Object>();
            dist.put("agents", Collections.unmodifiableList(new ArrayList<String>(names)));
            dist.put("states", exactResult.states);
            dist.put("probabilities", exactResult.probabilities.clone());
            result.diagnostics.put("group_distributions", Collections.singletonList(dist));
            result.diagnostics.put("approximation", null);
            result.diagnostics.put("product_form_certified", false);
            result.diagnostics.put("certificate_reason", "One group was solved by explicit finite CTMC.");
            LalTable stateTable = exactResult.stateTable.copy();
            LalTable actionTable = exactResult.actionTable.copy();
            for (LalTable t : new LalTable[]{stateTable, actionTable}) {
                t.setAttr("method", "grouped");
                t.setAttr("exact", exact);
                t.setAttr("converged", true);
                t.setAttr("groups", partition);
                t.setAttr("product_form_certified", false);
            }
            result.stateTable = stateTable;
            result.actionTable = actionTable;
            result.iterations = 1;
            result.converged = true;
            result.residual = 0.0;
            result.method = "grouped";
            result.exact = exact;
            return result;
        }

        List<String> labels = LalCore.eventKernel(snapshot).getLabels();
        Map<Endpoint, List<Endpoint>> ordinary = new HashMap<Endpoint, List<Endpoint>>();
        for (Sync s : snapshot.getSyncs()) ordinary.put(s.getActive(), s.getPassives());
        Set<Endpoint> minMembers = new HashSet<Endpoint>();
        for (MinSync m : snapshot.getMinSyncs()) minMembers.addAll(m.getActives());
        Map<String, List<Endpoint>[]> declarations = new LinkedHashMap<String, List<Endpoint>[]>();
        for (AgentRecord agent : snapshot.getAgents().values()) {
            for (String action : LalAgUtil.activeActions(agent)) {
                Endpoint endpoint = new Endpoint(agent.getName(), action);
                if (minMembers.contains(endpoint)) continue;
                List<Endpoint> ps = ordinary.get(endpoint);
                declarations.put(agent.getName() + "." + action,
                        pairOf(Collections.singletonList(endpoint), ps == null ? Collections.<Endpoint>emptyList() : ps));
            }
        }
        for (MinSync m : snapshot.getMinSyncs()) {
            declarations.put(m.getActives().get(0).label(), pairOf(m.getActives(), m.getPassives()));
        }

        List<Map<String, double[]>> groupCaps = new ArrayList<Map<String, double[]>>();
        List<Map<String, double[][]>> groupKernels = new ArrayList<Map<String, double[][]>>();
        List<List<List<String>>> groupStates = new ArrayList<List<List<String>>>();
        long denseBytes = 0;
        for (List<String> group : partition) {
            Map<String, Integer> positions = new HashMap<String, Integer>();
            for (int i = 0; i < group.size(); i++) positions.put(group.get(i), i);
            Map<String, List<Participant>> localEvents = new LinkedHashMap<String, List<Participant>>();
            for (Map.Entry<String, List<Endpoint>[]> e : declarations.entrySet()) {
                List<Participant> participants = new ArrayList<Participant>();
                for (Endpoint a : e.getValue()[0]) {
                    if (positions.containsKey(a.getAgent())) participants.add(new Participant(a.getAgent(), a.getAction(), true));
                }
                for (Endpoint p : e.getValue()[1]) {
                    if (positions.containsKey(p.getAgent())) participants.add(new Participant(p.getAgent(), p.getAction(), false));
                }
                if (!participants.isEmpty()) localEvents.put(e.getKey(), participants);
            }
            List<List<String>> initialChoices = new ArrayList<List<String>>();
            double support = 1;
            for (String name : group) {
                AgentRecord agent = snapshot.agent(name);
                double[] dist = agent.getInitialDistribution();
                List<String> choices = new ArrayList<String>();
                if (dist == null) {
                    choices.add(agent.getInitial());
                } else {
                    for (int j = 0; j < agent.getStates().size(); j++) if (dist[j] > 0) choices.add(agent.getStates().get(j));
                }
                initialChoices.add(choices);
                support *= choices.size();
            }
            if (support > maxStates) {
                throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"), "Initial group support exceeds group_max_states.");
            }
            List<List<String>> states = new ArrayList<List<String>>();
            Map<List<String>, Integer> lookup = new HashMap<List<String>, Integer>();
            int[] sel = new int[group.size()];
            boolean empty = false;
            for (List<String> c : initialChoices) if (c.isEmpty()) empty = true;
            while (!empty) {
                List<String> s = new ArrayList<String>();
                for (int i = 0; i < sel.length; i++) s.add(initialChoices.get(i).get(sel[i]));
                if (!lookup.containsKey(s)) lookup.put(s, states.size());
                states.add(s);
                int b = sel.length - 1;
                while (b >= 0) {
                    sel[b]++;
                    if (sel[b] < initialChoices.get(b).size()) break;
                    sel[b] = 0;
                    b--;
                }
                if (b < 0) break;
            }
            // Existential projection over the other groups is conservative: it may
            // admit unreachable combinations across groups, but not omit a local
            // transition. Only positive local branches enter the reachability set.
            for (int si = 0; si < states.size(); si++) {
                List<String> state = states.get(si);
                for (List<Participant> participants : localEvents.values()) {
                    for (Choice c : transitions(snapshot, positions, state, participants).choices) {
                        if (c.probability > 0 && !lookup.containsKey(c.target)) {
                            if (states.size() >= maxStates) {
                                throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                                        "Projected group exceeds group_max_states.");
                            }
                            lookup.put(c.target, states.size());
                            states.add(c.target);
                        }
                    }
                }
            }
            int n = states.size();
            denseBytes += (long) (localEvents.size() + 1) * n * n * 8L;
            if (denseBytes > 256L * 1024 * 1024) {
                throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                        "Grouped local matrices exceed the 256 MiB memory limit.");
            }
            Map<String, double[]> capsByLabel = new HashMap<String, double[]>();
            Map<String, double[][]> kernels = new HashMap<String, double[][]>();
            for (Map.Entry<String, List<Participant>> e : localEvents.entrySet()) {
                double[] caps = new double[n];
                double[][] kernel = new double[n][n];
                for (int i = 0; i < n; i++) {
                    Moves mv = transitions(snapshot, positions, states.get(i), e.getValue());
                    caps[i] = mv.cap;
                    for (Choice c : mv.choices) kernel[i][lookup.get(c.target)] += c.probability;
                }
                capsByLabel.put(e.getKey(), caps);
                kernels.put(e.getKey(), kernel);
            }
            groupCaps.add(capsByLabel);
            groupKernels.add(kernels);
            groupStates.add(states);
        }

        List<double[]> marginals = new ArrayList<double[]>();
        for (List<List<String>> states : groupStates) {
            double[] m = new double[states.size()];
            Arrays.fill(m, 1.0 / m.length);
            marginals.add(m);
        }
        boolean converged = false;
        double residual = Double.POSITIVE_INFINITY;
        int iteration;
        Map<String, Double> throughputs = null;
        for (iteration = 1; iteration <= maxIter; iteration++) {
            List<double[]> updated = localSolve(partition, labels, groupCaps, groupKernels, groupStates, marginals, null);
            residual = Double.NEGATIVE_INFINITY;
            for (int k = 0; k < updated.size(); k++) residual = Math.max(residual, LalRcat.l1(updated.get(k), marginals.get(k)));
            if (residual <= tol) {
                converged = true;
                break;
            }
            List<double[]> next = new ArrayList<double[]>();
            for (int k = 0; k < updated.size(); k++) {
                double[] old = marginals.get(k), nw = updated.get(k), v = new double[old.length];
                for (int j = 0; j < v.length; j++) v[j] = (1 - damping) * old[j] + damping * nw[j];
                next.add(v);
            }
            marginals = next;
        }
        if (iteration > maxIter) iteration = maxIter;
        throughputs = new HashMap<String, Double>();
        localSolve(partition, labels, groupCaps, groupKernels, groupStates, marginals, throughputs);
        Map<String, Double> localProb = new HashMap<String, Double>();
        for (int g = 0; g < partition.size(); g++) {
            List<String> group = partition.get(g);
            List<List<String>> states = groupStates.get(g);
            double[] pi = marginals.get(g);
            for (int pos = 0; pos < group.size(); pos++) {
                String name = group.get(pos);
                for (String value : snapshot.agent(name).getStates()) {
                    double s = 0;
                    for (int i = 0; i < states.size(); i++) if (states.get(i).get(pos).equals(value)) s += pi[i];
                    localProb.put(name + "\u0000" + value, s);
                }
            }
        }
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (String name : names) {
            for (String value : snapshot.agent(name).getStates()) stateTable.addRow(name, value, localProb.get(name + "\u0000" + value));
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String label : labels) actionTable.addRow(label, throughputs.get(label));
        LalAGResult result = LalAGResult.withDiagnostics();
        result.diagnostics.put("groups", partition);
        List<Integer> sizes = new ArrayList<Integer>();
        List<Map<String, Object>> dists = new ArrayList<Map<String, Object>>();
        for (int g = 0; g < partition.size(); g++) {
            sizes.add(groupStates.get(g).size());
            Map<String, Object> d = new LinkedHashMap<String, Object>();
            d.put("agents", partition.get(g));
            List<String[]> states = new ArrayList<String[]>();
            for (List<String> s : groupStates.get(g)) states.add(s.toArray(new String[0]));
            d.put("states", states);
            d.put("probabilities", marginals.get(g).clone());
            dists.add(d);
        }
        result.diagnostics.put("group_states", sizes);
        result.diagnostics.put("group_distributions", dists);
        result.diagnostics.put("approximation", "independent group marginals");
        result.diagnostics.put("damping", damping);
        result.diagnostics.put("fixed_point_residual", residual);
        result.diagnostics.put("product_form_certified", false);
        for (LalTable t : new LalTable[]{stateTable, actionTable}) {
            t.setAttr("method", "grouped");
            t.setAttr("exact", false);
            t.setAttr("converged", converged);
            t.setAttr("groups", partition);
            t.setAttr("fixed_point_residual", residual);
            t.setAttr("product_form_certified", false);
        }
        result.stateTable = stateTable;
        result.actionTable = actionTable;
        result.iterations = iteration;
        result.converged = converged;
        result.residual = residual;
        result.method = "grouped";
        result.exact = false;
        return result;
    }

    @SuppressWarnings("unchecked")
    private static List<Endpoint>[] pairOf(List<Endpoint> a, List<Endpoint> p) {
        return (List<Endpoint>[]) new List[]{a, p};
    }

    private static List<double[]> localSolve(List<List<String>> partition, List<String> labels,
                                             List<Map<String, double[]>> groupCaps,
                                             List<Map<String, double[][]>> groupKernels,
                                             List<List<List<String>>> groupStates, List<double[]> marginals,
                                             Map<String, Double> throughputs) {
        List<double[][]> blocks = new ArrayList<double[][]>();
        for (List<List<String>> states : groupStates) blocks.add(new double[states.size()][states.size()]);
        for (String label : labels) {
            List<Integer> participants = new ArrayList<Integer>();
            for (int i = 0; i < partition.size(); i++) if (groupCaps.get(i).containsKey(label)) participants.add(i);
            List<LalMeanField.Dist> distributions = new ArrayList<LalMeanField.Dist>();
            for (int i : participants) distributions.add(new LalMeanField.Dist(groupCaps.get(i).get(label), marginals.get(i)));
            double tp = expectation(distributions, null);
            if (throughputs != null) throughputs.put(label, tp);
            for (int offset = 0; offset < participants.size(); offset++) {
                int i = participants.get(offset);
                double[] caps = groupCaps.get(i).get(label);
                double[][] kernel = groupKernels.get(i).get(label);
                List<LalMeanField.Dist> other = new ArrayList<LalMeanField.Dist>(distributions);
                other.remove(offset);
                double[][] target = blocks.get(i);
                for (int r = 0; r < caps.length; r++) {
                    double cap = caps[r];
                    double factor = !Double.isInfinite(cap) && !Double.isNaN(cap) ? expectation(other, cap) : expectation(other, null);
                    if (factor == 0) continue;
                    for (int c = 0; c < caps.length; c++) target[r][c] += factor * kernel[r][c];
                }
            }
        }
        List<double[]> updated = new ArrayList<double[]>();
        for (int i = 0; i < blocks.size(); i++) {
            double[][] off = blocks.get(i);
            for (int r = 0; r < off.length; r++) off[r][r] = 0.0;
            if (LalAgUtil.sccCount(off) != 1) {
                throw new LineUnsupportedException(ErrorId.unsupported("ReducibleCTMC"),
                        "Grouped local chain " + pyTuple(partition.get(i))
                                + " is reducible; its stationary approximation is not unique.");
            }
            updated.add(LalAgUtil.stationary(off));
        }
        return updated;
    }

    /** Python {@code repr(tuple(names))}, used in the reducibility message. */
    static String pyTuple(List<String> names) {
        StringBuilder sb = new StringBuilder("(");
        for (int i = 0; i < names.size(); i++) {
            if (i > 0) sb.append(", ");
            sb.append('\'').append(names.get(i)).append('\'');
        }
        if (names.size() == 1) sb.append(',');
        return sb.append(')').toString();
    }
}
