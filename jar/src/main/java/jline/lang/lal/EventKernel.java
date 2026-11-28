package jline.lang.lal;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Event labels and the lazy joint-state event iterator of a LAL model (Python
 * {@code core.events} and {@code core.event_kernel}). Joint states are arrays of
 * local state indices in agent declaration order; an embedded LINE model holds
 * a global state index of its own enumerated space.
 *
 * <p>{@link #events(int[])} is the extended kernel: it yields every enabled
 * {@link LalEvent} with its labels, rate (weight if immediate), immediate flag
 * and priority, applies the per-agent timed priority rule, and interprets
 * functional rates, embedded models, injected arrivals and extension
 * synchronizations. {@link #outgoing(int[], Set)} is the legacy timed kernel,
 * one label per move; {@link LalCore#eventKernel} refuses the models it cannot
 * represent.
 */
public final class EventKernel {

    /** One outgoing move of the legacy kernel: target joint state, event label and rate. */
    public static final class Move {
        public final int[] target;
        public final String label;
        public final double rate;

        Move(int[] target, String label, double rate) {
            this.target = target;
            this.label = label;
            this.rate = rate;
        }
    }

    private static final class Choice {
        final int agent;
        final int target;
        final double probability;

        Choice(int agent, int target, double probability) {
            this.agent = agent;
            this.target = target;
            this.probability = probability;
        }
    }

    private final LalModel model;
    private final List<String> names;
    private final Map<String, Integer> indices = new HashMap<String, Integer>();
    private final List<AgentRecord> agents = new ArrayList<AgentRecord>();
    private final Map<Endpoint, List<Endpoint>> sync = new HashMap<Endpoint, List<Endpoint>>();
    private final Set<Endpoint> minMembers = new HashSet<Endpoint>();
    private final Map<String, List<ExtSync>> ext = new HashMap<String, List<ExtSync>>();
    private final List<String> labels;
    // per hand agent: per local source state index, transitions in declaration order
    private final List<List<List<Transition>>> bySource = new ArrayList<List<List<Transition>>>();
    private final List<Map<String, Integer>> stateIndex = new ArrayList<Map<String, Integer>>();

    EventKernel(LalModel model) {
        this.model = model;
        this.names = model.agentNames();
        for (int i = 0; i < names.size(); i++) {
            indices.put(names.get(i), i);
            AgentRecord a = model.agent(names.get(i));
            agents.add(a);
            Map<String, Integer> si = new HashMap<String, Integer>();
            for (int s = 0; s < a.getStates().size(); s++) si.put(a.getStates().get(s), s);
            stateIndex.add(si);
            List<List<Transition>> lists = new ArrayList<List<Transition>>();
            for (int s = 0; s < a.getStates().size(); s++) lists.add(new ArrayList<Transition>());
            for (Transition t : a.getTransitions()) lists.get(si.get(t.getSource())).add(t);
            bySource.add(lists);
        }
        for (Sync s : model.getSyncs()) sync.put(s.getActive(), s.getPassives());
        for (MinSync ms : model.getMinSyncs()) minMembers.addAll(ms.getActives());
        for (ExtSync e : model.getExtSyncs()) {
            List<ExtSync> l = ext.get(e.getAgent());
            if (l == null) {
                l = new ArrayList<ExtSync>();
                ext.put(e.getAgent(), l);
            }
            l.add(e);
        }
        this.labels = Collections.unmodifiableList(eventLabels(model));
    }

    /** Ordered event labels: hand active/immediate labels, then embedded node keys (Python {@code event_labels}). */
    static List<String> eventLabels(LalModel model) {
        Set<Endpoint> members = new HashSet<Endpoint>();
        Set<Endpoint> heads = new HashSet<Endpoint>();
        for (MinSync ms : model.getMinSyncs()) {
            members.addAll(ms.getActives());
            heads.add(ms.getActives().get(0));
        }
        List<NodeEvent> injected = new ArrayList<NodeEvent>();
        for (Sync s : model.getSyncs()) {
            for (Endpoint ep : s.getPassives()) if (ep.isNodeEvent()) injected.add(ep.getNodeEvent());
        }
        LinkedHashSet<String> lab = new LinkedHashSet<String>();
        for (AgentRecord a : model.getAgents().values()) {
            EmbeddedPart emb = a.getEmbedded();
            if (emb != null) {
                for (NodeEvent k : emb.getLabels()) lab.add(k.label());
                for (NodeEvent k : injected) if (k.getModel().equals(emb.getPrefix())) lab.add(k.label());
                continue;
            }
            for (Transition t : a.getTransitions()) {
                if (!t.isActive() && !t.isImmediate()) continue;
                Endpoint ep = new Endpoint(a.getName(), t.getAction());
                if (!members.contains(ep) || heads.contains(ep)) lab.addAll(t.eventLabels(a.getName()));
            }
        }
        return new ArrayList<String>(lab);
    }

    public LalModel getModel() { return model; }
    public List<String> getLabels() { return labels; }
    public List<String> getAgentNames() { return Collections.unmodifiableList(names); }
    public int agentIndex(String name) { return indices.get(name); }
    public AgentRecord agent(int i) { return agents.get(i); }
    public int localIndex(int agent, String state) { return stateIndex.get(agent).get(state); }

    /** Local state names of a joint state; an embedded model contributes its global state index. */
    public String[] stateNames(int[] state) {
        String[] out = new String[state.length];
        for (int i = 0; i < state.length; i++) {
            out[i] = agents.get(i).getEmbedded() != null ? Integer.toString(state[i])
                    : agents.get(i).getStates().get(state[i]);
        }
        return out;
    }

    /** Joint state from local state names. */
    public int[] stateIndices(String[] state) {
        int[] out = new int[state.length];
        for (int i = 0; i < state.length; i++) {
            out[i] = agents.get(i).getEmbedded() != null ? Integer.parseInt(state[i]) : localIndex(i, state[i]);
        }
        return out;
    }

    /** The Cartesian product of local state spaces, last agent varying fastest (hand agents only). */
    public List<int[]> cartesianStates() {
        int n = agents.size();
        List<int[]> out = new ArrayList<int[]>();
        int[] c = new int[n];
        while (true) {
            out.add(c.clone());
            int a = n - 1;
            while (a >= 0) {
                c[a]++;
                if (c[a] < agents.get(a).getStates().size()) break;
                c[a] = 0;
                a--;
            }
            if (a < 0) break;
        }
        return out;
    }

    /** The joint-state view of a state, for functional rates and rewards. */
    public StateView view(int[] state) {
        return new StateView(indices, state, model);
    }

    private List<List<Choice>> passiveChoices(int[] state, StateView view, List<Endpoint> partners) {
        List<List<Choice>> out = new ArrayList<List<Choice>>();
        for (Endpoint other : partners) {
            int pi = indices.get(other.getAgent());
            AgentRecord rec = agents.get(pi);
            List<Choice> cs = new ArrayList<Choice>();
            if (rec.getEmbedded() != null) {
                for (EmbeddedPart.Response r : rec.getEmbedded().inject(state[pi], other.getNodeEvent())) {
                    cs.add(new Choice(pi, r.target, r.probability));
                }
                out.add(cs);
                continue;
            }
            List<Transition> candidates = new ArrayList<Transition>();
            List<Double> weights = new ArrayList<Double>();
            double total = 0;
            for (Transition p : bySource.get(pi).get(state[pi])) {
                if (p.isPassive() && p.getAction().equals(other.getAction())) {
                    double w = p.value(view);
                    if (w > 0) {
                        candidates.add(p);
                        weights.add(w);
                        total += w;
                    }
                }
            }
            if (total != 0) {
                for (int k = 0; k < candidates.size(); k++) {
                    cs.add(new Choice(pi, localIndex(pi, candidates.get(k).getTarget()), weights.get(k) / total));
                }
            }
            out.add(cs);
        }
        return out;
    }

    /**
     * Every enabled joint event of a state (Python {@code events} iterator), in
     * kernel order, including self-events and events of zero rate only where the
     * rule keeps them (functional rates of zero are dropped).
     */
    public List<LalEvent> events(int[] state) {
        StateView view = view(state);
        List<LalEvent> out = new ArrayList<LalEvent>();
        for (int ai = 0; ai < agents.size(); ai++) {
            AgentRecord agent = agents.get(ai);
            String name = agent.getName();
            EmbeddedPart emb = agent.getEmbedded();
            if (emb != null) {
                List<ExtSync> joins = ext.get(name);
                for (EmbeddedPart.Arc arc : emb.outgoing(state[ai])) {
                    List<Endpoint> partners = new ArrayList<Endpoint>();
                    if (joins != null) {
                        for (ExtSync j : joins) {
                            boolean hit = false;
                            for (NodeEvent k : arc.keys) {
                                if (k.matches(j.getPattern())) {
                                    hit = true;
                                    break;
                                }
                            }
                            if (hit) partners.addAll(j.getPartners());
                        }
                    }
                    List<String> keys = new ArrayList<String>();
                    for (NodeEvent k : arc.keys) keys.add(k.label());
                    for (List<Choice> choice : product(passiveChoices(state, view, partners))) {
                        int[] target = state.clone();
                        target[ai] = arc.target;
                        double prod = 1;
                        for (Choice c : choice) {
                            target[c.agent] = c.target;
                            prod *= c.probability;
                        }
                        out.add(new LalEvent(target, keys, arc.rate * prod, arc.immediate, 0));
                    }
                }
                continue;
            }
            List<Integer> timedPriority = new ArrayList<Integer>();
            List<List<LalEvent>> timedEvents = new ArrayList<List<LalEvent>>();
            for (Transition t : bySource.get(ai).get(state[ai])) {
                if (!t.isActive() && !t.isImmediate()) continue;
                Endpoint endpoint = new Endpoint(name, t.getAction());
                if (minMembers.contains(endpoint)) continue;
                double rate = t.value(view);
                if (!(rate > 0)) continue;
                List<Endpoint> partners = sync.get(endpoint);
                List<List<Choice>> choices = partners == null ? new ArrayList<List<Choice>>()
                        : passiveChoices(state, view, partners);
                List<String> tlabels = new ArrayList<String>(t.eventLabels(name));
                if (partners != null) {
                    // an injected arrival is also the node's own ARV event
                    for (Endpoint ep : partners) if (ep.isNodeEvent()) tlabels.add(ep.getNodeEvent().label());
                }
                int targetLocal = localIndex(ai, t.getTarget());
                List<LalEvent> evs = new ArrayList<LalEvent>();
                for (List<Choice> choice : product(choices)) {
                    int[] target = state.clone();
                    target[ai] = targetLocal;
                    double prod = 1;
                    for (Choice c : choice) {
                        target[c.agent] = c.target;
                        prod *= c.probability;
                    }
                    evs.add(new LalEvent(target, tlabels, rate * prod, t.isImmediate(), t.getPriority()));
                }
                if (t.isImmediate()) {
                    out.addAll(evs);
                } else if (!evs.isEmpty()) {
                    timedPriority.add(t.getPriority());
                    timedEvents.add(evs);
                }
            }
            // Priorities on timed actions: a timed action of an agent is disabled
            // while a timed action of the same agent with a higher priority is
            // enabled (e.g. preemptive priority service of one server).
            if (!timedPriority.isEmpty()) {
                int top = Collections.max(timedPriority);
                for (int k = 0; k < timedPriority.size(); k++) {
                    if (timedPriority.get(k) == top) out.addAll(timedEvents.get(k));
                }
            }
        }
        for (MinSync ms : model.getMinSyncs()) {
            List<List<Choice>> choices = new ArrayList<List<Choice>>();
            List<Double> totals = new ArrayList<Double>();
            for (Endpoint ep : ms.endpoints()) {
                int pi = indices.get(ep.getAgent());
                String role = ms.getActives().contains(ep) ? Transition.ACTIVE : Transition.PASSIVE;
                List<Transition> candidates = new ArrayList<Transition>();
                List<Double> weights = new ArrayList<Double>();
                double total = 0;
                for (Transition p : bySource.get(pi).get(state[pi])) {
                    if (p.getRole().equals(role) && p.getAction().equals(ep.getAction())) {
                        double w = p.value(view);
                        if (w > 0) {
                            candidates.add(p);
                            weights.add(w);
                            total += w;
                        }
                    }
                }
                if (Transition.ACTIVE.equals(role)) totals.add(total);
                List<Choice> cs = new ArrayList<Choice>();
                if (total != 0) {
                    for (int k = 0; k < candidates.size(); k++) {
                        cs.add(new Choice(pi, localIndex(pi, candidates.get(k).getTarget()), weights.get(k) / total));
                    }
                }
                choices.add(cs);
            }
            double rate = Collections.min(totals);
            if (rate == 0) continue;
            Endpoint first = ms.getActives().get(0);
            AgentRecord head = model.agent(first.getAgent());
            String label = first.label();
            for (Transition t : head.getTransitions()) {
                if (t.getAction().equals(first.getAction())) {
                    label = t.primaryLabel(head.getName());
                    break;
                }
            }
            List<String> one = Collections.singletonList(label);
            for (List<Choice> choice : product(choices)) {
                int[] target = state.clone();
                double prod = 1;
                for (Choice c : choice) {
                    target[c.agent] = c.target;
                    prod *= c.probability;
                }
                out.add(new LalEvent(target, one, rate * prod, false, 0));
            }
        }
        return out;
    }

    /**
     * Maximal progress and immediate priorities (Python {@code selected}): when
     * an immediate event is enabled only the immediate events of the highest
     * priority remain.
     */
    public static List<LalEvent> selected(List<LalEvent> events) {
        boolean any = false;
        int top = Integer.MIN_VALUE;
        for (LalEvent e : events) {
            if (e.immediate) {
                any = true;
                top = Math.max(top, e.priority);
            }
        }
        if (!any) return events;
        List<LalEvent> out = new ArrayList<LalEvent>();
        for (LalEvent e : events) if (e.immediate && e.priority == top) out.add(e);
        return out;
    }

    public List<Move> outgoing(int[] state) {
        return outgoing(state, null);
    }

    /**
     * Outgoing moves of the legacy timed kernel in kernel order, one label per
     * move. {@code include}, when non-null, restricts the event labels.
     */
    public List<Move> outgoing(int[] state, Set<String> include) {
        List<Move> out = new ArrayList<Move>();
        for (LalEvent e : events(state)) {
            String label = e.labels.get(0);
            if (include != null && !include.contains(label)) continue;
            out.add(new Move(e.target, label, e.rate));
        }
        return out;
    }

    /** itertools.product: last list varies fastest; any empty list yields nothing. */
    private static List<List<Choice>> product(List<List<Choice>> lists) {
        List<List<Choice>> result = new ArrayList<List<Choice>>();
        result.add(new ArrayList<Choice>());
        for (List<Choice> options : lists) {
            List<List<Choice>> next = new ArrayList<List<Choice>>();
            for (List<Choice> prefix : result) {
                for (Choice c : options) {
                    List<Choice> item = new ArrayList<Choice>(prefix);
                    item.add(c);
                    next.add(item);
                }
            }
            result = next;
        }
        return result;
    }
}
