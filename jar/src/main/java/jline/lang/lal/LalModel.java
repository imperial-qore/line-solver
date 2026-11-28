package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.ToDoubleFunction;

/**
 * The agent records and synchronizations of a composition (Python {@code core.Model}):
 * ordinary and minimum synchronizations, extension synchronizations of embedded
 * node keys with hand passives, the labels hidden from the action tables and the
 * declared state rewards.
 */
public final class LalModel implements Serializable {
    private static final long serialVersionUID = 1L;
    private final LinkedHashMap<String, AgentRecord> agents;
    private final List<Sync> syncs;
    private final List<MinSync> minSyncs;
    private final List<ExtSync> extSyncs;
    private final Set<String> hidden;
    private final transient LinkedHashMap<String, ToDoubleFunction<StateView>> rewards;

    public LalModel(Map<String, AgentRecord> agents, List<Sync> syncs, List<MinSync> minSyncs) {
        this(agents, syncs, minSyncs, null, null, null);
    }

    /**
     * @param extSyncs node-key synchronizations with hand passives, or {@code null}
     * @param hidden   labels (or {@code label[*]} families) removed from the action tables, or {@code null}
     * @param rewards  named state rewards, or {@code null}
     */
    public LalModel(Map<String, AgentRecord> agents, List<Sync> syncs, List<MinSync> minSyncs,
                    List<ExtSync> extSyncs, Set<String> hidden, Map<String, ToDoubleFunction<StateView>> rewards) {
        this.agents = new LinkedHashMap<String, AgentRecord>(agents);
        this.syncs = Collections.unmodifiableList(new ArrayList<Sync>(syncs));
        this.minSyncs = Collections.unmodifiableList(new ArrayList<MinSync>(minSyncs == null ? new ArrayList<MinSync>() : minSyncs));
        this.extSyncs = Collections.unmodifiableList(new ArrayList<ExtSync>(extSyncs == null ? new ArrayList<ExtSync>() : extSyncs));
        this.hidden = Collections.unmodifiableSet(new LinkedHashSet<String>(hidden == null ? Collections.<String>emptySet() : hidden));
        this.rewards = new LinkedHashMap<String, ToDoubleFunction<StateView>>(
                rewards == null ? Collections.<String, ToDoubleFunction<StateView>>emptyMap() : rewards);
    }

    /** Agents in declaration order. */
    public Map<String, AgentRecord> getAgents() { return Collections.unmodifiableMap(agents); }
    public List<Sync> getSyncs() { return syncs; }
    public List<MinSync> getMinSyncs() { return minSyncs; }
    /** Node-key synchronizations with hand passives (Python {@code ext_syncs}). */
    public List<ExtSync> getExtSyncs() { return extSyncs; }
    /** Labels hidden from the action tables (Python {@code hidden}). */
    public Set<String> getHidden() { return hidden; }
    /** Named state rewards (Python {@code rewards}). */
    public Map<String, ToDoubleFunction<StateView>> getRewards() {
        return Collections.unmodifiableMap(rewards == null
                ? new LinkedHashMap<String, ToDoubleFunction<StateView>>() : rewards);
    }
    public List<String> agentNames() { return new ArrayList<String>(agents.keySet()); }
    public AgentRecord agent(String name) { return agents.get(name); }

    /** True when some agent is discrete-time (an embedded MarkovChain). */
    public boolean hasDiscreteAgent() {
        for (AgentRecord a : agents.values()) if (a.isDiscrete()) return true;
        return false;
    }

    /** True when {@link Composition#hide} removed {@code label} from the action tables (Python {@code is_hidden}). */
    public boolean isHidden(String label) {
        for (String h : hidden) {
            if (h.equals(label)) return true;
            if (h.endsWith("[*]")) {
                String stem = h.substring(0, h.length() - 3);
                if (label.equals(stem) || label.startsWith(stem + "[")) return true;
            }
        }
        return false;
    }

    /** Deterministic textual signature, used to detect a model changed during an analysis. */
    public String signature() { return toString(); }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder("Model(agents=").append(agents).append(", syncs=").append(syncs)
                .append(", min_syncs=").append(minSyncs);
        if (!extSyncs.isEmpty()) sb.append(", ext_syncs=").append(extSyncs);
        if (!hidden.isEmpty()) sb.append(", hidden=").append(hidden);
        if (rewards != null && !rewards.isEmpty()) {
            sb.append(", rewards={");
            boolean first = true;
            for (Map.Entry<String, ToDoubleFunction<StateView>> e : rewards.entrySet()) {
                if (!first) sb.append(", ");
                first = false;
                sb.append(e.getKey()).append(": @").append(Integer.toHexString(System.identityHashCode(e.getValue())));
            }
            sb.append('}');
        }
        return sb.append(")").toString();
    }
}
