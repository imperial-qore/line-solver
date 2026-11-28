package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * Immutable snapshot of one agent (Python {@code core.Agent}). Built by the
 * parser and by {@link Agent#record()}; the compiler and every solver read these.
 */
public final class AgentRecord implements Serializable {
    private static final long serialVersionUID = 1L;
    private final String name;
    private final List<String> states;
    private final String initial;
    private final List<Transition> transitions;
    private final double[] initialDistribution;
    private final boolean unboundedQueue;
    private final Integer unboundedInitial;
    private final QueueInfo queueInfo;
    private final List<List<Object>> stateValues;
    private final List<String> varNames;
    private final transient EmbeddedPart embedded;
    private final boolean discrete;

    public AgentRecord(String name, List<String> states, String initial, List<Transition> transitions) {
        this(name, states, initial, transitions, null, false, null, null);
    }

    /**
     * Full record: {@code stateValues} and {@code varNames} describe a typed-variable
     * agent (one value list per state, in state order), {@code embedded} an embedded
     * LINE model (whose local states are global state indices), and {@code discrete}
     * a discrete-time agent (an embedded MarkovChain).
     */
    public AgentRecord(String name, List<String> states, String initial, List<Transition> transitions,
                       double[] initialDistribution, boolean unboundedQueue, Integer unboundedInitial,
                       QueueInfo queueInfo, List<List<Object>> stateValues, List<String> varNames,
                       EmbeddedPart embedded, boolean discrete) {
        this.name = name;
        this.states = Collections.unmodifiableList(new ArrayList<String>(states));
        this.initial = initial;
        this.transitions = Collections.unmodifiableList(new ArrayList<Transition>(transitions));
        this.initialDistribution = initialDistribution == null ? null : initialDistribution.clone();
        this.unboundedQueue = unboundedQueue;
        this.unboundedInitial = unboundedInitial;
        this.queueInfo = queueInfo;
        List<List<Object>> values = null;
        if (stateValues != null) {
            values = new ArrayList<List<Object>>();
            for (List<Object> v : stateValues) values.add(Collections.unmodifiableList(new ArrayList<Object>(v)));
            values = Collections.unmodifiableList(values);
        }
        this.stateValues = values;
        this.varNames = varNames == null ? null : Collections.unmodifiableList(new ArrayList<String>(varNames));
        this.embedded = embedded;
        this.discrete = discrete;
    }

    /** Record of an embedded LINE model; it has no named states. */
    static AgentRecord embedded(String name, EmbeddedPart part) {
        return new AgentRecord(name, Collections.<String>emptyList(), null, Collections.<Transition>emptyList(),
                null, false, null, null, null, null, part, false);
    }

    public AgentRecord(String name, List<String> states, String initial, List<Transition> transitions,
                       double[] initialDistribution, boolean unboundedQueue, Integer unboundedInitial,
                       QueueInfo queueInfo) {
        this.name = name;
        this.states = Collections.unmodifiableList(new ArrayList<String>(states));
        this.initial = initial;
        this.transitions = Collections.unmodifiableList(new ArrayList<Transition>(transitions));
        this.initialDistribution = initialDistribution == null ? null : initialDistribution.clone();
        this.unboundedQueue = unboundedQueue;
        this.unboundedInitial = unboundedInitial;
        this.queueInfo = queueInfo;
        this.stateValues = null;
        this.varNames = null;
        this.embedded = null;
        this.discrete = false;
    }

    public String getName() { return name; }
    public List<String> getStates() { return states; }
    public String getInitial() { return initial; }
    public List<Transition> getTransitions() { return transitions; }
    /** Initial distribution over {@link #getStates()}, or {@code null} for the point mass at {@link #getInitial()}. */
    public double[] getInitialDistribution() { return initialDistribution == null ? null : initialDistribution.clone(); }
    public boolean isUnboundedQueue() { return unboundedQueue; }
    public Integer getUnboundedInitial() { return unboundedInitial; }
    public QueueInfo getQueueInfo() { return queueInfo; }
    /** Variable values per state of a typed-variable agent, else {@code null}. */
    public List<List<Object>> getStateValues() { return stateValues; }
    /** Variable names of a typed-variable agent, else {@code null}. */
    public List<String> getVarNames() { return varNames; }
    /** The embedded LINE model of this part, else {@code null}. */
    public EmbeddedPart getEmbedded() { return embedded; }
    /** True for a discrete-time agent (an embedded MarkovChain). */
    public boolean isDiscrete() { return discrete; }

    public int stateIndex(String state) { return states.indexOf(state); }

    @Override
    public String toString() {
        if (embedded != null) {
            return "Agent(name='" + name + "', embedded=" + embedded.getClass().getSimpleName() + "@"
                    + Integer.toHexString(System.identityHashCode(embedded)) + ")";
        }
        StringBuilder sb = new StringBuilder("Agent(name='").append(name).append("', states=[");
        for (int i = 0; i < states.size(); i++) {
            if (i > 0) sb.append(", ");
            sb.append('\'').append(states.get(i)).append('\'');
        }
        sb.append("], initial='").append(initial).append("', transitions=").append(transitions)
                .append(", initial_distribution=");
        if (initialDistribution == null) {
            sb.append("None");
        } else {
            List<String> parts = new ArrayList<String>();
            for (double p : initialDistribution) parts.add(LalFormat.pyFloat(p));
            sb.append(LalFormat.tuple(parts));
        }
        sb.append(", unbounded_queue=").append(unboundedQueue ? "True" : "False")
                .append(", unbounded_initial=").append(unboundedInitial == null ? "None" : unboundedInitial.toString())
                .append(", queue_info=").append(queueInfo == null ? "None" : queueInfo.toString());
        if (discrete) sb.append(", discrete=True");
        sb.append(")");
        return sb.toString();
    }

    @Override
    public boolean equals(Object o) {
        if (!(o instanceof AgentRecord)) return false;
        return toString().equals(o.toString());
    }

    @Override
    public int hashCode() { return toString().hashCode(); }

    static boolean sameDistribution(double[] a, double[] b) { return Arrays.equals(a, b); }
}
