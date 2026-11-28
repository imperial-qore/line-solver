package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Objects;
import java.util.function.ToDoubleFunction;

/**
 * One local transition of a LAL agent: {@code source --(action, role, value)--> target}
 * (Python {@code core.Transition}).
 *
 * <p>The role is {@code active} (the value is a rate), {@code passive} (a positive
 * weight among the enabled reactions) or {@code immediate} (a positive weight of a
 * zero-time action). The value may be functional, a {@code ToDoubleFunction} of the
 * joint-state {@link StateView}. {@code priority} orders immediate actions and the
 * timed actions of one agent. {@code labels} are user aliases of the event label;
 * a transition with several labels credits one firing to each.
 */
public final class Transition implements Serializable {
    private static final long serialVersionUID = 1L;
    public static final String ACTIVE = "active";
    public static final String PASSIVE = "passive";
    public static final String IMMEDIATE = "immediate";

    private final String source;
    private final String action;
    private final String role;
    private final double value;
    private final transient ToDoubleFunction<StateView> function;
    private final String target;
    private final int priority;
    private final List<String> labels;
    /** True when the labels were given as a tuple (Python {@code tuple} label), even of one element. */
    private final boolean tupleLabel;

    public Transition(String source, String action, String role, double value, String target) {
        this(source, action, role, value, null, target, 0, null);
    }

    /**
     * Internal: a transition whose labels form a tuple (Python {@code label=(...)}),
     * which counts as a multi-label event even with one element.
     */
    static Transition tupleLabelled(String source, String action, String role, double value, String target,
                                    List<String> labels) {
        return new Transition(source, action, role, value, null, target, 0, labels, true);
    }

    /**
     * @param value    constant rate or weight (ignored when {@code function} is given)
     * @param function functional rate or weight, or {@code null}
     * @param priority immediate (or timed, per agent) priority; higher fires first
     * @param labels   event label aliases, or {@code null} for {@code agent.action}
     */
    public Transition(String source, String action, String role, double value, ToDoubleFunction<StateView> function,
                      String target, int priority, List<String> labels) {
        this(source, action, role, value, function, target, priority, labels, false);
    }

    private Transition(String source, String action, String role, double value, ToDoubleFunction<StateView> function,
                       String target, int priority, List<String> labels, boolean tupleLabel) {
        this.tupleLabel = tupleLabel && labels != null;
        this.source = source;
        this.action = action;
        this.role = role;
        this.value = function == null ? value : Double.NaN;
        this.function = function;
        this.target = target;
        this.priority = priority;
        this.labels = labels == null ? null : Collections.unmodifiableList(new ArrayList<String>(labels));
    }

    public String getSource() { return source; }
    public String getAction() { return action; }
    public String getRole() { return role; }
    /** The constant rate or weight; {@code NaN} for a functional value. */
    public double getValue() { return value; }
    /** The functional rate or weight, or {@code null}. */
    public ToDoubleFunction<StateView> getFunction() { return function; }
    public boolean isFunctional() { return function != null; }
    public String getTarget() { return target; }
    public int getPriority() { return priority; }
    /** Label aliases, or {@code null} when the event is labelled {@code agent.action}. */
    public List<String> getLabels() { return labels; }
    /** True when the transition carries more than one label. */
    public boolean isMultiLabel() { return labels != null && (labels.size() > 1 || tupleLabel); }
    public boolean isActive() { return ACTIVE.equals(role); }
    public boolean isPassive() { return PASSIVE.equals(role); }
    public boolean isImmediate() { return IMMEDIATE.equals(role); }

    /** The rate or weight in a joint state (Python {@code core._value}). */
    public double value(StateView view) {
        return function != null ? function.applyAsDouble(view) : value;
    }

    /** Primary event label: the first alias, else {@code agent.action}. */
    public String primaryLabel(String agentName) {
        return labels != null && !labels.isEmpty() ? labels.get(0) : agentName + "." + action;
    }

    /** All event labels: each alias, else {@code agent.action}. */
    public List<String> eventLabels(String agentName) {
        if (labels != null && !labels.isEmpty()) return labels;
        return Collections.singletonList(agentName + "." + action);
    }

    /** A copy with the labels replaced. */
    Transition withLabels(List<String> newLabels) {
        return new Transition(source, action, role, value, function, target, priority, newLabels, tupleLabel);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof Transition)) return false;
        Transition t = (Transition) o;
        return Double.compare(value, t.value) == 0 && function == t.function && priority == t.priority
                && source.equals(t.source) && action.equals(t.action) && role.equals(t.role)
                && target.equals(t.target) && Objects.equals(labels, t.labels) && tupleLabel == t.tupleLabel;
    }

    @Override
    public int hashCode() {
        return Objects.hash(source, action, role, value, target, priority, labels,
                function == null ? 0 : System.identityHashCode(function));
    }

    @Override
    public String toString() {
        String v = function != null ? "<function@" + Integer.toHexString(System.identityHashCode(function)) + ">"
                : LalFormat.pyFloat(value);
        String l;
        if (labels == null) {
            l = "None";
        } else if (labels.size() == 1 && !tupleLabel) {
            l = "'" + labels.get(0) + "'";
        } else {
            List<String> q = new ArrayList<String>();
            for (String s : labels) q.add("'" + s + "'");
            l = LalFormat.tuple(q);
        }
        return "Transition(source='" + source + "', action='" + action + "', role='" + role
                + "', value=" + v + ", target='" + target + "', priority=" + priority + ", label=" + l + ")";
    }
}
