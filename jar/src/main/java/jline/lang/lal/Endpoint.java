package jline.lang.lal;

import java.io.Serializable;
import java.util.Objects;

/**
 * A synchronization endpoint: the pair (agent name, action name), or, for an
 * arrival injected into an embedded LINE model, the pair (embedded part name,
 * {@link NodeEvent} key).
 */
public final class Endpoint implements Serializable {
    private static final long serialVersionUID = 1L;
    private final String agent;
    private final String action;
    private final NodeEvent key;

    public Endpoint(String agent, String action) {
        this.agent = agent;
        this.action = action;
        this.key = null;
    }

    /** Endpoint naming a node action of the embedded part {@code agent}. */
    public Endpoint(String agent, NodeEvent key) {
        this.agent = agent;
        this.action = key.label();
        this.key = key;
    }

    public String getAgent() { return agent; }
    /** The action name, or the label of the node key for a node endpoint. */
    public String getAction() { return action; }
    /** The node key of a node endpoint, else {@code null}. */
    public NodeEvent getNodeEvent() { return key; }
    /** True for a node action of an embedded LINE model. */
    public boolean isNodeEvent() { return key != null; }

    /** The event label {@code agent.action}, or the node key label. */
    public String label() { return key != null ? key.label() : agent + "." + action; }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof Endpoint)) return false;
        Endpoint e = (Endpoint) o;
        return agent.equals(e.agent) && action.equals(e.action) && Objects.equals(key, e.key);
    }

    @Override
    public int hashCode() { return Objects.hash(agent, action, key); }

    /** Python tuple representation, used verbatim in validation messages. */
    @Override
    public String toString() {
        return key != null ? "('" + agent + "', " + key.label() + ")" : "('" + agent + "', '" + action + "')";
    }
}
