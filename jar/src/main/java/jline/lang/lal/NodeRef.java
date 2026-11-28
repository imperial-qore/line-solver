package jline.lang.lal;

/**
 * An action of a node of an embedded LINE model (Python {@code builder.NodeRef}),
 * returned by {@link Composition#action}. {@code part} names the embedded agent
 * that owns the node and {@code key} is its {@link NodeEvent}.
 */
public final class NodeRef {
    private final String part;
    private final NodeEvent key;

    NodeRef(String part, NodeEvent key) {
        this.part = part;
        this.key = key;
    }

    /** Name of the embedded part owning the node. */
    public String getPart() { return part; }
    /** The node key {@code (node, EventType, class | mode)}. */
    public NodeEvent getKey() { return key; }

    Endpoint endpoint() { return new Endpoint(part, key); }

    @Override
    public boolean equals(Object o) {
        return o instanceof NodeRef && ((NodeRef) o).part.equals(part) && ((NodeRef) o).key.equals(key);
    }

    @Override
    public int hashCode() { return part.hashCode() * 31 + key.hashCode(); }

    @Override
    public String toString() { return key.label(); }
}
