package jline.lang.lal;

import jline.lang.constant.EventType;

import java.io.Serializable;
import java.util.Objects;

/**
 * Key of an action of a node of an embedded LINE model (Python
 * {@code embed.NodeEvent}): the triple {@code (node, EventType, class | mode)}
 * that LINE's own {@code Sync} and {@code ModeEvent} records carry.
 *
 * <p>{@code model} is the embedding prefix (empty when none was given);
 * {@code index} is a class name, a Petri-net mode name, or {@code null} for an
 * event with no class. A key is rendered as {@code Node.EVENT[index]}, with the
 * prefix in front when there is one.
 */
public final class NodeEvent implements Serializable {
    private static final long serialVersionUID = 1L;
    private final String model;
    private final String node;
    private final EventType event;
    private final String index;

    /**
     * @param model embedding prefix, empty for none
     * @param node  node name
     * @param event LINE event type
     * @param index class or mode name, or {@code null}
     */
    public NodeEvent(String model, String node, EventType event, String index) {
        this.model = model == null ? "" : model;
        this.node = node;
        this.event = event;
        this.index = index;
    }

    public String getModel() { return model; }
    public String getNode() { return node; }
    public EventType getEvent() { return event; }
    /** Class or mode name, or {@code null} when the key names no class. */
    public String getIndex() { return index; }

    /** Table label {@code [prefix.]Node.EVENT[index]}. */
    public String label() {
        String prefix = model.isEmpty() ? "" : model + ".";
        String suffix = index == null ? "" : "[" + index + "]";
        return prefix + node + "." + event.name() + suffix;
    }

    /** True when this key is {@code pattern}, or {@code pattern} leaves the index open. */
    public boolean matches(NodeEvent pattern) {
        return model.equals(pattern.model) && node.equals(pattern.node) && event == pattern.event
                && (pattern.index == null || Objects.equals(index, pattern.index));
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof NodeEvent)) return false;
        NodeEvent k = (NodeEvent) o;
        return model.equals(k.model) && node.equals(k.node) && event == k.event && Objects.equals(index, k.index);
    }

    @Override
    public int hashCode() { return Objects.hash(model, node, event, index); }

    @Override
    public String toString() { return label(); }
}
