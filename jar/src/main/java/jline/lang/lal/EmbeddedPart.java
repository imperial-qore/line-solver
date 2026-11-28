package jline.lang.lal;

import jline.lang.NetworkStruct;
import jline.lang.constant.EventType;
import jline.util.matrix.Matrix;

import java.util.List;
import java.util.Set;

/**
 * An embedded LINE model seen as one part of a composition: an
 * {@link EmbeddedNetwork} or an {@link EmbeddedEnvironment}. The agent record
 * of the part holds global state indices; its node agents are projections of
 * them, used for the state table and for injection. The enumeration behind
 * these methods is lazy and is redone after {@link #refresh()}.
 */
public interface EmbeddedPart {

    /** One arc leaving a global state: target state, node keys, rate (weight if immediate). */
    final class Arc {
        public final int target;
        public final List<NodeEvent> keys;
        public final double rate;
        public final boolean immediate;

        public Arc(int target, List<NodeEvent> keys, double rate, boolean immediate) {
            this.target = target;
            this.keys = keys;
            this.rate = rate;
            this.immediate = immediate;
        }
    }

    /** A passive response to an injected arrival: target global state and probability. */
    final class Response {
        public final int target;
        public final double probability;

        public Response(int target, double probability) {
            this.target = target;
            this.probability = probability;
        }
    }

    /** {@code (sn, node index, state row)} of a stateful node in a global state. */
    final class NodeRow {
        public final NetworkStruct sn;
        public final int node;
        public final Matrix row;

        public NodeRow(NetworkStruct sn, int node, Matrix row) {
            this.sn = sn;
            this.node = node;
            this.row = row;
        }
    }

    /** A stateful node agent: node name and stateful index. */
    final class NodeAgent {
        public final String name;
        public final int isf;

        public NodeAgent(String name, int isf) {
            this.name = name;
            this.isf = isf;
        }
    }

    /** Name of the part in the composition. */
    String getName();

    /** Embedding prefix, empty when none was given. */
    String getPrefix();

    /** Global index of the initial state. */
    int getInitial();

    /** Node keys of the part's events, in first-seen order. */
    List<NodeEvent> getLabels();

    /** True when some global state of the part is vanishing. */
    boolean hasVanishing();

    /** True when global state {@code s} is vanishing. */
    boolean isVanishing(int s);

    /** Arcs leaving global state {@code s}. */
    List<Arc> outgoing(int s);

    /** Passive response of a node to an injected arrival; empty blocks the injection. */
    List<Response> inject(int s, NodeEvent key);

    /** Refuse a key that cannot receive an injected arrival. */
    void checkInjection(NodeEvent key);

    /** Key of a node action, validating names against the model. */
    NodeEvent resolve(Object node, EventType event, Object jobclass, String mode);

    /** Record the injected classes (names); a change invalidates the enumeration. */
    void setInjected(Set<String> classes);

    /** Drop the enumeration so that the next use re-reads the LINE model. */
    void refresh();

    /** The stateful node agents. */
    List<NodeAgent> nodeStates();

    /** State row of a stateful node in global state {@code s}. */
    NodeRow nodeRow(int s, Object node);

    /** Rendered state row {@code [v ...]} of stateful node {@code isf} in global state {@code s}. */
    String nodeStateLabel(int s, int isf);

    /** Stage of global state {@code s}, or {@code -1} when the part has no stages. */
    int stageOf(int s);

    /** Stage names, empty when the part has no stages. */
    List<String> stageNames();
}
