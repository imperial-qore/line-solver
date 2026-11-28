package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * An extension synchronization (Python {@code Model.ext_syncs} entry): hand
 * passive endpoints that join every event of an embedded part carrying a node
 * key matching {@code pattern}, and block it while any of them is disabled.
 */
public final class ExtSync implements Serializable {
    private static final long serialVersionUID = 1L;
    private final String agent;
    private final NodeEvent pattern;
    private final List<Endpoint> partners;

    public ExtSync(String agent, NodeEvent pattern, List<Endpoint> partners) {
        this.agent = agent;
        this.pattern = pattern;
        this.partners = Collections.unmodifiableList(new ArrayList<Endpoint>(partners));
    }

    /** Name of the embedded part whose events are joined. */
    public String getAgent() { return agent; }
    /** Node key pattern; an open index matches every class. */
    public NodeEvent getPattern() { return pattern; }
    /** Hand passive endpoints joining the matching events. */
    public List<Endpoint> getPartners() { return partners; }

    @Override
    public String toString() {
        return "('" + agent + "', " + pattern.label() + ", " + LalFormat.tuple(partners) + ")";
    }
}
