package jline.lang.lal;

/** A named action belonging to a particular agent instance (Python {@code builder.ActionRef}). */
public final class ActionRef {
    private final Agent agent;
    private final String name;

    ActionRef(Agent agent, String name) {
        this.agent = agent;
        this.name = name;
    }

    public Agent getAgent() { return agent; }
    public String getName() { return name; }

    Endpoint endpoint() { return new Endpoint(agent.getName(), name); }

    @Override
    public boolean equals(Object o) {
        return o instanceof ActionRef && ((ActionRef) o).agent == agent && ((ActionRef) o).name.equals(name);
    }

    @Override
    public int hashCode() { return System.identityHashCode(agent) * 31 + name.hashCode(); }
}
