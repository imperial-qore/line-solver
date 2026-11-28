package jline.lang.lal;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

import java.util.Map;

/**
 * Read-only view of a joint state, the argument of functional rates, weights
 * and rewards (Python {@code core.StateView}).
 *
 * <p>{@link #get(String)} returns the local state of an agent: its state name
 * for an agent declared by states, the list of variable values for a
 * typed-variable agent, and the global state index of an embedded LINE model.
 * {@link #node} and {@link #jobs} read a node of an embedded model.
 */
public final class StateView {
    private final Map<String, Integer> index;
    private final int[] state;
    private final LalModel model;

    StateView(Map<String, Integer> index, int[] state, LalModel model) {
        this.index = index;
        this.state = state;
        this.model = model;
    }

    private int position(String agent) {
        Integer i = index.get(agent);
        if (i == null) throw new IllegalArgumentException("no agent named " + agent + " in the composition");
        return i;
    }

    /** True when the composition has an agent of this name. */
    public boolean contains(String agent) { return index.containsKey(agent); }

    /** Local state index of an agent (the global state index for an embedded model). */
    public int local(String agent) { return state[position(agent)]; }

    /**
     * Local state of an agent: a state name, the list of variable values of a
     * typed-variable agent, or the global state index (an {@code Integer}) of an
     * embedded LINE model.
     */
    public Object get(String agent) {
        AgentRecord a = model.agent(agent);
        int s = state[position(agent)];
        if (a.getEmbedded() != null) return Integer.valueOf(s);
        if (a.getStateValues() != null) return a.getStateValues().get(s);
        return a.getStates().get(s);
    }

    /** Local state name of an agent (the rendered valuation of a typed-variable agent). */
    public String state(String agent) {
        AgentRecord a = model.agent(agent);
        int s = state[position(agent)];
        if (a.getEmbedded() != null) return Integer.toString(s);
        return a.getStates().get(s);
    }

    /** Value of variable {@code var} of a typed-variable agent. */
    public Object var(String agent, String var) {
        AgentRecord a = model.agent(agent);
        if (a.getVarNames() == null) throw new IllegalArgumentException(agent + " is not a typed-variable agent");
        int k = a.getVarNames().indexOf(var);
        if (k < 0) throw new IllegalArgumentException(agent + " has no variable " + var);
        return a.getStateValues().get(state[position(agent)]).get(k);
    }

    /** State row of a stateful node of an embedded LINE model, as in LINE's state space. */
    public Matrix node(String agent, Object node) {
        EmbeddedPart emb = embedded(agent);
        return emb.nodeRow(state[position(agent)], node).row;
    }

    /** Jobs at a node of an embedded LINE model, over every class. */
    public double jobs(String agent, Object node) {
        return jobs(agent, node, null);
    }

    /** Jobs of one class (object or name) at a node of an embedded LINE model; all classes when null. */
    public double jobs(String agent, Object node, Object jobclass) {
        EmbeddedPart emb = embedded(agent);
        EmbeddedPart.NodeRow r = emb.nodeRow(state[position(agent)], node);
        NetworkStruct sn = r.sn;
        Matrix nir = jline.lang.state.ToMarginal.toMarginal(sn, r.node, r.row, null, null, null, null, null).nir;
        if (jobclass == null) {
            double s = 0;
            for (int k = 0; k < nir.getNumElements(); k++) s += nir.get(k);
            return s;
        }
        String name = LalEmbed.nameOf(jobclass);
        int k = sn.classnames.indexOf(name);
        if (k < 0) throw new IllegalArgumentException("no class named " + name);
        return nir.get(k);
    }

    private EmbeddedPart embedded(String agent) {
        AgentRecord a = model.agent(agent);
        if (a == null || a.getEmbedded() == null) {
            throw new IllegalArgumentException(agent + " is not an embedded LINE model");
        }
        return a.getEmbedded();
    }
}
