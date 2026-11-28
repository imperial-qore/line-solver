package jline.lang.lal;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Function;
import java.util.function.Predicate;
import java.util.function.ToDoubleBiFunction;
import java.util.function.ToDoubleFunction;
import java.util.regex.Pattern;

/**
 * A finite-state LAL agent with active, weighted passive and immediate
 * transitions (Python {@code builder.Agent}).
 *
 * <p>Declare its states either by name ({@link #Agent(String, List, String)})
 * and add transitions with {@link #active}, {@link #passive} and
 * {@link #immediate}, or by typed variables
 * ({@link #Agent(String, Map, Map)}) and add guarded commands with
 * {@link #command}; the local state of a typed-variable agent is then the tuple
 * of variable values, enumerated from the initial valuation. Rates and weights
 * may be functional, a {@code ToDoubleFunction} of the joint-state
 * {@link StateView}.
 */
public class Agent {
    static final Pattern IDENT = Pattern.compile("[A-Za-z_][A-Za-z_0-9]*");

    private String name;
    List<String> states;
    String initial;
    double[] initialDistribution;
    List<Transition> transitions = new ArrayList<Transition>();
    QueueInfo queueInfo;
    Template queueTemplate;
    boolean unboundedQueue;
    Integer unboundedInitial;
    Template unboundedTemplate;
    /** True for a discrete-time agent (an embedded MarkovChain). */
    boolean discrete;
    // typed variables: names, domains, initial valuation and guarded commands, else null
    private List<String> varNames;
    private List<List<Object>> varDomains;
    private List<Object> initialVars;
    private List<Command> commands;

    /** One guarded command of a typed-variable agent (Python {@code _commands} entry). */
    private static final class Command {
        final String action;
        final String role;
        final double value;
        final ToDoubleFunction<Map<String, Object>> local;
        final ToDoubleBiFunction<Map<String, Object>, StateView> joint;
        final Predicate<Map<String, Object>> guard;
        final Function<Map<String, Object>, Map<String, Object>> update;
        final int priority;
        final String label;

        Command(String action, String role, double value, ToDoubleFunction<Map<String, Object>> local,
                ToDoubleBiFunction<Map<String, Object>, StateView> joint, Predicate<Map<String, Object>> guard,
                Function<Map<String, Object>, Map<String, Object>> update, int priority, String label) {
            this.action = action;
            this.role = role;
            this.value = value;
            this.local = local;
            this.joint = joint;
            this.guard = guard;
            this.update = update;
            this.priority = priority;
            this.label = label;
        }

        Command withLabel(String newLabel) {
            return new Command(action, role, value, local, joint, guard, update, priority, newLabel);
        }
    }

    /** Snapshot of states, initial state and transitions, used to detect direct modification. */
    static final class Template {
        final List<String> states;
        final String initial;
        final List<Transition> transitions;

        Template(Agent a) {
            this.states = new ArrayList<String>(a.states);
            this.initial = a.initial;
            this.transitions = new ArrayList<Transition>(a.transitions);
        }

        boolean matches(Agent a) {
            return states.equals(a.states) && initial.equals(a.initial) && transitions.equals(a.transitions);
        }
    }

    static String identifier(String value, String kind) {
        if (value == null || !IDENT.matcher(value).matches()) {
            throw new IllegalArgumentException(kind + " must be a valid LAL identifier");
        }
        return value;
    }

    public Agent(String name, List<String> states, String initial) {
        this.name = identifier(name, "agent name");
        if (states == null) throw new IllegalArgumentException("states must be a collection of state names");
        List<String> s = new ArrayList<String>();
        for (String x : states) s.add(identifier(x, "state name"));
        if (s.isEmpty() || new HashSet<String>(s).size() != s.size()) {
            throw new IllegalArgumentException("states must be nonempty and unique");
        }
        if (!s.contains(initial)) throw new IllegalArgumentException("initial state must belong to the agent");
        this.states = s;
        this.initial = initial;
    }

    public Agent(String name, String[] states, String initial) {
        this(name, Arrays.asList(states), initial);
    }

    /**
     * Typed-variable agent: {@code vars} maps each variable name to its finite
     * domain of distinct values (in declaration order), and {@code initial}
     * gives a value to every variable. Add transitions with {@link #command}.
     */
    public Agent(String name, Map<String, ? extends Collection<?>> vars, Map<String, ?> initial) {
        this.name = identifier(name, "agent name");
        if (vars == null || vars.isEmpty()) throw new IllegalArgumentException("vars must map variable names to finite domains");
        this.varNames = new ArrayList<String>();
        this.varDomains = new ArrayList<List<Object>>();
        for (Map.Entry<String, ? extends Collection<?>> e : vars.entrySet()) {
            identifier(e.getKey(), "variable name");
            List<Object> values = e.getValue() == null ? new ArrayList<Object>() : new ArrayList<Object>(e.getValue());
            if (values.isEmpty() || new HashSet<Object>(values).size() != values.size()) {
                throw new IllegalArgumentException("variable " + e.getKey() + " needs a nonempty domain of distinct values");
            }
            varNames.add(e.getKey());
            varDomains.add(values);
        }
        if (initial == null || !initial.keySet().equals(new HashSet<String>(varNames))) {
            throw new IllegalArgumentException("initial must give a value to every variable");
        }
        this.initialVars = new ArrayList<Object>();
        for (int k = 0; k < varNames.size(); k++) {
            Object v = initial.get(varNames.get(k));
            if (!varDomains.get(k).contains(v)) {
                throw new IllegalArgumentException("initial value of " + varNames.get(k) + " is outside its domain");
            }
            initialVars.add(v);
        }
        this.commands = new ArrayList<Command>();
        this.states = null;
        this.initial = null;
    }

    public String getName() { return name; }
    /** State names; for a typed-variable agent, the rendered valuations reachable from the initial one. */
    public List<String> getStates() {
        if (varNames != null) return Collections.unmodifiableList(record().getStates());
        return Collections.unmodifiableList(states);
    }
    public String getInitial() { return varNames != null ? renderValues(initialVars) : initial; }
    public List<Transition> getTransitions() {
        if (varNames != null) return record().getTransitions();
        return Collections.unmodifiableList(transitions);
    }
    public double[] getInitialDistribution() { return initialDistribution == null ? null : initialDistribution.clone(); }
    /** True for an agent declared by typed variables. */
    public boolean isTypedVariable() { return varNames != null; }

    // ---------------------------------------------------------------- transitions

    private Agent add(String source, String action, double value, ToDoubleFunction<StateView> fn, String target,
                      String role, int priority, String label) {
        if (varNames != null) {
            throw new IllegalArgumentException("a typed-variable agent declares its transitions with command()");
        }
        identifier(action, "action name");
        if (!states.contains(source) || !states.contains(target)) {
            throw new IllegalArgumentException("Unknown state in " + name);
        }
        if (label != null && label.isEmpty()) {
            throw new IllegalArgumentException("an action label must be a nonempty string");
        }
        if (fn == null && (Double.isNaN(value) || Double.isInfinite(value) || value <= 0)) {
            throw new IllegalArgumentException("Rates and weights must be finite and positive");
        }
        transitions.add(new Transition(source, action, role, value, fn, target, priority,
                label == null ? null : Collections.singletonList(label)));
        return this;
    }

    /** Add an active transition with the given rate. */
    public Agent active(String source, String action, double rate, String target) {
        return add(source, action, rate, null, target, Transition.ACTIVE, 0, null);
    }

    /**
     * Add a timed action with an event label alias and a priority. A timed
     * action of this agent is disabled while one of the same agent with a
     * higher priority is enabled.
     *
     * @param label event label, or {@code null} for {@code agent.action}
     */
    public Agent active(String source, String action, double rate, String target, String label, int priority) {
        return add(source, action, rate, null, target, Transition.ACTIVE, priority, label);
    }

    /** Add a timed action whose rate is a function of the joint state. */
    public Agent active(String source, String action, ToDoubleFunction<StateView> rate, String target) {
        return active(source, action, rate, target, null, 0);
    }

    /** Add a timed action with a functional rate, an event label alias and a priority. */
    public Agent active(String source, String action, ToDoubleFunction<StateView> rate, String target,
                        String label, int priority) {
        if (rate == null) throw new IllegalArgumentException("Rates and weights must be finite and positive");
        return add(source, action, Double.NaN, rate, target, Transition.ACTIVE, priority, label);
    }

    /** Add a passive transition of weight 1. */
    public Agent passive(String source, String action, String target) {
        return passive(source, action, target, 1.0);
    }

    /** Add a passive transition with the given positive weight. */
    public Agent passive(String source, String action, String target, double weight) {
        return add(source, action, weight, null, target, Transition.PASSIVE, 0, null);
    }

    /** Add a passive transition whose weight is a function of the joint state. */
    public Agent passive(String source, String action, String target, ToDoubleFunction<StateView> weight) {
        if (weight == null) throw new IllegalArgumentException("Rates and weights must be finite and positive");
        return add(source, action, Double.NaN, weight, target, Transition.PASSIVE, 0, null);
    }

    /** Add a zero-time action of weight 1 and priority 0. */
    public Agent immediate(String source, String action, String target) {
        return immediate(source, action, target, 1.0, 0, null);
    }

    /** Add a zero-time action with the given weight and priority 0. */
    public Agent immediate(String source, String action, String target, double weight) {
        return immediate(source, action, target, weight, 0, null);
    }

    /**
     * Add a zero-time action. Immediate actions have maximal progress: in a
     * state where any is enabled, only those of the highest {@code priority}
     * fire, chosen in proportion to {@code weight}, and timed actions wait. The
     * vanishing states this creates are eliminated by the solvers.
     *
     * @param label event label, or {@code null} for {@code agent.action}
     */
    public Agent immediate(String source, String action, String target, double weight, int priority, String label) {
        return add(source, action, weight, null, target, Transition.IMMEDIATE, priority, label);
    }

    /** Add a zero-time action whose weight is a function of the joint state. */
    public Agent immediate(String source, String action, String target, ToDoubleFunction<StateView> weight,
                           int priority, String label) {
        if (weight == null) throw new IllegalArgumentException("Rates and weights must be finite and positive");
        return add(source, action, Double.NaN, weight, target, Transition.IMMEDIATE, priority, label);
    }

    /** Reference to an action of this agent, for use in synchronizations. */
    public ActionRef action(String actionName) {
        identifier(actionName, "action name");
        if (varNames != null) {
            for (Command c : commands) if (c.action.equals(actionName)) return new ActionRef(this, actionName);
        } else {
            for (Transition t : transitions) {
                if (t.getAction().equals(actionName)) return new ActionRef(this, actionName);
            }
        }
        throw new IllegalArgumentException("Unknown action " + name + "." + actionName);
    }

    /**
     * Start the agent from a law over its states, given as a map
     * {@code state -> probability} (absent states have probability 0).
     */
    public Agent setInitialDistribution(Map<String, Double> distribution) {
        if (varNames != null) throw new IllegalArgumentException("a typed-variable agent starts from its initial valuation");
        if (distribution == null) throw new IllegalArgumentException(
                "the initial distribution of " + name + " must be a probability vector over its states");
        for (String s : distribution.keySet()) {
            if (!states.contains(s)) throw new IllegalArgumentException("unknown state in the initial distribution of " + name);
        }
        double[] p = new double[states.size()];
        for (int i = 0; i < p.length; i++) {
            Double v = distribution.get(states.get(i));
            p[i] = v == null ? 0.0 : v;
        }
        return setInitialDistribution(p);
    }

    /** Start the agent from a probability vector over its states, in state order. */
    public Agent setInitialDistribution(double[] distribution) {
        if (varNames != null) throw new IllegalArgumentException("a typed-variable agent starts from its initial valuation");
        boolean bad = distribution == null || distribution.length != states.size();
        double sum = 0;
        if (!bad) {
            for (double x : distribution) {
                if (Double.isNaN(x) || Double.isInfinite(x) || x < 0) bad = true;
                sum += x;
            }
        }
        if (bad || !(Math.abs(sum - 1.0) <= 1e-12)) {
            throw new IllegalArgumentException("the initial distribution of " + name
                    + " must be a probability vector over its states");
        }
        this.initialDistribution = distribution.clone();
        int k = 0;
        while (!(distribution[k] > 0)) k++;
        this.initial = states.get(k);
        return this;
    }

    // ---------------------------------------------------------------- typed variables

    /** Active guarded command at a constant rate, priority 0 and no label. */
    public Agent command(String action, double rate, Predicate<Map<String, Object>> guard,
                         Function<Map<String, Object>, Map<String, Object>> update) {
        return command(action, Transition.ACTIVE, rate, guard, update, 0, null);
    }

    /**
     * Add a guarded command to a typed-variable agent. {@code guard} and
     * {@code update} take the map of the agent's variables; {@code update}
     * returns the variables it changes. A command is disabled where its guard
     * is false or its update leaves a domain. {@code value} is the rate (role
     * {@code active}) or the weight ({@code passive}/{@code immediate}).
     *
     * @param guard  enabling predicate, or {@code null} for always enabled
     * @param update variable changes, or {@code null} for none
     * @param label  event label, or {@code null} for {@code agent.action}
     */
    public Agent command(String action, String role, double value, Predicate<Map<String, Object>> guard,
                         Function<Map<String, Object>, Map<String, Object>> update, int priority, String label) {
        checkCommand(action, role);
        commands.add(new Command(action, role, value, null, null, guard, update, priority, label));
        return this;
    }

    /** Guarded command whose rate or weight is a function of the agent's own variables. */
    public Agent command(String action, String role, ToDoubleFunction<Map<String, Object>> value,
                         Predicate<Map<String, Object>> guard,
                         Function<Map<String, Object>, Map<String, Object>> update, int priority, String label) {
        checkCommand(action, role);
        if (value == null) throw new IllegalArgumentException("an active command needs a rate");
        commands.add(new Command(action, role, Double.NaN, value, null, guard, update, priority, label));
        return this;
    }

    /**
     * Guarded command whose rate or weight reads the agent's variables and the
     * joint state of the composition (a functional rate).
     */
    public Agent command(String action, String role, ToDoubleBiFunction<Map<String, Object>, StateView> value,
                         Predicate<Map<String, Object>> guard,
                         Function<Map<String, Object>, Map<String, Object>> update, int priority, String label) {
        checkCommand(action, role);
        if (value == null) throw new IllegalArgumentException("an active command needs a rate");
        commands.add(new Command(action, role, Double.NaN, null, value, guard, update, priority, label));
        return this;
    }

    private void checkCommand(String action, String role) {
        if (varNames == null) {
            throw new IllegalArgumentException("command() applies to agents declared with vars; use active/passive/immediate");
        }
        identifier(action, "action name");
        if (!Transition.ACTIVE.equals(role) && !Transition.PASSIVE.equals(role) && !Transition.IMMEDIATE.equals(role)) {
            throw new IllegalArgumentException("role must be 'active', 'passive' or 'immediate'");
        }
    }

    /** Python {@code repr} of a value tuple, used as the state name of a valuation. */
    static String renderValues(List<Object> values) {
        List<String> parts = new ArrayList<String>();
        for (Object v : values) {
            if (v instanceof String) parts.add("'" + v + "'");
            else if (v instanceof Boolean) parts.add(((Boolean) v) ? "True" : "False");
            else if (v instanceof Double || v instanceof Float) parts.add(LalFormat.pyFloat(((Number) v).doubleValue()));
            else parts.add(String.valueOf(v));
        }
        return LalFormat.tuple(parts);
    }

    private Map<String, Object> asMap(List<Object> values) {
        LinkedHashMap<String, Object> m = new LinkedHashMap<String, Object>();
        for (int k = 0; k < varNames.size(); k++) m.put(varNames.get(k), values.get(k));
        return m;
    }

    /** Enumerate the reachable valuations and expand commands into transitions (Python {@code _expand_vars}). */
    private AgentRecord expandVars() {
        List<List<Object>> found = new ArrayList<List<Object>>();
        Map<List<Object>, Integer> seen = new LinkedHashMap<List<Object>, Integer>();
        found.add(initialVars);
        seen.put(initialVars, 0);
        List<Object[]> raw = new ArrayList<Object[]>();   // {source index, Command, target values, value, fn}
        for (int k = 0; k < found.size(); k++) {
            List<Object> state = found.get(k);
            Map<String, Object> v = asMap(state);
            for (Command c : commands) {
                if (c.guard != null && !c.guard.test(new LinkedHashMap<String, Object>(v))) continue;
                Map<String, Object> changes = c.update != null ? c.update.apply(new LinkedHashMap<String, Object>(v)) : null;
                if (changes == null) changes = Collections.emptyMap();
                if (!varNames.containsAll(changes.keySet())) {
                    throw new IllegalArgumentException("the update of " + name + "." + c.action
                            + " must return a dict of its variables");
                }
                List<Object> next = new ArrayList<Object>(state);
                boolean inDomain = true;
                for (int i = 0; i < varNames.size(); i++) {
                    if (changes.containsKey(varNames.get(i))) next.set(i, changes.get(varNames.get(i)));
                    if (!varDomains.get(i).contains(next.get(i))) inDomain = false;
                }
                if (!inDomain) continue;
                double val = c.value;
                ToDoubleFunction<StateView> fn = null;
                if (c.joint != null) {
                    final Map<String, Object> localVars = Collections.unmodifiableMap(new LinkedHashMap<String, Object>(v));
                    final ToDoubleBiFunction<Map<String, Object>, StateView> f = c.joint;
                    fn = new ToDoubleFunction<StateView>() {
                        public double applyAsDouble(StateView view) { return f.applyAsDouble(localVars, view); }
                    };
                } else if (c.local != null) {
                    val = c.local.applyAsDouble(new LinkedHashMap<String, Object>(v));
                    if (Double.isNaN(val) || Double.isInfinite(val) || val < 0) {
                        throw new IllegalArgumentException(name + "." + c.action
                                + ": rates and weights must be finite and nonnegative");
                    }
                    if (val == 0) continue;
                }
                if (!seen.containsKey(next)) {
                    seen.put(next, found.size());
                    found.add(next);
                }
                raw.add(new Object[]{k, c, next, val, fn});
            }
        }
        List<String> names = new ArrayList<String>();
        for (List<Object> s : found) names.add(renderValues(s));
        if (new HashSet<String>(names).size() != names.size()) {
            throw new IllegalArgumentException("the values of the variables of " + name + " must render distinctly");
        }
        List<Transition> ts = new ArrayList<Transition>();
        for (Object[] r : raw) {
            Command c = (Command) r[1];
            @SuppressWarnings("unchecked")
            List<Object> next = (List<Object>) r[2];
            @SuppressWarnings("unchecked")
            ToDoubleFunction<StateView> fn = (ToDoubleFunction<StateView>) r[4];
            ts.add(new Transition(names.get((Integer) r[0]), c.action, c.role, (Double) r[3], fn,
                    names.get(seen.get(next)), c.priority, c.label == null ? null : Collections.singletonList(c.label)));
        }
        return new AgentRecord(name, names, names.get(0), ts, null, false, null, null, found, varNames, null, false);
    }

    /**
     * Return {@code n} copies of {@code prototype} named {@code <name>_0} ...
     * {@code <name>_{n-1}}; a label alias {@code L} of the prototype becomes
     * {@code L[i]} in copy {@code i}.
     */
    public static List<Agent> array(Agent prototype, int n) {
        if (prototype == null) throw new IllegalArgumentException("array() replicates an Agent");
        if (n < 1) throw new IllegalArgumentException("n must be a positive integer");
        List<Agent> copies = new ArrayList<Agent>();
        for (int i = 0; i < n; i++) copies.add(prototype.copyAs(identifier(prototype.name + "_" + i, "agent name"), i));
        return copies;
    }

    private Agent copyAs(String newName, int i) {
        Agent clone;
        if (varNames != null) {
            LinkedHashMap<String, List<Object>> vars = new LinkedHashMap<String, List<Object>>();
            for (int k = 0; k < varNames.size(); k++) vars.put(varNames.get(k), varDomains.get(k));
            clone = new Agent(newName, vars, asMap(initialVars));
            for (Command c : commands) clone.commands.add(c.label == null ? c : c.withLabel(c.label + "[" + i + "]"));
            return clone;
        }
        clone = new Agent(newName, states, initial);
        clone.initialDistribution = initialDistribution == null ? null : initialDistribution.clone();
        for (Transition t : transitions) {
            List<String> labels = null;
            if (t.getLabels() != null) {
                labels = new ArrayList<String>();
                for (String l : t.getLabels()) labels.add(l + "[" + i + "]");
            }
            clone.transitions.add(t.withLabels(labels));
        }
        // Python deep-copies the prototype: its queue metadata and templates travel with it
        clone.discrete = discrete;
        clone.queueInfo = queueInfo;
        clone.queueTemplate = queueTemplate;
        clone.unboundedQueue = unboundedQueue;
        clone.unboundedInitial = unboundedInitial;
        clone.unboundedTemplate = unboundedTemplate;
        return clone;
    }

    /** Immutable record of this agent (Python {@code Agent._record}). */
    public AgentRecord record() {
        if (varNames != null) return expandVars();
        if (unboundedQueue && !unboundedTemplate.matches(this)) {
            throw new IllegalArgumentException("Unbounded queue transitions cannot be modified directly.");
        }
        QueueInfo qi = (queueInfo != null && queueTemplate != null && queueTemplate.matches(this)) ? queueInfo : null;
        return new AgentRecord(name, states, initial, transitions, initialDistribution, unboundedQueue,
                unboundedInitial, qi, null, null, null, discrete);
    }

    /** Distinct action names of this agent, in declaration order. */
    Set<String> actionNames() {
        LinkedHashSet<String> out = new LinkedHashSet<String>();
        if (varNames != null) {
            for (Command c : commands) out.add(c.action);
        } else {
            for (Transition t : transitions) out.add(t.getAction());
        }
        return out;
    }

    /**
     * Event labels of an action: the labels of its declared transitions (Python
     * reads {@code _transitions}, which a typed-variable agent leaves empty, so
     * its actions have no single label and are named by label string instead).
     */
    Set<String> actionLabels(String actionName) {
        LinkedHashSet<String> out = new LinkedHashSet<String>();
        if (varNames != null) return out;
        for (Transition t : transitions) {
            if (t.getAction().equals(actionName)) {
                out.add(t.getLabels() != null && !t.getLabels().isEmpty() ? t.getLabels().get(0) : name + "." + t.getAction());
            }
        }
        return out;
    }
}
