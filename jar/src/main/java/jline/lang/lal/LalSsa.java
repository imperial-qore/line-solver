package jline.lang.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Random;
import java.util.Set;

/**
 * On-demand Gillespie simulation of finite LAL compositions (Python
 * {@code lal.ssa}). The joint state space is never constructed: each step
 * asks the event kernel for the moves of the current state.
 *
 * <p>Two engines are offered. {@code "ssa"} is the serial direct method: one
 * exponential holding time at the total enabled rate, then a cumulative choice
 * among the enabled moves. {@code "nrm"} is the next-reaction method: one clock
 * per event label, kept in a heap, with clocks rescaled when an agent the
 * label reads changes and redrawn when the label fires or becomes enabled.
 *
 * <p>The random stream is a {@link java.util.Random} seeded by {@code seed},
 * consumed in the same order as the Python reference (initial-state draws per
 * agent with an initial distribution, then per step an exponential followed by
 * a uniform for {@code ssa}, or the per-label exponentials and one uniform per
 * firing for {@code nrm}). The draws are not numpy's PCG64 stream, so paths
 * are not bit-identical to Python; the statistics and seeding semantics are.
 */
public final class LalSsa {

    private LalSsa() {}

    /** Result of {@link #simulate} (Python {@code LALSSAResult}). */
    public static final class Result {
        public final LalTable stateTable;
        public final LalTable actionTable;
        /** Measured (post-warmup) events. */
        public final int events;
        /** Measured simulated time, infinite when absorbed. */
        public final double duration;
        public final boolean absorbed;
        public final String method;
        /** Estimates of the declared rewards, by name. */
        public Map<String, Double> rewards = new LinkedHashMap<String, Double>();

        Result(LalTable stateTable, LalTable actionTable, int events, double duration, boolean absorbed, String method) {
            this.stateTable = stateTable;
            this.actionTable = actionTable;
            this.events = events;
            this.duration = duration;
            this.absorbed = absorbed;
            this.method = method;
        }
    }

    /** Consecutive zero-time firings after which an immediate cycle is reported. */
    private static final int IMMEDIATE_CYCLE_LIMIT = 1000000;

    private static int drawInitial(Random rng, double[] d) {
        double u = rng.nextDouble();
        double cum = 0;
        int pick = d.length - 1;
        for (int k = 0; k < d.length; k++) {
            cum += d[k];
            if (u < cum) {
                pick = k;
                break;
            }
        }
        return pick;
    }

    /**
     * Serial simulation of compositions with immediate, functional or embedded
     * actions (Python {@code _simulate_extended}). Immediate events fire in zero
     * time with maximal progress and priorities, as in
     * {@link LalCore#compileModel}; their firings are counted in the throughputs
     * but take no time. Embedded LINE models contribute their own events.
     */
    private static Result simulateExtended(LalModel snapshot, int events, long seed, double warmupfrac, String method) {
        if (snapshot.hasDiscreteAgent()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"), "SolverSSA simulates continuous time; a "
                    + "discrete-time composition (MarkovChain) has no holding times to sample.");
        }
        if (!"ssa".equals(method)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "the next-reaction method (nrm) supports "
                    + "timed hand-declared agents only; use the serial method for immediate, functional or embedded actions.");
        }
        EventKernel kernel = LalCore.events(snapshot);
        List<String> labels = kernel.getLabels();
        Random rng = new Random(seed);
        List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        int[] state = new int[agents.size()];
        List<Integer> vanishingParts = new ArrayList<Integer>();
        for (int i = 0; i < agents.size(); i++) {
            AgentRecord a = agents.get(i);
            if (a.getEmbedded() != null) {
                state[i] = a.getEmbedded().getInitial();
                if (a.getEmbedded().hasVanishing()) vanishingParts.add(i);
            } else if (a.getInitialDistribution() == null) {
                state[i] = a.getStates().indexOf(a.getInitial());
            } else {
                state[i] = drawInitial(rng, a.getInitialDistribution());
            }
        }
        int warmup = (int) (events * warmupfrac);
        LinkedHashMap<LalCore.StateKey, Double> occupied = new LinkedHashMap<LalCore.StateKey, Double>();
        Map<String, Integer> counts = new HashMap<String, Integer>();
        double elapsed = 0.0;
        int measured = 0;
        int zeroRun = 0;
        boolean absorbed = false;
        for (int step = 0; step < events; step++) {
            List<LalEvent> evs = new ArrayList<LalEvent>();
            boolean immediate = false;
            for (LalEvent e : kernel.events(state)) {
                if (e.rate > 0) {
                    evs.add(e);
                    if (e.immediate) immediate = true;
                }
            }
            if (evs.isEmpty()) {
                absorbed = true;
                break;
            }
            boolean vanishing = immediate;
            for (int i : vanishingParts) if (agents.get(i).getEmbedded().isVanishing(state[i])) vanishing = true;
            if (vanishing) evs = EventKernel.selected(evs);
            double total = 0;
            for (LalEvent e : evs) total += e.rate;
            if (Double.isNaN(total) || Double.isInfinite(total)) {
                throw new IllegalArgumentException("Total enabled event rate must be finite");
            }
            double duration = immediate ? 0.0 : exponential(rng, 1.0 / total);
            zeroRun = immediate ? zeroRun + 1 : 0;
            if (zeroRun > IMMEDIATE_CYCLE_LIMIT) {
                throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                        "the immediate actions form a cycle that never returns to a tangible state.");
            }
            double draw = rng.nextDouble() * total;
            double cumulative = 0.0;
            LalEvent chosen = evs.get(evs.size() - 1);
            for (LalEvent e : evs) {
                cumulative += e.rate;
                if (draw < cumulative) {
                    chosen = e;
                    break;
                }
            }
            if (step >= warmup) {
                LalCore.StateKey key = new LalCore.StateKey(state);
                Double old = occupied.get(key);
                occupied.put(key, (old == null ? 0.0 : old) + duration);
                elapsed += duration;
                for (String label : chosen.labels) {
                    Integer c = counts.get(label);
                    counts.put(label, c == null ? 1 : c + 1);
                }
                measured++;
            }
            state = chosen.target;
        }
        if (absorbed) {
            occupied.clear();
            occupied.put(new LalCore.StateKey(state), 1.0);
            counts.clear();
            elapsed = Double.POSITIVE_INFINITY;
        }
        if (!absorbed && elapsed <= 0) {
            throw new IllegalArgumentException("SSA produced no positive measurement time");
        }
        List<int[]> visited = new ArrayList<int[]>();
        double[] weights = new double[occupied.size()];
        int k = 0;
        for (Map.Entry<LalCore.StateKey, Double> e : occupied.entrySet()) {
            visited.add(e.getKey().get());
            weights[k++] = absorbed ? e.getValue() : e.getValue() / elapsed;
        }
        LalTable stateTable = LalCtmc.agentStateRows(snapshot, visited, weights);
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String label : labels) {
            if (snapshot.isHidden(label)) continue;
            Integer c = counts.get(label);
            actionTable.addRow(label, absorbed ? 0.0 : (c == null ? 0 : c) / elapsed);
        }
        Result result = new Result(stateTable, actionTable, measured, elapsed, absorbed, method);
        result.rewards = LalCtmc.rewardValues(snapshot, visited, weights);
        return result;
    }

    /** One fired event: previous state, target state, label and holding time. */
    private static final class Step {
        final int[] previous;
        final int[] target;
        final String label;
        final double duration;

        Step(int[] previous, int[] target, String label, double duration) {
            this.previous = previous;
            this.target = target;
            this.label = label;
            this.duration = duration;
        }
    }

    private interface Stream {
        /** The next step, or {@code null} when the chain is absorbed or the budget is spent. */
        Step next();
    }

    private static double exponential(Random rng, double scale) {
        return -Math.log(1.0 - rng.nextDouble()) * scale;
    }

    public static Result simulate(Composition model, int events, long seed) {
        return simulate(model.getModel(), events, seed, 0.0, "ssa");
    }

    public static Result simulate(LalModel snapshot, int events, long seed) {
        return simulate(snapshot, events, seed, 0.0, "ssa");
    }

    /**
     * Simulate event races without constructing the joint state space.
     *
     * @param events     positive event budget
     * @param seed       random seed
     * @param warmupfrac fraction of the budget discarded before measuring, in [0, 1)
     * @param method     {@code "ssa"} or {@code "nrm"}
     */
    public static Result simulate(final LalModel snapshot, final int events, long seed, double warmupfrac,
                                  String method) {
        if (events <= 0) {
            throw new IllegalArgumentException("SSA event budget must be a positive integer");
        }
        if (Double.isNaN(warmupfrac) || Double.isInfinite(warmupfrac) || !(warmupfrac >= 0 && warmupfrac < 1)) {
            throw new IllegalArgumentException("warmupfrac must be in [0, 1)");
        }
        if (!LalCore.modelFeatures(snapshot).isEmpty() || snapshot.hasDiscreteAgent()) {
            return simulateExtended(snapshot, events, seed, warmupfrac, method);
        }
        final EventKernel kernel = LalCore.eventKernel(snapshot);
        final List<String> labels = kernel.getLabels();
        final Random rng = new Random(seed);
        List<AgentRecord> agents = new ArrayList<AgentRecord>(snapshot.getAgents().values());
        int[] initial = new int[agents.size()];
        for (int i = 0; i < agents.size(); i++) {
            AgentRecord a = agents.get(i);
            double[] d = a.getInitialDistribution();
            if (d == null) {
                initial[i] = a.getStates().indexOf(a.getInitial());
            } else {
                double u = rng.nextDouble();
                double cum = 0;
                int pick = d.length - 1;
                for (int k = 0; k < d.length; k++) {
                    cum += d[k];
                    if (u < cum) {
                        pick = k;
                        break;
                    }
                }
                initial[i] = pick;
            }
        }
        int warmup = (int) (events * warmupfrac);
        Stream stream;
        if ("ssa".equals(method)) {
            stream = serial(kernel, initial, rng, events);
        } else if ("nrm".equals(method)) {
            stream = nrm(snapshot, kernel, labels, initial, rng, events);
        } else {
            throw new IllegalArgumentException("Unknown LAL SSA method");
        }
        LinkedHashMap<LalCore.StateKey, Double> occupied = new LinkedHashMap<LalCore.StateKey, Double>();
        Map<String, Integer> counts = new HashMap<String, Integer>();
        double elapsed = 0.0;
        int measured = 0;
        boolean absorbed = false;
        int steps = 0;
        int[] state = initial;
        Step s;
        while ((s = stream.next()) != null) {
            if (steps >= warmup) {
                LalCore.StateKey key = new LalCore.StateKey(s.previous);
                Double old = occupied.get(key);
                occupied.put(key, (old == null ? 0.0 : old) + s.duration);
                elapsed += s.duration;
                Integer c = counts.get(s.label);
                counts.put(s.label, c == null ? 1 : c + 1);
                measured++;
            }
            steps++;
            state = s.target;
        }
        if (steps < events) {
            // The limiting occupation is the reached absorbing state; all
            // preceding events have zero long-run throughput.
            occupied.clear();
            occupied.put(new LalCore.StateKey(state), 1.0);
            counts.clear();
            elapsed = Double.POSITIVE_INFINITY;
            absorbed = true;
        }
        if (!absorbed && elapsed <= 0) {
            throw new IllegalArgumentException("SSA produced no positive measurement time");
        }
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (int i = 0; i < agents.size(); i++) {
            AgentRecord a = agents.get(i);
            for (int local = 0; local < a.getStates().size(); local++) {
                double p = 0;
                for (Map.Entry<LalCore.StateKey, Double> e : occupied.entrySet()) {
                    if (e.getKey().get()[i] == local) p += absorbed ? e.getValue() : e.getValue() / elapsed;
                }
                stateTable.addRow(a.getName(), a.getStates().get(local), p);
            }
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String label : labels) {
            if (snapshot.isHidden(label)) continue;
            Integer c = counts.get(label);
            actionTable.addRow(label, absorbed ? 0.0 : (c == null ? 0 : c) / elapsed);
        }
        Result result = new Result(stateTable, actionTable, measured, elapsed, absorbed, method);
        List<int[]> visited = new ArrayList<int[]>();
        double[] w = new double[occupied.size()];
        int k = 0;
        for (Map.Entry<LalCore.StateKey, Double> e : occupied.entrySet()) {
            visited.add(e.getKey().get());
            w[k++] = absorbed ? e.getValue() : e.getValue() / elapsed;
        }
        result.rewards = LalCtmc.rewardValues(snapshot, visited, w);
        return result;
    }

    private static Stream serial(final EventKernel kernel, final int[] initial, final Random rng, final int events) {
        return new Stream() {
            int[] current = initial;
            int fired = 0;

            public Step next() {
                if (fired >= events) return null;
                List<EventKernel.Move> transitions = new ArrayList<EventKernel.Move>();
                double total = 0;
                for (EventKernel.Move m : kernel.outgoing(current)) {
                    if (m.rate > 0) {
                        transitions.add(m);
                        total += m.rate;
                    }
                }
                if (Double.isNaN(total) || Double.isInfinite(total)) {
                    throw new IllegalArgumentException("Total enabled event rate must be finite");
                }
                if (total == 0) return null;
                double duration = exponential(rng, 1.0 / total);
                double choice = rng.nextDouble() * total;
                double cumulative = 0.0;
                EventKernel.Move pick = transitions.get(transitions.size() - 1);
                for (EventKernel.Move m : transitions) {
                    cumulative += m.rate;
                    if (choice < cumulative) {
                        pick = m;
                        break;
                    }
                }
                Step step = new Step(current, pick.target, pick.label, duration);
                current = pick.target;
                fired++;
                return step;
            }
        };
    }

    /** Labels whose rates read each agent (Python {@code _dependencies}). */
    private static Map<String, Set<String>> dependencies(LalModel snapshot, List<String> labels) {
        Map<String, Set<String>> deps = new HashMap<String, Set<String>>();
        for (String label : labels) {
            Set<String> s = new HashSet<String>();
            s.add(label.split("\\.", 2)[0]);
            deps.put(label, s);
        }
        for (Sync sync : snapshot.getSyncs()) {
            Set<String> d = deps.get(sync.getActive().label());
            for (Endpoint p : sync.getPassives()) d.add(p.getAgent());
        }
        for (MinSync ms : snapshot.getMinSyncs()) {
            Set<String> d = deps.get(ms.getActives().get(0).label());
            for (Endpoint p : ms.endpoints()) d.add(p.getAgent());
        }
        return deps;
    }

    /** A clock entry in the heap; stale when its version is not the label's current one. */
    private static final class Clock implements Comparable<Clock> {
        final double time;
        final int version;
        final String label;

        Clock(double time, int version, String label) {
            this.time = time;
            this.version = version;
            this.label = label;
        }

        public int compareTo(Clock o) {
            int c = Double.compare(time, o.time);
            if (c != 0) return c;
            c = Integer.compare(version, o.version);
            if (c != 0) return c;
            return label.compareTo(o.label);
        }
    }

    /** Local updates of one alternative move: agent indices and their new local states. */
    private static final class Alternative {
        final int[] agents;
        final int[] values;
        final double rate;

        Alternative(int[] agents, int[] values, double rate) {
            this.agents = agents;
            this.values = values;
            this.rate = rate;
        }
    }

    /** Next-reaction clocks with dependency-based clock updates (Python {@code _nrm_events}). */
    private static Stream nrm(LalModel snapshot, final EventKernel kernel, final List<String> labels,
                              final int[] initial, final Random rng, final int limit) {
        final Map<String, Set<String>> deps = dependencies(snapshot, labels);
        final List<String> names = kernel.getAgentNames();
        final Map<String, Integer> versions = new HashMap<String, Integer>();
        final Map<String, Double> rates = new HashMap<String, Double>();
        final Map<String, Double> scheduled = new HashMap<String, Double>();
        final Map<String, List<Alternative>> groups = new HashMap<String, List<Alternative>>();
        for (String label : labels) {
            versions.put(label, 0);
            rates.put(label, 0.0);
            scheduled.put(label, Double.POSITIVE_INFINITY);
        }
        return new Stream() {
            int[] state = initial;
            double time = 0.0;
            PriorityQueue<Clock> heap = new PriorityQueue<Clock>();
            int fired = 0;
            boolean started = false;

            // Store each move as the local updates it makes, not as a joint target.
            // An event is refreshed only when an agent it reads changes, so a joint
            // target cached earlier would restore stale states of other agents.
            void alternatives(int[] current, Set<String> selected) {
                Iterable<String> keys = selected == null ? labels : selected;
                for (String label : keys) groups.put(label, new ArrayList<Alternative>());
                for (EventKernel.Move m : kernel.outgoing(current, selected)) {
                    if (m.rate > 0) {
                        int n = 0;
                        for (int i = 0; i < current.length; i++) if (current[i] != m.target[i]) n++;
                        int[] ag = new int[n], val = new int[n];
                        int p = 0;
                        for (int i = 0; i < current.length; i++) {
                            if (current[i] != m.target[i]) {
                                ag[p] = i;
                                val[p] = m.target[i];
                                p++;
                            }
                        }
                        groups.get(m.label).add(new Alternative(ag, val, m.rate));
                    }
                }
            }

            double total(String label) {
                double s = 0;
                for (Alternative a : groups.get(label)) s += a.rate;
                return s;
            }

            void update(String label, double newRate, boolean wasFired) {
                double oldRate = rates.get(label), oldTime = scheduled.get(label);
                if (Double.isNaN(newRate) || Double.isInfinite(newRate)) {
                    throw new IllegalArgumentException("Total enabled event rate must be finite");
                }
                double newTime;
                if (newRate == 0) {
                    newTime = Double.POSITIVE_INFINITY;
                } else if (wasFired || oldRate == 0) {
                    newTime = time + exponential(rng, 1.0 / newRate);
                } else {
                    newTime = time + (oldRate / newRate) * Math.max(0.0, oldTime - time);
                }
                rates.put(label, newRate);
                scheduled.put(label, newTime);
                int v = versions.get(label) + 1;
                versions.put(label, v);
                if (!Double.isInfinite(newTime) && !Double.isNaN(newTime)) heap.add(new Clock(newTime, v, label));
            }

            public Step next() {
                if (!started) {
                    started = true;
                    alternatives(state, null);
                    for (String label : labels) update(label, total(label), false);
                }
                if (fired >= limit) return null;
                while (!heap.isEmpty() && heap.peek().version != versions.get(heap.peek().label)) heap.poll();
                if (heap.isEmpty()) return null;
                Clock c = heap.poll();
                String label = c.label;
                double duration = c.time - time;
                time = c.time;
                List<Alternative> options = groups.get(label);
                double draw = rng.nextDouble() * rates.get(label);
                double cumulative = 0.0;
                Alternative delta = options.get(options.size() - 1);
                for (Alternative a : options) {
                    cumulative += a.rate;
                    if (draw < cumulative) {
                        delta = a;
                        break;
                    }
                }
                int[] previous = state;
                int[] target = state.clone();
                for (int k = 0; k < delta.agents.length; k++) target[delta.agents[k]] = delta.values[k];
                state = target;
                fired++;
                Step step = new Step(previous, target, label, duration);
                Set<String> changed = new HashSet<String>();
                for (int i = 0; i < previous.length; i++) if (previous[i] != target[i]) changed.add(names.get(i));
                Set<String> affected = new java.util.LinkedHashSet<String>();
                for (String name : labels) {
                    if (name.equals(label)) {
                        affected.add(name);
                        continue;
                    }
                    for (String agent : deps.get(name)) {
                        if (changed.contains(agent)) {
                            affected.add(name);
                            break;
                        }
                    }
                }
                alternatives(state, affected);
                for (String name : labels) {
                    if (affected.contains(name)) update(name, total(name), name.equals(label));
                }
                if (heap.size() > Math.max(100, 4 * labels.size())) {
                    PriorityQueue<Clock> fresh = new PriorityQueue<Clock>();
                    for (String name : labels) {
                        double t = scheduled.get(name);
                        if (!Double.isInfinite(t) && !Double.isNaN(t)) fresh.add(new Clock(t, versions.get(name), name));
                    }
                    heap = fresh;
                }
                return step;
            }
        };
    }
}
