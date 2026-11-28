package jline.lang.lal;

import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Compiled finite CTMC of a composition (Python {@code core.Compiled}): joint
 * states, initial state index, generator and labelled event-rate matrices.
 * Event matrices keep observable self-events on their diagonal; the generator
 * excludes them. Vanishing states are eliminated: states, generator and event
 * matrices are over the tangible states.
 */
public final class LalCompiled {
    private final List<String[]> states;
    private final List<int[]> stateIndices;
    private final int initial;
    private final double[][] generator;
    private final LinkedHashMap<String, double[][]> events;
    private final double[] initialDistribution;
    private final int vanishingEliminated;

    LalCompiled(List<String[]> states, List<int[]> stateIndices, int initial, double[][] generator,
                LinkedHashMap<String, double[][]> events, double[] initialDistribution) {
        this(states, stateIndices, initial, generator, events, initialDistribution, 0);
    }

    LalCompiled(List<String[]> states, List<int[]> stateIndices, int initial, double[][] generator,
                LinkedHashMap<String, double[][]> events, double[] initialDistribution, int vanishingEliminated) {
        this.vanishingEliminated = vanishingEliminated;
        this.states = states;
        this.stateIndices = stateIndices;
        this.initial = initial;
        this.generator = generator;
        this.events = events;
        this.initialDistribution = initialDistribution;
    }

    /** Joint states as tuples of local state names, in agent declaration order. */
    public List<String[]> getStates() { return Collections.unmodifiableList(states); }
    /** Joint states as tuples of local state indices. */
    public List<int[]> getStateIndices() { return Collections.unmodifiableList(stateIndices); }
    public int getInitial() { return initial; }
    /** Number of vanishing states eliminated by stochastic complementation (Python {@code vanishing_eliminated}). */
    public int getVanishingEliminated() { return vanishingEliminated; }
    public int size() { return states.size(); }
    public double[][] generatorArray() { return generator; }
    public LinkedHashMap<String, double[][]> eventArrays() { return events; }
    public double[] initialDistributionArray() { return initialDistribution; }
    public List<String> getEventLabels() { return new ArrayList<String>(events.keySet()); }

    public Matrix getGenerator() { return new Matrix(generator); }
    public Matrix getInitialDistribution() {
        Matrix m = new Matrix(1, initialDistribution.length);
        for (int i = 0; i < initialDistribution.length; i++) m.set(0, i, initialDistribution[i]);
        return m;
    }
    public Map<String, Matrix> getEvents() {
        LinkedHashMap<String, Matrix> out = new LinkedHashMap<String, Matrix>();
        for (Map.Entry<String, double[][]> e : events.entrySet()) {
            out.put(e.getKey(), new Matrix(e.getValue()));
        }
        return out;
    }
}
