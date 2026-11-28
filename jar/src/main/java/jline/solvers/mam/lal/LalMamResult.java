package jline.solvers.mam.lal;

import jline.lang.lal.LalTable;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Result of a LAL matrix-analytic analysis. One class carries the fields of the
 * Python {@code LALQBDResult}, {@code LALInfiniteQBDResult},
 * {@code LALReachableQBDResult}, {@code LALJacksonResult},
 * {@code LALMAPNetworkResult}, {@code LALMarkedNetworkResult} and
 * {@code LALParallelQBDResult} dataclasses; a field a method does not produce
 * stays {@code null} (or NaN).
 */
public class LalMamResult {
    public LalTable stateTable;
    public LalTable actionTable;
    /**
     * The recognizers' own action rows of a lowered composition (route-specific
     * {@code agent.action} names), kept for {@code getQueueTable}, or {@code null}
     * when nothing was lowered and {@link #actionTable} holds them.
     */
    public LalTable rawActionTable;
    /** Level-by-phase probability matrix (finite and reachable QBD); boundary levels (infinite QBD). */
    public double[][] levelProbabilities;
    public List<String[]> phaseStates;
    public String levelAgent;
    public double residual;
    public boolean truncated;
    public boolean exact;
    public String method;
    /** Offered or fitted traffic description, or {@code null}. */
    public Map<String, Object> traffic;
    public String fallbackReason;

    // infinite QBD
    public double[][] rateMatrix;
    public double rateMatrixResidual = Double.NaN;
    public double spectralRadius = Double.NaN;
    public double drift = Double.NaN;
    public double tailProbability = Double.NaN;
    public double meanLevel = Double.NaN;
    public double[] phaseMarginal;

    // reachable QBD
    public int reachableStates;
    public double[] closedClassWeights;

    // network lowerings
    /** Jackson: queue name to mean queue length. */
    public Map<String, Double> queueMeans;
    /** MAP, marked and parallel networks: per-queue measures. */
    public LalTable queueMeasures;

    /** Any further method-specific attribute. */
    public final Map<String, Object> extras = new LinkedHashMap<String, Object>();
}
