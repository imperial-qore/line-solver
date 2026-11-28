package jline.solvers.ag.lal;

import jline.lang.lal.LalCompiled;
import jline.lang.lal.LalTable;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Result container of SolverAG on a finite LAL composition, covering the
 * Python {@code LALCTMCResult}, {@code LALRCATResult},
 * {@code LALMeanFieldResult} and {@code LALGroupedResult}. Fields not produced
 * by a method stay at their defaults ({@code null}, {@code 0}, {@code false}).
 */
public class LalAGResult {
    /** Agent/State/Probability table with provenance attrs. */
    public LalTable stateTable;
    /** Action/Throughput table with provenance attrs. */
    public LalTable actionTable;
    /** ctmc, inap, inaprc, rcat, meanfield or grouped. */
    public String method;
    public boolean exact;
    public boolean converged = true;
    public int iterations;
    /** Mean-field and grouped fixed-point residual. */
    public double residual;
    /** RCAT: reversed rates per synchronized action, in sync order. */
    public double[] reversedRates;
    /** RCAT: max L1 local reversed-rate residual. */
    public double rcatResidual;
    /** Diagnostics dictionary; {@code null} for the explicit CTMC. */
    public Map<String, Object> diagnostics;
    /** True when the composition is a truncation of an unbounded source. */
    public boolean truncated;
    /** Reason the exact CTMC was abandoned under method 'default', else null. */
    public String fallbackReason;
    /** CTMC only: reachable joint states and their probabilities. */
    public List<String[]> states;
    public double[] probabilities;
    public LalCompiled compiled;

    LalAGResult() {
        this.diagnostics = null;
    }

    /** Wrap the explicit finite-CTMC result of {@link jline.lang.lal.LalCtmc}. */
    public static LalAGResult fromCtmc(jline.lang.lal.LalCtmc.Result r) {
        LalAGResult out = new LalAGResult();
        out.stateTable = r.stateTable;
        out.actionTable = r.actionTable;
        out.method = r.method;
        out.exact = true;
        out.converged = true;
        out.states = r.states;
        out.probabilities = r.probabilities;
        out.compiled = r.compiled;
        return out;
    }

    static LalAGResult withDiagnostics() {
        LalAGResult r = new LalAGResult();
        r.diagnostics = new LinkedHashMap<String, Object>();
        return r;
    }

    public LalTable getStateTable() { return stateTable; }
    public LalTable getActionTable() { return actionTable; }
    public String getMethod() { return method; }
    public boolean isExact() { return exact; }
    public boolean isConverged() { return converged; }
    public int getIterations() { return iterations; }
    public double getResidual() { return residual; }
    public double getRcatResidual() { return rcatResidual; }
    public double[] getReversedRates() { return reversedRates == null ? null : reversedRates.clone(); }
    public Map<String, Object> getDiagnostics() { return diagnostics; }
    public boolean isTruncated() { return truncated; }
    public String getFallbackReason() { return fallbackReason; }
    public List<String[]> getStates() { return states; }
    public double[] getProbabilities() { return probabilities == null ? null : probabilities.clone(); }
}
