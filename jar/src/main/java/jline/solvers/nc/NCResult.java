/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.nc;

import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;

public class NCResult extends SolverResult {
    // solver/method/iter are inherited from SolverResult, not redeclared: see _kb/11-conventions-and-gotchas.md
    public Prob prob;
    public double lG;
    public Matrix STeff;
    public int it;
    public Matrix pij;  // Item probabilities for cache analyzer

    // hitProb/missProb are used only by SolverNCCacheQNAnalyzer
    public Matrix hitProb;
    public Matrix missProb;
    /** Product-form certificate of a Petri net, set by Solver_nc_spn_analyzer. */
    public jline.api.spn.Spn_pf.SpnPfResult spnpf;
    /**
     * Inputs of the loss network solved by Solver_nc_lossn_analyzer (offered
     * loads, requirement matrix, capacities, link names, method, options), null
     * for every other model. Read by SolverNC.getAvgLinkTable; mirrors MATLAB
     * {@code result.LossN}.
     */
    public jline.solvers.nc.analyzers.Solver_nc_lossn_analyzer.LossnInfo lossn;

    /**
     * Full output of Qsys_match_fcfm (edge matching rates, omega, blocking,
     * P(empty), ...) for a model with a Matching node solved by
     * Solver_nc_matching_analyzer, null otherwise. Mirrors MATLAB
     * {@code result.Match}.
     */
    public jline.api.qsys.Qsys_match_fcfm.Result match;

    /**
     * Perfect-sampling output of the {@code cftp} and {@code cftp.approx}
     * methods, null under every other method. {@code spaceAggr} holds the
     * distinct sampled states (one row each, stations as columns) and {@code pi}
     * their empirical probabilities; {@code space} is the same matrix as
     * {@code spaceAggr}, since the sampler draws aggregate states. {@code
     * cftpSamples} holds the drawn states, one per row (samples x stations),
     * and {@code cftpHorizon} the per-sample coalescence horizon ({@code cftp})
     * or number of mixing steps ({@code cftp.approx}). Mirrors MATLAB
     * {@code result.cftp.samples} / {@code result.cftp.horizon} and Python
     * {@code cftpSamples} / {@code cftpHorizon} on SolverNC.
     */
    public Matrix space;
    public Matrix spaceAggr;
    public Matrix pi;
    public Matrix cftpSamples;
    public Matrix cftpHorizon;

    /** Per-item occupancy of each cache node, (nitems x lists+1) keyed by node index; column 0 = miss. */
    public java.util.Map<Integer, Matrix> cacheItemProb = new java.util.HashMap<Integer, Matrix>();
    public java.util.Map<Integer, Matrix> cacheListCost = new java.util.HashMap<Integer, Matrix>();

    public NCResult() {
        this.prob = new Prob();
    }

    /**
     * Log normalizing constant of the analyzed model, or NaN when none was
     * computed. The analyzers park it in the package-private {@code prob} block
     * and leave the flat {@link #lG} at its zero default, so a caller outside
     * this package that reads the field alone gets 0 for every solve.
     *
     * @return log g(N), or NaN
     */
    public double logNormConstAggr() {
        if (this.prob != null && this.prob.logNormConstAggr != null) {
            return this.prob.logNormConstAggr.doubleValue();
        }
        return this.lG == 0 ? Double.NaN : this.lG;
    }

    class Prob {
        public Double logNormConstAggr;
        public Matrix marginal;
        public Double joint;
        public Matrix itemProb;
    }
}
