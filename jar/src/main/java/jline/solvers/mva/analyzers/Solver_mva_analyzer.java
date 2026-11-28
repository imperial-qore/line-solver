/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mva.analyzers;

import java.util.Map;

import jline.VerboseLevel;
import jline.api.sn.SnHasFractionalPopulations;
import jline.api.sn.SnHasProductForm;
import jline.api.sn.SnHasProductFormNotHetFCFS;
import jline.api.sn.SnHasBurstyArrival;
import jline.io.InputOutput;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.DropStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.solvers.mva.handlers.Solver_amva;
import jline.solvers.mva.handlers.Solver_sqd;
import jline.solvers.mva.handlers.Solver_mvablo;
import jline.solvers.mva.handlers.Solver_debemva;
import jline.solvers.mva.handlers.Solver_mva;
import jline.solvers.mva.handlers.Solver_mva_sum;
import jline.solvers.mva.handlers.Solver_qna;
import jline.solvers.mva.handlers.Solver_rqna;
import jline.solvers.mva.handlers.Solver_mapqn;
import jline.solvers.mva.handlers.Solver_rqt;

public final class Solver_mva_analyzer {
    private Solver_mva_analyzer() {}

    /**
     * Detects a closed single-class network with Blocking-After-Service (BAS) finite-buffer
     * blocking, which the {@link Solver_sqd} approximation handles but exact/AMVA MVA does not.
     * Mirrors MATLAB sn_is_bas_model (tests nclasses, not nchains).
     */
    public static boolean isBasModel(NetworkStruct sn) {
        if (sn.nclasses != 1 || sn.nclosedjobs <= 0 || sn.droprule == null) {
            return false;
        }
        for (int r = 0; r < sn.nclasses; r++) {
            if (Double.isInfinite(sn.njobs.get(0, r))) {
                return false; // open class present
            }
        }
        for (Station st : sn.stations) {
            Map<JobClass, DropStrategy> rules = sn.droprule.get(st);
            if (rules != null) {
                for (DropStrategy ds : rules.values()) {
                    if (ds == DropStrategy.BlockingAfterService) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /**
     * True when the MVA path this model already dispatches to carries a class-level interlock
     * matrix (Franks 1999, Eq. 4.7) itself, so that supplying one does not silently move the
     * model to a DIFFERENT algorithm.
     *
     * <p>Only two kernels implement the correction: {@link jline.api.pfqn.mva.Pfqn_mva} (exact,
     * closed single-server) and the AMVA forward step of
     * {@link jline.solvers.mva.handlers.Solver_amvald}. A model that would otherwise be solved
     * by exact multiserver or mixed MVA, or by the product-form AMVA kernels (linearizer and
     * relatives), cannot take the matrix without swapping its algorithm, and the swap is not a
     * small perturbation: it moves the answer by far more than the correction itself and, inside
     * SolverLN, can turn a converging Picard iteration into a limit cycle. Callers that hold a
     * matrix such a model cannot carry must apply their own correction instead.</p>
     *
     * <p>The test is deliberately conservative: where the AMVA product-form branch is entered
     * only for some resolved methods, this returns false for all of them, since refusing the
     * matrix falls back on the caller's own handling rather than on a changed algorithm.</p>
     */
    public static boolean mvaCarriesInterlock(NetworkStruct sn, SolverOptions options) {
        // A fork-join model is solved on its MMT/HT transformation, whose auxiliary classes the
        // class-indexed matrix does not cover and whose dispatch this test cannot see, so no path
        // of it carries the matrix.
        if (sn.nodetype != null) {
            for (jline.lang.constant.NodeType nt : sn.nodetype) {
                if (nt == jline.lang.constant.NodeType.Fork) {
                    return false;
                }
            }
        }
        String method = options == null || options.method == null ? "default" : options.method;
        method = method.replaceFirst("^amva\\.", "");
        boolean hasOpenClass = false, hasClosedClass = false, hasFiniteServer = false;
        double maxFiniteServers = Double.NaN;
        boolean closedPopsIntegral = true;
        for (int r = 0; r < sn.nclasses; r++) {
            double nj = sn.njobs.get(r);
            if (Double.isInfinite(nj)) {
                hasOpenClass = true;
            } else {
                if (nj > 0) hasClosedClass = true;
                if (nj != Math.floor(nj)) closedPopsIntegral = false;
            }
        }
        for (int i = 0; i < sn.nstations; i++) {
            double si = sn.nservers.get(i);
            if (!Double.isInfinite(si)) {
                hasFiniteServer = true;
                if (Double.isNaN(maxFiniteServers) || si > maxFiniteServers) maxFiniteServers = si;
            }
        }
        // Pfqn_mva takes the matrix for a closed single-server model, and for nothing else
        boolean pfqnMvaCanTakeIt = !hasOpenClass && closedPopsIntegral
                && (Double.isNaN(maxFiniteServers) || maxFiniteServers <= 1.0);
        if ("exact".equals(method) || "mva".equals(method)) {
            return pfqnMvaCanTakeIt;
        }
        if (isAmvaMethod(method)) {
            // Only Solver_amvald carries the correction among the AMVA handlers
            return !Solver_amva.amvaUsesProductFormKernels(sn);
        }
        if ("default".equals(method)) {
            if (isBasModel(sn)) {
                return false; // Solver_sqd has no interlock term
            }
            boolean exactMixed = hasOpenClass && hasClosedClass && hasFiniteServer && maxFiniteServers == 1.0
                    && SnHasProductForm.snHasProductForm(sn) && closedPopsIntegral;
            boolean exactSmall = sn.nchains <= 4 && sn.njobs.sumRows().toDouble() <= 20
                    && SnHasProductForm.snHasProductForm(sn)
                    && !SnHasFractionalPopulations.snHasFractionalPopulations(sn);
            if (exactMixed || exactSmall) {
                return pfqnMvaCanTakeIt;
            }
            return !Solver_amva.amvaUsesProductFormKernels(sn);
        }
        // mvac, sqd, sum, qna, rqna, rqt and mapqn reach neither kernel
        return false;
    }

    /** True for the method names that solver_mva_analyzer sends to Solver_amva. */
    private static boolean isAmvaMethod(String method) {
        return "amva".equals(method) || "bs".equals(method) || "qd".equals(method)
                || "qli".equals(method) || "fli".equals(method) || "lin".equals(method)
                || "qdlin".equals(method) || "sqni".equals(method) || "gflin".equals(method)
                || "egflin".equals(method) || "schmidt".equals(method) || "schmidt-ext".equals(method)
                || "ab".equals(method) || "aql".equals(method) || "qsa".equals(method)
                || "tay".equals(method) || "scat".equals(method)
                || "lcp".equals(method) || "chow".equals(method)
                || "pamb".equals(method) || "pami".equals(method) || "pamt".equals(method)
                || "clust".equals(method) || "dmlin".equals(method)
                || "priomva".equals(method);
    }

    /**
     * MVA Analyzer.
     */
    public static MVAResult solver_mva_analyzer(NetworkStruct sn, SolverOptions options) {
        MVAResult res = new MVAResult();
        String method = options.method;
        method = method.replaceFirst("^amva\\.", "");

        long startTime = System.nanoTime();
        MVAResult ret = null;
        if ("exact".equals(method) || "mva".equals(method)) {
            ret = Solver_mva.solver_mva(sn, options);
            ret.iter = 0;
        } else if ("mvac".equals(method)) {
            ret = Solver_mva.solver_mvac(sn, options);
            ret.iter = 0;
        } else if ("sqd".equals(method)) {
            ret = Solver_sqd.solver_sqd(sn, options);
        } else if ("mvablo".equals(method)) {
            ret = Solver_mvablo.solver_mvablo(sn, options);
        } else if ("debemva".equals(method)) {
            ret = Solver_debemva.solver_debemva(sn, options);
        } else if ("sum".equals(method) || "esum".equals(method)) {
            ret = Solver_mva_sum.solver_mva_sum(sn, options);
        } else if ("qna".equals(method)) {
            ret = Solver_qna.solver_qna(sn, options);
        } else if ("rqt".equals(method)) {
            ret = Solver_rqt.solver_rqt(sn, options);
        } else if ("rqna".equals(method)) {
            ret = Solver_rqna.solver_rqna(sn, options);
        } else if ("mapqn".equals(method)) {
            ret = Solver_mapqn.solver_mapqn(sn, options);
        } else if ("default".equals(method)) {
            // see _kb/06-solver-catalog.md for rationale
            boolean allOpen = true;
            for (int r = 0; r < sn.nclasses; r++) {
                if (!Double.isInfinite(sn.njobs.get(r))) { allOpen = false; break; }
            }
            if (sn.nclasses == 1 && allOpen && SnHasBurstyArrival.snHasBurstyArrival(sn)) {
                ret = Solver_rqna.solver_rqna(sn, options);
                method = "rqna";
            } else {
            // see _kb/06-solver-catalog.md for rationale
            boolean hasOpenClass = false, hasClosedClass = false;
            for (int r = 0; r < sn.nclasses; r++) {
                double nj = sn.njobs.get(r);
                if (Double.isInfinite(nj)) hasOpenClass = true;
                else if (nj > 0) hasClosedClass = true;
            }
            // see _kb/06-solver-catalog.md for rationale
            double maxFiniteServers = Double.NaN;
            boolean hasFiniteServer = false;
            for (int i = 0; i < sn.nstations; i++) {
                double si = sn.nservers.get(i);
                if (!Double.isInfinite(si)) {
                    hasFiniteServer = true;
                    if (Double.isNaN(maxFiniteServers) || si > maxFiniteServers) maxFiniteServers = si;
                }
            }
            // see _kb/06-solver-catalog.md for rationale
            boolean closedPopsIntegral = true;
            for (int r = 0; r < sn.nclasses; r++) {
                double nj = sn.njobs.get(r);
                if (!Double.isInfinite(nj) && nj != Math.floor(nj)) {
                    closedPopsIntegral = false;
                    break;
                }
            }
            // An interlock matrix that exact MVA cannot honour sends the model to AMVA, which
            // applies the same Eq. (4.7) correction to the arrival-instant queue length:
            // Pfqn_mva carries it for closed single-server models only.
            boolean ilNeedsAmva = options.config.interlock != null && !options.config.interlock.isEmpty()
                    && (hasOpenClass || (hasFiniteServer && maxFiniteServers > 1.0));
            if (isBasModel(sn)) {
                ret = Solver_sqd.solver_sqd(sn, options);
                method = "sqd";
            } else if (!ilNeedsAmva && hasOpenClass && hasClosedClass && hasFiniteServer && maxFiniteServers == 1.0
                    && SnHasProductForm.snHasProductForm(sn)
                    && closedPopsIntegral) {
                ret = Solver_mva.solver_mva(sn, options);
                method = "exact";
            } else if (!ilNeedsAmva && allOpen && hasFiniteServer && maxFiniteServers >= 1.0
                    && (sn.lldscaling == null || sn.lldscaling.isEmpty())
                    && SnHasProductFormNotHetFCFS.snHasProductFormNotHetFCFS(sn)
                    && SnHasProductForm.snHasProductForm(sn)) {
                // An OPEN product-form network is a set of INDEPENDENT M/M/c queues
                // (Jackson), so the exact per-station Erlang-C answer costs no more
                // than the approximation and there is no population to iterate over.
                // AMVA would apply the Seidmann multiserver transform, which replaces
                // the c servers by one c-times-faster server plus a delay: on
                // Source Exp(2) -> Queue(PS, c=3, Exp(1)) -> Queue(PS, Exp(8)) that
                // reports QLen = 2.0 at the first queue, which is exactly the offered
                // load a = lambda/mu, i.e. NO WAITING AT ALL, against the exact M/M/3
                // value 2.888889. see _kb/06-solver-catalog.md for rationale
                // c = 1 is admitted here too: egflin is a fixed point that only CONVERGES
                // towards rho/(1-rho), leaving 3.5e-5 on a two-station tandem and 1.1e-3
                // on a four-station one, against a closed form that costs nothing.
                // The STRICT predicate is conjoined because solver_mva refuses anything
                // snHasProductForm rejects: the relaxed one is blind to blocking,
                // fork-join, state-dependent routing and to per-class FCFS means that
                // differ WITHIN a chain, so at c = 1 it admitted class-switching and
                // LQN async layers that the exact routine then threw on.
                ret = Solver_mva.solver_mva(sn, options);
                method = "exact";
            } else if (!ilNeedsAmva && sn.nchains <= 4 && sn.njobs.sumRows().toDouble() <= 20
                    && SnHasProductForm.snHasProductForm(sn)
                    && !SnHasFractionalPopulations.snHasFractionalPopulations(sn)) {
                ret = Solver_mva.solver_mva(sn, options);
                method = "exact";
            } else {
                ret = Solver_amva.solver_amva(sn, options);
                method = ret.method;
            }
            }
        } else if ("amva".equals(method) || "bs".equals(method) || "qd".equals(method)
                || "qli".equals(method) || "fli".equals(method) || "lin".equals(method)
                || "qdlin".equals(method) || "sqni".equals(method) || "gflin".equals(method)
                || "egflin".equals(method) || "schmidt".equals(method) || "schmidt-ext".equals(method)
                || "ab".equals(method) || "aql".equals(method) || "qsa".equals(method) || "tay".equals(method)
                || "scat".equals(method)
                || "lcp".equals(method) || "chow".equals(method)
                || "pamb".equals(method) || "pami".equals(method) || "pamt".equals(method)
                || "clust".equals(method) || "dmlin".equals(method)
                || "priomva".equals(method)) {
            ret = Solver_amva.solver_amva(sn, options);
            method = ret.method;
        } else {
            // An unsupported method must FAIL by name. A result whose every
            // metric is null would surface as a NullPointerException naming
            // neither the method nor this analyzer, and with verbose SILENT as
            // no message at all. Matches the line_error in
            // matlab/src/solvers/MVA/solver_mva_analyzer.m.
            throw new RuntimeException("solver_mva_analyzer: the '" + method
                    + "' method is not dispatched by solver_mva_analyzer. Supported: default, "
                    + "exact, mva, mvac, amva, aql, qsa, bs, qd, qli, fli, lin, qdlin, sqni, egflin, gflin, ab, "
                    + "schmidt, schmidt-ext, tay, scat.");
        }
        long endTime = System.nanoTime();
        res.QN = ret.QN;
        res.UN = ret.UN;
        res.RN = ret.RN;
        res.TN = ret.TN;
        res.CN = ret.CN;
        res.XN = ret.XN;
        res.AN = ret.AN;
        res.WN = ret.WN;
        res.logNormConstAggr = ret.logNormConstAggr;
        res.iter = ret.iter;
        res.method = method;
        res.runtime = (endTime - startTime) / 1000000000.0;

        // see _kb/06-solver-catalog.md for rationale
        res.converged = ret.converged;
        boolean nonConverged;
        if (ret.converged != null) {
            nonConverged = !ret.converged.booleanValue();
        } else {
            // Single-loop handlers report no flag; there the count is sound.
            nonConverged = options.iter_max > 0 && res.iter >= options.iter_max;
        }
        if (nonConverged) {
            InputOutput.line_warning_always("solver_mva_analyzer",
                    String.format("AMVA method '%s' did not meet the convergence tolerance %g after %d iterations; the returned metrics may not be converged. Try another method (e.g. 'qd' or 'bs'), raise options.iter_max, or loosen options.iter_tol.",
                            method, options.iter_tol, res.iter));
        }
        return res;
    }
}
