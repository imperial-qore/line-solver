/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.solvers.fluid;

import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

/**
 * Second-order report of the fluid moment-closure methods ('minnormal', the
 * cache closure of 'rmf'/'refined', and 'dae'), returned by
 * {@link SolverFluid#getMoments()}. Mirrors the struct returned by MATLAB
 * {@code SolverFLD.getMoments} and the dict returned by the native python twin.
 *
 * <p>Index blocks are 0-based. {@link #classBlock} is nested as
 * {@code classBlock[i][k]}, as in MATLAB and python, rather than flattened.</p>
 */
public class FluidMoments {

    /** State-level stationary covariance: the linear noise Lyapunov solution at the fixed point. */
    public Matrix Sigma;

    /** Per-(station,class) queue-length variance. */
    public Matrix QVar;

    /** Per-(station,class) queue-length standard deviation, sqrt(max(0, QVar)). */
    public Matrix QStd;

    /** Per-station population variance. */
    public Matrix sigma2;

    /** The variance as it entered the drift, zero at the delay stations. */
    public Matrix sigma2Drift;

    /** Outer (mean, covariance) iterations performed. */
    public int outerIters;

    /** The 1/N correction of 'refined' in state coordinates; null for every other method. */
    public Matrix refinement;

    /** State coordinates of each station in {@link #Sigma}. Null on the Petri route. */
    public int[][] stationBlock;

    /** State coordinates of each (station,class) in {@link #Sigma}, as classBlock[i][k]. Null on the Petri route. */
    public int[][][] classBlock;

    /** Per-cache occupancy moments; empty unless the closure ran on a cache model. */
    public List<CacheMoments> cache = new ArrayList<CacheMoments>();

    /** Petri-net report (marking, its variance, flows, invariants); null unless the model is an SPN. */
    public jline.solvers.fluid.petri.PetriSolver.PetriReport petri;

    /** The method that produced the moments, as recorded on the result. */
    public String method;

    /** 'dae' only: infinity norm of the residual the simultaneous solve stopped at, else NaN. */
    public double residual = Double.NaN;

    /** 'dae' only: whether that residual reached options.tol. */
    public boolean converged;

    /** 'dae' only: largest violation of the population-conservation rows, else NaN. */
    public double conservation = Double.NaN;

    /** 'dae' transient covariance, one matrix per point of the mean's time grid; null otherwise. */
    public Matrix[] Sigmat;

    /** 'dae' transient queue-length variance [station][class] over the time grid; null otherwise. */
    public Matrix[][] QVart;

    /** 'dae' transient covariance aggregated onto station-class pairs (ir = r*M + i); null otherwise. */
    public Matrix[] QCovt;

    /** Per-cache second moments of the item occupancy under the linear noise approximation. */
    public static class CacheMoments {
        /** Node index of the cache. */
        public int node;
        /** Per-item miss probability. */
        public Matrix pi0;
        /** Stationary covariance of the item occupancy. */
        public Matrix Sigma;
        /** Diagonal of {@link #Sigma}, clipped at zero: the per-item occupancy variance. */
        public Matrix pi0Var;
        /** Per-class variance of the miss probability that class sees; null when not computed. */
        public Matrix missProbVar;
    }

    /**
     * The report of a solved fluid result, or null when the analysis that ran
     * computes no second moment at all (every first-order method).
     *
     * @param fr the fluid result
     * @return the moments, or null
     */
    static FluidMoments from(FluidResult fr) {
        if (fr == null || (fr.momentSigma == null && fr.petri == null)) {
            return null;
        }
        FluidMoments m = new FluidMoments();
        m.method = fr.method;
        m.Sigma = fr.momentSigma;
        m.QVar = fr.momentQVar;
        if (fr.momentQVar != null) {
            m.QStd = new Matrix(fr.momentQVar.getNumRows(), fr.momentQVar.getNumCols());
            for (int i = 0; i < fr.momentQVar.getNumRows(); i++) {
                for (int j = 0; j < fr.momentQVar.getNumCols(); j++) {
                    m.QStd.set(i, j, Math.sqrt(Math.max(0.0, fr.momentQVar.get(i, j))));
                }
            }
        }
        m.sigma2 = fr.momentSigma2;
        m.sigma2Drift = fr.momentSigma2Drift;
        m.outerIters = fr.momentOuterIters;
        m.refinement = fr.momentRefinement;
        m.stationBlock = fr.momentStationBlock;
        if (fr.momentClassBlock != null && fr.momentStationBlock != null
                && fr.momentStationBlock.length > 0) {
            // the result flattens the blocks as i*K + k
            int M = fr.momentStationBlock.length;
            int K = fr.momentClassBlock.length / M;
            m.classBlock = new int[M][K][];
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    m.classBlock[i][k] = fr.momentClassBlock[i * K + k];
                }
            }
        }
        if (fr.momentCacheSigma != null) {
            for (int c = 0; c < fr.momentCacheSigma.length; c++) {
                CacheMoments cm = new CacheMoments();
                cm.node = (fr.momentCacheNode != null && c < fr.momentCacheNode.length)
                        ? fr.momentCacheNode[c] : -1;
                cm.Sigma = fr.momentCacheSigma[c];
                cm.pi0 = (fr.momentCachePi0 != null && c < fr.momentCachePi0.length)
                        ? fr.momentCachePi0[c] : null;
                int n = (cm.pi0 == null) ? 0 : cm.pi0.length();
                cm.pi0Var = new Matrix(n, 1);
                for (int i = 0; i < n && cm.Sigma != null && i < cm.Sigma.getNumRows(); i++) {
                    cm.pi0Var.set(i, 0, Math.max(0.0, cm.Sigma.get(i, i)));
                }
                if (fr.momentCacheMissProbVar != null && c < fr.momentCacheMissProbVar.getNumRows()) {
                    int K = fr.momentCacheMissProbVar.getNumCols();
                    cm.missProbVar = new Matrix(K, 1);
                    for (int r = 0; r < K; r++) {
                        cm.missProbVar.set(r, 0, fr.momentCacheMissProbVar.get(c, r));
                    }
                }
                m.cache.add(cm);
            }
        }
        m.petri = fr.petri;
        if ("dae".equals(fr.method)) {
            m.residual = fr.daeResidual;
            m.converged = fr.daeConverged;
            if (fr.petri == null) {
                m.conservation = fr.daeConservation;
            }
            m.Sigmat = fr.Sigmat;
            m.QVart = fr.QVart;
            m.QCovt = fr.QCovt;
        }
        return m;
    }
}
