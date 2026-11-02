/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.inference.api;

import java.util.ArrayList;
import java.util.List;

import org.apache.commons.math3.ode.FirstOrderDifferentialEquations;
import org.apache.commons.math3.ode.events.EventHandler;
import org.apache.commons.math3.ode.nonstiff.DormandPrince853Integrator;

import java.util.HashMap;
import java.util.Map;

import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.JobClassType;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.fluid.handlers.PassageTimeODE;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Infer_fluid_ps_rt_likelihood {
    private Infer_fluid_ps_rt_likelihood() {}

    /**
     * Result of building the augmented fluid model for response time likelihood
     * (MATLAB outputs ode_h, q_indices, augPhases, LIKE).
     */
    public static final class FluidPsRtResult {
        public final FirstOrderDifferentialEquations ode;
        public final Matrix qIndices;
        public final Matrix augPhases;
        public final int stateSize;
        public final int refIdx;
        public final int newK;
        /** The likelihood of the sampled response time, NaN when none was asked for. */
        public final double LIKE;

        public FluidPsRtResult(FirstOrderDifferentialEquations ode,
                                Matrix qIndices,
                                Matrix augPhases,
                                int stateSize,
                                int refIdx,
                                int newK) {
            this(ode, qIndices, augPhases, stateSize, refIdx, newK, Double.NaN);
        }

        public FluidPsRtResult(FluidPsRtResult base, double LIKE) {
            this(base.ode, base.qIndices, base.augPhases, base.stateSize, base.refIdx, base.newK, LIKE);
        }

        public FluidPsRtResult(FirstOrderDifferentialEquations ode,
                                Matrix qIndices,
                                Matrix augPhases,
                                int stateSize,
                                int refIdx,
                                int newK,
                                double LIKE) {
            this.ode = ode;
            this.qIndices = qIndices;
            this.augPhases = augPhases;
            this.stateSize = stateSize;
            this.refIdx = refIdx;
            this.newK = newK;
            this.LIKE = LIKE;
        }
    }

    /**
     * Builds the augmented (M, K+1) fluid model and its ODE right-hand side through the
     * fluid solver's own ODE system ({@link PassageTimeODE}, the port of
     * solver_fluid_odes), so that phase-type service, every scheduling discipline and
     * schedparam are handled as in MATLAB infer_fluid_ps_rt_likelihood.m.
     *
     * @param sn          network structure
     * @param taggedClass tagged class (0-based)
     */
    public static FluidPsRtResult infer_fluid_ps_rt_likelihood(NetworkStruct sn, int taggedClass) {
        final int M = sn.nstations;
        final int K = sn.nclasses;
        int N = sn.nclosedjobs;
        final int Kc = K + 1;

        // Reference station (last non-INF station) and server counts, Inf -> N
        int refIdxLocal = -1;
        Matrix S = new Matrix(M, 1);
        for (int i = 0; i < M; i++) {
            Station station = sn.stations.get(i);
            if (sn.sched.get(station) != SchedStrategy.INF) {
                refIdxLocal = i;
            }
            double si = sn.nservers.get(i, 0);
            if (Double.isInfinite(si) || si == Integer.MAX_VALUE || si < 0) {
                si = N;
            }
            S.set(i, 0, si);
        }
        final int refIdx = refIdxLocal;

        // Augmented class Kc (0-based index K): a copy of the tagged class
        JobClass KcClass = new JobClass(JobClassType.OPEN, "taggedClass_" + taggedClass);
        JobClass tcJobclass = sn.jobclasses.get(taggedClass);
        Map<Station, Map<JobClass, Matrix>> newMu = new HashMap<Station, Map<JobClass, Matrix>>();
        Map<Station, Map<JobClass, Matrix>> newPi = new HashMap<Station, Map<JobClass, Matrix>>();
        Map<Station, Map<JobClass, MatrixCell>> newProc = new HashMap<Station, Map<JobClass, MatrixCell>>();
        for (int j = 0; j < M; j++) {
            Station station = sn.stations.get(j);
            Map<JobClass, Matrix> muJ = new HashMap<JobClass, Matrix>();
            Map<JobClass, Matrix> piJ = new HashMap<JobClass, Matrix>();
            Map<JobClass, MatrixCell> procJ = new HashMap<JobClass, MatrixCell>();
            Map<JobClass, Matrix> snMu = sn.mu.get(station);
            Map<JobClass, Matrix> snPhi = sn.phi.get(station);
            Map<JobClass, MatrixCell> snProc = sn.proc != null ? sn.proc.get(station) : null;
            for (int k = 0; k < K; k++) {
                JobClass jobclass = sn.jobclasses.get(k);
                muJ.put(jobclass, snMu != null ? snMu.get(jobclass) : null);
                piJ.put(jobclass, snPhi != null ? snPhi.get(jobclass) : null);
                procJ.put(jobclass, snProc != null ? snProc.get(jobclass) : null);
            }
            muJ.put(KcClass, snMu != null ? snMu.get(tcJobclass) : null);
            piJ.put(KcClass, snPhi != null ? snPhi.get(tcJobclass) : null);
            procJ.put(KcClass, snProc != null ? snProc.get(tcJobclass) : null);
            newMu.put(station, muJ);
            newPi.put(station, piJ);
            newProc.put(station, procJ);
        }

        // augPhases(i,c) = length(new_mu{i}{c}), zero for a disabled (NaN) class
        final Matrix augPhases = new Matrix(M, Kc);
        List<JobClass> augClasses = new ArrayList<JobClass>(sn.jobclasses);
        augClasses.add(KcClass);
        for (int i = 0; i < M; i++) {
            Station station = sn.stations.get(i);
            for (int c = 0; c < Kc; c++) {
                Matrix mu = newMu.get(station).get(augClasses.get(c));
                if (mu != null && !mu.isEmpty() && !(mu.length() == 1 && Double.isNaN(mu.get(0)))) {
                    augPhases.set(i, c, (double) mu.length());
                }
            }
        }

        // Expanded routing table: new_rt(l:Kc:end, m:Kc:end) = rt(l:K:end, m:K:end)
        Matrix rt = sn.rt;
        Matrix newRt = new Matrix(M * Kc, M * Kc);
        for (int l = 0; l < K; l++) {
            for (int m = 0; m < K; m++) {
                for (int i = 0; i < M; i++) {
                    for (int j = 0; j < M; j++) {
                        double v = rt.get(i * K + l, j * K + m);
                        if (v != 0.0) {
                            newRt.set(i * Kc + l, j * Kc + m, v);
                        }
                    }
                }
            }
        }
        // new_rt(Kc:Kc:end, Kc:Kc:end) = rt(taggedClass:K:end, taggedClass:K:end)
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                newRt.set(i * Kc + K, j * Kc + K, rt.get(i * K + taggedClass, j * K + taggedClass));
            }
        }
        // The tagged copy returns to the chain of the tagged class at the reference station
        int chainIdx = -1;
        if (sn.chains != null) {
            for (int ch = 0; ch < sn.chains.getNumRows(); ch++) {
                if (sn.chains.get(ch, taggedClass) == 1.0) {
                    chainIdx = ch;
                    break;
                }
            }
        }
        if (chainIdx >= 0) {
            for (int l = 0; l < K; l++) {
                if (sn.chains.get(chainIdx, l) == 1.0) {
                    for (int j = 0; j < M; j++) {
                        newRt.set(refIdx * Kc + K, j * Kc + l, rt.get(refIdx * K + taggedClass, j * K + l));
                    }
                }
            }
        }
        for (int j = 0; j < M; j++) {
            newRt.set(refIdx * Kc + K, j * Kc + K, 0.0);
        }

        // Augmented struct for the fluid ODE system (what solver_fluid_odes reads)
        NetworkStruct extendedSn = new NetworkStruct();
        extendedSn.nstations = M;
        extendedSn.nclasses = Kc;
        extendedSn.nservers = S.copy();
        extendedSn.nclosedjobs = N;
        extendedSn.stations = sn.stations;
        extendedSn.sched = sn.sched;
        extendedSn.schedparam = sn.schedparam != null ? sn.schedparam.copy() : null;
        extendedSn.nodetype = sn.nodetype;
        extendedSn.lldscaling = sn.lldscaling;
        extendedSn.jobclasses = augClasses;

        // ode_opts = struct('method','default','config',struct('hide_immediate',false))
        SolverOptions odeOpts = new SolverOptions(SolverType.FLUID);
        odeOpts.method = "default";
        odeOpts.config.hide_immediate = false;

        int totalPhases = (int) augPhases.elementSum();
        PassageTimeODE ode = new PassageTimeODE(extendedSn, newMu, newPi, newProc, newRt, S, odeOpts, totalPhases);
        Matrix qIndices = ode.getQIndices();

        return new FluidPsRtResult(ode, qIndices, augPhases, totalPhases, refIdx, Kc);
    }

    /**
     * The four-argument MATLAB form: also integrates the augmented ODE from the given
     * initial levels up to the sampled response time and returns the likelihood in
     * {@link FluidPsRtResult#LIKE}.
     *
     * @param y0Levels (M x K) initial fluid levels per station and class
     * @param Rsampled sampled response time
     */
    public static FluidPsRtResult infer_fluid_ps_rt_likelihood(NetworkStruct sn, int taggedClass,
                                                               Matrix y0Levels, double Rsampled) {
        FluidPsRtResult base = infer_fluid_ps_rt_likelihood(sn, taggedClass);
        double LIKE = infer_fluid_ps_rt_solve(base, y0Levels, Rsampled, taggedClass);
        return new FluidPsRtResult(base, LIKE);
    }

    /**
     * Integrates the augmented ODE from y0_levels, with one unit of tagged fluid moved
     * into the tagged copy at the reference station, until the tagged fluid is depleted
     * or Rsampled is reached; LIKE = -ode_h(t_end, y_end)(refTagIdx)/newFluid when the
     * integration reaches Rsampled and 0 otherwise.
     */
    public static double infer_fluid_ps_rt_solve(
            FluidPsRtResult result,
            Matrix y0Levels,
            double Rsampled,
            int taggedClass) {
        final double newFluid = 1.0;
        int M = y0Levels.getNumRows();
        int K = result.newK - 1;

        double[] y0 = new double[result.stateSize];
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                if ((int) result.augPhases.get(i, k) > 0) {
                    int idx = (int) result.qIndices.get(i, k);
                    y0[idx] = y0Levels.get(i, k);
                }
            }
        }

        final int refTaggedOrigIdx = (int) result.qIndices.get(result.refIdx, taggedClass);
        final int refTaggedNewIdx = (int) result.qIndices.get(result.refIdx, K);
        y0[refTaggedOrigIdx] -= newFluid;
        y0[refTaggedNewIdx] = newFluid;

        // odeset('NonNegative', 1:length(y0))
        for (int i = 0; i < y0.length; i++) y0[i] = Math.max(0.0, y0[i]);

        try {
            // ode15s with AbsTol 1e-8, RelTol 1e-5 and the depletion event on the tagged fluid
            DormandPrince853Integrator integrator = new DormandPrince853Integrator(1e-10, Rsampled, 1e-8, 1e-5);

            integrator.addEventHandler(new EventHandler() {
                @Override
                public void init(double t0, double[] y0, double t) {}

                @Override
                public double g(double t, double[] y) {
                    return y[refTaggedNewIdx];
                }

                @Override
                public Action eventOccurred(double t, double[] y, boolean increasing) {
                    return Action.STOP;
                }

                @Override
                public void resetState(double t, double[] y) {}
            }, 1e-6, 1e-8, 100);

            double[] yFinal = y0.clone();
            double tFinal = integrator.integrate(result.ode, 0.0, y0, Rsampled, yFinal);

            if (Rsampled <= tFinal + 1e-10) {
                double[] lastRates = new double[result.stateSize];
                result.ode.computeDerivatives(tFinal, yFinal, lastRates);
                // MATLAB: LIKE = -lastRates(refTagIdx) / newFluid (no clamping)
                return -lastRates[refTaggedNewIdx] / newFluid;
            }
        } catch (org.apache.commons.math3.exception.MathIllegalStateException
                 | org.apache.commons.math3.exception.MathIllegalArgumentException e) {
            // integrator gave up (evaluation cap, step below minimum): no likelihood, as MATLAB's LIKE = 0
        }
        return 0.0;
    }
}
