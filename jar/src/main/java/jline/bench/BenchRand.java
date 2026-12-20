/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.bench;

import jline.VerboseLevel;
import jline.gen.MatlabRandom;
import jline.gen.NetworkGenerator;
import jline.lang.Network;
import jline.solvers.NetworkAvgTable;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverOptions;
import jline.solvers.mva.SolverMVA;
import jline.solvers.nc.SolverNC;
import jline.solvers.wrappers.jmt.SolverJMT;

/**
 * Random-model benchmark, the twin of line-test.git/bench/allBenchRand.m:
 * one network drawn by {@link NetworkGenerator} with its default settings
 * (1 queue, 1 delay, no open class, 2 closed classes), solved by SolverJMT,
 * SolverMVA and SolverNC, each average table printed.
 *
 * The MATLAB script draws from whatever state the global stream is in. Here the
 * shared {@link MatlabRandom} stream is reseeded with {@link #SEED} BEFORE the
 * generator is constructed (its topology check already draws), which is the
 * order {@link NetworkGenerator#setSeed(long)} documents for reproducing a
 * MATLAB draw after {@code rng(SEED)}.
 */
public class BenchRand {

    /** Seed of the generator stream and of the solvers, as the other benchmarks. */
    public static final int SEED = 23000;

    public static void runAll() {
        run(1, 1, 0, 2);
    }

    /**
     * Draws one random network and solves it with SolverJMT, SolverMVA and SolverNC.
     *
     * @param nQueues        number of queues
     * @param nDelays        number of delay stations
     * @param nOpenClasses   number of open classes
     * @param nClosedClasses number of closed classes
     * @return the generated model
     */
    public static Network run(int nQueues, int nDelays, int nOpenClasses, int nClosedClasses) {
        MatlabRandom.rng(SEED);
        NetworkGenerator ng = new NetworkGenerator();
        Network model = ng.generate(nQueues, Integer.valueOf(nDelays), nOpenClasses, nClosedClasses);

        SolverOptions printOptions = new SolverOptions();
        printOptions.verbose = VerboseLevel.STD;

        NetworkSolver[] solvers = {
                new SolverJMT(model, solverOptions()),
                new SolverMVA(model, solverOptions()),
                new SolverNC(model, solverOptions())
        };
        for (NetworkSolver solver : solvers) {
            System.out.println("\n>> " + solver.getName() + " <<");
            NetworkAvgTable table = solver.getAvgTable();
            table.print(printOptions);
        }
        return model;
    }

    private static SolverOptions solverOptions() {
        SolverOptions options = new SolverOptions();
        options.verbose = VerboseLevel.SILENT;
        options.seed = SEED;
        return options;
    }
}
