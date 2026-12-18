/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.java.basic;

import jline.lang.Network;
import jline.solvers.ctmc.CTMC;
import jline.solvers.nc.NC;
import jline.solvers.ssa.SSA;

/**
 * Stochastic matching examples with the first-come-first-matched (FCFM)
 * policy of Comte (2022), mirroring matlab/examples/basic/matching and
 * python/examples/basic/matching. The models are built by {@link MatchingModel}.
 * <p>
 * The examples cover:
 * - the product form of the K3, C5 and paw compatibility graphs (SolverNC)
 * - impatient jobs with a finite buffer (SolverCTMC, checked by SolverSSA)
 */
public class MatchingExamples {

    /** Complete graph K3 with unit arrival rates, solved by SolverNC. */
    public static void matching_k3() throws Exception {
        Network model = MatchingModel.matching_k3();
        new NC(model).getAvgTable().print();
    }

    /** Cycle C5 with unit arrival rates, solved by SolverNC. */
    public static void matching_c5() throws Exception {
        Network model = MatchingModel.matching_c5();
        new NC(model).getAvgTable().print();
    }

    /** The paw graph of Comte (2022), Fig. 1, solved by SolverNC. */
    public static void matching_paw_comte() throws Exception {
        Network model = MatchingModel.matching_paw_comte();
        new NC(model).getAvgTable().print();
    }

    /**
     * K3 with reneging (thesis Table 6.1): the ordered-word chain solved by
     * SolverCTMC, then simulated by SolverSSA.
     */
    public static void matching_k3_reneging() throws Exception {
        Network model = MatchingModel.matching_k3_reneging();
        new CTMC(model).getAvgTable().print();
        new SSA(model, "samples", 50000, "seed", 23000).getAvgTable().print();
    }

    public static void main(String[] args) throws Exception {
        String[] names = {"matching_k3", "matching_c5", "matching_paw_comte", "matching_k3_reneging"};
        for (String name : names) {
            System.out.println("\n=== Running example: " + name + " ===");
            try {
                MatchingExamples.class.getMethod(name).invoke(null);
            } catch (Exception e) {
                System.err.println(name + " failed: " + e.getMessage());
                e.printStackTrace();
            }
        }
    }
}
