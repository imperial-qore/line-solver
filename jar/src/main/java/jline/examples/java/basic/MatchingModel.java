/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.java.basic;

import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.nodes.Matching;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.util.matrix.Matrix;

/**
 * Stochastic matching models with first-come-first-matched (FCFM) policy
 * (Comte 2022): the model builders behind {@link MatchingExamples}. Twins of
 * matlab/examples/basic/matching and python/examples/basic/matching.
 */
public class MatchingModel {

    private static Network serial(Network model, Source source, Matching match, Sink sink) {
        model.link(Network.serialRouting(source, match, sink));
        return model;
    }

    /**
     * Complete graph K3: three open classes arrive as Poisson processes of rate
     * 1 and any two distinct classes are compatible. By the product form each
     * class has L_i = 1/2 jobs waiting.
     *
     * @return the configured network
     */
    public static Network matching_k3() {
        Network model = new Network("K3matching");
        Source source = new Source(model, "Source");
        Matching match = new Matching(model, "Match");
        Sink sink = new Sink(model, "Sink");
        OpenClass[] c = new OpenClass[3];
        for (int i = 0; i < 3; i++) {
            c[i] = new OpenClass(model, "C" + (i + 1));
            source.setArrival(c[i], new Exp(1));
        }
        match.setCompatibility(c[0], c[1]);
        match.setCompatibility(c[0], c[2]);
        match.setCompatibility(c[1], c[2]);
        return serial(model, source, match, sink);
    }

    /**
     * Cycle C5 with unit arrival rates: Z = 16 and L_i = 3/4.
     *
     * @return the configured network
     */
    public static Network matching_c5() {
        Network model = new Network("C5matching");
        Source source = new Source(model, "Source");
        Matching match = new Matching(model, "Match");
        Sink sink = new Sink(model, "Sink");
        OpenClass[] c = new OpenClass[5];
        for (int i = 0; i < 5; i++) {
            c[i] = new OpenClass(model, "C" + (i + 1));
            source.setArrival(c[i], new Exp(1));
        }
        for (int i = 0; i < 5; i++) {
            match.setCompatibility(c[i], c[(i + 1) % 5]);
        }
        return serial(model, source, match, sink);
    }

    /**
     * The paw graph of Comte (2022), Fig. 1: a triangle {1,2,3} with a pendant
     * class 4 attached to 3, arrival rates (0.25, 0.25, 0.375, 0.125). Z = 6
     * and the mean total number waiting is 2.25.
     *
     * @return the configured network
     */
    public static Network matching_paw_comte() {
        Network model = new Network("PawMatching");
        Source source = new Source(model, "Source");
        Matching match = new Matching(model, "Match");
        Sink sink = new Sink(model, "Sink");
        double[] lam = {0.25, 0.25, 0.375, 0.125};
        OpenClass[] c = new OpenClass[4];
        for (int i = 0; i < 4; i++) {
            c[i] = new OpenClass(model, "C" + (i + 1));
            source.setArrival(c[i], new Exp(lam[i]));
        }
        Matrix G = new Matrix(4, 4);
        int[][] edges = {{0, 1}, {0, 2}, {1, 2}, {2, 3}};
        for (int[] e : edges) {
            G.set(e[0], e[1], 1);
            G.set(e[1], e[0], 1);
        }
        match.setCompatibility(G);
        return serial(model, source, match, sink);
    }

    /**
     * K3 with impatient jobs (thesis Table 6.1): capacity 10 and patience of
     * mean 2, Erlang-2 for class C1 and exponential for C2 and C3. Patience
     * breaks the product form, so the model is solved by SolverCTMC. Thesis
     * values: QLen = (0.365779, 0.291260, 0.291260), Tput = 1 - reneging rate
     * with reneging rates (0.107629, 0.145630, 0.145630).
     *
     * @return the configured network
     */
    public static Network matching_k3_reneging() {
        Network model = new Network("K3reneging");
        Source source = new Source(model, "Source");
        Matching match = new Matching(model, "Match");
        Sink sink = new Sink(model, "Sink");
        OpenClass[] c = new OpenClass[3];
        for (int i = 0; i < 3; i++) {
            c[i] = new OpenClass(model, "C" + (i + 1));
            source.setArrival(c[i], new Exp(1));
        }
        Matrix G = new Matrix(3, 3);
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                G.set(i, j, i == j ? 0 : 1);
            }
        }
        match.setCompatibility(G);
        match.setCap(10);
        match.setPatience(c[0], Erlang.fitMeanAndOrder(2, 2));
        match.setPatience(c[1], new Exp(0.5));
        match.setPatience(c[2], new Exp(0.5));
        return serial(model, source, match, sink);
    }
}
