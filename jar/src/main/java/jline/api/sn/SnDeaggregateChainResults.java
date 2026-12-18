package jline.api.sn;

import jline.GlobalConstants;
import jline.io.Ret;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Node;
import jline.lang.nodes.Sink;
import jline.util.Utils;
import jline.util.matrix.Matrix;

public final class SnDeaggregateChainResults {
    private SnDeaggregateChainResults() {}

    /**
     * Calculate class-based performance metrics for a queueing network based on performance measures of its chains.
     */
    public static Ret.snDeaggregateChainResults snDeaggregateChainResults(NetworkStruct sn,
                                                                          Matrix Lchain,
                                                                          Matrix ST,
                                                                          Matrix STchain,
                                                                          Matrix Vchain,
                                                                          Matrix alpha,
                                                                          Matrix Qchain,
                                                                          Matrix Uchain,
                                                                          Matrix Rchain,
                                                                          Matrix Tchain,
                                                                          Matrix Cchain,
                                                                          Matrix Xchain) {
        Matrix STlocal = ST;
        if (STlocal == null || STlocal.isEmpty()) {
            STlocal = new Matrix(0, 0);
            sn.rates.divide(1.0, STlocal, false);
            STlocal.removeNaN();
        }

        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix X = new Matrix(1, K);
        Matrix U = new Matrix(M, K);
        Matrix Q = new Matrix(M, K);
        Matrix T = new Matrix(M, K);
        Matrix R = new Matrix(M, K);
        Matrix C = new Matrix(1, K);

        int idxSink = 0;
        for (Node nodeIter : sn.nodes) {
            if (nodeIter instanceof Sink) idxSink = nodeIter.getNodeIndex();
        }

        Matrix Vsinktmp = new Matrix(sn.nodevisits.get(0).getNumRows(), sn.nodevisits.get(0).getNumCols());
        for (int i = 0; i < sn.nodevisits.size(); i++) {
            Vsinktmp = Vsinktmp.add(1.0, sn.nodevisits.get(i));
        }
        Matrix Vsink = Matrix.extractRows(Vsinktmp, idxSink, idxSink + 1, null);
        // stations whose discipline makes the waiting time independent of the class
        boolean[] commonWait = new boolean[M];
        for (int i = 0; i < M; i++) {
            SchedStrategy sched = sn.sched.get(sn.stations.get(i));
            commonWait[i] = sched == SchedStrategy.FCFS || sched == SchedStrategy.SIRO || sched == SchedStrategy.LCFS;
        }
        for (int c = 0; c < sn.nchains; c++) {
            Matrix inchain_c = sn.inchain.get(c);
            double sum = 0.0;
            for (int idx = 0; idx < inchain_c.getNumCols(); idx++) {
                sum += sn.njobs.get((int) inchain_c.get(idx));
            }
            for (int idx = 0; idx < inchain_c.getNumCols(); idx++) {
                int k = (int) inchain_c.get(0, idx);
                if (Utils.isInf(sum)) {
                    X.set(0, k, Xchain.get(0, c) * Vsink.get(0, k));
                } else {
                    // class throughput is read at that class's OWN reference station,
                    // which need not be the chain anchor Vchain is gauged at
                    int refk = (int) sn.refstat.get(k, 0);
                    X.set(0, k, Xchain.get(0, c) * Vchain.get(refk, c) * alpha.get(refk, k));
                }
                for (int i = 0; i < M; i++) {
                    if (Uchain == null || Uchain.isEmpty()) {
                        if (Utils.isInf(sn.nservers.get(i, 0))) {
                            U.set(i, k, STlocal.get(i, k) * (Xchain.get(0, c) * Vchain.get(i, c)) * alpha.get(i, k));
                        } else {
                            U.set(i, k, STlocal.get(i, k) * (Xchain.get(0, c) * Vchain.get(i, c)) * alpha.get(i, k) / sn.nservers.get(i, 0));
                        }
                    } else {
                        if (Utils.isInf(sn.nservers.get(i, 0))) {
                            U.set(i, k, STlocal.get(i, k) * (Xchain.get(0, c) * Vchain.get(i, c)) * alpha.get(i, k));
                        } else {
                            // busy time splits by the class's share of the chain DEMAND
                            // (alpha*ST/STchain), an identity; alpha alone held only for
                            // equal service times
                            U.set(i, k, Uchain.get(i, c) * demandShare(alpha.get(i, k), STlocal.get(i, k), STchain.get(i, c)));
                        }
                    }

                    if (Lchain.get(i, c) > 0) {
                        if (commonWait[i] && STchain.get(i, c) > 0 && Double.isFinite(STlocal.get(i, k))) {
                            // FCFS, SIRO and LCFS serve in an order blind to the class, so every
                            // class of the chain waits the SAME time and only its own service
                            // differs: R = (Rchain - STchain) + ST. The demand split below is the PS
                            // law, and with service times 3 and 8 at a saturated FCFS station it gave
                            // R 16.6/44.1 where simulation reads 26.3/31.3 (sn_deaggregate_chain_results.m)
                            if (Qchain != null && !Qchain.isEmpty()) {
                                double rvisit = Qchain.get(i, c) / Tchain.get(i, c);
                                Q.set(i, k, (rvisit - STchain.get(i, c) + STlocal.get(i, k)) * Tchain.get(i, c) * alpha.get(i, k));
                            } else {
                                Q.set(i, k, (Rchain.get(i, c) - STchain.get(i, c) + STlocal.get(i, k)) * Xchain.get(0, c) * Vchain.get(i, c) * alpha.get(i, k));
                            }
                        } else if (Qchain != null && !Qchain.isEmpty()) {
                            // within a product-form chain the classes at a station split the
                            // chain's jobs by demand, not visits (sn_deaggregate_chain_results.m)
                            Q.set(i, k, Qchain.get(i, c) * demandShare(alpha.get(i, k), STlocal.get(i, k), STchain.get(i, c)));
                        } else {
                            Q.set(i, k, Rchain.get(i, c) * STlocal.get(i, k) / STchain.get(i, c) * Xchain.get(0, c) * Vchain.get(i, c) * alpha.get(i, k));
                        }
                        T.set(i, k, Tchain.get(i, c) * alpha.get(i, k));
                        R.set(i, k, Q.get(i, k) / T.get(i, k));
                    } else {
                        T.set(i, k, 0.0);
                        R.set(i, k, 0.0);
                        Q.set(i, k, 0.0);
                    }
                }
                if (Double.isInfinite(sn.njobs.get(0, k))) {
                    // an open class has no population: Little's law over the whole
                    // network, class-k jobs in the system over X (njobs/X gave Inf,
                    // which the cleanup below zeroed)
                    double qk = 0.0;
                    for (int i = 0; i < Q.getNumRows(); i++) {
                        qk += Q.get(i, k);
                    }
                    C.set(0, k, qk / X.get(0, k));
                } else {
                    C.set(0, k, sn.njobs.get(0, k) / X.get(0, k));
                }
            }
            if (Cchain != null && !Cchain.isEmpty()) {
                // Little's law on the chain: Cchain(c)*Xchain(c) jobs in the system, of
                // which class k holds its population share (njobs(k)/Nchain closed, the
                // mean population share open); C(k) is that population over X(k). With
                // Cchain = Nchain/Xchain or sum(Q)/Xchain this is the C computed above.
                int nin = inchain_c.getNumCols();
                double[] share = new double[nin];
                if (Utils.isInf(sum)) {
                    double qtot = 0.0;
                    for (int idx = 0; idx < nin; idx++) {
                        int k = (int) inchain_c.get(0, idx);
                        double qk = 0.0;
                        for (int i = 0; i < M; i++) {
                            qk += Q.get(i, k);
                        }
                        share[idx] = qk;
                        qtot += qk;
                    }
                    for (int idx = 0; idx < nin; idx++) {
                        share[idx] = share[idx] / qtot;
                    }
                } else {
                    for (int idx = 0; idx < nin; idx++) {
                        share[idx] = sn.njobs.get(0, (int) inchain_c.get(0, idx)) / sum;
                    }
                }
                for (int idx = 0; idx < nin; idx++) {
                    int k = (int) inchain_c.get(0, idx);
                    C.set(0, k, Cchain.get(0, c) * Xchain.get(0, c) * share[idx] / X.get(0, k));
                }
            }
        }

        Q.absEq();
        R.absEq();
        X.absEq();
        U.absEq();
        T.absEq();
        C.absEq();
        Q.removeNaN();
        Q.apply(GlobalConstants.Inf, 0.0, "equal");
        R.removeNaN();
        R.apply(GlobalConstants.Inf, 0.0, "equal");
        X.removeNaN();
        X.apply(GlobalConstants.Inf, 0.0, "equal");
        U.removeNaN();
        U.apply(GlobalConstants.Inf, 0.0, "equal");
        T.removeNaN();
        T.apply(GlobalConstants.Inf, 0.0, "equal");
        C.removeNaN();
        C.apply(GlobalConstants.Inf, 0.0, "equal");

        return new Ret.snDeaggregateChainResults(Q, U, R, T, C, X);
    }

    /** Class k's share of chain c's demand at a station, alpha*ST/STchain; alpha when the chain has no time there. */
    private static double demandShare(double alphaIk, double stIk, double stchainIc) {
        if (stchainIc > 0 && Double.isFinite(stIk)) {
            return alphaIk * stIk / stchainIc;
        }
        return alphaIk;
    }
}
