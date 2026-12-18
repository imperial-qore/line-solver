package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.nodeparam.CacheNodeParam;
import jline.solvers.AvgHandle;
import jline.util.matrix.Matrix;

public final class SnGetNodeTputFromTput {
    private SnGetNodeTputFromTput() {}

    public static Matrix snGetNodeTputFromTput(NetworkStruct sn, Matrix TN, AvgHandle TH) {
        // MATLAB: if nargin<4, ANn = sn_get_node_arvr_from_tput(sn, TN, TH)
        Matrix ANn = SnGetNodeArvRFromTput.snGetNodeArvRFromTput(sn, TN, TH, null);
        return snGetNodeTputFromTput(sn, TN, TH, ANn);
    }

    public static Matrix snGetNodeTputFromTput(NetworkStruct sn, Matrix TN, AvgHandle TH, Matrix ANn) {
        int I = sn.nnodes;
        int C = sn.nchains;
        int M = sn.nstations;
        int R = sn.nclasses;
        Matrix TNn = new Matrix(I, R);

        // First, copy station throughput to station nodes
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (ind >= 0 && ind < I) {
                for (int r = 0; r < R; r++) {
                    TNn.set(ind, r, TN.get(ist, r));
                }
            }
        }

        // Process Cache hit/miss classes using nodevisits formula
        Matrix refstatchain = SnGetRefstatChain.snGetRefstatChain(sn);
        for (int ind = 0; ind < I; ind++) {
            for (int c = 0; c < C; c++) {
                Matrix inchain = sn.inchain.get(c);
                int refstat = (int) refstatchain.get(c); // chain anchor station (sn.refstat is per CLASS, c is a chain)
                for (int r = 0; r < inchain.length(); r++) {
                    int rIdx = (int) inchain.get(r);
                    if (sn.nodetype.get(ind) != NodeType.Source) {
                        if (sn.nodetype.get(ind) == NodeType.Cache) {
                            CacheNodeParam np = (CacheNodeParam) sn.nodeparam.get(sn.nodes.get(ind));
                            boolean isHitClass = !np.hitclass.findNumber((double) rIdx).isEmpty();
                            boolean isMissClass = !np.missclass.findNumber((double) rIdx).isEmpty();
                            if (isHitClass || isMissClass) {
                                double totalTput = 0.0;
                                for (int s = 0; s < inchain.length(); s++) {
                                    int sIdx = (int) inchain.get(s);
                                    totalTput = totalTput + TN.get(refstat, sIdx);
                                }
                                // MATLAB tests only actualhitprob for availability
                                boolean haveActual = np.actualhitprob != null && !np.actualhitprob.isEmpty();
                                boolean haveANn = ANn != null && !ANn.isEmpty();
                                if (haveActual) {
                                    // see _kb/03-api-layer.md for rationale
                                    double acc = 0.0;
                                    boolean touched = false;
                                    for (int origClass = 0; origClass < np.hitclass.length(); origClass++) {
                                        boolean inChain = !inchain.findNumber((double) origClass).isEmpty();
                                        double arvTput;
                                        if (haveANn) {
                                            arvTput = ANn.get(ind, origClass);
                                        } else if (inChain) {
                                            arvTput = TN.get(refstat, origClass);
                                        } else {
                                            arvTput = 0.0; // read class outside this chain
                                        }
                                        if (np.hitclass.get(origClass) == rIdx
                                                && origClass < np.actualhitprob.length()
                                                && !Double.isNaN(np.actualhitprob.get(origClass))) {
                                            // Hit-class throughput is (true hit + delayed hit) *
                                            // class arrival; delayed is zero for plain caches.
                                            double dh = 0.0;
                                            if (np.actualdelayedhitprob != null
                                                    && origClass < np.actualdelayedhitprob.length()
                                                    && !Double.isNaN(np.actualdelayedhitprob.get(origClass))) {
                                                dh = np.actualdelayedhitprob.get(origClass);
                                            }
                                            acc += arvTput * (np.actualhitprob.get(origClass) + dh);
                                            touched = true;
                                        } else if (np.missclass.get(origClass) == rIdx
                                                && np.actualmissprob != null
                                                && origClass < np.actualmissprob.length()
                                                && !Double.isNaN(np.actualmissprob.get(origClass))) {
                                            acc += arvTput * np.actualmissprob.get(origClass);
                                            touched = true;
                                        }
                                    }
                                    if (touched) {
                                        TNn.set(ind, rIdx, acc);
                                    }
                                } else {
                                    // Fallback to nodevisits-based calculation
                                    double num = sn.nodevisits.get(c).get(ind, rIdx);
                                    double den = 0.0;
                                    for (int s = 0; s < inchain.length(); s++) {
                                        int sIdx = (int) inchain.get(s);
                                        den = den + sn.visits.get(c).get((int) sn.stationToStateful.get(refstat), sIdx);
                                    }
                                    if (den > 0) {
                                        TNn.set(ind, rIdx, num / den * totalTput);
                                    } else {
                                        TNn.set(ind, rIdx, 0);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Process non-station nodes using routing formula
        for (int ind = 0; ind < I; ind++) {
            int nodeToStation = (int) sn.nodeToStation.get(ind);
            if (nodeToStation >= 0) continue;

            for (int c = 0; c < C; c++) {
                Matrix inchain = sn.inchain.get(c);
                for (int r = 0; r < inchain.length(); r++) {
                    int rIdx = (int) inchain.get(r);
                    // MATLAB: anystateful = find(sn.visits{c}(:,r)) -> any nonzero visit
                    boolean anystateful = false;
                    Matrix visitsC = sn.visits.get(c);
                    for (int row = 0; row < visitsC.getNumRows(); row++) {
                        if (visitsC.get(row, rIdx) != 0.0) {
                            anystateful = true;
                            break;
                        }
                    }
                    if (anystateful) {
                        if (sn.nodetype.get(ind) != NodeType.Sink && sn.nodetype.get(ind) != NodeType.Join) {
                            for (int s = 0; s < inchain.length(); s++) {
                                int sIdx = (int) inchain.get(s);
                                for (int jnd = 0; jnd < I; jnd++) {
                                    if (sn.nodetype.get(ind) == NodeType.Cache) {
                                        if (ind != jnd) {
                                            TNn.set(ind, sIdx, TNn.get(ind, sIdx) + ANn.get(ind, rIdx) * sn.rtnodes.get(ind * R + rIdx, jnd * R + sIdx));
                                        }
                                    } else {
                                        TNn.set(ind, sIdx, TNn.get(ind, sIdx) + ANn.get(ind, rIdx) * sn.rtnodes.get(ind * R + rIdx, jnd * R + sIdx));
                                    }
                                }
                            }
                        } else if (sn.nodetype.get(ind) == NodeType.Join) {
                            for (int s = 0; s < inchain.length(); s++) {
                                int sIdx = (int) inchain.get(s);
                                for (int jnd = 0; jnd < I; jnd++) {
                                    TNn.set(ind, sIdx, TNn.get(ind, sIdx) + ANn.get(ind, rIdx) * sn.rtnodes.get((ind) * R + rIdx, (jnd) * R + sIdx));
                                }
                            }
                        }
                    }
                }
            }
        }
        return TNn;
    }
}
