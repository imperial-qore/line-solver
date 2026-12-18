/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.lang.nodes;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.constant.ServerType;
import jline.lang.constant.SchedStrategy;
import jline.lang.processes.Distribution;
import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;

import java.io.Serializable;

/**
 * A stochastic matching node with first-come-first-matched (FCFM) policy.
 *
 * <p>Jobs of different open classes are paired off. The node carries an
 * undirected compatibility graph G between classes, set with
 * {@link #setCompatibility}. On a class-r arrival:
 * <ul>
 *   <li>if jobs of some class s with G(r,s) = 1 are waiting, the OLDEST of
 *       them is matched with the arrival and both leave the node at once,
 *       each following the routing of its own class (usually to a Sink);</li>
 *   <li>otherwise the arrival joins the ordered buffer, or is dropped when the
 *       buffer already holds the capacity set with {@link #setCap}.</li>
 * </ul>
 * The waiting jobs therefore always form an independent set of G. A waiting
 * job may renege after a per-class patience time, set with
 * {@link #setPatience(JobClass, Distribution)} (ImpatienceType.RENEGING only).
 *
 * <p>This is the non-bipartite FCFM matching model of Comte (2022). Without
 * patience it has the order-independent product form solved exactly by
 * SolverNC (Qsys_match_fcfm). SolverCTMC and SolverSSA solve it with or
 * without patience (any phase-type law), on the ordered word of waiting
 * (class, patience phase) pairs; both require a finite capacity. A Matching
 * node has no service time: per-class setService is refused.
 *
 * <p>Average measures reported for the node: QLen is the mean number of
 * waiting class-r jobs, RespT is QLen over the accepted class-r arrival rate
 * (0 for a job matched on arrival), Tput is the rate at which class-r jobs
 * leave matched, and Util is 0 (no server).
 *
 * <p>Reference: Comte (2022). Stochastic non-bipartite matching models and
 * order-independent loss queues. Stochastic Models 38(1):1-36.
 */
public class Matching extends Queue implements Serializable {

    private static final long serialVersionUID = 1L;

    /** R x R 0/1 class compatibility graph (empty when none set). */
    private Matrix compatibility;

    public Matching(Network model, String name) {
        super(model, name, SchedStrategy.FCFM);
        this.compatibility = new Matrix(0, 0);
    }

    /**
     * Makes the two classes compatible (an undirected edge of the graph).
     */
    public void setCompatibility(JobClass a, JobClass b) {
        setCompatibility(a, b, true);
    }

    /**
     * Adds (value true) or removes (value false) the undirected edge between
     * the two classes.
     */
    public void setCompatibility(JobClass a, JobClass b, boolean value) {
        if (a == null || b == null) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "setCompatibility(class1, class2) requires two job classes.");
        }
        int i = this.model.getClasses().indexOf(a);
        int j = this.model.getClasses().indexOf(b);
        if (i < 0 || j < 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "setCompatibility(class1, class2): both classes must belong to the model of node " + getName() + ".");
        }
        if (i == j) {
            throw new LineInputException(ErrorId.input("Argument"), "A class cannot be compatible with itself.");
        }
        int m = this.compatibility.getNumRows();
        int n = Math.max(m, Math.max(i, j) + 1);
        Matrix G = new Matrix(n, n);
        for (int p = 0; p < m; p++) {
            for (int q = 0; q < m; q++) {
                G.set(p, q, this.compatibility.get(p, q));
            }
        }
        G.set(i, j, value ? 1 : 0);
        G.set(j, i, value ? 1 : 0);
        this.compatibility = G;
        invalidateStruct();
    }

    /**
     * Sets the whole graph from an R x R symmetric 0/1 matrix with a zero
     * diagonal, R the number of classes of the model, in class index order.
     */
    public void setCompatibility(Matrix G) {
        if (G == null) {
            throw new LineInputException(ErrorId.input("Argument"), "setCompatibility(G) requires a matrix.");
        }
        int n = G.getNumRows();
        if (G.getNumCols() != n) {
            throw new LineInputException(ErrorId.input("Argument"), "The compatibility matrix must be square.");
        }
        Matrix B = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                B.set(i, j, G.get(i, j) != 0 ? 1 : 0);
            }
        }
        for (int i = 0; i < n; i++) {
            if (B.get(i, i) != 0) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "A class cannot be compatible with itself (the diagonal of G must be zero).");
            }
            for (int j = 0; j < n; j++) {
                if (B.get(i, j) != B.get(j, i)) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "The compatibility graph is undirected: G must be symmetric.");
                }
            }
        }
        this.compatibility = B;
        invalidateStruct();
    }

    /** The compatibility graph as an R x R 0/1 matrix, R the classes of the model. */
    public Matrix getCompatibility() {
        return getCompatibility(this.model.getNumberOfClasses());
    }

    /** The compatibility graph as an R x R 0/1 matrix. */
    public Matrix getCompatibility(int R) {
        Matrix G = new Matrix(R, R);
        int m = this.compatibility.getNumRows();
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                if (this.compatibility.get(i, j) == 0) {
                    continue;
                }
                if (i >= R || j >= R) {
                    throw new LineInputException(ErrorId.input("Argument"), "The compatibility graph of node "
                            + getName() + " refers to classes the model does not have.");
                }
                G.set(i, j, 1);
            }
        }
        return G;
    }

    private LineInputException noService() {
        return new LineInputException(ErrorId.input("Argument"),
                "A Matching node has no service time; jobs leave when they are matched. "
                        + "Use setCompatibility and, optionally, setPatience.");
    }

    @Override
    public void setService(JobClass jobClass, Distribution distribution) {
        throw noService();
    }

    @Override
    public void setService(JobClass jobClass, Distribution distribution, double weight) {
        throw noService();
    }

    @Override
    public void setService(JobClass jobClass, Object distribution, double weight) {
        throw noService();
    }

    @Override
    public void setService(JobClass jobClass, ServerType serverType, Distribution distribution) {
        throw noService();
    }

    @Override
    public void setService(SerializableFunction<Matrix, Double> muFun) {
        throw noService();
    }

    /**
     * Installs the representative per-class rate Exp(lambda(N(r))) (or
     * Disabled) that Network.sanitize gives each class slot, so that the rate
     * and process tables stay consistent. Not a service time: no solver reads
     * it as one.
     */
    public void setRepresentativeService(JobClass jobClass, Distribution distribution) {
        super.setService(jobClass, distribution);
    }
}
