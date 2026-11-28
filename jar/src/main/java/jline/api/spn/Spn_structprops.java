package jline.api.spn;

import java.util.ArrayList;
import java.util.List;

import org.apache.commons.math3.optim.PointValuePair;
import org.apache.commons.math3.optim.linear.LinearConstraint;
import org.apache.commons.math3.optim.linear.LinearConstraintSet;
import org.apache.commons.math3.optim.linear.LinearObjectiveFunction;
import org.apache.commons.math3.optim.linear.NonNegativeConstraint;
import org.apache.commons.math3.optim.linear.Relationship;
import org.apache.commons.math3.optim.linear.SimplexSolver;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
import jline.lang.NetworkStruct;

/**
 * Structural properties of a stochastic Petri net decided from its incidence
 * matrix C = Post - Pre by linear programming, and its net-class membership.
 *
 * <p>Each LP property is decided per coordinate with ONE linear program,
 * max sum(t) s.t. 0 &lt;= t &lt;= 1, t &lt;= z, z &gt;= 0 in the cone, whose
 * optimum is unique with t = 1 exactly on the coordinates some cone vector
 * covers; the property holds when all are covered:
 * <ul>
 * <li>bounded: y &gt; 0, y'C &lt;= 0 (boundedlevels: y(p) &gt; 0)</li>
 * <li>conservative: y &gt; 0, y'C = 0 (conservedlevels)</li>
 * <li>consistent: x &gt; 0, C x = 0 (consistentevents)</li>
 * <li>repetitive: x &gt; 0, C x &gt;= 0 (repetitiveevents)</li>
 * </ul>
 * Net classes (each requires an ordinary net): state machine, marked graph,
 * free choice, extended free choice, asymmetric choice.
 *
 * <p>Everything here is STRUCTURAL: inhibitor arcs, firing priorities and the
 * precedence of immediate events are ignored; {@code ignored} lists those the
 * net carries. Structural boundedness still implies boundedness of the GSPN.
 *
 * <p>References: T. Murata, Proc. IEEE 77(4) (1989), Secs. II-C and VII; M.
 * Silva, E. Teruel, J.M. Colom, LNCS 1491 (1998) 309-373.
 */
public class Spn_structprops {

    private Spn_structprops() {}

    /** The structural verdicts. */
    public static class SpnStructProps {
        public int[] places;
        public int[] transitions;
        public int[] modes;
        public boolean bounded;
        public boolean[] boundedlevels;
        public boolean conservative;
        public boolean[] conservedlevels;
        public boolean consistent;
        public boolean[] consistentevents;
        public boolean repetitive;
        public boolean[] repetitiveevents;
        public boolean ordinary;
        public boolean statemachine;
        public boolean markedgraph;
        public boolean freechoice;
        public boolean efc;
        public boolean asymmetric;
        /** GSPN features present and ignored: inhibitor, immediate, priority. */
        public List<String> ignored;
    }

    /**
     * Structural properties of a net.
     *
     * @param sn a NetworkStruct of a closed model holding Places and Transitions
     * @return the structural verdicts
     */
    public static SpnStructProps spn_structprops(NetworkStruct sn) {
        SpnNet net = SpnNet.build(sn, "spn_structprops");
        int n = net.n;
        int E = net.E;
        long[][] Ct = SpnNet.transpose(net.C, n, E);
        long[][] negC = new long[n][E];
        for (int l = 0; l < n; l++) {
            for (int e = 0; e < E; e++) {
                negC[l][e] = -net.C[l][e];
            }
        }
        SpnStructProps sp = new SpnStructProps();
        sp.places = net.places.clone();
        sp.transitions = net.transitions.clone();
        sp.modes = net.modes.clone();
        sp.boundedlevels = cover(Ct, true);
        sp.conservedlevels = cover(Ct, false);
        sp.consistentevents = cover(net.C, false);
        sp.repetitiveevents = cover(negC, true);
        sp.bounded = all(sp.boundedlevels);
        sp.conservative = all(sp.conservedlevels);
        sp.consistent = all(sp.consistentevents);
        sp.repetitive = all(sp.repetitiveevents);

        boolean ord = true;
        int[] nin = new int[E];
        int[] nout = new int[E];
        int[] npre = new int[n];
        int[] npost = new int[n];
        for (int l = 0; l < n; l++) {
            for (int e = 0; e < E; e++) {
                if (net.pre[l][e] > 0) {
                    ord = ord && net.pre[l][e] == 1;
                    nin[e]++;
                    npost[l]++;
                }
                if (net.post[l][e] > 0) {
                    ord = ord && net.post[l][e] == 1;
                    nout[e]++;
                    npre[l]++;
                }
            }
        }
        sp.ordinary = ord;
        boolean sm = ord;
        for (int e = 0; e < E; e++) {
            sm = sm && nin[e] == 1 && nout[e] == 1;
        }
        boolean mg = ord;
        for (int l = 0; l < n; l++) {
            mg = mg && npre[l] == 1 && npost[l] == 1;
        }
        sp.statemachine = sm;
        sp.markedgraph = mg;
        boolean fc = ord;
        boolean efc = ord;
        boolean ac = ord;
        for (int p = 0; p < n; p++) {
            if (npost[p] > 1) {
                for (int e = 0; e < E; e++) {
                    if (net.pre[p][e] > 0 && nin[e] != 1) {
                        fc = false;
                    }
                }
            }
            for (int q = 0; q < n; q++) {
                boolean meet = false;
                boolean aNotB = false;
                boolean bNotA = false;
                for (int e = 0; e < E; e++) {
                    boolean a = net.pre[p][e] > 0;
                    boolean b = net.pre[q][e] > 0;
                    meet = meet || (a && b);
                    aNotB = aNotB || (a && !b);
                    bNotA = bNotA || (b && !a);
                }
                if (meet) {
                    if (aNotB || bNotA) {
                        efc = false;
                    }
                    if (aNotB && bNotA) {
                        ac = false;
                    }
                }
            }
        }
        sp.freechoice = fc;
        sp.efc = efc;
        sp.asymmetric = ac;
        sp.ignored = new ArrayList<String>(net.ignored);
        return sp;
    }

    private static boolean all(boolean[] v) {
        for (boolean b : v) {
            if (!b) {
                return false;
            }
        }
        return true;
    }

    /**
     * Coordinates z(j) that some z &gt;= 0 with A z &lt;= 0 (le) or A z = 0
     * makes positive: max sum t, t &lt;= z, 0 &lt;= t &lt;= 1.
     */
    private static boolean[] cover(long[][] A, boolean le) {
        int m = A.length;
        int N = m == 0 ? 0 : A[0].length;
        int nv = 2 * N;
        List<LinearConstraint> rows = new ArrayList<LinearConstraint>();
        for (int i = 0; i < m; i++) {
            double[] c = new double[nv];
            for (int j = 0; j < N; j++) {
                c[j] = (double) A[i][j];
            }
            rows.add(new LinearConstraint(c, le ? Relationship.LEQ : Relationship.EQ, 0.0));
        }
        for (int j = 0; j < N; j++) {
            double[] c = new double[nv];
            c[N + j] = 1.0;
            c[j] = -1.0;
            rows.add(new LinearConstraint(c, Relationship.LEQ, 0.0));
            double[] u = new double[nv];
            u[N + j] = 1.0;
            rows.add(new LinearConstraint(u, Relationship.LEQ, 1.0));
        }
        double[] f = new double[nv];
        for (int j = 0; j < N; j++) {
            f[N + j] = 1.0;
        }
        PointValuePair sol;
        try {
            sol = new SimplexSolver().optimize(new LinearObjectiveFunction(f, 0.0),
                    new LinearConstraintSet(rows), new NonNegativeConstraint(true),
                    GoalType.MAXIMIZE);
        } catch (RuntimeException ex) {
            sol = null;
        }
        if (sol == null || sol.getPoint() == null) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"),
                    "spn_structprops: the covering linear program returned no solution, although "
                    + "z = 0 is feasible");
        }
        double[] x = sol.getPoint();
        boolean[] cov = new boolean[N];
        for (int j = 0; j < N; j++) {
            cov[j] = x[N + j] > 0.5;
        }
        return cov;
    }
}
