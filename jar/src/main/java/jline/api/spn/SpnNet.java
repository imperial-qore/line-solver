package jline.api.spn;

import java.util.ArrayList;
import java.util.List;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.NodeType;
import jline.lang.constant.TimingStrategy;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.nodes.Node;
import jline.lang.nodes.StatefulNode;
import jline.util.matrix.Matrix;

/**
 * The untimed Petri net shared by the structural and behavioural property
 * functions ({@link Spn_tinvariants}, {@link Spn_siphons}, {@link Spn_traps},
 * {@link Spn_structprops}, {@link Spn_reachgraph}, {@link Spn_reachprops},
 * {@link Spn_properties}); the port of the MATLAB reference's private helpers
 * spn_net, spn_initmarking, spn_farkas, spn_maxsiphon, spn_minsiphons and
 * spn_fireable.
 *
 * <p>Levels are the (place, class) pairs of {@link Spn_sinvariants},
 * place-major ({@code pp * R + k}); events are the (transition, mode) pairs in
 * node order. Per event, pre = max(0, enabling), post = max(0, firing) and the
 * inhibitor threshold is inhibiting (infinite: no arc).
 */
final class SpnNet {

    /** Node indices (0-based) of the places, in level order. */
    int[] places;
    int R;
    /** Number of levels. */
    int n;
    /** Number of events. */
    int E;
    /** Node index (0-based) and mode index (0-based) of each event. */
    int[] transitions;
    int[] modes;
    /** pre[l][e], post[l][e], C = post - pre. */
    long[][] pre;
    long[][] post;
    long[][] C;
    /** inh[l][e]: inhibitor threshold, infinite for no arc. */
    double[][] inh;
    boolean[] immediate;
    double[] prio;
    double[] weight;
    /** GSPN features the incidence matrix cannot see: inhibitor, immediate, priority. */
    List<String> ignored;

    private SpnNet() {}

    static SpnNet build(NetworkStruct sn, String caller) {
        List<Integer> pl = new ArrayList<Integer>();
        List<Integer> tr = new ArrayList<Integer>();
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == NodeType.Place) {
                pl.add(Integer.valueOf(i));
            } else if (sn.nodetype.get(i) == NodeType.Transition) {
                tr.add(Integer.valueOf(i));
            }
        }
        if (pl.isEmpty() || tr.isEmpty()) {
            throw new LineInputException(ErrorId.input("Model"),
                    caller + ": the model holds no Place or no Transition node");
        }
        SpnNet net = new SpnNet();
        net.R = sn.nclasses;
        for (int k = 0; k < net.R; k++) {
            double nj = sn.njobs.get(k);
            if (Double.isInfinite(nj) || Double.isNaN(nj)) {
                throw new LineUnsupportedException(ErrorId.unsupported("OpenClass"),
                        caller + ": class " + (k + 1) + " is open: its arrivals enter a place "
                        + "through a Source routing rather than a transition, so the incidence "
                        + "matrix does not describe the token game");
            }
        }
        int P = pl.size();
        int R = net.R;
        net.places = new int[P];
        for (int pp = 0; pp < P; pp++) {
            net.places[pp] = pl.get(pp).intValue();
        }
        net.n = P * R;
        List<Integer> evt = new ArrayList<Integer>();
        List<Integer> evm = new ArrayList<Integer>();
        List<long[]> pres = new ArrayList<long[]>();
        List<long[]> posts = new ArrayList<long[]>();
        List<double[]> inhs = new ArrayList<double[]>();
        List<Boolean> imm = new ArrayList<Boolean>();
        List<Double> pr = new ArrayList<Double>();
        List<Double> wt = new ArrayList<Double>();
        for (int t = 0; t < tr.size(); t++) {
            int ind = tr.get(t).intValue();
            Node node = sn.nodes.get(ind);
            NodeParam param = sn.nodeparam.get(node);
            if (!(param instanceof TransitionNodeParam)) {
                continue;
            }
            TransitionNodeParam tp = (TransitionNodeParam) param;
            for (int m = 0; m < tp.nmodes; m++) {
                long[] cpre = new long[net.n];
                long[] cpost = new long[net.n];
                double[] cinh = new double[net.n];
                for (int pp = 0; pp < P; pp++) {
                    for (int k = 0; k < R; k++) {
                        int l = pp * R + k;
                        int q = net.places[pp];
                        cpre[l] = asInteger(Math.max(0.0, get(tp.enabling, m, q, k, 0.0)),
                                "an enabling arc", caller);
                        cpost[l] = asInteger(Math.max(0.0, get(tp.firing, m, q, k, 0.0)),
                                "a firing arc", caller);
                        cinh[l] = get(tp.inhibiting, m, q, k, Double.POSITIVE_INFINITY);
                    }
                }
                boolean isimm = tp.timing != null && tp.timing.size() > m
                        && tp.timing.get(m) == TimingStrategy.IMMEDIATE;
                double p = 1.0;
                if (tp.firingprio != null && tp.firingprio.getNumElements() > m) {
                    p = tp.firingprio.get(m);
                }
                double w = 1.0;
                if (tp.fireweight != null && tp.fireweight.getNumElements() > m) {
                    w = tp.fireweight.get(m);
                }
                evt.add(Integer.valueOf(ind));
                evm.add(Integer.valueOf(m));
                pres.add(cpre);
                posts.add(cpost);
                inhs.add(cinh);
                imm.add(Boolean.valueOf(isimm));
                pr.add(Double.valueOf(p));
                wt.add(Double.valueOf(w));
            }
        }
        net.E = evt.size();
        if (net.E == 0) {
            throw new LineInputException(ErrorId.input("Model"), caller + ": the net has no firing mode");
        }
        net.transitions = new int[net.E];
        net.modes = new int[net.E];
        net.immediate = new boolean[net.E];
        net.prio = new double[net.E];
        net.weight = new double[net.E];
        net.pre = new long[net.n][net.E];
        net.post = new long[net.n][net.E];
        net.C = new long[net.n][net.E];
        net.inh = new double[net.n][net.E];
        for (int e = 0; e < net.E; e++) {
            net.transitions[e] = evt.get(e).intValue();
            net.modes[e] = evm.get(e).intValue();
            net.immediate[e] = imm.get(e).booleanValue();
            net.prio[e] = pr.get(e).doubleValue();
            net.weight[e] = wt.get(e).doubleValue();
            for (int l = 0; l < net.n; l++) {
                net.pre[l][e] = pres.get(e)[l];
                net.post[l][e] = posts.get(e)[l];
                net.C[l][e] = net.post[l][e] - net.pre[l][e];
                net.inh[l][e] = inhs.get(e)[l];
            }
        }
        net.ignored = new ArrayList<String>();
        boolean anyInh = false;
        boolean anyImm = false;
        boolean anyTimed = false;
        for (int e = 0; e < net.E; e++) {
            for (int l = 0; l < net.n; l++) {
                anyInh = anyInh || !Double.isInfinite(net.inh[l][e]);
            }
            anyImm = anyImm || net.immediate[e];
            anyTimed = anyTimed || !net.immediate[e];
        }
        if (anyInh) {
            net.ignored.add("inhibitor");
        }
        if (anyImm && anyTimed) {
            net.ignored.add("immediate");
        }
        boolean twoPrio = false;
        double firstPrio = Double.NaN;
        for (int e = 0; e < net.E; e++) {
            if (!net.immediate[e]) {
                continue;
            }
            if (Double.isNaN(firstPrio)) {
                firstPrio = net.prio[e];
            } else if (net.prio[e] != firstPrio) {
                twoPrio = true;
            }
        }
        if (twoPrio) {
            net.ignored.add("priority");
        }
        return net;
    }

    boolean monotone() {
        return ignored.isEmpty();
    }

    private static double get(List<Matrix> mats, int m, int node, int cls, double fill) {
        if (mats == null || mats.size() <= m || mats.get(m) == null) {
            return fill;
        }
        Matrix a = mats.get(m);
        if (node >= a.getNumRows() || cls >= a.getNumCols()) {
            return fill;
        }
        return a.get(node, cls);
    }

    private static long asInteger(double x, String what, String caller) {
        double r = Math.floor(x + 0.5);
        if (Math.abs(x - r) > 1e-9) {
            throw new LineInputException(ErrorId.input("Model"), caller + ": " + what
                    + " is not integral; a fractional arc multiplicity has no Petri-net meaning");
        }
        return (long) r;
    }

    /**
     * Initial tokens per level, by precedence: init when non-null, else the
     * marking declared on the Places when any level holds a token, else each
     * closed class's population at its reference station.
     */
    static long[] initMarking(NetworkStruct sn, SpnNet net, double[] init, String caller) {
        int n = net.n;
        int R = net.R;
        int P = net.places.length;
        long[] m0 = new long[n];
        if (init != null) {
            if (init.length != n) {
                throw new LineInputException(ErrorId.input("Argument"),
                        caller + ": init must hold one token count per place level");
            }
            for (int i = 0; i < n; i++) {
                m0[i] = asMarking(init[i], caller);
            }
            return m0;
        }
        boolean anyset = false;
        for (int pp = 0; pp < P; pp++) {
            Node node = sn.nodes.get(net.places[pp]);
            if (!(node instanceof StatefulNode)) {
                continue;
            }
            Matrix st = ((StatefulNode) node).getState();
            if (st == null || st.getNumElements() == 0) {
                continue;
            }
            for (int k = 0; k < R && k < st.getNumElements(); k++) {
                m0[pp * R + k] = asMarking(st.get(k), caller);
                anyset = anyset || m0[pp * R + k] > 0;
            }
        }
        if (anyset) {
            return m0;
        }
        m0 = new long[n];
        for (int k = 0; k < R; k++) {
            int ref = (int) sn.refstat.get(k);
            for (int pp = 0; pp < P; pp++) {
                if ((int) sn.nodeToStation.get(net.places[pp]) == ref) {
                    m0[pp * R + k] += asMarking(sn.njobs.get(k), caller);
                }
            }
        }
        return m0;
    }

    private static long asMarking(double x, String caller) {
        double r = Math.floor(x + 0.5);
        if (Math.abs(x - r) > 1e-9 || r < 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    caller + ": an initial marking must be a non-negative integer");
        }
        return (long) r;
    }

    private static long gcd(long a, long b) {
        a = a < 0 ? -a : a;
        b = b < 0 ? -b : b;
        while (b != 0) {
            long t = a % b;
            a = b;
            b = t;
        }
        return a;
    }

    /**
     * Minimal-support semi-positive integer x with x' A = 0 (one row per
     * vector, one column per row of A), by the Farkas algorithm of
     * {@link Spn_sinvariants}.
     */
    static long[][] farkas(long[][] A) {
        int nr = A.length;
        int nc = nr == 0 ? 0 : A[0].length;
        List<long[]> rows = new ArrayList<long[]>();
        for (int p = 0; p < nr; p++) {
            long[] row = new long[nc + nr];
            for (int c = 0; c < nc; c++) {
                row[c] = A[p][c];
            }
            row[nc + p] = 1;
            rows.add(row);
        }
        for (int c = 0; c < nc; c++) {
            List<long[]> next = new ArrayList<long[]>();
            for (int r = 0; r < rows.size(); r++) {
                if (rows.get(r)[c] == 0) {
                    next.add(rows.get(r));
                }
            }
            for (int a = 0; a < rows.size(); a++) {
                if (rows.get(a)[c] <= 0) {
                    continue;
                }
                for (int b = 0; b < rows.size(); b++) {
                    if (rows.get(b)[c] >= 0) {
                        continue;
                    }
                    long pa = rows.get(a)[c];
                    long nb = -rows.get(b)[c];
                    long d = gcd(pa, nb);
                    long fa = nb / d;
                    long fb = pa / d;
                    long[] combo = new long[nc + nr];
                    long gall = 0;
                    for (int k = 0; k < combo.length; k++) {
                        combo[k] = fa * rows.get(a)[k] + fb * rows.get(b)[k];
                        gall = gcd(gall, combo[k]);
                    }
                    if (gall > 1) {
                        for (int k = 0; k < combo.length; k++) {
                            combo[k] /= gall;
                        }
                    }
                    boolean nonzero = false;
                    for (int k = 0; k < nr; k++) {
                        nonzero = nonzero || combo[nc + k] != 0;
                    }
                    if (nonzero) {
                        next.add(combo);
                    }
                }
            }
            List<long[]> keep = new ArrayList<long[]>();
            for (int r = 0; r < next.size(); r++) {
                boolean dominated = false;
                for (int s = 0; s < next.size() && !dominated; s++) {
                    if (s == r) {
                        continue;
                    }
                    boolean subset = true;
                    boolean same = true;
                    for (int k = 0; k < nr; k++) {
                        boolean sk = next.get(s)[nc + k] != 0;
                        boolean rk = next.get(r)[nc + k] != 0;
                        if (sk && !rk) {
                            subset = false;
                        }
                        if (sk != rk) {
                            same = false;
                        }
                    }
                    if (subset && (!same || s < r)) {
                        dominated = true;
                    }
                }
                if (!dominated) {
                    keep.add(next.get(r));
                }
            }
            rows = keep;
        }
        List<long[]> out = new ArrayList<long[]>();
        for (int r = 0; r < rows.size(); r++) {
            boolean nonneg = true;
            for (int k = 0; k < nr; k++) {
                nonneg = nonneg && rows.get(r)[nc + k] >= 0;
            }
            if (!nonneg) {
                continue;
            }
            long[] y = new long[nr];
            for (int k = 0; k < nr; k++) {
                y[k] = rows.get(r)[nc + k];
            }
            out.add(y);
        }
        return out.toArray(new long[out.size()][]);
    }

    static long[][] transpose(long[][] A, int nr, int nc) {
        long[][] T = new long[nc][nr];
        for (int i = 0; i < nr; i++) {
            for (int j = 0; j < nc; j++) {
                T[j][i] = A[i][j];
            }
        }
        return T;
    }

    /**
     * The largest siphon inside the level set X; with pre and post swapped,
     * the largest trap.
     */
    static boolean[] maxSiphon(long[][] pre, long[][] post, boolean[] X0) {
        int n = X0.length;
        int E = n == 0 ? 0 : pre[0].length;
        boolean[] X = X0.clone();
        boolean changed = true;
        while (changed) {
            changed = false;
            boolean any = false;
            for (int l = 0; l < n; l++) {
                any = any || X[l];
            }
            if (!any) {
                return X;
            }
            boolean[] free = new boolean[E];
            for (int e = 0; e < E; e++) {
                free[e] = true;
                for (int l = 0; l < n && free[e]; l++) {
                    if (X[l] && pre[l][e] > 0) {
                        free[e] = false;
                    }
                }
            }
            boolean[] drop = new boolean[n];
            for (int l = 0; l < n; l++) {
                if (!X[l]) {
                    continue;
                }
                for (int e = 0; e < E; e++) {
                    if (free[e] && post[l][e] > 0) {
                        drop[l] = true;
                        break;
                    }
                }
            }
            for (int l = 0; l < n; l++) {
                if (drop[l]) {
                    X[l] = false;
                    changed = true;
                }
            }
        }
        return X;
    }

    private static boolean isMinimal(long[][] pre, long[][] post, boolean[] S) {
        for (int p = 0; p < S.length; p++) {
            if (!S[p]) {
                continue;
            }
            boolean[] X = S.clone();
            X[p] = false;
            boolean[] Y = maxSiphon(pre, post, X);
            for (int l = 0; l < Y.length; l++) {
                if (Y[l]) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * All minimal siphons (minimal traps with pre and post swapped), sorted
     * by size and then lexicographically by level indices.
     */
    static boolean[][] minSiphons(long[][] pre, long[][] post, int n) {
        List<boolean[]> found = new ArrayList<boolean[]>();
        List<boolean[]> stackI = new ArrayList<boolean[]>();
        List<boolean[]> stackO = new ArrayList<boolean[]>();
        stackI.add(new boolean[n]);
        stackO.add(new boolean[n]);
        while (!stackI.isEmpty()) {
            boolean[] I = stackI.remove(stackI.size() - 1);
            boolean[] O = stackO.remove(stackO.size() - 1);
            boolean[] notO = new boolean[n];
            for (int l = 0; l < n; l++) {
                notO[l] = !O[l];
            }
            boolean[] S = maxSiphon(pre, post, notO);
            boolean empty = true;
            boolean missesI = false;
            for (int l = 0; l < n; l++) {
                empty = empty && !S[l];
                missesI = missesI || (I[l] && !S[l]);
            }
            if (empty || missesI) {
                continue;
            }
            boolean cut = false;
            for (int f = 0; f < found.size() && !cut; f++) {
                boolean inside = true;
                for (int l = 0; l < n; l++) {
                    if (found.get(f)[l] && !I[l]) {
                        inside = false;
                        break;
                    }
                }
                cut = inside;
            }
            if (cut) {
                continue;
            }
            if (isMinimal(pre, post, S)) {
                found.add(S);
                continue;
            }
            int q = -1;
            for (int l = 0; l < n; l++) {
                if (S[l] && !I[l]) {
                    q = l;
                    break;
                }
            }
            if (q < 0) {
                continue;
            }
            boolean[] Oq = O.clone();
            Oq[q] = true;
            boolean[] Iq = I.clone();
            Iq[q] = true;
            stackI.add(Iq);
            stackO.add(O);
            stackI.add(I);
            stackO.add(Oq);
        }
        boolean[][] out = found.toArray(new boolean[found.size()][]);
        java.util.Arrays.sort(out, new java.util.Comparator<boolean[]>() {
            @Override
            public int compare(boolean[] a, boolean[] b) {
                int ca = 0;
                int cb = 0;
                for (int l = 0; l < a.length; l++) {
                    ca += a[l] ? 1 : 0;
                    cb += b[l] ? 1 : 0;
                }
                if (ca != cb) {
                    return ca < cb ? -1 : 1;
                }
                int ia = 0;
                int ib = 0;
                while (true) {
                    while (ia < a.length && !a[ia]) {
                        ia++;
                    }
                    while (ib < b.length && !b[ib]) {
                        ib++;
                    }
                    if (ia >= a.length || ib >= b.length) {
                        return 0;
                    }
                    if (ia != ib) {
                        return ia < ib ? -1 : 1;
                    }
                    ia++;
                    ib++;
                }
            }
        });
        return out;
    }

    /**
     * The events that may fire in marking m under the GSPN rules: enabled
     * (pre satisfied, no inhibitor threshold reached); if an enabled event is
     * IMMEDIATE, only the enabled immediate events of the highest firing
     * priority, otherwise every enabled event.
     */
    boolean[] fireable(long[] m) {
        boolean[] en = enabled(m);
        boolean anyImm = false;
        double best = Double.NEGATIVE_INFINITY;
        for (int e = 0; e < E; e++) {
            if (en[e] && immediate[e]) {
                anyImm = true;
                best = Math.max(best, prio[e]);
            }
        }
        if (!anyImm) {
            return en;
        }
        boolean[] f = new boolean[E];
        for (int e = 0; e < E; e++) {
            f[e] = en[e] && immediate[e] && prio[e] == best;
        }
        return f;
    }

    boolean[] enabled(long[] m) {
        boolean[] en = new boolean[E];
        for (int e = 0; e < E; e++) {
            boolean ok = true;
            for (int l = 0; l < n && ok; l++) {
                if (m[l] < pre[l][e] || (double) m[l] >= inh[l][e]) {
                    ok = false;
                }
            }
            en[e] = ok;
        }
        return en;
    }

    static double[] toDouble(long[] v) {
        double[] d = new double[v.length];
        for (int i = 0; i < v.length; i++) {
            d[i] = (double) v[i];
        }
        return d;
    }
}
