package jline.api.spn;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Function;

import jline.api.mam.Qbd_R;
import jline.api.mam.Qbd_R_logred;
import jline.io.ErrorId;
import jline.util.matrix.Matrix;

import static jline.io.InputOutput.line_error;

/**
 * Infinite-state stochastic Petri nets (iSPN) by the matrix-geometric method.
 *
 * <p>A net whose single unbounded place P0 is the level of a quasi-birth-death
 * process (B. R. Haverkort, "Performance of Computer Communication Systems: A
 * Model-Based Approach", Wiley, 1998, ch. 17; B. R. Haverkort, A. Ost, PNPM
 * 1997). The iSPN requirements are checked: every firing moves P0 by at most
 * one token, every other place is bounded, and above a threshold level K the
 * levels repeat with level-independent rates. Vanishing markings of immediate
 * transitions are eliminated, R solves A0 + R A1 + R^2 A2 = 0 by logarithmic
 * reduction (Latouche, Ramaswami 1993), the boundary levels 0..K solve
 * x B = 0 with the R A2 correction and the normalisation x_K (I-R)^-1 1, and
 * every measure is in closed form through sums of powers of R, with no
 * truncation of the level.</p>
 *
 * <p>Indices are 0-based: P0 is the row of the unbounded place in PRE/POST.
 * MATLAB twin: {@code spn_ispn.m} (1-based P0). Python twin:
 * {@code api/spn/ispn.py}.</p>
 */
public final class Spn_ispn {

    private static final String CALLER = "spn_ispn";

    private Spn_ispn() {}

    /** Options of {@link #spn_ispn}. */
    public static class Options {
        /** levels explored above the structural threshold (at least 3) */
        public int extra = 3;
        /** largest explored window before the net is refused */
        public int maxlevel = 200;
        /** largest number of markings explored */
        public int maxstates = 200000;
        /** tolerance of the block-repetition and affinity tests */
        public double tol = 1e-9;
        /** largest level of the reported distribution of P0 */
        public double distmax = 1e5;
        /** reward functions of the marking, affine in the level above K */
        public List<Function<double[], Double>> rewards = new ArrayList<Function<double[], Double>>();
        /** "logred" or "successive" */
        public String qbdmethod = "logred";
    }

    /** Result of {@link #spn_ispn}; fields as in the MATLAB help. */
    public static class Result {
        public int K;
        public int L;
        public double[][] A0, A1, A2, R, B;
        /** stationary vectors of the boundary levels 0..K */
        public List<double[]> x = new ArrayList<double[]>();
        /** markings (P x n) of the boundary levels 0..K */
        public List<double[][]> levelmarkings = new ArrayList<double[][]>();
        /** mean up and down drift above K */
        public double[] drift;
        public double spR;
        public double[] meanmarking;
        public double varlevel;
        public double[] leveldist;
        public double leveltail;
        /** marginal distribution of every place (P0: leveldist) */
        public List<double[]> marginal = new ArrayList<double[]>();
        public double[] tput;
        public double[] reward;
        public int ntangible;
        public int nvanishing;
    }

    // ------------------------------------------------------------------ net
    private static final class Net {
        double[][] pre, post, inh;
        double[] rate, srv;
        boolean[] imm;
        int p0, P, T;
        int[] other;
    }

    private static final class Walk {
        List<double[]> S = new ArrayList<double[]>();
        List<int[]> arcs = new ArrayList<int[]>();      // {src (1-based), dst (0 = escape), trn}
        List<Double> val = new ArrayList<Double>();
        List<Boolean> isvan = new ArrayList<Boolean>();
    }

    private static final class Elim {
        double[][] Q;          // nT x nT generator of the tangible markings
        double[][] S;          // P x nT markings
        int[][] levidx;        // tangible indices by level 0..Ktop+1
        double[][] trate;      // nT x T firing rates
        int nvan;
    }

    public static Result spn_ispn(double[][] pre, double[][] post, double[][] inh, double[] rate,
                                  boolean[] imm, double[] srv, double[] m0, int p0) {
        return spn_ispn(pre, post, inh, rate, imm, srv, m0, p0, new Options());
    }

    /**
     * Steady state of an infinite-state SPN.
     *
     * @param pre  P x T input multiplicities
     * @param post P x T output multiplicities
     * @param inh  P x T inhibitor thresholds (t disabled when m(p) &gt;= inh), Inf for none; null: none
     * @param rate length-T timed rate, or the weight of an immediate transition
     * @param imm  length-T, true for an immediate transition; null: all timed
     * @param srv  length-T servers (Inf allowed); null: all 1. A transition with no input fires at rate(t)
     * @param m0   length-P initial marking
     * @param p0   0-based index of the unbounded place
     * @param opt  options
     */
    public static Result spn_ispn(double[][] pre, double[][] post, double[][] inh, double[] rate,
                                  boolean[] imm, double[] srv, double[] m0, int p0, Options opt) {
        if (opt == null) opt = new Options();
        if (opt.extra < 3) err("input", "Argument", "OPTIONS.extra must be at least 3");
        int P = pre.length;
        int T = P > 0 ? pre[0].length : 0;
        if (post.length != P || (P > 0 && post[0].length != T)) {
            err("input", "Argument", "PRE and POST must both be P x T");
        }
        if (inh == null || inh.length == 0) {
            inh = new double[P][T];
            for (double[] r : inh) Arrays.fill(r, Double.POSITIVE_INFINITY);
        }
        if (imm == null || imm.length == 0) imm = new boolean[T];
        if (srv == null || srv.length == 0) {
            srv = new double[T];
            Arrays.fill(srv, 1.0);
        }
        if (inh.length != P || (P > 0 && inh[0].length != T) || rate.length != T || imm.length != T
                || srv.length != T || m0.length != P) {
            err("input", "Argument", "INH must be P x T, RATE, IMM and SRV of length T and M0 of length P");
        }
        for (int p = 0; p < P; p++) {
            if (m0[p] < 0 || m0[p] != Math.rint(m0[p])) {
                err("input", "Argument", "arc multiplicities and the initial marking must be non-negative integers");
            }
            for (int t = 0; t < T; t++) {
                if (pre[p][t] < 0 || post[p][t] < 0 || pre[p][t] != Math.rint(pre[p][t])
                        || post[p][t] != Math.rint(post[p][t])) {
                    err("input", "Argument", "arc multiplicities and the initial marking must be non-negative integers");
                }
            }
        }
        for (int t = 0; t < T; t++) {
            if (rate[t] < 0 || srv[t] < 1) {
                err("input", "Argument", "arc multiplicities, the initial marking and the rates must be non-negative, servers >= 1");
            }
        }
        if (p0 < 0 || p0 >= P) err("input", "Argument", "P0 must be the index of a place");

        for (int t = 0; t < T; t++) {
            double d = post[p0][t] - pre[p0][t];
            if (Math.abs(d) > 1) {
                err("unsupported", "Structure", String.format("iSPN requirement 2 violated: transition %d changes "
                        + "the unbounded place %d by %d tokens, but a firing may move the level by at most one",
                        t, p0, (int) d));
            }
        }
        int[] other = new int[P - 1];
        for (int p = 0, q = 0; p < P; p++) if (p != p0) other[q++] = p;

        int Kstr = 0;
        boolean[] infdeg = new boolean[T];
        for (int t = 0; t < T; t++) {
            if (pre[p0][t] > 0) {
                Kstr = Math.max(Kstr, (int) pre[p0][t]);
                if (!Double.isInfinite(srv[t])) {
                    Kstr = Math.max(Kstr, (int) (pre[p0][t] * srv[t]));
                } else {
                    boolean anyOther = false;
                    for (int p : other) anyOther |= pre[p][t] > 0;
                    if (anyOther) {
                        infdeg[t] = true;
                    } else {
                        err("unsupported", "Structure", String.format("iSPN requirement 3 violated: transition %d "
                                + "is infinite-server and consumes only from the unbounded place %d, so its rate "
                                + "grows with the level and never becomes level independent", t, p0));
                    }
                }
            }
            if (!Double.isInfinite(inh[p0][t])) Kstr = Math.max(Kstr, (int) inh[p0][t]);
        }

        Net net = new Net();
        net.pre = pre; net.post = post; net.inh = inh; net.rate = rate; net.imm = imm; net.srv = srv;
        net.p0 = p0; net.P = P; net.T = T; net.other = other;

        int Kneed = Kstr;
        int Ktop = Kneed + opt.extra;
        Elim E;
        int K;
        while (true) {
            if (Ktop > opt.maxlevel) {
                err("unsupported", "Structure", String.format("iSPN requirement 1/3 violated: the levels of place %d "
                        + "do not become identical (same phase markings and level-independent rates) up to level %d; "
                        + "either another place is unbounded or the rates depend on the level. Raise OPTIONS.maxlevel "
                        + "if the threshold is higher", p0, opt.maxlevel));
            }
            Walk W = explore(net, m0, Ktop + 2, opt);
            for (int t = 0; t < T; t++) {
                if (!infdeg[t]) continue;
                double mx = 0;
                for (double[] m : W.S) {
                    double dg = Double.POSITIVE_INFINITY;
                    for (int p : other) if (pre[p][t] > 0) dg = Math.min(dg, Math.floor(m[p] / pre[p][t]));
                    mx = Math.max(mx, dg);
                }
                Kneed = Math.max(Kneed, (int) (pre[p0][t] * mx));
            }
            if (Ktop < Kneed + opt.extra) {
                Ktop = Kneed + opt.extra;
                continue;
            }
            E = eliminate(W, net, Ktop);
            K = findK(E, Ktop, opt, p0);
            if (K >= 0) break;
            Ktop = 2 * Ktop + 1;
        }

        int[][] lv = E.levidx;
        double[][] Qt = E.Q;
        double[][] A0 = sub(Qt, lv[K], lv[K + 1]);
        double[][] A1 = sub(Qt, lv[K + 1], lv[K + 1]);
        double[][] A2 = sub(Qt, lv[K + 1], lv[K]);
        int nL = lv[K].length;
        if (allZero(A0)) {
            err("unsupported", "Structure", String.format("place %d is bounded: no transition raises its marking "
                    + "above level %d. The net has a finite state space; solve it with SolverCTMC", p0, K));
        }
        if (allZero(A2)) {
            err("numerical", "Instability", String.format("the iSPN is unstable: no transition lowers the marking "
                    + "of place %d above level %d, so it grows without bound", p0, K));
        }

        // drift (Haverkort (17.7))
        double[][] Aa = new double[nL][nL];
        for (int i = 0; i < nL; i++) for (int j = 0; j < nL; j++) Aa[i][j] = A0[i][j] + A1[i][j] + A2[i][j];
        for (int i = 0; i < nL; i++) Aa[i][nL - 1] = 1.0;
        double[] eLast = new double[nL];
        eLast[nL - 1] = 1.0;
        double[] piA = solveLeft(Aa, eLast);
        double up = dot(piA, rowSums(A0));
        double down = dot(piA, rowSums(A2));
        if (!(up < down * (1 - 1e-12))) {
            err("numerical", "Instability", String.format("the iSPN is unstable: the mean drift of place %d above "
                    + "level %d is up %.6g >= down %.6g (Haverkort (17.7)); no steady state exists", p0, K, up, down));
        }

        Matrix Rmat;
        String qm = opt.qbdmethod == null ? "logred" : opt.qbdmethod.toLowerCase();
        if (qm.equals("logred")) {
            Rmat = Qbd_R_logred.qbd_R_logred(new Matrix(A2), new Matrix(A1), new Matrix(A0), 100000);
        } else if (qm.equals("successive")) {
            Rmat = Qbd_R.qbd_R(new Matrix(A2), new Matrix(A1), new Matrix(A0));
        } else {
            err("input", "Argument", "unknown OPTIONS.qbdmethod '" + opt.qbdmethod + "'; use 'logred' or 'successive'");
            return null;
        }
        double[][] Rm = toArray(Rmat, nL, nL);
        double spR = 0;
        for (org.apache.commons.math3.complex.Complex c : new Matrix(Rm).eig()) spR = Math.max(spR, c.abs());
        if (!(spR < 1)) {
            err("numerical", "Instability", String.format("the iSPN is unstable: the spectral radius of R is %.6g >= 1", spR));
        }
        double[][] I = eye(nL);
        double[][] Ni = inv(minus(I, Rm));

        // boundary
        int nb = 0;
        for (int i = 0; i <= K; i++) nb += lv[i].length;
        int[] bidx = new int[nb];
        for (int i = 0, o = 0; i <= K; i++) for (int j : lv[i]) bidx[o++] = j;
        double[][] B = sub(Qt, bidx, bidx);
        double[][] Bm = copy(B);
        double[][] RA2 = mult(Rm, A2);
        for (int i = 0; i < nL; i++) for (int j = 0; j < nL; j++) Bm[nb - nL + i][nb - nL + j] += RA2[i][j];
        double[] NiOne = rowSums(Ni);
        for (int i = 0; i < nb; i++) Bm[i][nb - 1] = 1.0;
        for (int i = 0; i < nL; i++) Bm[nb - nL + i][nb - 1] = NiOne[i];
        double[] rhs = new double[nb];
        rhs[nb - 1] = 1.0;
        double[] xb = solveLeft(Bm, rhs);
        for (int i = 0; i < nb; i++) if (Math.abs(xb[i]) < 1e-300) xb[i] = 0.0;
        Result res = new Result();
        for (int i = 0, o = 0; i <= K; i++) {
            res.x.add(Arrays.copyOfRange(xb, o, o + lv[i].length));
            o += lv[i].length;
        }
        double[] xK = res.x.get(K);
        double[][] RN = mult(Rm, Ni);
        double[] c1 = vecMult(xK, RN);
        double[] c2 = vecMult(xK, mult(mult(Rm, Rm), mult(Ni, Ni)));

        double[][] S = E.S;
        int nT = S[0].length;
        double[] mm = new double[P];
        for (int p = 0; p < P; p++) mm[p] = expect(S[p], "marking of place " + p, res.x, lv, K, Ktop, c1, c2, opt.tol);
        double EL2 = 0;
        for (int i = 0; i <= K; i++) EL2 += (double) i * i * sum(res.x.get(i));
        double[][] N2 = mult(Ni, Ni);
        double[][] N3 = mult(N2, Ni);
        double[][] term = plus(plus(scale(RN, (double) K * K), scale(mult(Rm, N2), 2.0 * K)),
                mult(mult(Rm, plus(I, Rm)), N3));
        EL2 += dot(xK, rowSums(term));
        res.varlevel = Math.max(EL2 - mm[p0] * mm[p0], 0.0);

        List<Double> dist = new ArrayList<Double>();
        double tail = 1.0;
        for (int i = 0; i <= K; i++) {
            dist.add(sum(res.x.get(i)));
            tail -= dist.get(i);
        }
        double[] v = vecMult(xK, Rm);
        int lvl = K;
        while (lvl < opt.distmax && tail > 1e-12) {
            lvl++;
            double s = sum(v);
            dist.add(s);
            tail -= s;
            v = vecMult(v, Rm);
        }
        while (!Double.isInfinite(opt.distmax) && dist.size() > (int) opt.distmax + 1) dist.remove(dist.size() - 1);
        res.leveldist = new double[dist.size()];
        double ds = 0;
        for (int i = 0; i < dist.size(); i++) {
            res.leveldist[i] = dist.get(i);
            ds += dist.get(i);
        }
        res.leveltail = Math.max(1.0 - ds, 0.0);

        for (int p = 0; p < P; p++) {
            if (p == p0) {
                res.marginal.add(res.leveldist);
                continue;
            }
            int nmax = 0;
            for (int s = 0; s < nT; s++) nmax = Math.max(nmax, (int) S[p][s]);
            double[] mg = new double[nmax + 1];
            for (int n = 0; n <= nmax; n++) {
                double[] ind = new double[nT];
                for (int s = 0; s < nT; s++) ind[s] = S[p][s] == n ? 1.0 : 0.0;
                mg[n] = expect(ind, "marginal of place " + p, res.x, lv, K, Ktop, c1, c2, opt.tol);
            }
            res.marginal.add(mg);
        }

        res.tput = new double[T];
        for (int t = 0; t < T; t++) {
            double[] col = new double[nT];
            for (int s = 0; s < nT; s++) col[s] = E.trate[s][t];
            res.tput[t] = expect(col, "firing rate of transition " + t, res.x, lv, K, Ktop, c1, c2, opt.tol);
        }

        res.reward = new double[opt.rewards.size()];
        for (int j = 0; j < opt.rewards.size(); j++) {
            double[] rv = new double[nT];
            for (int s = 0; s < nT; s++) {
                double[] m = new double[P];
                for (int p = 0; p < P; p++) m[p] = S[p][s];
                rv[s] = opt.rewards.get(j).apply(m);
            }
            res.reward[j] = expect(rv, "reward " + j, res.x, lv, K, Ktop, c1, c2, opt.tol);
        }

        res.K = K;
        res.L = nL;
        res.A0 = A0; res.A1 = A1; res.A2 = A2; res.R = Rm; res.B = B;
        for (int i = 0; i <= K; i++) {
            double[][] lm = new double[P][lv[i].length];
            for (int p = 0; p < P; p++) for (int j = 0; j < lv[i].length; j++) lm[p][j] = S[p][lv[i][j]];
            res.levelmarkings.add(lm);
        }
        res.drift = new double[]{up, down};
        res.spR = spR;
        res.meanmarking = mm;
        res.ntangible = nT;
        res.nvanishing = E.nvan;
        return res;
    }

    // ------------------------------------------------------------------ helpers
    private static void err(String cat, String kind, String msg) {
        line_error(ErrorId.of(cat, kind), CALLER, msg);
    }

    private static double[] enabledWeights(Net net, double[] m, boolean[] en) {
        double[] w = new double[net.T];
        for (int t = 0; t < net.T; t++) {
            boolean ok = true;
            for (int p = 0; p < net.P && ok; p++) {
                if (m[p] < net.pre[p][t] || m[p] >= net.inh[p][t]) ok = false;
            }
            if (!ok) continue;
            double dg = Double.POSITIVE_INFINITY;
            for (int p = 0; p < net.P; p++) if (net.pre[p][t] > 0) dg = Math.min(dg, Math.floor(m[p] / net.pre[p][t]));
            if (Double.isInfinite(dg)) dg = 1;
            en[t] = true;
            w[t] = net.rate[t] * Math.min(dg, net.srv[t]);
        }
        return w;
    }

    private static String key(double[] m) {
        StringBuilder sb = new StringBuilder();
        for (double v : m) sb.append((long) v).append(',');
        return sb.toString();
    }

    private static Walk explore(Net net, double[] m0, int cap, Options opt) {
        Walk W = new Walk();
        Map<String, Integer> keys = new HashMap<String, Integer>();
        if (m0[net.p0] > cap) err("input", "Argument", "the initial marking of P0 exceeds the explored window");
        lookup(W, keys, m0.clone(), net, cap, opt);
        int head = 0;
        while (head < W.S.size()) {
            double[] m = W.S.get(head);
            head++;
            boolean[] en = new boolean[net.T];
            double[] w = enabledWeights(net, m, en);
            boolean v = false;
            for (int t = 0; t < net.T; t++) v |= en[t] && net.imm[t];
            W.isvan.add(v);
            List<Integer> fire = new ArrayList<Integer>();
            double tot = 0;
            for (int t = 0; t < net.T; t++) {
                if (en[t] && (net.imm[t] == v) && w[t] > 0) {
                    fire.add(t);
                    tot += w[t];
                }
            }
            if (v) {
                if (tot <= 0) err("input", "Argument", "an enabled immediate transition has zero weight");
                for (int t = 0; t < net.T; t++) w[t] /= tot;
            }
            for (int t : fire) {
                double[] mn = new double[net.P];
                for (int p = 0; p < net.P; p++) mn[p] = m[p] - net.pre[p][t] + net.post[p][t];
                int id = mn[net.p0] > cap ? 0 : lookup(W, keys, mn, net, cap, opt);
                W.arcs.add(new int[]{head, id, t});
                W.val.add(w[t]);
            }
        }
        return W;
    }

    private static int lookup(Walk W, Map<String, Integer> keys, double[] m, Net net, int cap, Options opt) {
        String k = key(m);
        Integer id = keys.get(k);
        if (id != null) return id;
        if (W.S.size() + 1 > opt.maxstates) {
            err("unsupported", "Structure", String.format("iSPN requirement 1 violated: more than %d markings below "
                    + "level %d; a place other than %d appears unbounded. Raise OPTIONS.maxstates if the net is just "
                    + "large", opt.maxstates, cap, net.p0));
        }
        W.S.add(m);
        keys.put(k, W.S.size());
        return W.S.size();
    }

    private static Elim eliminate(Walk W, Net net, int Ktop) {
        int n = W.S.size();
        int p0 = net.p0;
        List<Integer> tgl = new ArrayList<Integer>();
        List<Integer> vnl = new ArrayList<Integer>();
        for (int i = 0; i < n; i++) {
            if (W.isvan.get(i)) vnl.add(i); else tgl.add(i);
        }
        final List<double[]> SS = W.S;
        final int[] other = net.other;
        final int fp0 = p0;
        tgl.sort((a, b) -> {
            int c = Double.compare(SS.get(a)[fp0], SS.get(b)[fp0]);
            if (c != 0) return c;
            for (int p : other) {
                c = Double.compare(SS.get(a)[p], SS.get(b)[p]);
                if (c != 0) return c;
            }
            return 0;
        });
        int nT = tgl.size(), nV = vnl.size();
        int[] mapT = new int[n], mapV = new int[n];
        for (int i = 0; i < nT; i++) mapT[tgl.get(i)] = i;
        for (int i = 0; i < nV; i++) mapV[vnl.get(i)] = i;
        int esc = nT, T = net.T;
        double[][] QTT = new double[nT][nT + 1];
        double[][] QTV = new double[nT][nV];
        double[][] PVT = new double[nV][nT + 1];
        double[][] PVV = new double[nV][nV];
        double[][] trate = new double[nT][T];
        double[][] Fimm = new double[nV][T];
        for (int a = 0; a < W.arcs.size(); a++) {
            int[] arc = W.arcs.get(a);
            int s0 = arc[0] - 1, d = arc[1], t = arc[2];
            double v = W.val.get(a);
            if (!W.isvan.get(s0)) {
                int i = mapT[s0];
                trate[i][t] += v;
                if (d == 0) QTT[i][esc] += v;
                else if (W.isvan.get(d - 1)) QTV[i][mapV[d - 1]] += v;
                else QTT[i][mapT[d - 1]] += v;
            } else {
                int i = mapV[s0];
                Fimm[i][t] += v;
                if (d == 0) PVT[i][esc] += v;
                else if (W.isvan.get(d - 1)) PVV[i][mapV[d - 1]] += v;
                else PVT[i][mapT[d - 1]] += v;
            }
        }
        double[][] Q;
        if (nV > 0) {
            double[][] IP = minus(eye(nV), PVV);
            if (cond1(IP) > 1e14) {
                err("unsupported", "Structure", "the immediate transitions contain a loop of vanishing markings "
                        + "that is never left (a timeless trap)");
            }
            double[][] IPinv = inv(IP);
            Q = plus(QTT, mult(QTV, mult(IPinv, PVT)));
            trate = plus(trate, mult(QTV, mult(IPinv, Fimm)));
        } else {
            Q = QTT;
        }
        double[] levT = new double[nT + 1];
        for (int i = 0; i < nT; i++) levT[i] = W.S.get(tgl.get(i))[p0];
        levT[nT] = Ktop + 3;
        for (int a = 0; a < nT; a++) {
            for (int b = 0; b <= nT; b++) {
                if (Math.abs(Q[a][b]) > 1e-14 && Math.abs(levT[b] - levT[a]) > 1 && levT[a] <= Ktop) {
                    err("unsupported", "Structure", String.format("iSPN requirement 2 violated: a timed firing "
                            + "followed by immediate firings moves the unbounded place from level %d to level %d, "
                            + "but a level may change by at most one", (int) levT[a], (int) levT[b]));
                }
            }
        }
        double[][] G = new double[nT][nT];
        for (int i = 0; i < nT; i++) {
            double rs = 0;
            for (int j = 0; j <= nT; j++) if (j != i) rs += Q[i][j];
            for (int j = 0; j < nT; j++) if (j != i) G[i][j] = Q[i][j];
            G[i][i] = -rs;
        }
        Elim E = new Elim();
        E.Q = G;
        E.S = new double[net.P][nT];
        for (int p = 0; p < net.P; p++) for (int i = 0; i < nT; i++) E.S[p][i] = W.S.get(tgl.get(i))[p];
        E.levidx = new int[Ktop + 2][];
        for (int k = 0; k < Ktop + 2; k++) {
            List<Integer> l = new ArrayList<Integer>();
            for (int i = 0; i < nT; i++) if (levT[i] == k) l.add(i);
            E.levidx[k] = new int[l.size()];
            for (int i = 0; i < l.size(); i++) E.levidx[k][i] = l.get(i);
        }
        E.trate = trate;
        E.nvan = nV;
        return E;
    }

    private static int findK(Elim E, int Ktop, Options opt, int p0) {
        int[][] lv = E.levidx;
        double[][] S = E.S;
        for (int c = 0; c < Ktop - 2; c++) {
            int[] ref = lv[c];
            if (ref.length == 0) continue;
            boolean ok = true;
            for (int k = c + 1; k < Ktop + 2 && ok; k++) {
                if (lv[k].length != ref.length) {
                    ok = false;
                    break;
                }
                for (int p = 0; p < S.length && ok; p++) {
                    if (p == p0) continue;
                    for (int j = 0; j < ref.length; j++) {
                        if (S[p][lv[k][j]] != S[p][ref[j]]) {
                            ok = false;
                            break;
                        }
                    }
                }
            }
            if (!ok) continue;
            double[][] F0 = sub(E.Q, lv[c], lv[c + 1]);
            double[][] L1 = sub(E.Q, lv[c + 1], lv[c + 1]);
            double[][] D1 = sub(E.Q, lv[c + 1], lv[c]);
            double sc = Math.max(1.0, Math.max(maxAbs(F0), Math.max(maxAbs(L1), maxAbs(D1))));
            for (int k = c + 1; k <= Ktop && ok; k++) {
                if (maxAbsDiff(sub(E.Q, lv[k], lv[k + 1]), F0) > opt.tol * sc
                        || maxAbsDiff(sub(E.Q, lv[k], lv[k]), L1) > opt.tol * sc
                        || maxAbsDiff(sub(E.Q, lv[k], lv[k - 1]), D1) > opt.tol * sc) {
                    ok = false;
                }
            }
            if (ok) return c;
        }
        return -1;
    }

    private static double expect(double[] r, String what, List<double[]> x, int[][] lv, int K, int Ktop,
                                 double[] c1, double[] c2, double tol) {
        double y = 0;
        for (int i = 0; i <= K; i++) {
            double[] xi = x.get(i);
            for (int j = 0; j < xi.length; j++) y += xi[j] * r[lv[i][j]];
        }
        int n = lv[K + 1].length;
        double[] a = new double[n], b = new double[n];
        for (int j = 0; j < n; j++) {
            a[j] = r[lv[K + 1][j]];
            b[j] = r[lv[K + 2][j]] - a[j];
        }
        double sc = Math.max(1.0, Math.max(maxAbs(a), maxAbs(b)));
        for (int j = 3; j <= Ktop - K; j++) {
            for (int i = 0; i < n; i++) {
                if (Math.abs(r[lv[K + j][i]] - a[i] - (j - 1) * b[i]) > tol * sc * j) {
                    err("input", "Argument", String.format("the %s is not affine in the level above K = %d, so it "
                            + "has no closed form", what, K));
                }
            }
        }
        return y + dot(c1, a) + dot(c2, b);
    }

    // ------------------------------------------------------------------ dense algebra
    private static double[][] sub(double[][] A, int[] r, int[] c) {
        double[][] B = new double[r.length][c.length];
        for (int i = 0; i < r.length; i++) for (int j = 0; j < c.length; j++) B[i][j] = A[r[i]][c[j]];
        return B;
    }

    private static boolean allZero(double[][] A) {
        for (double[] r : A) for (double v : r) if (v != 0) return false;
        return true;
    }

    private static double maxAbs(double[][] A) {
        double m = 0;
        for (double[] r : A) m = Math.max(m, maxAbs(r));
        return m;
    }

    private static double maxAbs(double[] a) {
        double m = 0;
        for (double v : a) m = Math.max(m, Math.abs(v));
        return m;
    }

    private static double maxAbsDiff(double[][] A, double[][] B) {
        double m = 0;
        for (int i = 0; i < A.length; i++) for (int j = 0; j < A[i].length; j++) m = Math.max(m, Math.abs(A[i][j] - B[i][j]));
        return m;
    }

    private static double[][] eye(int n) {
        double[][] I = new double[n][n];
        for (int i = 0; i < n; i++) I[i][i] = 1.0;
        return I;
    }

    private static double[][] copy(double[][] A) {
        double[][] B = new double[A.length][];
        for (int i = 0; i < A.length; i++) B[i] = A[i].clone();
        return B;
    }

    private static double[][] plus(double[][] A, double[][] B) {
        double[][] C = copy(A);
        for (int i = 0; i < A.length; i++) for (int j = 0; j < A[i].length; j++) C[i][j] += B[i][j];
        return C;
    }

    private static double[][] minus(double[][] A, double[][] B) {
        double[][] C = copy(A);
        for (int i = 0; i < A.length; i++) for (int j = 0; j < A[i].length; j++) C[i][j] -= B[i][j];
        return C;
    }

    private static double[][] scale(double[][] A, double s) {
        double[][] C = copy(A);
        for (double[] r : C) for (int j = 0; j < r.length; j++) r[j] *= s;
        return C;
    }

    private static double[][] mult(double[][] A, double[][] B) {
        int n = A.length, m = B.length, p = m > 0 ? B[0].length : 0;
        double[][] C = new double[n][p];
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < m; k++) {
                double a = A[i][k];
                if (a == 0) continue;
                for (int j = 0; j < p; j++) C[i][j] += a * B[k][j];
            }
        }
        return C;
    }

    private static double[] vecMult(double[] x, double[][] A) {
        int p = A.length > 0 ? A[0].length : 0;
        double[] y = new double[p];
        for (int k = 0; k < x.length; k++) for (int j = 0; j < p; j++) y[j] += x[k] * A[k][j];
        return y;
    }

    private static double[] rowSums(double[][] A) {
        double[] s = new double[A.length];
        for (int i = 0; i < A.length; i++) s[i] = sum(A[i]);
        return s;
    }

    private static double sum(double[] a) {
        double s = 0;
        for (double v : a) s += v;
        return s;
    }

    private static double dot(double[] a, double[] b) {
        double s = 0;
        for (int i = 0; i < a.length; i++) s += a[i] * b[i];
        return s;
    }

    private static double[][] toArray(Matrix M, int n, int m) {
        double[][] A = new double[n][m];
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) A[i][j] = M.get(i, j);
        return A;
    }

    /** LU with partial pivoting: returns the factors in place and the permutation. */
    private static int[] lu(double[][] A) {
        int n = A.length;
        int[] piv = new int[n];
        for (int i = 0; i < n; i++) piv[i] = i;
        for (int k = 0; k < n; k++) {
            int p = k;
            for (int i = k + 1; i < n; i++) if (Math.abs(A[i][k]) > Math.abs(A[p][k])) p = i;
            if (p != k) {
                double[] tmp = A[p]; A[p] = A[k]; A[k] = tmp;
                int ti = piv[p]; piv[p] = piv[k]; piv[k] = ti;
            }
            double d = A[k][k];
            if (d == 0) continue;
            for (int i = k + 1; i < n; i++) {
                double f = A[i][k] / d;
                A[i][k] = f;
                if (f == 0) continue;
                for (int j = k + 1; j < n; j++) A[i][j] -= f * A[k][j];
            }
        }
        return piv;
    }

    /** Solves A X = B (B is n x m). */
    private static double[][] solve(double[][] A0, double[][] B) {
        int n = A0.length, m = B.length > 0 ? B[0].length : 0;
        double[][] A = copy(A0);
        int[] piv = lu(A);
        double[][] X = new double[n][m];
        for (int c = 0; c < m; c++) {
            double[] y = new double[n];
            for (int i = 0; i < n; i++) {
                double s = B[piv[i]][c];
                for (int j = 0; j < i; j++) s -= A[i][j] * y[j];
                y[i] = s;
            }
            for (int i = n - 1; i >= 0; i--) {
                double s = y[i];
                for (int j = i + 1; j < n; j++) s -= A[i][j] * X[j][c];
                X[i][c] = s / A[i][i];
            }
        }
        return X;
    }

    private static double[][] inv(double[][] A) {
        return solve(A, eye(A.length));
    }

    /** Solves x A = b for the row vector x. */
    private static double[] solveLeft(double[][] A, double[] b) {
        int n = A.length;
        double[][] At = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) At[j][i] = A[i][j];
        double[][] bb = new double[n][1];
        for (int i = 0; i < n; i++) bb[i][0] = b[i];
        double[][] x = solve(At, bb);
        double[] y = new double[n];
        for (int i = 0; i < n; i++) y[i] = x[i][0];
        return y;
    }

    private static double norm1(double[][] A) {
        double m = 0;
        int n = A.length;
        for (int j = 0; j < (n > 0 ? A[0].length : 0); j++) {
            double s = 0;
            for (int i = 0; i < n; i++) s += Math.abs(A[i][j]);
            m = Math.max(m, s);
        }
        return m;
    }

    private static double cond1(double[][] A) {
        double[][] Ai = inv(A);
        for (double[] r : Ai) for (double v : r) if (!Double.isFinite(v)) return Double.POSITIVE_INFINITY;
        return norm1(A) * norm1(Ai);
    }

    // ------------------------------------------------------------------ S-invariant coverage

    /**
     * Places covered by a non-negative S-invariant (P-semiflow) y' C = 0, by
     * Farkas' algorithm on [C | I] keeping minimal supports. The uncovered
     * places are the candidates for the unbounded place of an iSPN.
     *
     * @param C P x T incidence matrix POST - PRE
     */
    public static boolean[] spn_ispn_covered(double[][] C) {
        int P = C.length;
        int T = P > 0 ? C[0].length : 0;
        List<double[]> D = new ArrayList<double[]>();
        for (int p = 0; p < P; p++) {
            double[] row = new double[T + P];
            System.arraycopy(C[p], 0, row, 0, T);
            row[T + p] = 1.0;
            D.add(row);
        }
        for (int t = 0; t < T; t++) {
            List<double[]> nd = new ArrayList<double[]>();
            List<double[]> pos = new ArrayList<double[]>();
            List<double[]> neg = new ArrayList<double[]>();
            for (double[] r : D) {
                if (Math.abs(r[t]) < 1e-12) nd.add(r);
                else if (r[t] > 0) pos.add(r);
                else neg.add(r);
            }
            for (double[] a : pos) {
                for (double[] b : neg) {
                    double[] row = new double[T + P];
                    long g = 0;
                    for (int j = 0; j < T + P; j++) {
                        row[j] = -b[t] * a[j] + a[t] * b[j];
                        long rv = Math.abs(Math.round(row[j]));
                        if (rv != 0) g = gcd(g, rv);
                    }
                    if (g > 1) for (int j = 0; j < T + P; j++) row[j] /= g;
                    nd.add(row);
                }
            }
            D = minimal(nd, T, P);
        }
        boolean[] covered = new boolean[P];
        for (double[] r : D) for (int p = 0; p < P; p++) if (r[T + p] > 1e-12) covered[p] = true;
        return covered;
    }

    private static long gcd(long a, long b) {
        while (b != 0) {
            long t = a % b;
            a = b;
            b = t;
        }
        return a;
    }

    private static List<double[]> minimal(List<double[]> D, int T, int P) {
        int n = D.size();
        if (n <= 1) return D;
        boolean[][] supp = new boolean[n][P];
        for (int i = 0; i < n; i++) for (int p = 0; p < P; p++) supp[i][p] = D.get(i)[T + p] > 1e-12;
        boolean[] drop = new boolean[n];
        for (int i = 0; i < n; i++) {
            if (drop[i]) continue;
            for (int j = 0; j < n; j++) {
                if (i == j || drop[j]) continue;
                boolean le = true, lt = false;
                for (int p = 0; p < P; p++) {
                    if (supp[j][p] && !supp[i][p]) le = false;
                    if (!supp[j][p] && supp[i][p]) lt = true;
                }
                if (le && (lt || j < i)) {
                    drop[i] = true;
                    break;
                }
            }
        }
        List<double[]> out = new ArrayList<double[]>();
        for (int i = 0; i < n; i++) if (!drop[i]) out.add(D.get(i));
        return out;
    }
}
