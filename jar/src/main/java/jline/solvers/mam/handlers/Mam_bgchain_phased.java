/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mam.handlers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.api.mam.Map_pie;
import jline.api.mam.Map_scale;
import jline.api.mc.Ctmc_makeinfgen;
import jline.api.mc.Ctmc_solve;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * The background chain of {@link Mam_bgchain_ctmc} with a SERVICE-PHASE AXIS at
 * the FCFS stations where some background class is served under a law of order
 * above one. Twin of MATLAB {@code mam_bgchain_ctmc_phased.m},
 * {@code mam_bgchain_phased.m}, {@code mam_bgchain_classph.m} and
 * {@code mam_bgchain_phasecount.m}.
 *
 * <p>The mean-only chain is exact at an INF or PS station and under any
 * discipline when the law IS exponential; at a FCFS station with Erlang-3
 * service it returned the exponential answer to every digit. The state here is
 * the population vector plus, at each phased station, the counts of its
 * min(e,c) jobs in service over the (class, phase) pairs. A job in phase p moves
 * to q at rate f*T(p,q) and completes at f*t(p), with f = held/min(e,c) and held
 * = cshare(i,e) the servers its closed jobs hold; on a completion with jobs
 * waiting the next job is drawn in RANDOM ORDER among the waiting ones and starts
 * in phase p' with probability alpha(p'); an arrival finding a free server starts
 * service the same way. With one closed class this is exact under FCFS. A
 * completion routed back to its own station leaves and re-enters.</p>
 */
public final class Mam_bgchain_phased {

    private static final String MFILENAME = "mam_bgchain_ctmc_phased";

    private Mam_bgchain_phased() {
    }

    /** Service law of one background class at one station, as a phase-type. */
    public static final class ClassPh {
        /** Initial vector, length P. */
        public double[] alpha;
        /** Subgenerator, P x P. */
        public double[][] T;
        /** True when some component law is of order above one. */
        public boolean nonexp;
    }

    /**
     * Service law of a background class at station i: the mixture of its chains'
     * class laws weighted by the visit shares alpha(i,k), each scaled to its mean
     * S(i,k), the member chains mixed by their flow share Xclosed*Vchain(i,.) when
     * the class aggregates several of them. Its mean is STb(i,b). Null when the
     * class is not served at i. Twin of {@code mam_bgchain_classph.m}.
     */
    public static ClassPh classPh(NetworkStruct sn, int i, List<Integer> mem, Matrix alpha, Matrix S,
                                  double[] Xclosed, Matrix Vchain) {
        int nmem = mem.size();
        if (nmem == 0) return null;
        double[] flows = new double[nmem];
        double ftot = 0;
        for (int oi = 0; oi < nmem; oi++) {
            int o = mem.get(oi).intValue();
            flows[oi] = (nmem > 1) ? Xclosed[o] * Vchain.get(i, o) : 1.0;
            ftot += flows[oi];
        }
        if (ftot <= 0) {
            Arrays.fill(flows, 1.0);
            ftot = nmem;
        }
        List<double[]> pies = new ArrayList<double[]>();
        List<Matrix> gens = new ArrayList<Matrix>();
        boolean nonexp = false;
        int ntot = 0;
        for (int oi = 0; oi < nmem; oi++) {
            Matrix inchain = sn.inchain.get(mem.get(oi));
            double atot = 0;
            for (int t = 0; t < inchain.length(); t++) {
                double a = alpha.get(i, (int) inchain.get(t));
                if (a > 0) atot += a;
            }
            if (atot <= 0) continue;
            for (int t = 0; t < inchain.length(); t++) {
                int k = (int) inchain.get(t);
                double a = alpha.get(i, k);
                double sk = S.get(i, k);
                if (a <= 0 || sk <= 0) continue;
                Map<JobClass, MatrixCell> procI = sn.proc.get(sn.stations.get(i));
                MatrixCell phk = (procI == null) ? null : procI.get(sn.jobclasses.get(k));
                MatrixCell scaled;
                if (phk == null || phk.get(0) == null || phk.get(0).hasNaN()) {
                    Matrix d0 = new Matrix(1, 1);
                    Matrix d1 = new Matrix(1, 1);
                    d0.set(0, 0, -1.0 / sk);
                    d1.set(0, 0, 1.0 / sk);
                    scaled = new MatrixCell(2);
                    scaled.set(0, d0);
                    scaled.set(1, d1);
                } else {
                    scaled = Map_scale.map_scale(phk, sk);
                }
                Matrix d0 = scaled.get(0);
                int n = d0.getNumRows();
                if (n > 1) nonexp = true;
                Matrix pie = Map_pie.map_pie(scaled);
                double wgt = (flows[oi] / ftot) * (a / atot);
                double[] pv = new double[n];
                for (int p = 0; p < n; p++) pv[p] = wgt * pie.get(0, p);
                pies.add(pv);
                gens.add(d0);
                ntot += n;
            }
        }
        if (gens.isEmpty()) return null;
        ClassPh ph = new ClassPh();
        ph.alpha = new double[ntot];
        ph.T = new double[ntot][ntot];
        int pos = 0;
        double asum = 0;
        for (int g = 0; g < gens.size(); g++) {
            Matrix d0 = gens.get(g);
            double[] pv = pies.get(g);
            int n = d0.getNumRows();
            for (int p = 0; p < n; p++) {
                ph.alpha[pos + p] = pv[p];
                asum += pv[p];
                for (int q = 0; q < n; q++) ph.T[pos + p][pos + q] = d0.get(p, q);
            }
            pos += n;
        }
        if (asum > 0) {
            for (int p = 0; p < ntot; p++) ph.alpha[p] /= asum;
        }
        ph.nonexp = nonexp;
        return ph;
    }

    /**
     * Support stations at which the chain carries the service phase: FCFS, or HOL
     * or FCFSPRPRIO, which bgchain admits only with a single priority level, where
     * they ARE FCFS, with some background class holding jobs there served under a
     * law with a component of order above one. Twin of {@code mam_bgchain_phased.m}.
     */
    public static int[] phasedStations(SchedStrategy[] sched, ClassPh[][] phb, boolean[][] supp, int[] Nb) {
        List<Integer> out = new ArrayList<Integer>();
        if (phb == null) return new int[0];
        for (int i = 0; i < sched.length; i++) {
            if (sched[i] != SchedStrategy.FCFS && sched[i] != SchedStrategy.HOL
                    && sched[i] != SchedStrategy.FCFSPRPRIO) {
                continue;
            }
            for (int b = 0; b < Nb.length; b++) {
                boolean on = (supp == null) || supp[i][b];
                if (Nb[b] > 0 && on && phb[b][i] != null && phb[b][i].nonexp) {
                    out.add(Integer.valueOf(i));
                    break;
                }
            }
        }
        int[] res = new int[out.size()];
        for (int t = 0; t < res.length; t++) res[t] = out.get(t).intValue();
        return res;
    }

    /**
     * Number of states of the phase-augmented chain without building it. Twin of
     * {@code mam_bgchain_phasecount.m}.
     *
     * @param nph nph[i][b], phases of class b at station i (read at phased i only)
     */
    public static double phaseCount(int[] Nb, boolean[][] supp, int[] phs, int[][] nph, double[] nservers) {
        int B = Nb.length;
        int Mc = supp.length;
        int[] mfree = new int[B];
        for (int b = 0; b < B; b++) {
            for (int i = 0; i < Mc; i++) {
                if (supp[i][b] && indexOf(phs, i) < 0) mfree[b]++;
            }
        }
        int[] rem = new int[B];
        for (int b = 0; b < B; b++) rem[b] = Nb[b];
        return countRec(0, rem, supp, phs, nph, nservers, mfree);
    }

    private static double countRec(int idx, int[] rem, boolean[][] supp, int[] phs, int[][] nph,
                                   double[] nservers, int[] mfree) {
        int B = rem.length;
        if (idx == phs.length) {
            double tot = 1;
            for (int b = 0; b < B; b++) {
                tot *= spread(rem[b], mfree[b]);
                if (tot == 0) return 0;
            }
            return tot;
        }
        int i0 = phs[idx];
        int[] ub = new int[B];
        for (int b = 0; b < B; b++) ub[b] = supp[i0][b] ? rem[b] : 0;
        int[] nv = new int[B];
        int[] rem2 = new int[B];
        double tot = 0;
        while (true) {
            double f = insvc(nv, (int) Math.round(nservers[i0]), nph[i0]);
            if (f > 0) {
                for (int b = 0; b < B; b++) rem2[b] = rem[b] - nv[b];
                tot += f * countRec(idx + 1, rem2.clone(), supp, phs, nph, nservers, mfree);
            }
            int b = 0;
            while (b < B && nv[b] == ub[b]) {
                nv[b] = 0;
                b++;
            }
            if (b >= B) break;
            nv[b]++;
        }
        return tot;
    }

    private static double spread(int r, int m) {
        if (m == 0) return (r == 0) ? 1.0 : 0.0;
        return binomial(r + m - 1, m - 1);
    }

    private static double insvc(int[] nv, int c, int[] P) {
        int s = 0;
        for (int b = 0; b < nv.length; b++) s += nv[b];
        s = Math.min(s, c);
        return insvcRec(0, s, nv, P);
    }

    private static double insvcRec(int b, int left, int[] nv, int[] P) {
        if (b == nv.length) return (left == 0) ? 1.0 : 0.0;
        double tot = 0;
        for (int sb = 0; sb <= Math.min(nv[b], left); sb++) {
            double ways = (P[b] > 0) ? binomial(sb + P[b] - 1, P[b] - 1) : (sb == 0 ? 1.0 : 0.0);
            if (ways > 0) tot += ways * insvcRec(b + 1, left - sb, nv, P);
        }
        return tot;
    }

    private static double binomial(int n, int k) {
        if (k < 0 || k > n) return 0.0;
        int kk = Math.min(k, n - k);
        double acc = 1.0;
        for (int i = 1; i <= kk; i++) acc = acc * (n - kk + i) / i;
        return Math.rint(acc);
    }

    private static int indexOf(int[] arr, int v) {
        for (int t = 0; t < arr.length; t++) {
            if (arr[t] == v) return t;
        }
        return -1;
    }

    /**
     * Builds and solves the phase-augmented background chain. Same arguments as
     * {@link Mam_bgchain_ctmc#mam_bgchain_ctmc} plus the class laws {@code phb[b][i]}
     * and the phased stations {@code phs}; same result layout.
     */
    public static Mam_bgchain_ctmc.Result ctmcPhased(int[] Nb, double[][] STb, List<Matrix> Pb,
                                                     SchedStrategy[] sched, double[] nservers,
                                                     double[][] cshare, boolean[][] suppIn,
                                                     int bgstatesMax, ClassPh[][] phb, int[] phs) {
        final int Mc = STb.length;
        final int B = Nb.length;
        boolean[][] supp = suppIn;
        if (supp == null) {
            supp = new boolean[Mc][B];
            for (int i = 0; i < Mc; i++) Arrays.fill(supp[i], true);
        }
        boolean[] isph = new boolean[Mc];
        for (int t = 0; t < phs.length; t++) isph[phs[t]] = true;

        double[][] mu = new double[Mc][B];
        for (int b = 0; b < B; b++) {
            for (int i = 0; i < Mc; i++) {
                if (STb[i][b] > 0 && Double.isFinite(STb[i][b])) mu[i][b] = 1.0 / STb[i][b];
            }
        }
        double[][][] pa = new double[Mc][B][];
        double[][][][] pT = new double[Mc][B][][];
        double[][][] pt = new double[Mc][B][];
        int[][] nph = new int[Mc][B];
        int[][] off = new int[Mc][B];
        int[] nphs = new int[Mc];
        int[] cint = new int[Mc];
        for (int t = 0; t < phs.length; t++) {
            int i = phs[t];
            int o = 0;
            for (int b = 0; b < B; b++) {
                if (phb[b][i] != null) {
                    pa[i][b] = phb[b][i].alpha;
                    pT[i][b] = phb[b][i].T;
                } else {
                    pa[i][b] = new double[]{1.0};
                    pT[i][b] = new double[][]{{mu[i][b] > 0 ? -mu[i][b] : -1.0}};
                }
                int n = pa[i][b].length;
                pt[i][b] = new double[n];
                for (int p = 0; p < n; p++) {
                    double rs = 0;
                    for (int q = 0; q < n; q++) rs += pT[i][b][p][q];
                    pt[i][b][p] = -rs;
                }
                nph[i][b] = n;
                off[i][b] = o;
                o += n;
            }
            nphs[i] = o;
            cint[i] = (int) Math.round(nservers[i]);
        }

        double nbound = phaseCount(Nb, supp, phs, nph, nservers);
        if (nbound > bgstatesMax) {
            InputOutput.line_error(ErrorId.numerical("StateSpace"), MFILENAME, "The background chain of this model has "
                    + (long) nbound + " states, above the limit of " + bgstatesMax + ". The chain enumerates the "
                    + "closed-class population vector over the " + Mc + " stations the closed classes visit, together "
                    + "with the service phases of the jobs in service at its FCFS stations, and it "
                    + "carries " + B + " classes. Lower options.config.bgaggr to aggregate more of the closed chains "
                    + "into fewer classes, raise options.config.bgstates_max to solve it anyway, or reduce the closed "
                    + "populations or the order of the service processes.");
        }

        // State vector: population n(i,b) at b*Mc+i, then the in-service vector of
        // each phased station in the order of phs.
        int[] insOff = new int[Mc];
        int L = Mc * B;
        for (int t = 0; t < phs.length; t++) {
            insOff[phs[t]] = L;
            L += nphs[phs[t]];
        }
        final int Lf = L;

        int[] v0 = new int[Lf];
        for (int b = 0; b < B; b++) {
            int first = 0;
            for (int i = 0; i < Mc; i++) {
                if (supp[i][b]) {
                    first = i;
                    break;
                }
            }
            v0[b * Mc + first] = Nb[b];
        }
        for (int t = 0; t < phs.length; t++) {
            int i = phs[t];
            int e = 0;
            for (int b = 0; b < B; b++) e += v0[b * Mc + i];
            int free = Math.min(e, cint[i]);
            for (int b = 0; b < B; b++) {
                int take = Math.min(free, v0[b * Mc + i]);
                if (take > 0) {
                    int p0 = 0;
                    while (p0 < pa[i][b].length - 1 && pa[i][b][p0] <= 0) p0++;
                    v0[insOff[i] + off[i][b] + p0] += take;
                    free -= take;
                }
            }
        }

        List<int[]> states = new ArrayList<int[]>();
        Map<String, Integer> index = new HashMap<String, Integer>();
        states.add(v0);
        index.put(Arrays.toString(v0), Integer.valueOf(0));
        List<int[]> rowsIJ = new ArrayList<int[]>();
        List<Double> rowsV = new ArrayList<Double>();
        List<double[][]> tputs = new ArrayList<double[][]>();
        List<double[]> caps = new ArrayList<double[]>();
        List<double[][]> ushares = new ArrayList<double[][]>();

        int h = 0;
        while (h < states.size()) {
            int[] v = states.get(h);
            List<int[]> dest = new ArrayList<int[]>();
            List<Double> drate = new ArrayList<Double>();
            double[][] tp = new double[Mc][B];
            double[] cb = new double[Mc];
            double[][] us = new double[Mc][B];
            for (int i = 0; i < Mc; i++) {
                int e = 0;
                for (int b = 0; b < B; b++) e += v[b * Mc + i];
                if (e == 0) continue;
                double held;
                if (sched[i] == SchedStrategy.INF) {
                    held = e;
                } else {
                    held = cshare[i][Math.min(e, cshare[i].length - 1)];
                }
                if (held <= 0) continue;
                cb[i] = held;
                if (!isph[i]) {
                    for (int b = 0; b < B; b++) {
                        int nib = v[b * Mc + i];
                        if (nib == 0 || mu[i][b] == 0) continue;
                        double r = held * ((double) nib / e) * mu[i][b];
                        tp[i][b] = r;
                        us[i][b] = (double) nib / e;
                        Matrix P = Pb.get(b);
                        for (int j = 0; j < Mc; j++) {
                            if (j == i || P.get(i, j) <= 0) continue;
                            int[] v2 = v.clone();
                            v2[b * Mc + i]--;
                            arrive(v2, j, b, r * P.get(i, j), dest, drate, isph, cint, pa, insOff, off, Mc, B);
                        }
                    }
                    continue;
                }
                int nsv = Math.min(e, cint[i]);
                double f = held / nsv;
                for (int b = 0; b < B; b++) {
                    int base = insOff[i] + off[i][b];
                    int sb = 0;
                    for (int p = 0; p < nph[i][b]; p++) sb += v[base + p];
                    us[i][b] = (double) sb / nsv;
                    for (int p = 0; p < nph[i][b]; p++) {
                        int mcount = v[base + p];
                        if (mcount == 0) continue;
                        for (int q = 0; q < nph[i][b]; q++) {
                            if (q == p || pT[i][b][p][q] <= 0) continue;
                            int[] v2 = v.clone();
                            v2[base + p]--;
                            v2[base + q]++;
                            dest.add(v2);
                            drate.add(Double.valueOf(f * mcount * pT[i][b][p][q]));
                        }
                        double rc = f * mcount * pt[i][b][p];
                        if (rc <= 0) continue;
                        tp[i][b] += rc;
                        int[] v2 = v.clone();
                        v2[b * Mc + i]--;
                        v2[base + p]--;
                        List<int[]> d1 = new ArrayList<int[]>();
                        List<Double> w1 = new ArrayList<Double>();
                        start(v2, i, 1.0, d1, w1, cint, nph, pa, insOff, off, Mc, B);
                        Matrix P = Pb.get(b);
                        for (int t = 0; t < d1.size(); t++) {
                            for (int j = 0; j < Mc; j++) {
                                double pij = P.get(i, j);
                                if (pij <= 0) continue;
                                arrive(d1.get(t), j, b, rc * pij * w1.get(t).doubleValue(), dest, drate,
                                        isph, cint, pa, insOff, off, Mc, B);
                            }
                        }
                    }
                }
            }
            tputs.add(tp);
            caps.add(cb);
            ushares.add(us);
            for (int d = 0; d < dest.size(); d++) {
                int[] vd = dest.get(d);
                String key = Arrays.toString(vd);
                Integer tIdx = index.get(key);
                if (tIdx == null) {
                    tIdx = Integer.valueOf(states.size());
                    states.add(vd);
                    index.put(key, tIdx);
                }
                if (tIdx.intValue() == h) continue;
                rowsIJ.add(new int[]{h, tIdx.intValue()});
                rowsV.add(drate.get(d));
            }
            h++;
        }

        int nstates = states.size();
        Matrix Q = new Matrix(nstates, nstates);
        for (int t = 0; t < rowsIJ.size(); t++) {
            int r0 = rowsIJ.get(t)[0];
            int c0 = rowsIJ.get(t)[1];
            Q.set(r0, c0, Q.get(r0, c0) + rowsV.get(t).doubleValue());
        }
        Q = Ctmc_makeinfgen.ctmc_makeinfgen(Q);
        Matrix pi;
        if (nstates == 1) {
            pi = new Matrix(1, 1);
            pi.set(0, 0, 1.0);
        } else {
            pi = Ctmc_solve.ctmc_solve(Q);
        }
        double tot = 0;
        for (int s = 0; s < nstates; s++) {
            double val = Math.max(pi.get(0, s), 0.0);
            pi.set(0, s, val);
            tot += val;
        }
        if (tot > 0) pi.scaleEq(1.0 / tot);

        Mam_bgchain_ctmc.Result res = new Mam_bgchain_ctmc.Result();
        res.space = new int[nstates][Mc][B];
        res.totocc = new int[nstates][Mc];
        for (int s = 0; s < nstates; s++) {
            int[] v = states.get(s);
            for (int b = 0; b < B; b++) {
                for (int i = 0; i < Mc; i++) {
                    res.space[s][i][b] = v[b * Mc + i];
                    res.totocc[s][i] += v[b * Mc + i];
                }
            }
        }
        res.pi = pi;
        res.Q = Q;
        res.nstates = nstates;
        res.QLen = new double[Mc][B];
        res.Tput = new double[Mc][B];
        res.Ubusy = new double[Mc][B];
        for (int s = 0; s < nstates; s++) {
            double p = pi.get(0, s);
            if (p == 0) continue;
            double[][] tp = tputs.get(s);
            double[] cb = caps.get(s);
            double[][] us = ushares.get(s);
            for (int i = 0; i < Mc; i++) {
                for (int b = 0; b < B; b++) {
                    res.QLen[i][b] += p * res.space[s][i][b];
                    res.Tput[i][b] += p * tp[i][b];
                    if (sched[i] != SchedStrategy.INF) {
                        res.Ubusy[i][b] += p * cb[i] * us[i][b] / nservers[i];
                    }
                }
            }
        }
        for (int i = 0; i < Mc; i++) {
            if (sched[i] == SchedStrategy.INF) {
                for (int b = 0; b < B; b++) res.Ubusy[i][b] = res.QLen[i][b];
            }
        }
        return res;
    }

    /** Successors of a class-b arrival at station j, appended with their rates. */
    private static void arrive(int[] vIn, int j, int b, double rate, List<int[]> dest, List<Double> drate,
                               boolean[] isph, int[] cint, double[][][] pa, int[] insOff, int[][] off,
                               int Mc, int B) {
        int[] v = vIn.clone();
        v[b * Mc + j]++;
        int ej = 0;
        for (int bb = 0; bb < B; bb++) ej += v[bb * Mc + j];
        if (!isph[j] || ej - 1 >= cint[j]) {
            dest.add(v);
            drate.add(Double.valueOf(rate));
            return;
        }
        double[] a = pa[j][b];
        for (int p = 0; p < a.length; p++) {
            if (a[p] <= 0) continue;
            int[] v3 = v.clone();
            v3[insOff[j] + off[j][b] + p]++;
            dest.add(v3);
            drate.add(Double.valueOf(rate * a[p]));
        }
    }

    /** After a departure at phased station i, a waiting job enters service in random order. */
    private static void start(int[] v, int i, double w, List<int[]> dest, List<Double> wts,
                              int[] cint, int[][] nph, double[][][] pa, int[] insOff, int[][] off,
                              int Mc, int B) {
        int ei = 0;
        for (int bb = 0; bb < B; bb++) ei += v[bb * Mc + i];
        if (ei < cint[i]) {
            dest.add(v);
            wts.add(Double.valueOf(w));
            return;
        }
        int[] wait = new int[B];
        int tot = 0;
        for (int bb = 0; bb < B; bb++) {
            int sb = 0;
            for (int p = 0; p < nph[i][bb]; p++) sb += v[insOff[i] + off[i][bb] + p];
            wait[bb] = v[bb * Mc + i] - sb;
            tot += wait[bb];
        }
        if (tot <= 0) {
            dest.add(v);
            wts.add(Double.valueOf(w));
            return;
        }
        for (int bb = 0; bb < B; bb++) {
            if (wait[bb] <= 0) continue;
            double[] a = pa[i][bb];
            for (int p = 0; p < a.length; p++) {
                if (a[p] <= 0) continue;
                int[] v3 = v.clone();
                v3[insOff[i] + off[i][bb] + p]++;
                dest.add(v3);
                wts.add(Double.valueOf(w * ((double) wait[bb] / tot) * a[p]));
            }
        }
    }
}
