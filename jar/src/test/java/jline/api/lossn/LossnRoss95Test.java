package jline.api.lossn;

import jline.io.Ret;
import jline.util.matrix.Matrix;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Validates the multirate link, asymptotic, per-link and revenue-sensitivity
 * functions of the lossn API against the worked examples of K. W. Ross,
 * "Multiservice Loss Models for Broadband Telecommunication Networks",
 * Springer, 1995, and against exact references. Port of MATLAB
 * test_lossn_ross95.m, with the same 41 checks and tolerances.
 */
public class LossnRoss95Test {

    private static final double[] B3 = {1, 6, 24};
    private static final double[] NU2 = {3, 1.5};
    private static final double[][] A2 = {{1, 1}, {1, 2}};
    private static final double[] C2 = {4, 5};

    private static Matrix row(double... x) {
        return Lossn_kr.rowVector(x);
    }

    private static Matrix col(double... x) {
        return Lossn_links.columnVector(x);
    }

    private static Matrix mat(double[][] x) {
        Matrix m = new Matrix(x.length, x[0].length);
        for (int i = 0; i < x.length; i++) {
            for (int j = 0; j < x[0].length; j++) {
                m.set(i, j, x[i][j]);
            }
        }
        return m;
    }

    private static double[] v(Matrix m) {
        return m.toArray1D();
    }

    private static double maxAbsDiff(double[] a, double[] b) {
        double d = 0;
        for (int i = 0; i < a.length; i++) {
            d = Math.max(d, Math.abs(a[i] - b[i]));
        }
        return d;
    }

    private static double[] scale(double s, double[] x) {
        double[] y = new double[x.length];
        for (int i = 0; i < x.length; i++) {
            y[i] = s * x[i];
        }
        return y;
    }

    private static double erlangBRef(double rho, int C) {
        double B = 1;
        for (int n = 1; n <= C; n++) {
            B = rho * B / (n + rho * B);
        }
        return B;
    }

    /** Normalization constant by enumeration of the box {0..N_1} x ... x {0..N_R}. */
    private static double enumG(double[] nu, double[][] A, double[] C) {
        for (double c : C) {
            if (c < 0) {
                return 0;
            }
        }
        int R = nu.length;
        int J = C.length;
        int[] N = new int[R];
        for (int k = 0; k < R; k++) {
            double best = Double.POSITIVE_INFINITY;
            for (int j = 0; j < J; j++) {
                if (A[j][k] > 0) {
                    best = Math.min(best, C[j] / A[j][k]);
                }
            }
            N[k] = (int) Math.floor(best);
        }
        int[] n = new int[R];
        double G = 0;
        while (true) {
            boolean feas = true;
            for (int j = 0; j < J; j++) {
                double s = 0;
                for (int k = 0; k < R; k++) {
                    s += A[j][k] * n[k];
                }
                if (s > C[j]) {
                    feas = false;
                }
            }
            if (feas) {
                double lt = 0;
                for (int k = 0; k < R; k++) {
                    lt += n[k] * Math.log(nu[k]) - org.apache.commons.math3.special.Gamma.logGamma(n[k] + 1);
                }
                G += Math.exp(lt);
            }
            int k = 0;
            while (k < R && n[k] == N[k]) {
                n[k] = 0;
                k++;
            }
            if (k == R) {
                break;
            }
            n[k]++;
        }
        return G;
    }

    private static double[][] starA() {
        int[][] pairs = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
        double[][] A = new double[4][12];
        for (int p = 0; p < 6; p++) {
            A[pairs[p][0]][p] = 1;
            A[pairs[p][1]][p] = 1;
            A[pairs[p][0]][p + 6] = 5;
            A[pairs[p][1]][p + 6] = 5;
        }
        return A;
    }

    private static final double[] CSTAR = {90, 100, 110, 120};
    private static final double[] NUSTAR = {15, 15, 15, 15, 15, 15, 3, 3, 3, 3, 3, 3};

    /** T1: Ross Table 2.2, Kaufman-Roberts and the critical-loading approximation. */
    @Test
    public void testT1RossTable22() {
        double[] Cs = {10, 100, 1000};
        double[][] exact = {{0.073, 0.467, 1.000}, {0.022, 0.135, 0.544}, {0.008, 0.046, 0.183}};
        double[][] approx = {{0.078, 0.471, 1.000}, {0.025, 0.149, 0.596}, {0.008, 0.047, 0.188}};
        for (int i = 0; i < 3; i++) {
            double[] rho = new double[3];
            for (int k = 0; k < 3; k++) {
                rho[k] = Cs[i] / (3 * B3[k]);
            }
            Lossn_kr.LossnKrResult kr =
                    Lossn_kr.lossn_kr(row(rho), row(B3), Cs[i]);
            Lossn_kr_asy.LossnKrAsyResult ka =
                    Lossn_kr_asy.lossn_kr_asy(row(rho), row(B3), Cs[i]);
            double[] B = v(kr.B);
            double[] Ba = v(ka.B);
            System.out.printf("  C=%4d exact %.3f %.3f %.3f  approx %.3f %.3f %.3f%n", (int) Cs[i],
                    B[0], B[1], B[2], Ba[0], Ba[1], Ba[2]);
            assertTrue(maxAbsDiff(B, exact[i]) < 5e-4 + 1e-12,
                    "T1 C=" + (int) Cs[i] + " exact blocking matches table");
            assertTrue(maxAbsDiff(Ba, approx[i]) < 5e-4 + 1e-12,
                    "T1 C=" + (int) Cs[i] + " approximate blocking matches table");
            assertTrue(Math.abs(ka.alpha) < 1e-12 && Math.abs(ka.sigma * ka.sigma - 31.0 / 3) < 1e-12,
                    "T1 C=" + (int) Cs[i] + " alpha=0, sigma^2=31/3");
            double[] q = v(kr.q);
            double sq = 0;
            for (double x : q) {
                sq += x;
            }
            double[] ql = v(kr.QLen);
            double[] qref = new double[3];
            for (int k = 0; k < 3; k++) {
                qref[k] = rho[k] * (1 - B[k]);
            }
            assertTrue(Math.abs(sq - 1) < 1e-12 && q.length == (int) Cs[i] + 1 && maxAbsDiff(ql, qref) < 1e-12,
                    "T1 C=" + (int) Cs[i] + " q normalized, QLen");
        }
    }

    /** T2: single class reduces to Erlang B; zero-size and oversize classes. */
    @Test
    public void testT2ErlangB() {
        double[] B = v(Lossn_kr.lossn_kr(row(8, 2, 1), row(1, 0, 11), 10).B);
        double eb = erlangBRef(8, 10);
        System.out.printf("[T2] Erlang B %.12f  KR %.12f%n", eb, B[0]);
        assertTrue(Math.abs(B[0] - eb) < 1e-12, "T2 unit class equals Erlang B");
        assertTrue(B[1] == 0 && B[2] == 1, "T2 b=0 never and b>C always blocked");
    }

    /** T3: dimensioning returns the smallest feasible capacity. */
    @Test
    public void testT3Dimensioning() {
        double[] rho = new double[3];
        for (int k = 0; k < 3; k++) {
            rho[k] = 1000 / (3 * B3[k]);
        }
        double[] target = {0.01, 0.05, 0.2};
        Lossn_kr_dim.LossnKrDimResult d =
                Lossn_kr_dim.lossn_kr_dim(row(rho), row(B3), row(target));
        double[] Bd = v(d.B);
        double[] Bprev = v(Lossn_kr.lossn_kr(row(rho), row(B3), d.C - 1).B);
        double[] Bat = v(Lossn_kr.lossn_kr(row(rho), row(B3), d.C).B);
        System.out.printf("[T3] dimensioning C=%d B=[%.4g %.4g %.4g]%n", d.C, Bd[0], Bd[1], Bd[2]);
        boolean allLe = true;
        boolean anyGt = false;
        for (int k = 0; k < 3; k++) {
            allLe &= Bd[k] <= target[k];
            anyGt |= Bprev[k] > target[k];
        }
        assertTrue(allLe && anyGt, "T3 C is the smallest feasible");
        assertTrue(maxAbsDiff(Bd, Bat) < 1e-12, "T3 B equals the recursion at C");
        double eb = erlangBRef(8, 10);
        long Cd1 = Lossn_kr_dim.lossn_kr_dim(row(8), row(1), eb).C;
        assertTrue(Cd1 == 10, "T3 Erlang B inverse");
    }

    /** T4: Kelly limit. */
    @Test
    public void testT4KellyLimit() {
        double[][] A = starA();
        Lossn_asy.LossnAsyResult r = Lossn_asy.lossn_asy(row(NUSTAR), mat(A), col(CSTAR));
        boolean ok = true;
        for (double x : v(r.Loss)) {
            ok &= x == 0;
        }
        for (double x : v(r.a)) {
            ok &= x == 0;
        }
        ok &= maxAbsDiff(v(r.QLen), NUSTAR) == 0;
        assertTrue(ok, "T4 underloaded star has zero limiting loss");

        Lossn_asy.LossnAsyResult r1 = Lossn_asy.lossn_asy(row(15), mat(new double[][]{{1}}), col(10));
        assertTrue(Math.abs(r1.Loss.get(0) - 1.0 / 3) < 1e-12 && Math.abs(r1.a.get(0) - 1.0 / 3) < 1e-12,
                "T4 single link 1 - C/nu");

        Lossn_asy.LossnAsyResult r3 = Lossn_asy.lossn_asy(row(scale(3, NUSTAR)), mat(A), col(CSTAR));
        double[] QL3 = v(r3.QLen);
        double[] L3 = v(r3.Loss);
        double[] a3 = v(r3.a);
        boolean slackOk = true;
        for (int j = 0; j < 4; j++) {
            double s = 0;
            for (int k = 0; k < 12; k++) {
                s += A[j][k] * QL3[k];
            }
            double slack = s - CSTAR[j];
            slackOk &= slack <= 1e-8;
            if (a3[j] > 0) {
                slackOk &= Math.abs(slack) < 1e-8;
            }
        }
        assertTrue(slackOk, "T4 complementary slackness at 3x load");
        double[] Lref = new double[12];
        for (int k = 0; k < 12; k++) {
            double p = 1;
            for (int j = 0; j < 4; j++) {
                p *= Math.pow(1 - a3[j], A[j][k]);
            }
            Lref[k] = 1 - p;
        }
        assertTrue(maxAbsDiff(L3, Lref) < 1e-12, "T4 route loss from link blocking");

        // Both links strictly overloaded (a = 1 - 1/sqrt(2) each, loss 1/2), so
        // the exact loss of the N-scaled network converges at rate O(1/N)
        double[] nuS = {2, 1};
        double[][] AS = {{1, 2}, {1, 0}};
        double[] CS = {2, 1};
        double[] Llim = v(Lossn_asy.lossn_asy(row(nuS), mat(AS), col(CS)).Loss);
        double[] Lex60 = v(Lossn_manjunath.lossn_manjunath(row(scale(60, nuS)), mat(AS), col(scale(60, CS))).lossProb);
        double[] Lex120 = v(Lossn_manjunath.lossn_manjunath(row(scale(120, nuS)), mat(AS), col(scale(120, CS))).lossProb);
        System.out.printf("[T4] heavy traffic: Kelly [%.4g %.4g] exact N=60 [%.4g %.4g] N=120 [%.4g %.4g]%n",
                Llim[0], Llim[1], Lex60[0], Lex60[1], Lex120[0], Lex120[1]);
        assertTrue(maxAbsDiff(Llim, new double[]{0.5, 0.5}) < 1e-12, "T4 Kelly limit loss 1/2");
        assertTrue(maxAbsDiff(Llim, Lex120) < 0.01 && maxAbsDiff(Llim, Lex120) < 0.6 * maxAbsDiff(Llim, Lex60),
                "T4 exact loss converges to the Kelly limit");
        Lossn_asy.LossnAsyResult rd = Lossn_asy.lossn_asy(row(1, 1), mat(new double[][]{{1, 0}, {1, 1}}), col(0, 2));
        double[] Ld = v(rd.Loss);
        assertTrue(Ld[0] == 1 && Ld[1] == 0 && rd.a.get(0) == 1, "T4 zero-capacity link blocks its routes");
    }

    /** T5: per-link blocking and occupancy. */
    @Test
    public void testT5LinkBlocking() {
        Lossn_links.LossnLinksResult ex = Lossn_links.lossn_links(row(NU2), mat(A2), col(C2), "exact");
        Lossn_links.LossnLinksResult rc = Lossn_links.lossn_links(row(NU2), mat(A2), col(C2), "rec");
        double[] Lm = v(Lossn_manjunath.lossn_manjunath(row(NU2), mat(A2), col(C2)).lossProb);
        double Gref = enumG(NU2, A2, C2);
        double[][] Eref = new double[2][2];
        for (int j = 0; j < 2; j++) {
            for (int r = 0; r < 2; r++) {
                double[] Cj = C2.clone();
                Cj[j] -= A2[j][r];
                Eref[j][r] = 1 - enumG(NU2, A2, Cj) / Gref;
            }
        }
        double[][] Ee = ex.E.toArray2D();
        System.out.printf("[T5] link blocking exact [%.6g %.6g; %.6g %.6g]  enumeration [%.6g %.6g; %.6g %.6g]%n",
                Ee[0][0], Ee[0][1], Ee[1][0], Ee[1][1], Eref[0][0], Eref[0][1], Eref[1][0], Eref[1][1]);
        double dE = 0;
        for (int j = 0; j < 2; j++) {
            dE = Math.max(dE, maxAbsDiff(Ee[j], Eref[j]));
        }
        assertTrue(dE < 1e-10, "T5 exact E matches enumeration");
        assertTrue(maxAbsDiff(v(rc.E), v(ex.E)) < 1e-10 && maxAbsDiff(v(rc.Occ), v(ex.Occ)) < 1e-10
                && maxAbsDiff(v(rc.Loss), v(ex.Loss)) < 1e-10, "T5 rec agrees with exact");
        double[] Le = v(ex.Loss);
        double[] Qe = v(ex.QLen);
        double[] Oref = {A2[0][0] * Qe[0] + A2[0][1] * Qe[1], A2[1][0] * Qe[0] + A2[1][1] * Qe[1]};
        assertTrue(maxAbsDiff(Le, Lm) < 1e-12 && maxAbsDiff(v(ex.Occ), Oref) < 1e-12,
                "T5 loss and occupancy consistent");
        boolean ge = true;
        for (int r = 0; r < 2; r++) {
            ge &= Le[r] >= Math.max(Ee[0][r], Ee[1][r]) - 1e-12;
        }
        assertTrue(ge, "T5 route loss >= link blocking");
        double eb = erlangBRef(8, 10);
        Lossn_links.LossnLinksResult one = Lossn_links.lossn_links(row(8), mat(new double[][]{{1}}), col(10), "exact");
        assertTrue(Math.abs(one.E.get(0) - eb) < 1e-12 && Math.abs(one.Loss.get(0) - eb) < 1e-12,
                "T5 single link E = Erlang B");
        Lossn_links.LossnLinksResult fp = Lossn_links.lossn_links(row(NU2), mat(A2), col(C2), "erlangfp");
        Ret.lossnErlangFP fpr = Lossn_erlangfp.lossn_erlangfp(row(NU2), mat(A2), col(C2));
        assertTrue(maxAbsDiff(v(fp.E), v(fpr.blockProb)) == 0 && maxAbsDiff(v(fp.Loss), v(fpr.lossProb)) == 0,
                "T5 erlangfp E is the fixed point");
        Lossn_mci.Options mo = new Lossn_mci.Options();
        mo.samples = 200000;
        mo.seed = 1;
        Lossn_links.LossnLinksResult mc = Lossn_links.lossn_links(row(NU2), mat(A2), col(C2), "mci", mo);
        assertTrue(maxAbsDiff(v(mc.E), v(ex.E)) < 0.01 && maxAbsDiff(v(mc.Loss), Le) < 0.01, "T5 mci E near exact");
        Lossn_links.LossnLinksResult as = Lossn_links.lossn_links(row(NU2), mat(A2), col(C2), "asy");
        double[] aa = v(Lossn_asy.lossn_asy(row(NU2), mat(A2), col(C2)).a);
        double[][] Ea = as.E.toArray2D();
        double dA = 0;
        for (int j = 0; j < 2; j++) {
            for (int r = 0; r < 2; r++) {
                double ref = 1 - Math.pow(1 - aa[j], A2[j][r]) * (A2[j][r] > 0 ? 1 : 0) - (A2[j][r] == 0 ? 1 : 0);
                dA = Math.max(dA, Math.abs(Ea[j][r] - ref));
            }
        }
        assertTrue(dA < 1e-12, "T5 asy E from link blocking");
    }

    /** T6: revenue sensitivity, exact methods against central differences. */
    @Test
    public void testT6RevenueSensitivity() {
        double[] w2 = {1, 2};
        Lossn_revsens.LossnRevsensResult ex = Lossn_revsens.lossn_revsens(row(NU2), mat(A2), col(C2), row(w2), "exact");
        Lossn_revsens.LossnRevsensResult rc = Lossn_revsens.lossn_revsens(row(NU2), mat(A2), col(C2), row(w2), "rec");
        double h = 1e-5;
        double[] fd = new double[2];
        for (int k = 0; k < 2; k++) {
            double[] np = NU2.clone();
            np[k] += h;
            double[] nm = NU2.clone();
            nm[k] -= h;
            double[] qp = v(Lossn_manjunath.lossn_manjunath(row(np), mat(A2), col(C2)).qLen);
            double[] qm = v(Lossn_manjunath.lossn_manjunath(row(nm), mat(A2), col(C2)).qLen);
            fd[k] = ((w2[0] * qp[0] + w2[1] * qp[1]) - (w2[0] * qm[0] + w2[1] * qm[1])) / (2 * h);
        }
        double[] dW = v(ex.dW);
        double[] c = v(ex.c);
        System.out.printf("[T6] dW exact [%.10g %.10g]  central differences [%.10g %.10g]%n", dW[0], dW[1], fd[0], fd[1]);
        assertTrue(maxAbsDiff(dW, fd) < 1e-7, "T6 exact dW matches finite differences");
        assertTrue(Math.max(Math.max(maxAbsDiff(v(rc.dW), dW), maxAbsDiff(v(rc.c), c)),
                Math.max(Math.abs(rc.W - ex.W), maxAbsDiff(v(rc.clink), v(ex.clink)))) < 1e-10,
                "T6 rec agrees with exact");
        Lossn_links.LossnLinksResult lk = Lossn_links.lossn_links(row(NU2), mat(A2), col(C2), "exact");
        double[] Qe = v(lk.QLen);
        double[] Le = v(lk.Loss);
        double[] idt = {(1 - Le[0]) * (w2[0] - c[0]), (1 - Le[1]) * (w2[1] - c[1])};
        assertTrue(Math.abs(ex.W - (w2[0] * Qe[0] + w2[1] * Qe[1])) < 1e-12 && maxAbsDiff(dW, idt) < 1e-12,
                "T6 Theorem 5.11 identity");
        Lossn_mci.Options mo = new Lossn_mci.Options();
        mo.samples = 400000;
        mo.seed = 3;
        Lossn_revsens.LossnRevsensResult mc = Lossn_revsens.lossn_revsens(row(NU2), mat(A2), col(C2), row(w2), "mci", mo);
        double[][] ci = mc.ci.revsensCI.toArray2D();
        double[] dWm = v(mc.dW);
        System.out.printf("  mci [%.6g %.6g]  CI [%.6g %.6g; %.6g %.6g]%n", dWm[0], dWm[1],
                ci[0][0], ci[0][1], ci[1][0], ci[1][1]);
        boolean inside = true;
        for (int k = 0; k < 2; k++) {
            inside &= ci[k][0] <= dW[k] + 1e-3 && dW[k] - 1e-3 <= ci[k][1];
        }
        assertTrue(inside, "T6 exact dW inside the mci interval");
        assertTrue(Math.abs(mc.W - ex.W) < 0.01 && maxAbsDiff(v(mc.c), c) < 0.05
                && maxAbsDiff(v(mc.clink), v(ex.clink)) < 0.05, "T6 mci revenue and implied costs near exact");
        Lossn_revsens.LossnRevsensResult nf = Lossn_revsens.lossn_revsens(row(1, 1), mat(new double[][]{{1, 3}}),
                col(2), row(1, 1), "exact");
        assertTrue(nf.dW.get(1) == 0 && Double.isNaN(nf.c.get(1)), "T6 a class that never fits has dW = 0");
    }

    /** T7: Ross Table 5.1, approximate revenue sensitivities of the star network. */
    @Test
    public void testT7RossTable51() {
        double[] wstar = {1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 3.0, 3.6, 4.2, 4.8, 5.4, 6.0};
        double[] book = {0.34, 0.66, 0.94, 1.12, 1.41, 1.76, -0.29, 0.64, 1.51, 2.00, 3.02, 4.44};
        double[] dWfp = v(Lossn_revsens.lossn_revsens(row(NUSTAR), mat(starA()), col(CSTAR), row(wstar), "erlangfp").dW);
        StringBuilder sb = new StringBuilder();
        for (double x : dWfp) {
            sb.append(String.format("%7.3f", x));
        }
        System.out.println("[T7] Ross Table 5.1 approximate\n  LINE " + sb);
        double d7 = 0;
        for (int k = 0; k < 7; k++) {
            d7 = Math.max(d7, Math.abs(dWfp[k] - book[k]));
        }
        assertTrue(d7 < 0.005 + 1e-12, "T7 narrowband classes match");
        assertTrue(maxAbsDiff(dWfp, book) < 0.03, "T7 all classes within 0.03");
        assertTrue(dWfp[6] < 0, "T7 negative sensitivity of the first wideband class");
    }
}
