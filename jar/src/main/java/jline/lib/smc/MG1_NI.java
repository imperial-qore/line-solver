/**
 * @file Newton Iteration for M/G/1-type Markov chains
 *
 * Port of MG1_NI.m (SMCSolver; Perez, Telek, Van Houdt).
 *
 * @since LINE 3.1.0
 */
package jline.lib.smc;

import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.InputOutput;
import jline.util.matrix.Matrix;

import static jline.lib.smc.MG1Dense.*;

public final class MG1_NI {
    private MG1_NI() {}

    static final List<String> MODES = Arrays.asList("DirectSum", "DirectSumShift", "RealSchur",
            "RealSchurShift", "ComplexSchur", "ComplexSchurShift");
    static final List<String> SHIFT_TYPES = Arrays.asList("one", "tau", "dbl");

    /**
     * Solves G = A0 + A1 G + A2 G^2 + ... + A_N G^N by Newton iteration, A = [A0 A1 ... AN].
     *
     * <p>Optional name/value pairs, as in the reference: {@code Mode} ('DirectSum',
     * 'DirectSumShift', 'RealSchur', 'RealSchurShift' (default), 'ComplexSchur',
     * 'ComplexSchurShift'), {@code MaxNumIt} (50), {@code ShiftType} ('one' (default), 'tau',
     * 'dbl'), {@code EpsilonValue} (1e-14) and {@code Verbose} (0).</p>
     *
     * <p>Each step linearizes the equation about the current iterate, which leaves
     * sum_j B_j Y G^{j-1} = C, solved by {@link SolveSylvPowers} in the chosen form.</p>
     */
    public static Matrix mg1_ni(Matrix A, Object... optParams) {
        Map<String, Object> defaults = new HashMap<String, Object>();
        defaults.put("Mode", "RealSchurShift");
        defaults.put("MaxNumIt", 50);
        defaults.put("ShiftType", "one");
        defaults.put("EpsilonValue", 1e-14);
        defaults.put("Verbose", 0);
        Map<String, String> types = new HashMap<String, String>();
        types.put("Mode", "char");
        types.put("MaxNumIt", "numeric");
        types.put("ShiftType", "char");
        types.put("EpsilonValue", "numeric");
        types.put("Verbose", "numeric");
        Map<String, List<String>> values = new HashMap<String, List<String>>();
        values.put("Mode", MODES);
        values.put("ShiftType", SHIFT_TYPES);
        Map<String, Object> o = ParseOptPara.parse(defaults, optParams, types, values);
        return mg1_ni(A, (String) o.get("Mode"), ((Number) o.get("MaxNumIt")).intValue(),
                (String) o.get("ShiftType"), ((Number) o.get("EpsilonValue")).doubleValue(),
                ((Number) o.get("Verbose")).intValue());
    }

    public static Matrix mg1_ni(Matrix A, String mode, int maxNumIt, String shiftType,
                                double epsilonValue, int verbose) {
        if (!MODES.contains(mode)) {
            throw new IllegalArgumentException("MG1_NI: Mode '" + mode + "' is not one of " + MODES);
        }
        if (!SHIFT_TYPES.contains(shiftType)) {
            throw new IllegalArgumentException("MG1_NI: ShiftType '" + shiftType + "' is not one of " + SHIFT_TYPES);
        }
        Matrix Geg = MG1_EG.mg1_eg(A, verbose == 1);
        if (Geg != null) {
            return Geg;
        }
        boolean shift = mode.contains("Shift");
        double drift = 0.0;
        double tau = 1.0;
        Matrix v = null;
        Matrix work = A;
        if (shift) {
            Quadruple<Matrix, Double, Double, Matrix> sh = MG1_Shifts.mg1_shifts(A, shiftType);
            work = sh.getFirst();
            drift = sh.getSecond();
            tau = sh.getThird();
            v = sh.getFourth();
        }
        double[][] D = of(work);
        int m = rows(D);
        int N = cols(D) / m - 1;

        double[][] G = zeros(m, m);
        double check = 1.0;
        int numit = 0;
        while (check > epsilonValue && numit < maxNumIt) {
            double[][] Gold = G;
            // B: the matrices premultiplying Y_k, C: the right-hand side
            double[][] Bfull = zeros(m, (N + 1) * m);
            put(Bfull, 0, N * m, blk(D, N, m));
            for (int i = N - 1; i >= 0; i--) {
                put(Bfull, 0, i * m, add(blk(D, i, m), mul(blk(Bfull, i + 1, m), G)));
            }
            double[][] C = sub(G, blk(Bfull, 0, m));
            double[][] B = sub(Bfull, 0, m, m, N * m);
            for (int i = 0; i < m; i++) B[i][i] -= 1.0;

            double[][] Y;
            if (mode.contains("RealSchur")) {
                Y = SolveSylvPowers.realSchur(G, B, C);
            } else if (mode.contains("ComplexSchur")) {
                Y = SolveSylvPowers.complexSchur(G, B, C);
            } else {
                Y = SolveSylvPowers.directSum(G, B, C);
            }
            G = add(G, Y);
            check = normInf(sub(G, Gold));
            numit++;
            if (verbose > 0 && numit % verbose == 0) {
                System.out.printf("Check after %d iterations: %g\n", numit, check);
            }
        }
        if (numit == maxNumIt) {
            InputOutput.line_warning("MG1_NI", "Maximum Number of Iterations %d reached", numit);
        }

        Matrix Gm = toMatrix(G);
        if (shift) {
            Gm = unshift(Gm, shiftType, drift, tau, v);
        }
        if (verbose > 0) {
            System.out.printf("Final Residual Error for G: %g\n", residual(A, Gm));
        }
        return Gm;
    }

    /** Put back on G the rank-one term MG1_Shifts removed, the switch MG1_CR/FI/NI share. */
    static Matrix unshift(Matrix G, String shiftType, double drift, double tau, Matrix v) {
        int m = G.getNumRows();
        boolean one = "one".equals(shiftType) || "dbl".equals(shiftType);
        boolean tauS = "tau".equals(shiftType) || "dbl".equals(shiftType);
        Matrix out = G.copy();
        if (one && drift < 1) {
            out = out.add(Matrix.ones(m, m).scale(1.0 / m));
        }
        if (tauS && drift > 1) {
            out = out.add(v.mult(Matrix.ones(1, m)).scale(tau));
        }
        return out;
    }

    /** norm(G - sum_i A_i G^i, inf). */
    static double residual(Matrix A, Matrix Gm) {
        double[][] D = of(A);
        double[][] G = of(Gm);
        int m = rows(D);
        int N = cols(D) / m - 1;
        double[][] t = blk(D, N, m);
        for (int i = N - 1; i >= 0; i--) t = add(blk(D, i, m), mul(t, G));
        return normInf(sub(G, t));
    }
}
