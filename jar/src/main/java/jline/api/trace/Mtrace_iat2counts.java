package jline.api.trace;

import jline.util.matrix.Matrix;

import java.util.TreeSet;

public final class Mtrace_iat2counts {
    private Mtrace_iat2counts() {}

    /**
     * Computes the per-class counting processes of T, i.e., the counts after
     * "scale" units of time from an arrival.
     *
     * @param T inter-arrival times
     * @param A class labels
     * @param scale time after an arrival
     * @return matrix where column k is the counting process for class k
     */
    public static Matrix mtrace_iat2counts(double[] T, int[] A, double scale) {
        int n = T.length;
        // CT[k] = sum of the first k inter-arrival times, i.e. MATLAB CT(k) (1-based);
        // the loop below keeps MATLAB's 1-based i and cur, so arrival k is A[k - 1].
        double[] CT = new double[n + 1];
        for (int k = 1; k <= n; k++) {
            CT[k] = CT[k - 1] + T[k - 1];
        }

        TreeSet<Integer> uniq = new TreeSet<Integer>();
        for (int v : A) uniq.add(v);
        Integer[] K = uniq.toArray(new Integer[0]);
        int rows = Math.max(0, n - 1);
        double[][] C = new double[rows][K.length];

        int cur = 1;
        for (int i = 1; i <= n - 1; i++) {
            // cur only grows with i (the window end is monotone), so the previous
            // row's end is a valid start for the scan
            if (cur < i - 1) {
                cur = i - 1;
            }
            boolean hitEnd = false;
            while (CT[cur + 1] - CT[i] <= scale) {
                cur++;
                // when the window first hits the end of the trace we return
                if (cur == n) {
                    hitEnd = true;
                    break;
                }
            }
            // C(i,j) = sum(A((i+1):cur) == K(j))
            for (int j = 0; j < K.length; j++) {
                int count = 0;
                for (int idx = i + 1; idx <= cur; idx++) {
                    if (A[idx - 1] == K[j].intValue()) count++;
                }
                C[i - 1][j] = count;
            }
            if (hitEnd) {
                double[][] truncated = new double[i][];
                for (int r = 0; r < i; r++) truncated[r] = C[r];
                return new Matrix(truncated);
            }
        }
        return new Matrix(C);
    }
}
