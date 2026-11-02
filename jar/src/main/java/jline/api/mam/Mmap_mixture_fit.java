package jline.api.mam;

import jline.io.Ret;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Port of m3a {@code mmap_mixture_fit.m}: an MMAP[m] built as a mixture of m^2
 * APH(2) components, one per (last class, next class) pair.
 *
 * <p>Component (i,j) carries the inter-arrival law conditioned on the previous
 * arrival being of class i and the next of class j, fitted by {@code aph2_fit} to
 * the cross moments M1..M3(i,j). On absorption of component (i1,j1) an arrival of
 * class j1 is emitted and the process restarts in component (j1,j2) with
 * probability P2(i1,j1,j2)/sum_h P2(i1,j1,h), so the two-step class transition
 * probabilities P2 are retained.
 */
public final class Mmap_mixture_fit {
    private Mmap_mixture_fit() {}

    /**
     * Fits the order-2 mixture.
     *
     * @param P2 two-step class transition probabilities P2[i][j][h] as returned by
     *           {@link Mmap_sigma2#mmap_sigma2}
     * @param M1 first cross moments, M1(i,j) = E[T | last class i, next class j]
     * @param M2 second cross moments
     * @param M3 third cross moments
     * @return the fitted MMAP and the APH(2) component of each class pair
     */
    public static Ret.mamMMAPMixtureFit mmap_mixture_fit(double[][][] P2, Matrix M1, Matrix M2, Matrix M3) {
        Ret.mamMMAPMixtureFit result = new Ret.mamMMAPMixtureFit();
        int m = M1.getNumRows();

        MatrixCell[][] PHs = new MatrixCell[m][m];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                PHs[i][j] = Aph2_fit.aph2_fit(M1.get(i, j), M2.get(i, j), M3.get(i, j)).APH;
                result.PHs.put(new Integer[]{i, j}, PHs[i][j]);
            }
        }

        int n = 2 * m * m;
        Matrix D0 = new Matrix(n, n);
        Matrix D1 = new Matrix(n, n);
        Matrix[] Dc = new Matrix[m];
        for (int c = 0; c < m; c++) Dc[c] = new Matrix(n, n);

        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                int first = (i * m + j) * 2;
                Matrix ph0 = PHs[i][j].get(0);
                for (int r = 0; r < 2; r++)
                    for (int c = 0; c < 2; c++) D0.set(first + r, first + c, ph0.get(r, c));
            }
        }

        for (int i1 = 0; i1 < m; i1++) {
            for (int j1 = 0; j1 < m; j1++) {
                int firstr = (i1 * m + j1) * 2;
                Matrix ph0 = PHs[i1][j1].get(0);
                double[] exit = new double[2];
                for (int r = 0; r < 2; r++) exit[r] = -(ph0.get(r, 0) + ph0.get(r, 1));
                // the next component starts with the restart pair (j1, j2)
                int i2 = j1;
                double tot = 0.0;
                for (int h = 0; h < m; h++) tot += P2[i1][i2][h];
                for (int j2 = 0; j2 < m; j2++) {
                    int firstc = (i2 * m + j2) * 2;
                    Matrix pie = Map_pie.map_pie(PHs[i2][j2].get(0), PHs[i2][j2].get(1));
                    double p = P2[i1][i2][j2] / tot;
                    for (int r = 0; r < 2; r++) {
                        for (int c = 0; c < 2; c++) {
                            double v = p * (exit[r] * pie.get(c));
                            D1.set(firstr + r, firstc + c, v);
                            Dc[j1].set(firstr + r, firstc + c, v);
                        }
                    }
                }
            }
        }

        // MATLAB re-derives the diagonal of the first m^2 rows (sic) of D0 from the row sums
        for (int i = 0; i < m * m; i++) D0.set(i, i, 0.0);
        for (int i = 0; i < m * m; i++) {
            double s = 0.0;
            for (int c = 0; c < n; c++) s += D0.get(i, c) + D1.get(i, c);
            D0.set(i, i, -s);
        }

        MatrixCell mmap = new MatrixCell(2 + m);
        mmap.set(0, D0);
        mmap.set(1, D1);
        for (int c = 0; c < m; c++) mmap.set(2 + c, Dc[c]);
        result.MMAP = mmap;
        return result;
    }

    /**
     * Overload accepting P2 as a boxed array ({@link Mmap_sigma2#mmap_sigma2}) or as a
     * MatrixCell whose cell i holds P2(i,:,:) ({@link Mmap_sigma2#mmap_sigma2_cell}).
     */
    public static Ret.mamMMAPMixtureFit mmap_mixture_fit(Object P2, Matrix M1, Matrix M2, Matrix M3) {
        int m = M1.getNumRows();
        double[][][] p = new double[m][m][m];
        if (P2 instanceof double[][][]) {
            p = (double[][][]) P2;
        } else if (P2 instanceof Double[][][]) {
            Double[][][] b = (Double[][][]) P2;
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    for (int h = 0; h < m; h++) p[i][j][h] = b[i][j][h];
        } else if (P2 instanceof MatrixCell) {
            MatrixCell cell = (MatrixCell) P2;
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    for (int h = 0; h < m; h++) p[i][j][h] = cell.get(i).get(j, h);
        } else {
            throw new IllegalArgumentException("mmap_mixture_fit: P2 must be the m-by-m-by-m two-step class "
                    + "transition probabilities (double[][][], Double[][][] or MatrixCell)");
        }
        return mmap_mixture_fit(p, M1, M2, M3);
    }
}
