package jline.api.mam;

import java.util.HashMap;
import java.util.Map;

import jline.GlobalConstants;
import jline.api.mam.m3pp.M3pp2m_fitc_theoretical;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Compresses an MMAP using various approximation methods.
 */
public final class Mmap_compress {
    private Mmap_compress() {}

    public static Matrix[] mmap_compress(Matrix[] mmap) {
        return mmap_compress(mmap, "default");
    }

    public static Matrix[] mmap_compress(Matrix[] mmap, String method) {
        if (mmap.length < 2) throw new IllegalArgumentException("MMAP must have at least D0 and D1 matrices");
        String lc = method == null ? "default" : method.toLowerCase();
        Matrix[] result;
        // Mirrors the switch of mmap_compress.m: an unknown method falls through to the
        // final mmap_normalize with the MMAP unchanged.
        if ("default".equals(lc) || "mixture".equals(lc) || "mixture.order1".equals(lc)) result = compressMixtureOrder1(mmap);
        else if ("mixture.order2".equals(lc)) result = compressMixtureOrder2(mmap);
        else if ("mamap2".equals(lc)) result = compressMAMAP2(mmap);
        else if ("mamap2.fb".equals(lc)) result = compressMAMAP2FB(mmap);
        else if ("m3pp.approx_cov".equals(lc)) result = compressM3PP(mmap, "approx_cov");
        else if ("m3pp.approx_ag".equals(lc)) result = compressM3PP(mmap, "approx_ag");
        else if ("m3pp.exact_delta".equals(lc)) result = compressM3PP(mmap, "exact_delta");
        else if ("m3pp.approx_delta".equals(lc)) result = compressM3PP(mmap, "approx_delta");
        else result = mmap;
        // MATLAB mmap_compress.m:74 normalizes on every return path; the JAR used to skip this.
        MatrixCell norm = Mmap_normalize.mmap_normalize(new MatrixCell(result));
        Matrix[] out = new Matrix[norm.size()];
        for (int i = 0; i < norm.size(); i++) out[i] = norm.get(i);
        return out;
    }

    /**
     * Order-1 mixture (M3A). Builds K components, one per class, and recombines them with
     * {@link Mmap_mixture} using the class probabilities p_c as mixing weights.
     *
     * <p>Component c must carry the law of the inter-arrival time <em>conditioned on the arrival
     * that ends it being of class c</em>: mmap_mixture marks the arrival leaving component c with
     * class c, so the class of an arrival and the interval preceding it are both governed by the
     * component active during that interval. That conditional law is the class-c BACKWARD moment
     * set B(c,1:3) = E[T^k | class of the ending arrival = c]. It is NOT the forward moment
     * (which conditions on the class of the STARTING arrival) and it is NOT the class-c marginal
     * MAP from mmap_maps (whose mean is 1/lambda_c). This mirrors 'mixture.order2', which
     * conditions on the (last,next) class pair and fits the cross moments; order 1 drops the
     * "last" index.
     *
     * <p>Preserved exactly: aggregate moments 1..3 via the M3A mixture law M_k = sum_c B(k,c)*p_c
     * (M1 always, since aph2_adjust never alters M1; M2/M3 when APH(2)-feasible); the class
     * probabilities p_c and hence the per-class rates lambda_c = p_c/M1; marking consistency
     * D1 = sum_c D1^(c); and MAP feasibility.
     *
     * <p>Lost by construction: every autocorrelation. Each component is re-entered at its map_pie
     * on every arrival, so the intervals are i.i.d. and the result is a RENEWAL process
     * (acf -> 0, IDC -> the SCV-determined renewal value, class sequence i.i.d.).
     */
    private static Matrix[] compressMixtureOrder1(Matrix[] mmap) {
        int m = mmap.length - 2;
        MatrixCell cell = new MatrixCell(mmap);
        Matrix pc = Mmap_pc.mmap_pc(cell);
        Matrix orders = new Matrix(1, 3, 3);
        orders.set(0, 0, 1.0);
        orders.set(0, 1, 2.0);
        orders.set(0, 2, 3.0);
        Matrix B = Mmap_backward_moment.mmap_backward_moment(cell, orders, 1);
        Map<Integer, MatrixCell> maps = new HashMap<Integer, MatrixCell>();
        for (int c = 0; c < m; c++) {
            if (pc.get(c) <= GlobalConstants.Zero) {
                // Class c never arrives, so B(c,:) is an 0/0 normalization. The component
                // carries zero mixture weight: any proper MAP leaves the result unchanged.
                maps.put(c, Map_exponential.map_exponential(1.0));
            } else {
                maps.put(c, Aph2_fit.aph2_fit(B.get(c, 0), B.get(c, 1), B.get(c, 2)).APH);
            }
        }
        MatrixCell res = Mmap_mixture.mmap_mixture(pc, maps);
        Matrix[] result = new Matrix[res.size()];
        for (int i = 0; i < res.size(); i++) result[i] = res.get(i);
        return result;
    }

    /** MATLAB: MMAP = mmap_mixture_fit_mmap(MMAP) (order-2 mixture fitted on the cross moments). */
    private static Matrix[] compressMixtureOrder2(Matrix[] mmap) {
        MatrixCell res = Mmap_mixture_fit_mmap.mmap_mixture_fit_mmap(new MatrixCell(mmap)).MMAP;
        Matrix[] result = new Matrix[res.size()];
        for (int i = 0; i < res.size(); i++) result[i] = res.get(i);
        return result;
    }

    /** MATLAB: MMAP = mmap_normalize(MMAP); MMAP = mamap2m_fit_mmap(MMAP). */
    private static Matrix[] compressMAMAP2(Matrix[] mmap) {
        MatrixCell norm = Mmap_normalize.mmap_normalize(new MatrixCell(mmap));
        MatrixCell res = Mamap2m_fit_mmap.mamap2m_fit_mmap(norm);
        Matrix[] result = new Matrix[res.size()];
        for (int i = 0; i < res.size(); i++) result[i] = res.get(i);
        return result;
    }

    /** MATLAB: MMAP = mmap_normalize(MMAP); MMAP = mamap2m_fit_gamma_fb_mmap(MMAP). */
    private static Matrix[] compressMAMAP2FB(Matrix[] mmap) {
        MatrixCell norm = Mmap_normalize.mmap_normalize(new MatrixCell(mmap));
        MatrixCell result = Mamap2m_fit_gamma_fb_mmap.mamap2m_fit_gamma_fb_mmap(norm);
        Matrix[] arr = new Matrix[result.size()];
        for (int i = 0; i < result.size(); i++) arr[i] = result.get(i);
        return arr;
    }

    /** MATLAB: MMAP = m3pp2m_fitc_theoretical(MMAP, method, 1, 1e6). */
    private static Matrix[] compressM3PP(Matrix[] mmap, String method) {
        return M3pp2m_fitc_theoretical.m3pp2m_fitc_theoretical(new MatrixCell(mmap), method, 1.0, 1e6);
    }

    /** MMAP compress algorithms. */
    public static final class MmapCompressAlgo {}
}
