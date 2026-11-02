/**
 * @file NPFQN Traffic Merging
 *
 * Implements traffic merging algorithms for non-product-form queueing networks.
 * Provides methods for combining multiple arrival streams in NPFQN analysis
 * while preserving important distributional properties.
 *
 * @since LINE 3.0
 */
package jline.api.npfqn;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import jline.api.mam.Mmap_compress;
import jline.api.mam.Mmap_isfeasible;
import jline.api.mam.Mmap_mixture_fit_mmap;
import jline.api.mam.Mmap_normalize;
import jline.api.mam.Mmap_super;
import jline.api.mam.m3pp.M3pp2m_fitc_theoretical;
import jline.api.mam.m3pp.M3pp2m_interleave;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
public final class Npfqn_traffic_merge {
    private Npfqn_traffic_merge() {}

    /**
     * Merges MMAP traffic flows with specified configurations.
     *
     * @param MMAPa            Map of MMAP traffic flows to be merged
     * @param config_merge_    Configuration for merging ("default", "super", "mixture", "interpos")
     * @param config_compress_ Configuration for compressing ("none", "default"; any other
     *                         value leaves the merged MMAP uncompressed, as in MATLAB)
     * @return Merged and normalized MMAP traffic flow (a single non-empty flow is returned as is)
     * @throws RuntimeException If unsupported configuration for merge is provided
     */
    public static MatrixCell npfqn_traffic_merge(Map<Integer, MatrixCell> MMAPa, String config_merge_, String config_compress_) {
        // Filter out empty MMAPs
        List<MatrixCell> MMAP = new ArrayList<MatrixCell>();
        for (MatrixCell c : MMAPa.values()) {
            if (c != null && !c.isEmpty()) {
                MMAP.add(c);
            }
        }
        int n = MMAP.size();

        if (n == 0) {
            // MATLAB fails indexing MMAP{1} on an empty cell
            throw new IllegalArgumentException("npfqn_traffic_merge: no non-empty MMAP to merge");
        }

        if (n == 1) {
            // MATLAB returns MMAP{1} as is (no normalization)
            return MMAP.get(0);
        }

        // Set merge configuration
        String merge = "default";
        if ("super".equals(config_merge_) || "mixture".equals(config_merge_) || "interpos".equals(config_merge_)) {
            merge = config_merge_;
        } else if (!"default".equals(config_merge_)) {
            throw new LineUnsupportedException(ErrorId.unsupported("ConfigKey"), "Unsupported configuration for merge: " + config_merge_);
        }

        // Set compression configuration: MATLAB's switch compresses only on 'default'
        // and is a no-op for 'none' or any other value
        String compress = "default".equals(config_compress_) ? "default" : "none";

        // Perform merging based on configuration
        MatrixCell SMMAP;
        if ("default".equals(merge) || "super".equals(merge)) {
            MatrixCell result = MMAP.get(0);
            for (int j = 1; j < n; j++) {
                result = Mmap_super.mmap_super(result, MMAP.get(j), "match");
            }
            SMMAP = result;
        } else if ("mixture".equals(merge)) {
            MatrixCell result = MMAP.get(0);
            for (int j = 1; j < n; j++) {
                result = Mmap_super.mmap_super(result, MMAP.get(j), "match");
                if (Mmap_isfeasible.mmap_isfeasible(result)) {
                    result = Mmap_mixture_fit_mmap.mmap_mixture_fit_mmap(result).MMAP;
                }
            }
            SMMAP = result;
        } else if ("interpos".equals(merge)) {
            List<MatrixCell> FLOW = new ArrayList<MatrixCell>();
            for (int j = 0; j < n; j++) {
                Matrix[] m3pp = M3pp2m_fitc_theoretical.m3pp2m_fitc_theoretical(MMAP.get(j), "exact_delta", 1, 1e6);
                FLOW.add(new MatrixCell(m3pp));
            }
            MatrixCell lumped = M3pp2m_interleave.m3pp2m_interleave(FLOW);
            // the interleave concatenates the class lists of its flows, while mark k
            // of every flow is class k: fold like marks together, as 'match' does
            int R = FLOW.get(0).size() - 2;
            for (MatrixCell f : FLOW) {
                if (f.size() - 2 != R) {
                    throw new LineInputException(ErrorId.input("Model"), "Merged flows carry different numbers of classes.");
                }
            }
            SMMAP = new MatrixCell(2 + R);
            SMMAP.set(0, lumped.get(0));
            SMMAP.set(1, lumped.get(1));
            for (int k = 0; k < R; k++) {
                Matrix Dk = lumped.get(2 + k).copy();
                for (int j = 1; j < FLOW.size(); j++) {
                    Dk = Dk.add(lumped.get(2 + j * R + k));
                }
                SMMAP.set(2 + k, Dk);
            }
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("ConfigKey"), "Unsupported configuration for merge: " + merge);
        }

        // Apply compression if requested
        if ("default".equals(compress)) {
            Matrix[] arr = new Matrix[SMMAP.size()];
            for (int i = 0; i < SMMAP.size(); i++) {
                arr[i] = SMMAP.get(i);
            }
            SMMAP = new MatrixCell(Mmap_compress.mmap_compress(arr));
        }

        return Mmap_normalize.mmap_normalize(SMMAP);
    }
}
