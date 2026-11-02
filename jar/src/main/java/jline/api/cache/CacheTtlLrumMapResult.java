/**
 * @file Result of the LRU(m)-MAP TTL approximation
 *
 * @since LINE 3.0
 */
package jline.api.cache;

import jline.util.matrix.Matrix;

/**
 * Outputs of {@link Cache_ttl_lrum_map#cache_ttl_lrum_map}: the MATLAB
 * {@code [pij, pijtime]} plus the characteristic times used.
 */
public final class CacheTtlLrumMapResult {
    /** (n x h+1) request-weighted probabilities: column 0 miss, column l hit in list l. */
    public final Matrix pij;
    /** (n x h+1) time-stationary level occupancy probabilities. */
    public final Matrix pijtime;
    /** (1 x h) characteristic times of the lists. */
    public final Matrix t;

    public CacheTtlLrumMapResult(Matrix pij, Matrix pijtime, Matrix t) {
        this.pij = pij;
        this.pijtime = pijtime;
        this.t = t;
    }

    public Matrix getPij() { return pij; }
    public Matrix getPijtime() { return pijtime; }
    public Matrix getT() { return t; }
}
