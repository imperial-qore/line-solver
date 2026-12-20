/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.ldes.handlers;

/**
 * The six MRG32k3a seeds of an LDES stream, derived from (run seed, stream offset) by splitmix64.
 *
 * <p>The offset only NAMES a stream. Do not add it to the seed directly,
 * {@code {seed+off, ..., seed+off+5}}: that is wrong for MRG32k3a, whose two recurrences are
 * linear, so streams whose seed vectors are equally spaced are linearly dependent, the draws of
 * offsets o, o+10 and o+20 satisfying u1 - 2*u2 + u3 = 0 (mod 1) draw for draw. Sibling stations
 * sit at exactly such offsets, so the branches of a 3-way fork would draw in lockstep and bias
 * E[max].</p>
 *
 * <p>The C++ engine's {@code rng::SeedHash} (cpp/include/line/util/rng_ssj.h) is the same function
 * draw for draw, which is what keeps the two flat engines on one sample path. The arithmetic is
 * unsigned 64-bit: Java's wrapping multiplication and addition agree with C++'s, the shifts are
 * logical ({@code >>>}) and the reduction uses {@link Long#remainderUnsigned}.</p>
 */
public final class LdesStreamSeeds {

    private static final long GOLDEN = 0x9E3779B97F4A7C15L;
    private static final long M1 = 4294967087L;
    private static final long M2 = 4294944443L;

    private LdesStreamSeeds() {
    }

    /**
     * The seed vector of the stream named {@code offset} in a run seeded {@code seed}: the first
     * three in [1, m1), the last three in [1, m2), so neither component can start from the
     * all-zero state SSJ rejects.
     *
     * @param seed   the run seed
     * @param offset the stream's offset
     * @return the six seeds, for {@code MRG32k3a.setSeed}
     */
    public static long[] mrg32k3a(long seed, long offset) {
        long z = seed * GOLDEN ^ offset;
        long[] s = new long[6];
        for (int i = 0; i < 6; i++) {
            z += GOLDEN;
            long x = z;
            x = (x ^ (x >>> 30)) * 0xBF58476D1CE4E5B9L;
            x = (x ^ (x >>> 27)) * 0x94D049BB133111EBL;
            x = x ^ (x >>> 31);
            long m = (i < 3) ? M1 : M2;
            s[i] = 1 + Long.remainderUnsigned(x, m - 1);
        }
        return s;
    }
}
