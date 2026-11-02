/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_EXAMPLES_PY_RANDOM_H
#define LINE_EXAMPLES_PY_RANDOM_H

/**
 * Python's `round`, for the gallery factories that draw their parameters.
 *
 * Those factories draw from MATLAB's `rand` after `rng(seed)`, which is
 * numpy's `RandomState(seed)`, so the stream itself is
 * `line::opt::de::NumpyRandomState` and not defined here. Until 2026-10-13
 * this header also carried CPython's `random` (MT19937 under `init_by_array`
 * seeding), because the Python twins drew from `random.seed`: a third stream
 * that matched neither MATLAB nor numpy. They now draw from numpy, and only
 * the rounding rule the Python reference applies to the draws remains.
 */

#include <cmath>

namespace line {
namespace examples {

/**
 * Python's `round`, which is BANKER'S ROUNDING: a value exactly halfway goes to
 * the even neighbour, where C's `round` goes away from zero. The populations of
 * `gallery_cqn` and `gallery_repairmen` are `round(random() * ...)`, so the two
 * rules differ on a half-integer draw and the model would differ with them.
 */
inline double py_round(double v) {
    const double f = std::floor(v), diff = v - f;
    if (diff > 0.5) return f + 1.0;
    if (diff < 0.5) return f;
    return (std::fmod(f, 2.0) == 0.0) ? f : f + 1.0;
}

}  // namespace examples
}  // namespace line

#endif  // LINE_EXAMPLES_PY_RANDOM_H
