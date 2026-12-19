/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * P0 license/performance spike: what does the permissive default backend cost?
 *
 * Runs pfqn_ca on the four models used by bench/mp-cpp (M,R,N given on the
 * command line) in every arithmetic the build offers, all of them Boost
 * (cpp_rational, cpp_bin_float). The GMP/MPFR comparison build this spike was
 * written for no longer exists: that LGPL option was removed 2026-11-01.
 */
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "line/api/pfqn/pfqn_ca.h"

using line::Matrix;
using line::Rational;
using line::Real50;
using line::pfqn::pfqn_ca;

namespace {

/** Integer demands L(i,r) = 10 + ((i*R+r) mod 7) and Z = 10, as in the .qn models. */
template <class T>
void build_model(int M, int R, int Nr, Matrix<T>& L, Matrix<T>& Z, std::vector<int>& N) {
    L = Matrix<T>(M, R);
    for (int i = 0; i < M; ++i)
        for (int r = 0; r < R; ++r)
            L(i, r) = line::num_traits<T>::from_int(10 + ((i * R + r) % 7));
    Z = Matrix<T>(1, R);
    for (int r = 0; r < R; ++r) Z(0, r) = line::num_traits<T>::from_int(10);
    N.assign(R, Nr);
}

template <class T>
void run(const char* label, int M, int R, int Nr, int reps) {
    Matrix<T> L, Z;
    std::vector<int> N;
    build_model(M, R, Nr, L, Z, N);
    auto r0 = pfqn_ca(L, N, Z);  // warmup
    auto t0 = std::chrono::steady_clock::now();
    for (int k = 0; k < reps; ++k) r0 = pfqn_ca(L, N, Z);
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / reps;
    std::printf("%-24s M=%d R=%d N=%d lG=%.10f time_ms=%.4f\n", label, M, R, Nr, r0.lG, ms);
}

}  // namespace

int main(int argc, char** argv) {
    int M = argc > 1 ? std::atoi(argv[1]) : 6;
    int R = argc > 2 ? std::atoi(argv[2]) : 3;
    int Nr = argc > 3 ? std::atoi(argv[3]) : 20;
    int reps = argc > 4 ? std::atoi(argv[4]) : 3;

    const char* tag = "boost";
    char lbl[64];
    std::snprintf(lbl, sizeof(lbl), "double");
    run<double>(lbl, M, R, Nr, reps);
    std::snprintf(lbl, sizeof(lbl), "exact(%s)", tag);
    run<Rational>(lbl, M, R, Nr, reps);
    std::snprintf(lbl, sizeof(lbl), "real50(%s)", tag);
    run<Real50>(lbl, M, R, Nr, reps);
    return 0;
}
