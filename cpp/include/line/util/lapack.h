/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_UTIL_LAPACK_H
#define LINE_UTIL_LAPACK_H

/**
 * @file
 * @ingroup line_util
 * The five LAPACK routines the port calls, behind one indirection.
 *
 * Every LAPACK call in the tree goes through `line::lapack::<routine>` rather
 * than the Fortran symbol, so that HOW the library is reached is decided here
 * and nowhere else. There are two ways, chosen at configure time:
 *
 * - LINE_MP_LAPACK_DLOPEN (the default): the library is NOT linked. The first
 *   call loads it with dlopen and resolves the routine with dlsym. A published
 *   binary (`common/ldes`, `common/line-cli`, the wheel's `bin/ldes`) then
 *   carries no DT_NEEDED entry for liblapack.so.3, so it STARTS on a machine
 *   that has no LAPACK at all, and only a computation that actually reaches one
 *   of these routines refuses, by name, with the install hint. Before
 *   2026-11-02 the link-time dependency made such a machine fail at exec
 *   (`error while loading shared libraries: liblapack.so.3`, exit 127) for
 *   every model, including the ones that never touch LAPACK.
 *
 *   This is also the licensing answer. Every distro LAPACK is gfortran-built,
 *   so it reaches libquadmath (LGPL-2.1) through libgfortran; linking it
 *   statically was removed on 2026-11-01 for exactly that reason. Loading the
 *   USER'S OWN copy at run time links nothing of it into the binary.
 *
 * - otherwise: the Fortran symbols are declared and linked directly, as before.
 *   r/capi uses this, because R supplies its own LAPACK at link time.
 *
 * Candidates, first hit wins: $LINE_LAPACK_LIBRARY (a path or soname), then
 * liblapack.so.3 (whatever the distro's alternatives point at, which is what a
 * linked build would have used), liblapack.so, libopenblas.so.0, libopenblas.so,
 * libflexiblas.so.3; on macOS the Accelerate framework, then liblapack.dylib.
 * The library is opened RTLD_LOCAL so its symbols cannot interpose on anything
 * else in the process.
 *
 * OPENBLAS STARTS SINGLE-THREADED unless the user chose a thread count
 * (OPENBLAS_NUM_THREADS, GOTO_NUM_THREADS or OMP_NUM_THREADS set). OpenBLAS
 * starts one worker per core at load time, and every worker spins on
 * sched_yield for ~2^28 cycles before it sleeps. Every LAPACK call here is on a
 * small matrix (a few phases), so the pool did no work and only burnt the
 * cores: on a 20-core host it turned the 0.05 s ofbiz layered solve into 0.26 s
 * wall with 1.3 s of system time (3.0.10, measured 2026-11-30). The variable is
 * set only around the dlopen, so child processes do not inherit it.
 */

#include <string>

#include "line/util/error.h"

#ifdef LINE_MP_HAVE_LAPACK

#ifdef LINE_MP_LAPACK_DLOPEN
#include <dlfcn.h>
#include <cstdlib>
#include <mutex>
#else
extern "C" {
void dgeev_(const char* jobvl, const char* jobvr, const int* n, double* a, const int* lda,
            double* wr, double* wi, double* vl, const int* ldvl, double* vr, const int* ldvr,
            double* work, const int* lwork, int* info);
void dgesvd_(const char* jobu, const char* jobvt, const int* m, const int* n, double* a,
             const int* lda, double* s, double* u, const int* ldu, double* vt, const int* ldvt,
             double* work, const int* lwork, int* info);
void dgees_(const char* jobvs, const char* sort, int (*select)(const double*, const double*),
            const int* n, double* a, const int* lda, int* sdim, double* wr, double* wi, double* vs,
            const int* ldvs, double* work, const int* lwork, int* bwork, int* info);
void dtrexc_(const char* compq, const int* n, double* t, const int* ldt, double* q, const int* ldq,
             int* ifst, int* ilst, double* work, int* info);
/** Quasi-triangular Sylvester solve, the core of Bartels-Stewart. */
void dtrsyl_(const char* trana, const char* tranb, const int* isgn, const int* m, const int* n,
             const double* a, const int* lda, const double* b, const int* ldb, double* c,
             const int* ldc, double* scale, int* info);
}
#endif

namespace line {
namespace lapack {

using dgeev_t = void (*)(const char*, const char*, const int*, double*, const int*, double*,
                         double*, double*, const int*, double*, const int*, double*, const int*,
                         int*);
using dgesvd_t = void (*)(const char*, const char*, const int*, const int*, double*, const int*,
                          double*, double*, const int*, double*, const int*, double*, const int*,
                          int*);
using dgees_t = void (*)(const char*, const char*, int (*)(const double*, const double*),
                         const int*, double*, const int*, int*, double*, double*, double*,
                         const int*, double*, const int*, int*, int*);
using dtrexc_t = void (*)(const char*, const int*, double*, const int*, double*, const int*, int*,
                          int*, double*, int*);
using dtrsyl_t = void (*)(const char*, const char*, const int*, const int*, const int*,
                          const double*, const int*, const double*, const int*, double*,
                          const int*, double*, int*);

#ifdef LINE_MP_LAPACK_DLOPEN
namespace detail {

/** The opened library, or nullptr with `tried` naming every candidate that failed. */
struct Library {
    void* handle = nullptr;
    std::string tried;
};

inline const Library& library() {
    static Library lib;
    static std::once_flag once;
    std::call_once(once, [] {
        const char* env = std::getenv("LINE_LAPACK_LIBRARY");
        const char* const candidates[] = {
            (env != nullptr && env[0] != '\0') ? env : nullptr,
#ifdef __APPLE__
            "/System/Library/Frameworks/Accelerate.framework/Accelerate",
            "liblapack.dylib",
#else
            "liblapack.so.3",
            "liblapack.so",
            "libopenblas.so.0",
            "libopenblas.so",
            "libflexiblas.so.3",
#endif
        };
        const bool pin = std::getenv("OPENBLAS_NUM_THREADS") == nullptr &&
                         std::getenv("GOTO_NUM_THREADS") == nullptr && std::getenv("OMP_NUM_THREADS") == nullptr;
        if (pin) setenv("OPENBLAS_NUM_THREADS", "1", 0);
        for (const char* name : candidates) {
            if (name == nullptr) continue;
            void* h = dlopen(name, RTLD_NOW | RTLD_LOCAL);
            if (h != nullptr && dlsym(h, "dgeev_") != nullptr) {
                lib.handle = h;
                break;
            }
            if (h != nullptr) dlclose(h);
            if (!lib.tried.empty()) lib.tried += ", ";
            lib.tried += name;
        }
        if (pin) unsetenv("OPENBLAS_NUM_THREADS");
    });
    return lib;
}

/** Resolve one routine, or refuse by name with what to install. */
template <class Fn>
inline Fn resolve(const char* symbol) {
    const Library& lib = library();
    if (lib.handle == nullptr) {
        throw ExternalError(ErrorKind{"LAPACK"},
            std::string(symbol) + " requires LAPACK at run time and none could be loaded (tried " +
            lib.tried + "). Install liblapack3 or libopenblas0 (apt), lapack (dnf), or set "
            "LINE_LAPACK_LIBRARY to the library's path");
    }
    void* p = dlsym(lib.handle, symbol);
    if (p == nullptr) {
        throw ExternalError(ErrorKind{"LAPACK"},
            std::string("the loaded LAPACK has no ") + symbol +
            "; set LINE_LAPACK_LIBRARY to a complete LAPACK");
    }
    return reinterpret_cast<Fn>(p);
}

}  // namespace detail

#define LINE_LAPACK_FN(name) \
    static const name##_t fn = detail::resolve<name##_t>(#name "_"); \
    return fn
#else
#define LINE_LAPACK_FN(name) return &::name##_
#endif

/**
 * Whether a LAPACK can be reached at all, for the one caller that has a
 * non-LAPACK fallback (cache_miss_rmf's null space) and must take it on a
 * machine without the library, exactly as a build configured without LAPACK does.
 */
inline bool available() {
#ifdef LINE_MP_LAPACK_DLOPEN
    return detail::library().handle != nullptr;
#else
    return true;
#endif
}

inline dgeev_t dgeev_fn() { LINE_LAPACK_FN(dgeev); }
inline dgesvd_t dgesvd_fn() { LINE_LAPACK_FN(dgesvd); }
inline dgees_t dgees_fn() { LINE_LAPACK_FN(dgees); }
inline dtrexc_t dtrexc_fn() { LINE_LAPACK_FN(dtrexc); }
inline dtrsyl_t dtrsyl_fn() { LINE_LAPACK_FN(dtrsyl); }

#undef LINE_LAPACK_FN

inline void dgeev(const char* jobvl, const char* jobvr, const int* n, double* a, const int* lda,
                  double* wr, double* wi, double* vl, const int* ldvl, double* vr, const int* ldvr,
                  double* work, const int* lwork, int* info) {
    dgeev_fn()(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info);
}
inline void dgesvd(const char* jobu, const char* jobvt, const int* m, const int* n, double* a,
                   const int* lda, double* s, double* u, const int* ldu, double* vt,
                   const int* ldvt, double* work, const int* lwork, int* info) {
    dgesvd_fn()(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info);
}
inline void dgees(const char* jobvs, const char* sort,
                  int (*select)(const double*, const double*), const int* n, double* a,
                  const int* lda, int* sdim, double* wr, double* wi, double* vs, const int* ldvs,
                  double* work, const int* lwork, int* bwork, int* info) {
    dgees_fn()(jobvs, sort, select, n, a, lda, sdim, wr, wi, vs, ldvs, work, lwork, bwork, info);
}
inline void dtrexc(const char* compq, const int* n, double* t, const int* ldt, double* q,
                   const int* ldq, int* ifst, int* ilst, double* work, int* info) {
    dtrexc_fn()(compq, n, t, ldt, q, ldq, ifst, ilst, work, info);
}
inline void dtrsyl(const char* trana, const char* tranb, const int* isgn, const int* m,
                   const int* n, const double* a, const int* lda, const double* b, const int* ldb,
                   double* c, const int* ldc, double* scale, int* info) {
    dtrsyl_fn()(trana, tranb, isgn, m, n, a, lda, b, ldb, c, ldc, scale, info);
}

}  // namespace lapack
}  // namespace line

#endif  // LINE_MP_HAVE_LAPACK

#endif  // LINE_UTIL_LAPACK_H
