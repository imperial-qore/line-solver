/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * `solve_avg` (examples/example_util.cpp) answers a MAP-only refusal through
 * `getAvg`'s map_env image, as MATLAB's `getAvgTable` and the public facade's
 * `avg_table` do. It used to call the bare MVA / NC / fluid runners, so an
 * example solving M/MAP/1 with MVA threw where its reference printed a table.
 * Lives in line-dev.git because it exercises the examples library.
 */
#include <cmath>

#include "doctest.h"
#include "example_util.h"
#include "gallery/gallery.h"
#include "line/solvers/map_env.h"
#include "line/solvers/map_env_stages.h"
#include "line/solvers/mva/solver_mva_runner.h"

namespace qn = line::qn;
namespace mva = line::mva;
namespace solvers = line::solvers;
using line::Matrix;
using line::examples::AvgTable;
using line::examples::Net;
using line::examples::solve_avg;
using line::examples::gallery_mmap1;
using line::examples::gallery_mmapk;

namespace {

void check_finite(const AvgTable& t) {
    REQUIRE_FALSE(t.QLen.empty());
    for (std::size_t i = 0; i < t.QLen.size(); ++i) {
        CHECK(std::isfinite(t.QLen[i]));
        CHECK(std::isfinite(t.Tput[i]));
    }
}

}  // namespace

TEST_CASE("example_util solve_avg: MVA on M/MAP/1 goes through the map_env image") {
    Net m = gallery_mmap1();
    const qn::NetworkStruct<double>& sn = m.get_struct();
    mva::MvaOptions opt;
    const Matrix<double> init;
    // The bare runner refuses the MAP, which is what made the funnel necessary.
    CHECK_THROWS(mva::solver_mva_run_analyzer(sn, opt, init));

    const AvgTable t = solve_avg("MVA", m);
    check_finite(t);
    const mva::AvgResult<double> ref = solvers::run_avg<double>(
        sn, "SolverMVA", qn::mva_feature_set(mva::resolve_method(sn, opt.method), sn), solvers::MapEnvConfig(),
        [&opt, &init](const qn::NetworkStruct<double>& s) { return mva::solver_mva_run_analyzer(s, opt, init); },
        solvers::mva_stage_fn(opt), opt.method);
    CHECK(t.method == ref.actualmethod);
    CHECK(t.get("QLen", "myQueue", "myClass") == doctest::Approx(ref.QN(1, 0)).epsilon(1e-12));
}

TEST_CASE("example_util solve_avg: NC and FLD on M/MAP/1 go through the map_env image") {
    Net m = gallery_mmap1();
    check_finite(solve_avg("NC", m));
    check_finite(solve_avg("FLD", m));
}

TEST_CASE("example_util solve_avg: gallery_mmapk is overloaded, so the image reports Inf as MATLAB does") {
    // map_rand_23000 has mean 3.0094 against Exp(1) arrivals and k = 2: rho = 1.50. QLen = Inf is the right
    // answer, matching MATLAB getAvgTable on the same matrices, not a fault of the env image.
    Net m = gallery_mmapk();
    const AvgTable t = solve_avg("MVA", m);
    CHECK(std::isinf(t.get("QLen", "myQueue", "myClass")));
    CHECK(t.get("Util", "myQueue", "myClass") == doctest::Approx(1.0));
}
