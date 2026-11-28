/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * NNPP: Lewis-Shedler thinning plus SCIATA (Liu, Kuhl, Liu and Wilson, WSC 2015).
 *
 *  - the piecewise-constant majorizer bounds lambda on a 10^4 grid (paper Case 1
 *    EPTMP and a piecewise-linear rate), and the pwlinear majorizer is exact;
 *  - the Weibull renewal base has mean 1 and SCV C;
 *  - the generated counts per cycle match mu(S) in mean, C in var/mean, and the
 *    unit-bin mean-value increments of the rate;
 *  - LDES end to end: Source(NNPP) -> Queue(Exp) -> Sink throughput equals the
 *    time-average rate;
 *  - refusals (NNPP as a service process, MVA) and a JSON round trip;
 *  - citations: the model contributes nnpp, plus sciata when C != 1.
 *
 * Seeds are fixed, so the outcome is deterministic.
 */

#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "doctest.h"
#include "line/io/model_citations.h"
#include "line/io/network_reader.h"
#include "line/io/network_writer.h"
#include "line/lang/nnpp.h"
#include "line/lang/qn/feature_set.h"
#include "line/lang/qn/network_builder.h"
#include "line/lang/qn/solver_feature_sets.h"
#include "line/solvers/ldes/ldes_engine.h"

using namespace line;
using lang::Nnpp;

namespace {

Nnpp nnpp_case1(double C) {
    return Nnpp::eptmp({3.6269}, {1.0592, 0.5}, {6.2831, 12.5664}, {-0.6193, 0.5}, 8.0, C, true, 160);
}

Nnpp nnpp_pwl() { return Nnpp::piecewise_linear({0, 2, 5, 8}, {10, 40, 5, 20}, 1.0, true, 12); }

void check_majorizer(const Nnpp& n) {
    const int G = 10000;
    for (int k = 0; k <= G; ++k) {
        const double t = n.horizon() * k / G * (1.0 - 1e-12);
        CHECK(n.majorizer_at(t) >= n.rate_at(t) - 1e-9);
    }
}

qn::Network<double> nnpp_queue(const lang::Distrib<double>& arr, double mu) {
    qn::Network<double> m("nnpp");
    const std::size_t src = m.add_source("Source");
    const std::size_t q = m.add_queue("Queue", lang::SchedStrategy::FCFS);
    const std::size_t snk = m.add_sink("Sink");
    const std::size_t c = m.add_open_class("Class1");
    m.set_arrival(src, c, arr);
    m.set_service(q, c, lang::Distrib<double>::exp_rate(mu));
    qn::RoutingMatrix<double> P;
    P.set(c, c, src, q, 1.0);
    P.set(c, c, q, snk, 1.0);
    m.link(P);
    return m;
}

lang::Distrib<double> case1_dist(double C) {
    return lang::Distrib<double>::nnpp_eptmp({3.6269}, {1.0592, 0.5}, {6.2831, 12.5664}, {-0.6193, 0.5}, 8.0,
                                             C, true, 160);
}

}  // namespace

TEST_CASE("NNPP: the majorizer bounds lambda on a 10^4 grid, Case 1 and pwlinear") {
    check_majorizer(nnpp_case1(1.0));
    check_majorizer(nnpp_pwl());
}

TEST_CASE("NNPP: the pwlinear majorizer takes the exact segment maxima") {
    const Nnpp n = nnpp_pwl();
    const std::vector<double> want = {20, 30, 40, 40, 32.0 + 2.0 / 9.0, 24.0 + 4.0 / 9.0, 16.0 + 2.0 / 3.0,
                                      8.0 + 8.0 / 9.0, 10, 40.0 / 3.0, 50.0 / 3.0, 20};
    REQUIRE(n.majorizer_rates().size() == want.size());
    for (std::size_t k = 0; k < want.size(); ++k) CHECK(n.majorizer_rates()[k] == doctest::Approx(want[k]).epsilon(1e-12));
    CHECK(n.mean_value(8.0) == doctest::Approx(155.0).epsilon(1e-12));
    CHECK(n.mean_value_majorizer() == doctest::Approx(4900.0 / 27.0).epsilon(1e-12));
}

TEST_CASE("NNPP: the Weibull renewal base has mean 1 and SCV C") {
    for (double C : {0.5, 0.75, 1.0, 1.5, 2.0}) {
        double a = 0, b = 0;
        Nnpp::weibull_for_dispersion(C, a, b);
        const double m1 = b * std::tgamma(1.0 + 1.0 / a);
        const double m2 = b * b * std::tgamma(1.0 + 2.0 / a);
        CHECK(m1 == doctest::Approx(1.0).epsilon(1e-9));
        CHECK((m2 - m1 * m1) / (m1 * m1) == doctest::Approx(C).epsilon(1e-9));
    }
}

TEST_CASE("NNPP: counts per cycle match mu(S), the dispersion and the bin increments (Case 1)") {
    for (double C : {0.5, 1.0, 2.0}) {
        const Nnpp n = nnpp_case1(C);
        std::mt19937_64 rng(12345);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        auto unif = [&]() {
            double u;
            do u = U(rng);
            while (!(u > 0.0));
            return u;
        };
        Nnpp::Stream s;
        const int K = 3000;
        std::vector<double> cnt(K, 0.0), bins(8, 0.0);
        for (;;) {
            const double t = n.next_arrival(s, unif);
            const int k = static_cast<int>(t / 8.0);
            if (k >= K) break;
            cnt[k] += 1;
            bins[std::min(7, static_cast<int>(t - 8.0 * k))] += 1;
        }
        double m = 0, v = 0;
        for (double c : cnt) m += c;
        m /= K;
        for (double c : cnt) v += (c - m) * (c - m);
        v /= (K - 1);
        CAPTURE(C);
        CHECK(m == doctest::Approx(n.mean_value(8.0)).epsilon(0.02));
        CHECK(v / m == doctest::Approx(C).epsilon(0.15));
        for (int b = 0; b < 8; ++b)
            CHECK(bins[b] / K == doctest::Approx(n.mean_value(b + 1.0) - n.mean_value(double(b))).epsilon(0.03));
    }
}

TEST_CASE("NNPP: LDES Source(NNPP) -> Queue(Exp) -> Sink throughput equals the time-average rate") {
    for (double C : {1.0, 2.0}) {
        const lang::Distrib<double> arr = case1_dist(C);
        const double rate = arr.nnpp->time_average_rate();
        qn::Network<double> m = nnpp_queue(arr, 2.0 * rate);
        ldes::LdesOptions o;
        o.seed = 23000;
        o.samples = 400000;
        const ldes::LdesResult r = ldes::ldes_engine_solve(m.get_struct(), o);
        CAPTURE(C);
        CHECK(r.TN(1, 0) == doctest::Approx(rate).epsilon(0.03));
        CHECK(r.UN(1, 0) == doctest::Approx(0.5).epsilon(0.05));
    }
}

TEST_CASE("NNPP: refused as a service process and under slotted mode") {
    {
        qn::Network<double> m("nnpp-svc");
        const std::size_t src = m.add_source("Source");
        const std::size_t q = m.add_queue("Queue", lang::SchedStrategy::FCFS);
        const std::size_t snk = m.add_sink("Sink");
        const std::size_t c = m.add_open_class("Class1");
        m.set_arrival(src, c, lang::Distrib<double>::exp_rate(1.0));
        m.set_service(q, c, case1_dist(1.0));
        qn::RoutingMatrix<double> P;
        P.set(c, c, src, q, 1.0);
        P.set(c, c, q, snk, 1.0);
        m.link(P);
        ldes::LdesOptions o;
        o.seed = 1;
        o.samples = 1000;
        CHECK_THROWS_AS(ldes::ldes_engine_solve(m.get_struct(), o), UnsupportedError);
    }
    {
        qn::Network<double> m = nnpp_queue(case1_dist(1.0), 100.0);
        ldes::LdesOptions o;
        o.seed = 1;
        o.samples = 1000;
        o.slotted = true;
        CHECK_THROWS_AS(ldes::ldes_engine_solve(m.get_struct(), o), UnsupportedError);
    }
}

TEST_CASE("NNPP: the feature is declared by LDES only, so MVA refuses it") {
    qn::Network<double> m = nnpp_queue(case1_dist(1.0), 100.0);
    const qn::NetworkStruct<double> sn = m.get_struct();
    const qn::FeatureSet used = qn::used_lang_features(sn);
    CHECK(used.has(qn::Feature::NNPP));
    const qn::SupportResult mva = qn::feature_set_supports("SolverMVA", qn::mva_feature_set("default"), used);
    CHECK_FALSE(mva.ok);
    CHECK(mva.reason.find("NNPP") != std::string::npos);
    CHECK_THROWS(qn::feature_gate("SolverMVA", qn::mva_feature_set("default"), sn));
    CHECK(qn::ldes_feature_set("default").has(qn::Feature::NNPP));
}

TEST_CASE("NNPP: JSON round trip reproduces the object") {
    const std::vector<lang::Distrib<double> > ds = {
        lang::Distrib<double>::nnpp_eptmp({3.6269}, {1.0592, 0.5}, {6.2831, 12.5664}, {-0.6193, 0.5}, 8.0, 1.5,
                                          true, 160),
        lang::Distrib<double>::nnpp_piecewise_linear({0, 2, 5, 8}, {10, 40, 5, 20}, 0.5, false, 12)};
    for (const lang::Distrib<double>& d : ds) {
        const io::detail::json j = io::detail::dist_to_json(d);
        CHECK(j.at("type").get<std::string>() == "NNPP");
        REQUIRE(j.contains("params"));
        CHECK(j.at("params").contains("rate"));
        CHECK_FALSE(j.contains("rate"));
        const lang::Distrib<double> e = io::detail::dist_from_json<double>(io::detail::json::parse(j.dump()));
        REQUIRE(e.type == lang::ProcessType::NNPP);
        REQUIRE(e.nnpp);
        const Nnpp& a = *d.nnpp;
        const Nnpp& b = *e.nnpp;
        CHECK(a.kind() == b.kind());
        CHECK(a.horizon() == b.horizon());
        CHECK(a.dispersion() == b.dispersion());
        CHECK(a.is_cyclic() == b.is_cyclic());
        CHECK(a.q() == b.q());
        CHECK(a.params() == b.params());
        CHECK(a.majorizer_rates() == b.majorizer_rates());
        CHECK(a.mean_value(a.horizon()) == b.mean_value(b.horizon()));
        CHECK(io::detail::dist_to_json(e) == j);
    }
    // A pwlinear horizon that disagrees with the last time is refused.
    io::detail::json bad = io::detail::dist_to_json(ds[1]);
    bad["params"]["horizon"] = 9.0;
    CHECK_THROWS(io::detail::dist_from_json<double>(bad));
    // Top-level fields are read when "params" is absent.
    io::detail::json flat = io::detail::dist_to_json(ds[0]);
    io::detail::json inner = flat.at("params");
    flat.erase("params");
    for (auto it = inner.begin(); it != inner.end(); ++it) flat[it.key()] = it.value();
    const lang::Distrib<double> f = io::detail::dist_from_json<double>(flat);
    REQUIRE(f.nnpp);
    CHECK(f.nnpp->params() == ds[0].nnpp->params());
}

TEST_CASE("NNPP: the model contributes the nnpp citation, plus sciata when C != 1") {
    const double mu = 40.0;
    qn::Network<double> poisson = nnpp_queue(
        lang::Distrib<double>::nnpp_piecewise_linear({0, 2, 5, 8}, {10, 40, 5, 20}, 1.0, true, 12), mu);
    qn::Network<double> sciata = nnpp_queue(
        lang::Distrib<double>::nnpp_piecewise_linear({0, 2, 5, 8}, {10, 40, 5, 20}, 0.5, true, 12), mu);
    qn::Network<double> plain = nnpp_queue(lang::Distrib<double>::exp_rate(19.375), mu);

    CHECK(io::model_citation_tokens(poisson.get_struct()) == std::vector<std::string>{"nnpp"});
    CHECK(io::model_citation_tokens(sciata.get_struct()) == std::vector<std::string>{"nnpp", "sciata"});
    CHECK(io::model_citation_tokens(plain.get_struct()).empty());

    const std::vector<io::Citation> c = io::line_citations_for_model(sciata.get_struct(), "default/ldes");
    std::vector<std::string> keys;
    for (const io::Citation& x : c) keys.push_back(x.key);
    REQUIRE(keys.size() >= 2);
    CHECK(keys[keys.size() - 2] == "lewi.shed79");
    CHECK(keys[keys.size() - 1] == "liu.ea15");
    CHECK(io::line_citations_for_model(plain.get_struct()).empty());
}
