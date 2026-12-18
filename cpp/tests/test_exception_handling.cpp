/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#include "doctest.h"

#include "line/io/lqn_json_reader.h"
#include "line/io/marshal.h"
#include "line/io/network_reader.h"
#include "line/io/workflow_reader.h"
#include "line/lang/qn/network_builder.h"
#include "line/solvers/ag/ag_exec.h"
#include "line/solvers/auto/solver_auto.h"
#include "line/solvers/sens/solver_sens_table.h"
#include "line/solvers/wrappers/ldes/solver_ldes.h"
#include "line/solvers/wrappers/lqns/lqns_qnsolver.h"
#include "line/util/line_timeout.h"
#include "line/util/subprocess.h"

#include <atomic>
#include <fstream>
#include <sstream>

using namespace line;

TEST_CASE("a nested solve inherits the parent's timeout latch") {
    auto outer = util::timeout_arm(60.0);
    util::timeout_trip();
    {
        auto inner = util::timeout_arm(60.0);
        CHECK(util::timeout_tripped());
        CHECK_THROWS_AS(util::timeout_check("child"), NumericError);
    }
    CHECK(util::timeout_tripped());
}

#ifndef _WIN32
TEST_CASE("subprocess deadline survives a closed output pipe") {
    const auto result = util::capture({"sh", "-c", "printf done; exec >&-; exec sleep 3"}, 1);
    CHECK(result.out == "done");
    CHECK(result.timedOut);
    CHECK(result.exitCode == -1);
    const auto normal = util::capture({"sh", "-c", "exec >&-; exit 23"}, 1);
    CHECK_FALSE(normal.timedOut);
    CHECK(normal.exitCode == 23);
}
#endif

TEST_CASE("sensitivity restores the original model when a perturbed solve fails") {
    qn::Network<double> model("repairmen");
    const auto delay = model.add_delay("Delay");
    const auto queue = model.add_queue("Queue", lang::SchedStrategy::PS);
    const auto cls = model.add_closed_class("C", 3, delay);
    model.set_service(delay, cls, lang::Distrib<double>::exp_rate(1));
    model.set_service(queue, cls, lang::Distrib<double>::exp_rate(2));
    qn::RoutingMatrix<double> routing;
    routing.set(cls, cls, delay, queue, 1);
    routing.set(cls, cls, queue, delay, 1);
    model.link(routing);
    auto sn = model.get_struct();
    const auto q = queue - 1;  // both nodes in this model are stations
    int calls = 0, fail_on = 2, resets = 0;
    sens::SensOptions options;
    options.method = "fd";
    options.step = 0.1;
    SUBCASE("forward") {}
    SUBCASE("central down-step") { options.scheme = "central"; fail_on = 3; }
    SUBCASE("tuned simulation with a failing reset") {
        options.scheme = "central";
        options.simulation = true;
        options.step = -1;
        options.replicate = [&](std::size_t, std::size_t pairs) {
            if (!pairs) { ++resets; throw InternalError("reset failed"); }
        };
    }
    auto solve = [&]() {
        if (++calls == fail_on) throw NumericError(ErrorKind{"Timeout"}, "budget exhausted");
        mva::MvaSolution<double> result;
        result.Tp = result.U = result.R = result.Q = sn.rates;
        return result;
    };
    CHECK_THROWS_WITH_AS(sens::solver_sensitivity_table<double>(sn, options, false, solve),
                         "budget exhausted", NumericError);
    CHECK(calls == fail_on);
    CHECK(sn.service[q][0].rate() == 2);
    CHECK(sn.rates(q, 0) == 2);
    CHECK(sn.scv(q, 0) == 1);
    CHECK_FALSE(sn.disabled[q][0]);
    if (options.simulation) CHECK(resets == 1);

    options = sens::SensOptions{};
    options.method = "fd";
    fail_on = 0;
    const auto retry = sens::solver_sensitivity_table<double>(sn, options, false, solve);
    REQUIRE(retry.rows.size() == 1);
    CHECK(retry.rows[0].dTput == doctest::Approx(1.0));
    CHECK(sn.rates(q, 0) == 2);
}

TEST_CASE("parallel AG preserves the worker exception and joins the other workers") {
    std::vector<Matrix<double>> generators(2);
    std::vector<std::vector<double>> probabilities(2);
    std::atomic<bool> finished{false};
    auto gen = [](std::size_t k) {
        if (k == 0) throw NumericError(ErrorKind{"Singular"}, "singular generator");
        return Matrix<double>();
    };
    auto solve = [&](const Matrix<double>&, std::size_t) {
        finished = true;
        return std::vector<double>();
    };
    CHECK_THROWS_WITH_AS(ag::ag_sweep_parallel<double>(2, 2, gen, solve, generators, probabilities),
                         "singular generator", NumericError);
    CHECK(finished.load());
}

TEST_CASE("qnsolver honors verbatim labels and rejects malformed metrics") {
    lqns::detail::ParsedRow row;
    CHECK_FALSE(lqns::detail::parse_row("Station, $Q, $R, $U, $X", 1, &row));
    REQUIRE(lqns::detail::parse_row("Station, $Queue, inf, 2, 0, 1", 1, &row));
    CHECK(row.station == "Station, $Queue");
    CHECK(std::isinf(row.Q.at(0)));
    for (const char* data : {"Queue,1,0.1x,0,1", "Queue,1,0,1", "Queue,1,,0,1"})
        CHECK_THROWS_AS(lqns::detail::parse_row(data, 1, &row), ExternalError);
}

TEST_CASE("reported LINE ids survive worker transport and local marshalling") {
    const UnsupportedError malformed(ErrorKind{"bad-kind"}, "invalid identifier");
    CHECK(std::string(io::error_id(malformed)) == "line:internal");
    const auto doc = nlohmann::json{{"error", "bad model"}, {"errorId", "LINE:input:Model"}};
    CHECK_THROWS_AS(ldes::parse_ldes_result(doc), InputError);
    CHECK_THROWS_AS(throw_reported_error(reported_error_id("Error: [LINE:numerical:Timeout] expired"),
                                        "expired"), NumericError);
    CHECK_NOTHROW(throw_reported_error("LINE:unknown:Type", "foreign diagnostic"));
}

TEST_CASE("malformed model JSON is an input error at the reader") {
    std::istringstream truncated("{");
    CHECK_THROWS_AS(io::detail::read_model_document(truncated, "stdin"), InputError);
    CHECK_THROWS_AS(io::build_network_from_json<double>(nlohmann::json{{"type", 42}}), InputError);
    const std::string malformed = R"({"model":{"type":42}})";
    util::TempDir temp("model-type");
    const auto path = temp.file("model.json");
    std::ofstream(path) << malformed;
    CHECK_FALSE(io::is_layered_json(path));
    CHECK_FALSE(io::is_layered_json_text(malformed));
    const auto layered = nlohmann::json::parse(R"({"type":"LayeredNetwork","hosts":[{"name":42}]})");
    CHECK_THROWS_AS(io::build_lqn_model_from_json<double>(layered), InputError);
    const auto workflow = nlohmann::json::parse(R"({"type":"Workflow","activities":[{"name":42}]})");
    CHECK_THROWS_AS(io::build_workflow_from_json<double>(workflow), InputError);
}

TEST_CASE("AUTO retries only eligible families for an exact or simulation request") {
    qn::Network<double> model("closed");
    const auto station = model.add_queue("Queue", lang::SchedStrategy::PS);
    const auto cls = model.add_closed_class("C", 2, station);
    model.set_service(station, cls, lang::Distrib<double>::exp_rate(1));
    qn::RoutingMatrix<double> routing;
    routing.set(cls, cls, station, station, 1);
    model.link(routing);
    const auto& sn = model.get_struct();
    using namespace autosolver;
    const auto exact = auto_proposed_solvers(sn, "getCdfRespT", AutoMode::EXACT);
    REQUIRE(exact.size() == 1);
    CHECK(exact.front() == AutoSolver::CTMC);
    const auto simulators = auto_proposed_solvers(sn, "getAvgTable", AutoMode::SIM);
    REQUIRE_FALSE(simulators.empty());
    for (auto solver : simulators) CHECK((solver == AutoSolver::SSA || solver == AutoSolver::LDES));
}
