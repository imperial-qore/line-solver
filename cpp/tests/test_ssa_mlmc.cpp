#include "doctest.h"
#include "line/solvers/ssa/ssa_mlmc_network.h"
#include "line/lang/qn/network_builder.h"

TEST_CASE("SSA MLMC corrects immigration-death leap bias") {
    line::ssa::MlmcProblem p;
    p.x0={0}; p.nu={{1,-1}};
    p.rates=[](const std::vector<double>& x){return std::vector<double>{5,2*std::max(x[0],0.0)};};
    p.observe=[](const std::vector<double>& x){return x;};
    line::ssa::MlmcOptions o; o.absTol={.25};o.pilotPaths=128;o.minPaths=256;o.levels=2;o.baseSteps=2;o.seed=734;
    auto e=line::ssa::ssa_mlmc(p,1,o);
    CHECK(std::abs(e.estimate[0]-2.5*(1-std::exp(-2)))<5*e.standardError[0]);
    CHECK(e.exactCorrectionIncluded);
    CHECK(e.pathsPerLevel.size()==4);
    CHECK(e.biasStatus=="zero-discretization-bias");
}

TEST_CASE("SSA MLMC constant rates cancel at every correction") {
    line::ssa::MlmcProblem p;
    p.x0={0};p.nu={{1}};p.rates=[](const std::vector<double>&){return std::vector<double>{4};};
    p.observe=[](const std::vector<double>& x){return x;};
    line::ssa::MlmcOptions o;o.absTol={.5};o.pilotPaths=32;o.minPaths=64;
    auto e=line::ssa::ssa_mlmc(p,1,o);
    for(std::size_t l=1;l<e.pathsPerLevel.size();++l) { CHECK(e.levelMeans[0][l]==0); CHECK(e.levelVariances[0][l]==0); }
    CHECK(std::abs(e.estimate[0]-4)<5*e.standardError[0]);
    auto again=line::ssa::ssa_mlmc(p,1,o); CHECK(e.estimate==again.estimate);
    o.refinementFactor=1; CHECK_THROWS(line::ssa::ssa_mlmc(p,1,o));
}

TEST_CASE("SSA MLMC preserves conserved population even on signed leap states") {
    line::ssa::MlmcProblem p;p.x0={10,0};p.nu={{-1,1},{1,-1}};
    p.rates=[](const std::vector<double>& x){return std::vector<double>{8*std::max(x[0],0.0),3*std::max(x[1],0.0)};};
    p.observe=[](const std::vector<double>& x){return std::vector<double>{x[0]+x[1]};};
    line::ssa::MlmcOptions o;o.pilotPaths=16;o.minPaths=16;
    auto e=line::ssa::ssa_mlmc(p,.2,o);CHECK(e.estimate[0]==10);CHECK(e.standardError[0]==0);
    e=line::ssa::ssa_mlmc(p,0,o);CHECK(e.estimate[0]==10);CHECK(e.standardError[0]==0);
}

TEST_CASE("SSA MLMC network reward getter") {
    line::qn::Network<double> model("MLMC");
    auto source=model.add_source("source"),delay=model.add_delay("delay"),sink=model.add_sink("sink");
    auto c=model.add_open_class("jobs");
    model.set_arrival(source,c,line::lang::Distrib<double>::exp_rate(5));
    model.set_service(delay,c,line::lang::Distrib<double>::exp_rate(2));
    line::qn::RoutingMatrix<double> routing;routing.set(source,delay,1);routing.set(delay,sink,1);model.link(routing);
    model.set_reward("jobs",[](const std::vector<double>& x){return x[1];});
    line::ssa::SsaOptions s;s.method="mlmc";s.seed=23;
    line::ssa::MlmcOptions o;o.absTol={.4};o.pilotPaths=64;o.minPaths=128;o.levels=1;
    auto e=line::ssa::solver_ssa_get_tran_reward(model.get_struct(),s,{1},"jobs",o).at(0);
    CHECK(e.names==std::vector<std::string>{"jobs"});
    CHECK(std::abs(e.estimate[0]-2.5*(1-std::exp(-2)))<5*e.standardError[0]);
    CHECK_THROWS(line::ssa::solver_ssa_get_tran_reward(model.get_struct(),s,{1},"absent",o));
}

TEST_CASE("SSA MLMC exact correction removes large coarse grid bias") {
    line::ssa::MlmcProblem p;p.x0={0};p.nu={{1,-1}};
    p.rates=[](const std::vector<double>& x){return std::vector<double>{5,2*std::max(x[0],0.0)};};
    p.observe=[](const std::vector<double>& x){return x;};
    line::ssa::MlmcOptions o;o.absTol={.2};o.pilotPaths=128;o.minPaths=256;o.levels=0;o.baseSteps=1;o.seed=28;
    auto exact=line::ssa::ssa_mlmc(p,1,o);
    double truth=2.5*(1-std::exp(-2));
    CHECK(std::abs(exact.estimate[0]-truth)<5*exact.standardError[0]);
    CHECK(exact.levelMeans[0].back()<-2);
}

TEST_CASE("SSA MLMC closed multiclass switching conserves population") {
    line::qn::Network<double> model("closed MLMC");
    auto a=model.add_delay("a"),b=model.add_queue("b",line::lang::SchedStrategy::PS);
    auto c=model.add_closed_class("c",6,a),d=model.add_closed_class("d",0,a);
    model.set_service(a,c,line::lang::Distrib<double>::exp_rate(1));
    model.set_service(a,d,line::lang::Distrib<double>::exp_rate(2));
    model.set_service(b,c,line::lang::Distrib<double>::exp_rate(1));
    model.set_service(b,d,line::lang::Distrib<double>::exp_rate(2));
    line::qn::RoutingMatrix<double> routing;
    routing.set(c,d,a,b,1);routing.set(d,c,b,a,1);routing.set(d,d,a,b,1);routing.set(c,c,b,a,1);
    model.link(routing);model.set_reward("total",[](const std::vector<double>& x){return std::accumulate(x.begin(),x.end(),0.0);});
    line::ssa::SsaOptions s;s.method="mlmc";
    line::ssa::MlmcOptions o;o.pilotPaths=8;o.minPaths=8;o.levels=1;
    auto e=line::ssa::solver_ssa_get_tran_reward(model.get_struct(),s,{.5},"total",o).at(0);
    CHECK(e.estimate[0]==6);CHECK(e.standardError[0]==0);
}
