/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_NC_SOLVER_NC_RUNNER_H
#define LINE_SOLVERS_NC_SOLVER_NC_RUNNER_H

/**
 * @file
 * @ingroup line_solvers
 * The SolverNC class surface: `@@SolverNC/runAnalyzer.m` and the gates around it.
 *
 * What sits here rather than in the dispatch is everything that happens BEFORE
 * and AFTER one inner solve: the method whitelist, the structural gates, the
 * MULTISERVER-TO-LOAD-DEPENDENCE conversion, the conversions from response time
 * to residence time and from throughput to arrival rate, and the metric filter.
 *
 * THE MULTISERVER CONVERSION IS THE INTERESTING PART, and it belongs here and
 * not in an analyzer. A c-server station is rewritten as the rate lattice
 * mu(n) = min(n, c), which routes the model to `solver_ncld` and is EXACT,
 * whereas leaving it alone routes it to `solver_nc` and Seidmann's
 * approximation. The reference does the rewrite on 'exact' and 'is' always, and
 * on 'default' only for the two-station Delay-plus-multiserver shape (which is
 * every SolverLN layer submodel), and only when the model is product-form --
 * a non-product-form model has no exact load-dependent solution, so it is sent
 * to 'comom' instead. The server count is deliberately KEPT: utilization is the
 * fraction of the c servers busy, and c is not recoverable from min(1:Nt, c)
 * once the population is below it.
 *
 * The metric filter is shared with SolverMVA verbatim (`filter_metric`,
 * `sn_get_residt_from_respt`, `sn_get_arvr_from_tput` in `solver_mva_runner.h`)
 * because `@@NetworkSolver/getAvg` is solver-independent: it is the same code
 * path for both solvers in the reference.
 */

#include "line/util/line_console.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "line/api/qsys/qsys_mm1k_loss.h"
#include "line/api/pfqn/pfqn_panaceald.h"
#include "line/api/sn/sn_predicates.h"
#include "line/api/sn/sn_reducible_chain.h"
#include "line/lang/qn/network_struct.h"
#include "line/lang/qn/solver_feature_sets.h"
#include "line/solvers/cache_metrics.h"
#include "line/solvers/mva/fj_driver.h"
#include "line/solvers/mva/fj_ht.h"
#include "line/solvers/mva/fj_mmt.h"
#include "line/solvers/mva/sn_chain.h"
#include "line/solvers/mva/solver_mva_runner.h"
#include "line/solvers/nc/nc_dispatch.h"
#include "line/solvers/nc/solver_nc_cache.h"
#include "line/solvers/nc/solver_nc_cacheqn.h"
#include "line/solvers/nc/solver_nc_cacheqn_retrieval.h"
#include "line/solvers/nc/solver_nc_cftp.h"
#include "line/solvers/nc/solver_nc_lossn.h"
#include "line/solvers/nc/solver_nc_spn.h"
#include "line/solvers/nc/solver_nc_mem.h"
#include "line/solvers/nc/solver_nc_oi.h"
#include "line/solvers/nc/solver_nc_matching.h"
#include "line/solvers/nc/solver_nc_dps.h"
#include "line/solvers/nc/solver_nc_retrieval.h"
#include "line/solvers/nc/nc_types.h"
#include "line/util/error.h"
#include "line/solvers/method_registry.h"

namespace line {
namespace nc {

/**
 * Port of `SolverNC.listValidMethods`.
 *
 * A LISTED NAME MUST ACTUALLY RUN, or be refused with a message that names the
 * missing analyzer. `erlangfp` and `mci` (the loss-network Erlang fixed point
 * and its Monte Carlo counterpart) DO run: a Finite Capacity Region is now
 * representable -- `sn.regions` and `Network::add_region` -- and
 * `solver_nc_lossn_analyzer` claims the model above the product-form and
 * multiserver gates. A model that is not a loss network still reaches the
 * refusal further down, which is the honest outcome and different from silently
 * solving a model with its region ignored. `comomld` is not in the reference's
 * list; it is accepted because the reference selects it internally from
 * 'default'. `ms` names the same lossn_manjunath transform as `exact` on a loss
 * network (solver_nc_lossn.h's own method name alias) and was missing here, which
 * blocked it before it ever reached the analyzer that already accepts it.
 */
inline std::vector<std::string> list_valid_methods() {
    // the names and their order are this solver's row of the method registry (doc/line-methods.json)
    return ::line::method_registry::methods("NC");
}

/**
 * Port of `SolverNC.isStochasticMethod`.
 *
 * NC is deterministic except for the Monte Carlo integrators, the logistic
 * sampler, the importance-sampling estimators and the Chen-O'Cinneide Markov
 * chain Monte Carlo method, whose answer depends on the seed. The name is TOKENIZED on `.` and `/` so that a runtime-resolved name
 * such as `default/imci` and a prefixed one such as `nc.ls` classify alike.
 */
inline bool is_stochastic_method(const std::string& method) {
    std::string tok;
    std::vector<std::string> toks;
    for (char ch : method) {
        if (ch == '.' || ch == '/') {
            toks.push_back(tok);
            tok.clear();
        } else {
            tok += static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
        }
    }
    toks.push_back(tok);
    for (const std::string& t : toks)
        if (t == "mci" || t == "imci" || t == "ls" || t == "sampling" || t == "is" ||
            t == "mcmc")
            return true;
    return false;
}

/**
 * Port of `SolverNC.resolveMethod`: `default` is NOT resolved ahead of the run.
 *
 * Every route the default dispatch takes (Morrison, the OI convolution, the
 * cache and loss-network families, comom, the cubature) is gated as `default`
 * itself, which is what `nc_method_refusal` and the feature set answer. Until
 * MATLAB's 2026-09-05 change this resolved an open non-Markovian model to `mem`,
 * mirroring a dispatch the run had stopped taking (mem on explicit request
 * only), so the gate asked mem's questions about a run that took the
 * product-form path. The identity is kept as a function so findSolver's
 * resolution step names every family's rule in one place.
 */
template <class T>
std::string resolve_method(const qn::NetworkStruct<T>& /*L*/, const std::string& method) {
    return method;
}

/** Port of `runAnalyzerChecks`' method gate: an unlisted method is refused. */
inline void check_method(const std::string& method) {
    const std::vector<std::string> valid = list_valid_methods();
    if (std::find(valid.begin(), valid.end(), method) != valid.end()) return;
    throw UnsupportedError(ErrorKind{"Method"}, "SolverNC: the '" + method + "' method is unsupported by this solver");
}

namespace detail {

/** Is there a node of this type? */
template <class T>
bool has_node_type(const qn::NetworkStruct<T>& sn, qn::NodeType ty) {
    for (const qn::NodeDef& nd : sn.nodes)
        if (nd.nodetype == ty) return true;
    return false;
}

/**
 * The cache-metric assemblers now live in `line/solvers/cache_metrics.h`, beside
 * the struct they build, because SolverMVA's cache branches need the identical
 * rule. Re-exported into this namespace so the call sites below read unchanged.
 */
using solvers::cache_metrics_of;
using solvers::cache_metrics_of_matrix;

/**
 * Rewrite every finite multiserver station as the rate lattice mu(n)=min(n,c).
 * Port of `nc_lld_from_nservers.m`.
 *
 * On an open or mixed model the row only has to reach the largest finite
 * server count c (and the closed population), because min(n,c) is constant
 * beyond c and `solver_ncld` holds the last column; its mixed route
 * (`pfqn_ncldmx`) is then exact. That conversion is made only for an
 * UNBUDGETED caller, the 'exact' arm: the budgeted 'default' arms keep
 * Seidmann's approximation on an open or mixed model, as they always have.
 *
 * @param unbudgeted true on the 'exact' arm, which converts open and mixed
 *                   models too
 * @return false when the conversion does not apply (an open or mixed model
 *         for a budgeted caller, or a closed model with no population), in
 *         which case the reference leaves the model alone
 */
template <class T>
bool multiserver_to_lld(qn::NetworkStruct<T>& sn, bool unbudgeted = false) {
    double Nt = 0.0;
    bool hasOpen = false;
    for (const qn::JobClass& c : sn.classes) {
        if (std::isinf(c.population))
            hasOpen = true;
        else
            Nt += c.population;
    }
    if (hasOpen && !unbudgeted) return false;
    std::size_t n = static_cast<std::size_t>(std::llround(Nt));
    if (hasOpen) {
        // width = max(1, closed population, largest finite c)
        n = std::max<std::size_t>(1, n);
        for (std::size_t i = 0; i < sn.nstations; ++i) {
            const double c = sn.stations[i].nservers;
            if (std::isfinite(c))
                n = std::max(n, static_cast<std::size_t>(std::llround(c)));
        }
    }
    if (n < 1) return false;
    for (std::size_t i = 0; i < sn.nstations; ++i) {
        std::vector<T> lld(n, num_traits<T>::from_int(1));
        const double c = sn.stations[i].nservers;
        if (std::isfinite(c) && c > 1.0)
            for (std::size_t k = 1; k <= n; ++k)
                lld[k - 1] =
                    num_traits<T>::from_double(std::min<double>(static_cast<double>(k), c));
        sn.stations[i].lldscaling = lld;
    }
    return true;
}

/**
 * Resolves `NcSolverOptions::multiserver` into the handling this solver
 * implements: `default`, `seidmann` or `lld`.
 *
 * Unknown values -- the SolverMVA approximations NC has no counterpart for
 * (`softmin`, `conway`, `krzesinski`, `suri`, `erlang`) -- resolve to `default`
 * rather than throwing, because one options object is commonly reused across
 * solvers. They are NOT honoured silently: `warning`, when given, receives the
 * text the other three codebases pass to `line_warning`. The port has no
 * `line_warning` channel, so a warning travels on `NcSolution::warning`, which
 * `line-cli` prints to stderr; see `NcSolution::warning`.
 */
inline std::string nc_multiserver_policy(const std::string& requested,
                                         std::string* warning = nullptr) {
    if (requested.empty() || requested == "default") return "default";
    if (requested == "seidmann") return "seidmann";
    if (requested == "lld" || requested == "exact" || requested == "loaddep" ||
        requested == "load-dependent")
        return "lld";
    if (warning != nullptr)
        *warning = "SolverNC does not implement config.multiserver='" + requested +
                   "' (it is a SolverMVA approximation); using 'default'. SolverNC accepts "
                   "'default', 'seidmann' and 'lld'.";
    return "default";
}

/**
 * The per-chain population lattice `prod(1+Nchain)`, which prices the exact
 * enumeration `solver_ncld` performs.
 */
template <class T>
double nc_population_lattice(const qn::NetworkStruct<T>& sn) {
    double lattice = 1.0;
    if (!sn.chains.empty()) {
        // sn.chains is (nchains x nclasses) as vector<vector<bool>>, not a Matrix
        for (std::size_t c = 0; c < sn.chains.size(); ++c) {
            double popc = 0.0;
            for (std::size_t r = 0; r < sn.nclasses && r < sn.chains[c].size(); ++r)
                if (sn.chains[c][r]) {
                    const double v = sn.classes[r].population;
                    if (std::isfinite(v)) popc += v;
                }
            lattice *= (1.0 + popc);
        }
    } else {
        for (const qn::JobClass& c : sn.classes)
            if (std::isfinite(c.population)) lattice *= (1.0 + c.population);
    }
    return lattice;
}

}  // namespace detail

/**
 * Is the closed model in NORMAL USAGE, the domain of the Mitra-McKenna PANACEA
 * asymptotic expansion (J. ACM 33(3), 1986)?
 *
 * Normal usage asks that every queueing centre absorb the load the think
 * stations offer it: with rho_j0 = Ztot(j) the aggregate think demand of chain
 * j, r_ij = L_ij / rho_j0 and mu_i(Ntot) the saturation rate,
 *
 *     alpha_i = 1 - (sum_j N_j r_ij) / mu_i(Ntot) > 0     at every centre i.
 *
 * Outside it the {phi(n)} series DIVERGES, which is why `pfqn_panaceald` returns
 * NaN there and `pfqn_ncld` turns that NaN into a refusal rather than a warning.
 * It is a property of the DEMANDS and not of a declared construct, so it has no
 * feature-registry name and cannot live in `nc_feature_set`.
 *
 * The rates are the ones `solver_ncld` would build: one for an ordinary single
 * server, min(n, c) for a finite multiserver (the conversion the runner performs
 * on the 'panald' arm), and the declared lldscaling row when the model sets
 * one. An infinite server is a think station and feeds Ztot.
 *
 * `seidmann` selects which of the two shapes the demands take on the way to the
 * expansion. false (default) is the load-dependent lattice form above, what
 * `pfqn_panaceald` receives. true is the load-INDEPENDENT form of the 'pana' arm
 * of `pfqn_nc`, which `solver_nc` reaches through Seidmann's approximation: a
 * c-server centre enters as demand L/c with mu_i(n) = 1 and its remainder
 * L(c-1)/c is added to the think demand, so a multiserver model may be in normal
 * usage in one form and not in the other.
 */
template <class T>
bool nc_is_normal_usage(const qn::NetworkStruct<T>& sn, bool seidmann = false) {
    if (sn.has_open_classes()) return true;  // no rho_j0 to expand around
    const std::size_t M = sn.nstations, C = sn.nchains;
    const std::vector<double> Nchain = detail::chain_population(sn);
    double NtD = 0.0;
    for (std::size_t c = 0; c < C; ++c)
        if (std::isfinite(Nchain[c])) NtD += Nchain[c];
    const std::size_t Nt = static_cast<std::size_t>(std::llround(NtD));
    if (Nt < 1) return true;  // the empty network: G = 1, nothing to expand

    const mva::ChainDemands<T> d = mva::sn_get_demands_chain(sn);

    std::vector<double> Ztot(C, 0.0);
    for (std::size_t i = 0; i < M; ++i) {
        const double nserv = sn.stations[i].nservers;
        for (std::size_t c = 0; c < C; ++c) {
            const double L = num_traits<T>::to_double(d.Lchain(i, c));
            if (std::isinf(nserv))
                Ztot[c] += L;
            else if (seidmann && nserv > 1.0)
                Ztot[c] += L * (nserv - 1.0) / nserv;  // Seidmann's surrogate delay
        }
    }
    for (std::size_t c = 0; c < C; ++c)
        if (Nchain[c] > 0.0 && !(Ztot[c] > 0.0))
            return false;  // no think station on a populated chain's route

    for (std::size_t i = 0; i < M; ++i) {
        const double nserv = sn.stations[i].nservers;
        if (std::isinf(nserv)) continue;
        const std::vector<T>& lld = sn.stations[i].lldscaling;
        double muK;
        // Seidmann's split: demand L/c at a unit-rate centre
        const double lscale = (seidmann && nserv > 1.0) ? 1.0 / nserv : 1.0;
        if (seidmann)
            muK = 1.0;
        else if (!lld.empty())
            muK = num_traits<T>::to_double(lld[std::min(Nt, lld.size()) - 1]);
        else if (nserv > 1.0)
            muK = std::min(static_cast<double>(Nt), nserv);
        else
            muK = 1.0;
        if (!(muK > 0.0) || !std::isfinite(muK)) return false;
        double lambda = 0.0;
        for (std::size_t c = 0; c < C; ++c)
            if (Ztot[c] > 0.0)
                lambda += num_traits<T>::to_double(d.Lchain(i, c)) * lscale / Ztot[c] * Nchain[c];
        if (!(1.0 - lambda / muK > 0.0)) return false;
    }
    // Every centre cleared the test; a model with no queueing centre at all
    // reaches here too, and there the delay-only constant is exact.
    if (seidmann) return true;
    // Normal usage is necessary, not sufficient: pfqn_panaceald also declines
    // when the retained terms of its asymptotic series do not decrease, which
    // happens at small populations close to saturation. The run evaluates the
    // constant at N and at every N-e_r, so the report asks the kernel itself at
    // those populations instead of restating its rule.
    std::vector<std::size_t> qrows;
    for (std::size_t i = 0; i < M; ++i)
        if (!std::isinf(sn.stations[i].nservers)) qrows.push_back(i);
    if (qrows.empty()) return true;
    Matrix<double> Lq(qrows.size(), C, 0.0), muq(qrows.size(), Nt, 1.0);
    for (std::size_t a = 0; a < qrows.size(); ++a) {
        const std::size_t i = qrows[a];
        const double nserv = sn.stations[i].nservers;
        const std::vector<T>& lld = sn.stations[i].lldscaling;
        for (std::size_t c = 0; c < C; ++c) Lq(a, c) = num_traits<T>::to_double(d.Lchain(i, c));
        for (std::size_t k = 0; k < Nt; ++k) {
            if (!lld.empty())
                muq(a, k) = num_traits<T>::to_double(lld[std::min(k, lld.size() - 1)]);
            else if (nserv > 1.0)
                muq(a, k) = std::min(static_cast<double>(k + 1), nserv);
        }
    }
    std::vector<int> Nint(C, 0);
    for (std::size_t c = 0; c < C; ++c)
        Nint[c] = std::isfinite(Nchain[c]) ? static_cast<int>(std::llround(Nchain[c])) : 0;
    if (!pfqn::pfqn_panaceald(Lq, Nint, Ztot, muq).normalUsage) return false;
    for (std::size_t c = 0; c < C; ++c) {
        if (Nint[c] <= 0) continue;
        std::vector<int> Nr = Nint;
        --Nr[c];
        if (!pfqn::pfqn_panaceald(Lq, Nr, Ztot, muq).normalUsage) return false;
    }
    return true;
}

/**
 * Is Birman-Kogan load concealment ('lc'/'lc.ue') degenerate on this model?
 * True when a populated closed chain with no think demand has its whole demand
 * at one queueing station that another populated chain also visits: that
 * station is always busy and the concealment's residual capacity for the other
 * chains is zero. Mirrors the MATLAB nc_method_refusal block.
 */
template <class T>
bool nc_lc_concealment_degenerate(const qn::NetworkStruct<T>& sn) {
    const std::size_t M = sn.nstations, C = sn.nchains;
    const std::vector<double> Nchain = detail::chain_population(sn);
    std::vector<bool> popd(C, false);
    bool any = false;
    for (std::size_t c = 0; c < C; ++c) {
        popd[c] = std::isfinite(Nchain[c]) && Nchain[c] > 0.0;
        any = any || popd[c];
    }
    if (!any) return false;
    const mva::ChainDemands<T> d = mva::sn_get_demands_chain(sn);
    for (std::size_t c = 0; c < C; ++c) {
        if (!popd[c]) continue;
        double Lz = 0.0;
        std::size_t at = 0, count = 0;
        for (std::size_t i = 0; i < M; ++i) {
            const double L = num_traits<T>::to_double(d.Lchain(i, c));
            if (std::isinf(sn.stations[i].nservers)) {
                Lz += L;
            } else if (L > 0.0) {
                at = i;
                ++count;
            }
        }
        if (Lz > 0.0 || count != 1) continue;
        for (std::size_t s2 = 0; s2 < C; ++s2)
            if (s2 != c && popd[s2] && num_traits<T>::to_double(d.Lchain(at, s2)) > 0.0)
                return true;
    }
    return false;
}

/**
 * How many queueing (non-infinite-server) stations carry demand from a CLOSED
 * chain?
 *
 * That is the row count L reaches `pfqn_nc` and `pfqn_comomrm_ld` with, once the
 * delay rows have been folded into Z and the zero-demand rows dropped. Zero when
 * the model has no closed population at all.
 */
template <class T>
std::size_t nc_closed_queueing_stations(const qn::NetworkStruct<T>& sn) {
    const std::size_t M = sn.nstations, C = sn.nchains;
    const std::vector<double> Nchain = detail::chain_population(sn);
    bool any_closed = false;
    std::vector<bool> closed(C, false);
    for (std::size_t c = 0; c < C; ++c) {
        closed[c] = std::isfinite(Nchain[c]) && Nchain[c] > 0.0;
        if (closed[c]) any_closed = true;
    }
    if (!any_closed) return 0;

    const mva::ChainDemands<T> d = mva::sn_get_demands_chain(sn);
    std::size_t nq = 0;
    for (std::size_t i = 0; i < M; ++i) {
        if (std::isinf(sn.stations[i].nservers)) continue;
        for (std::size_t c = 0; c < C; ++c)
            if (closed[c] &&
                std::fabs(num_traits<T>::to_double(d.Lchain(i, c))) > GlobalConstants::FineTol) {
                ++nq;
                break;
            }
    }
    return nq;
}

/**
 * May `method` run on this model? "" when it may, otherwise the reason it may
 * not, in the words the runner refuses with.
 *
 * ONE PREDICATE, TWO CALLERS. `solver_nc_solve` asks it once, ahead of the
 * dispatch, and throws on a non-empty answer; `auto_family_refusal` asks it so
 * that `auto_find_solver` never offers a (family, method) pair that would throw,
 * and so that the ranking never delegates to one. Two copies of these rules is
 * precisely how the report and the run drift apart, which is the failure this
 * function exists to prevent, so a new rule goes here and not at a call site.
 *
 * ONLY WHAT THE FEATURE REGISTRY CANNOT NAME LIVES HERE. A feature set declares
 * what the method ACCEPTS, so it can refuse a model for HAVING a construct and
 * never for lacking one: "closed population only" and "no think time" are said
 * in `qn::nc_feature_set` by dropping OpenClass and SchedStrategy_INF, while
 * "requires a cache", "requires state-dependent routing", "requires a loss
 * network", "requires exactly two stations" and "requires normal usage" have no
 * such form and are decided here.
 *
 * `for_report` says WHICH QUESTION IS BEING ASKED, and for two method names the
 * two questions have different answers:
 *
 *   true  -- "should `auto_find_solver` offer this pair?" A pair that comes back
 *            as a table of zeros must not be offered, so the answer is no.
 *   false -- "what does the reference DO when asked for it by name?" For 'mmint2'
 *            and 'gleint' outside their shape the reference deliberately WARNS AND
 *            RETURNS A ZERO TABLE (pfqn_nc.m, case {'mmint2','gleint'}: lG = [] and
 *            return, unconditionally), and a caller who names the method keeps that
 *            answer -- which is what `test_nc.cpp` pins.
 *
 * THE ASYMMETRY IS A RULING, NOT AN OVERSIGHT (2026-07-25, reaffirmed when this
 * gate was added): the report answers "should this be offered" and the run answers
 * "what does the reference do". 'comomld' is NOT in that bucket --
 * `pfqn_comomrm_ld` refuses "The solver accepts at most a single queueing station."
 * natively -- so it is refused on both paths.
 *
 * @param sn         the refreshed struct
 * @param method     the concrete method name
 * @param slotted    true on the discrete-time route, which answers for itself
 * @param for_report true when the caller is the report, false when it is the run
 * @param multiserver the caller's config.multiserver; empty when the caller
 *                    passes no options (the report), which reads as 'default'
 */
template <class T>
std::string nc_method_refusal(const qn::NetworkStruct<T>& sn, const std::string& method,
                              bool slotted = false, bool for_report = true,
                              const std::string& multiserver = std::string()) {
    const std::string m = method.empty() ? std::string("default") : method;

    // The discrete-time route answers for itself: `solver_nc_dt` decides
    // admissibility on the slot lattice, and every gate below is written about a
    // continuous-time queueing network.
    if (slotted) return "";

    // -- perfect sampling --------------------------------------------------
    // The sampler's structural predicate is the whole of its envelope: a
    // closed single-class Gordon-Newell network, which excludes every shape the
    // rules below route (DPS, SDR, Petri nets, OI, caches, regions).
    if (m == "cftp" || m == "cftp.approx") return solver_nc_cftp_supports(sn);

    // -- discriminatory processor sharing ---------------------------------
    // Morrison's heavy-usage expansion is the ONLY NC route that can see the DPS
    // weights; every other method builds a product-form normalizing constant
    // that silently drops them and answers with the egalitarian-PS network,
    // which is a wrong number rather than a coarse one.
    if (nc_is_dps_model(sn)) {
        if (m != "default" && m != "morrison")
            return "SolverNC: method '" + m +
                   "' cannot represent the DPS weights of a discriminatory processor-sharing "
                   "station; it would return the egalitarian-PS network. Use method 'default' or "
                   "'morrison' (npfqn_dps_morrison), SolverMVA, SolverFLD or SolverCTMC.";
        return "";
    }
    if (sn_has_dps(sn))
        // A DPS station outside Morrison's shape. SchedStrategy_DPS is declared
        // in the feature set because a boolean feature cannot express "this shape
        // only"; this is that imperative half.
        return "SolverNC analyzes a discriminatory processor-sharing station only in the shape "
               "Morrison's expansion is derived for: a CLOSED network of exactly two stations, one "
               "infinite-server (think) station and one single-server DPS station, exponential "
               "service, each class visiting the two equally often. Use SolverMVA, SolverFLD or "
               "SolverCTMC for any other DPS model.";
    if (m == "morrison")
        // The method named on a model that is not the shape at all -- not even a
        // DPS station in it. Left ungated it reaches no route of its own and
        // falls through to the ordinary normalizing-constant path, which would
        // answer the product-form model UNDER THE CALLER'S LABEL.
        return "SolverNC: method 'morrison' is the heavy-usage expansion of a CLOSED network of "
               "exactly two stations, one infinite-server (think) station and one single-server DPS "
               "station with exponential service, which this model is not. Remove the method option "
               "to let SolverNC choose, or use SolverMVA, SolverFLD or SolverCTMC.";

    // -- Krzesinski state-dependent routing -------------------------------
    // An SDR model is intercepted by `solver_nc_sdr` whatever the method says,
    // so reaching the second test means the model declares none.
    if (!sn.sdr.branch.empty()) return "";
    if (m == "sdr" || m == "sdr.mva")
        return "SolverNC: method '" + m +
               "' requires state-dependent routing, which this model does not declare.";

    // -- stochastic Petri net ---------------------------------------------
    // A net is served only by the MDD-rec route, and none of the gates below --
    // written about stations, capacities and the queueing-network product form --
    // says anything about a net. `spn_pf` decides its product-form class, by name.
    for (std::size_t ind = 0; ind < sn.nodes.size(); ++ind)
        if (sn.nodes[ind].nodetype == lang::NodeType::Place) {
            if (m != "default" && m != "rec")
                return "solver_nc: a stochastic Petri net is solved by the MDD-rec route; method '" +
                       m + "' is a normalizing-constant algorithm for queueing networks. Use 'rec' "
                       "or 'default'";
            return "";
        }

    // -- order-independent stations ---------------------------------------
    // Every method other than the four listed reads the single-job rate mu([r])
    // of an OI station: the rank rate mu(n) is silently dropped and the answer is
    // that of an ordinary queue.
    // What each OI route then refuses on its own shape is `nc_oi_refusal`
    // (nc_oi_refusal.m), asked here as the reference asks it, so the report
    // never offers a pair the run refuses: the sampler needs a closed network,
    // a finite buffer at an open OI station is a loss queue that only the
    // isolated Source -> OI -> Sink shape answers, a Fork or a declared
    // load/class/joint dependence has no OI route.
    // A Matching (FCFM) node has one route, the exact product form of Comte
    // (2022) through qsys_match_fcfm, which takes no method of its own.
    if (sn_is_matching_model(sn)) {
        if (m != "default" && m != "exact")
            return "SolverNC: method '" + m +
                   "' has no route for a Matching node; use method 'default' or 'exact' "
                   "(qsys_match_fcfm), or SolverCTMC.";
        return sn_matching_refusal(sn);
    }

    if (nc_is_oi_model(sn)) {
        if (m != "default" && m != "exact" && m != "is" && m != "sampling")
            return "SolverNC: method '" + m +
                   "' cannot represent the rank rate mu(n) of an order-independent station; use "
                   "method 'default' or 'exact' (pfqn_ncoi), 'is', SolverMVA, or SolverCTMC.";
        return (m == "is" || m == "sampling") ? nc_oi_refusal(sn, "pas") : nc_oi_refusal(sn, "oi");
    }

    // -- caches -------------------------------------------------------------
    // 'rayint' and 'spm' both name the SPM saddle point of a cache (and, on a
    // retrieval model, the ray/WKB delayed-hit expansion), so they are admissible
    // here and nowhere else. Three cache routes, three name sets
    // (nc_method_refusal.m):
    //   Source-Cache-Sink     solver_nc_cache_analyzer switches on exact / sampling
    //                         and sends EVERY other name to the SPM saddle point;
    //   open retrieval cache  solver_nc_retrieval_analyzer reads 'rayint' and
    //                         answers every other name with the exact recurrences;
    //   cache-queueing        the cache takes exact or SPM and the name is handed to
    //                         the network solve, where pfqn_nc has no arm for
    //                         'rayint'/'spm' on a closed chain.
    // cache_prob_erec, which 'exact' uses on the first and the third, is exact for
    // the exchangeable (RR/FIFO) family only.
    for (std::size_t ind = 0; ind < sn.nodes.size(); ++ind)
        if (sn.nodes[ind].nodetype == qn::NodeType::Cache) {
            const auto itp = sn.nodeparam.find(ind + 1);
            const bool has_retrieval =
                itp != sn.nodeparam.end() && itp->second.retrieval_capacity > 0;
            bool has_source = false;
            for (std::size_t j = 0; j < sn.nodes.size(); ++j)
                if (sn.nodes[j].nodetype == qn::NodeType::Source) has_source = true;
            if (nc_is_noreentrant_cache(sn)) {
                if (m != "default" && m != "exact" && m != "sampling" && m != "rayint" && m != "spm")
                    return "Method '" + m + "' has no route on a Source-Cache-Sink model: "
                           "solver_nc_cache_analyzer would answer it with the SPM saddle point under "
                           "that name. Use 'default' (or 'spm'/'rayint'), 'exact' or 'sampling'.";
            } else if (has_retrieval && has_source) {
                if (m != "default" && m != "exact" && m != "rayint")
                    return "Method '" + m + "' has no route on a delayed-hit retrieval cache: "
                           "solver_nc_retrieval_analyzer would answer it with the exact recurrences "
                           "under that name. Use 'default', 'exact' or 'rayint'.";
            } else if ((m == "rayint" || m == "spm") && sn.nclosedjobs() > 0) {
                return "Method '" + m + "' names the SPM saddle point of an isolated cache; on an "
                       "integrated cache-queueing model the name is handed to the network solve, "
                       "where pfqn_nc has no arm for it. Use 'default' (SPM cache, default network) "
                       "or 'exact'.";
            }
            if (m == "exact" && !has_retrieval && itp != sn.nodeparam.end() &&
                itp->second.replacestrat != lang::ReplacementStrategy::RR &&
                itp->second.replacestrat != lang::ReplacementStrategy::FIFO)
                return "NC does not support exact solution of the specified cache replacement "
                       "policy; use the default (approximate) method or SolverCTMC.";
            return "";
        }
    if (m == "rayint" || m == "spm")
        return "SolverNC: method " + m +
               " names the SPM saddle point of a cache and, on a retrieval model, the ray/WKB "
               "delayed-hit expansion; this model declares no Cache node.";

    // -- loss networks and finite capacity regions --------------------------
    if (nc_is_lossn_model(sn)) {
        // solver_nc_lossn_analyzer switches on its seven method names and would answer any
        // other name with the residue transform ('exact') under that name.
        std::string ml = m;
        for (char& ch : ml) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
        if (ml != "default" && ml != "exact" && ml != "ms" && ml != "erlangfp" && ml != "asy" &&
            ml != "rec" && ml != "mci")
            return "Method '" + m + "' has no route on a loss network, which "
                   "solver_nc_lossn_analyzer would answer with the residue transform under that "
                   "name. Use 'default', 'exact' (or 'ms'), 'rec', 'erlangfp', 'asy' or 'mci'.";
        return "";
    }
    if (nc_has_lossn_shape(sn))
        return "SolverNC: the Finite Capacity Region holds a single infinite server but does not "
               "apply DROP to every class; holding an arrival back (WAITQ) or blocking the server "
               "(BAS/BBS/RSRD) keeps the job in the region while it waits, which the Erlang loss "
               "model has no state for -- use DROP, or SolverCTMC/SolverJMT";
    if (m == "erlangfp")
        return "SolverNC: the 'erlangfp' Erlang fixed point applies only to a loss network, which "
               "is an open model whose single Delay sits inside a Finite Capacity Region under a "
               "DROP rule; this model declares no such region (see nc_is_lossn_model)";
    if (m == "ms")
        return "SolverNC: method 'ms' is admissible only on a loss network (open model, one DROP "
               "region holding a single Delay).";
    if (m == "asy")
        return "SolverNC: method 'asy' is admissible only on a loss network (open model, one DROP "
               "region holding a single Delay).";
    if (m == "rec")
        return "SolverNC: method rec is the MDD-rec route, admissible on a stochastic Petri net or "
               "on a loss network (open model, one DROP region holding a single Delay); this model "
               "is neither.";
    if (!sn.regions.empty())
        return "SolverNC: this model applies a Finite Capacity Region to queueing stations, whose "
               "aggregate population limit no normalizing-constant algorithm here enforces; only "
               "the loss network -- one region over a single infinite server, DROP on every "
               "class -- is solvable. Use SolverCTMC or SolverJMT, or setCapacity for a "
               "single-station limit";

    // -- the maximum-entropy route reads ONE service law ----------------------
    // `solver_nc_mem` builds Kouvatsos's GE/GE/1/N from the first two moments of a
    // SINGLE service law -- neither it nor `solver_nc_mem_supports` mentions
    // lldscaling, cdscaling or jdscaling -- so a station declaring one is answered
    // with the UNSCALED queue. That is worse than it looks: 'mem' is also the one
    // name exempt from the binding-capacity gate, so on a finite buffer it is the
    // last route standing and the silent answer is the one the caller gets. A
    // method that cannot read a declared field has no feature name for it.
    if (m == "mem") {
        for (std::size_t i = 0; i < sn.nstations; ++i)
            if (!sn.stations[i].lldscaling.empty() ||
                static_cast<bool>(sn.stations[i].cdscaling) ||
                static_cast<bool>(sn.stations[i].jdscaling))
                return "SolverNC: method 'mem' is the maximum-entropy GE/GE/1/N of "
                       "solver_nc_mem, which reads the first two moments of ONE service law and "
                       "cannot apply a declared load-, class- or joint-dependent rate. Use "
                       "SolverMVA, SolverCTMC or SolverLDES";
    }

    // -- class-dependent rates: closed only -----------------------------------
    // A cdscaling station diverts the whole model, on every route and whatever
    // the method, to `solver_nc_conv`, Sauer's multichain convolution. That
    // recursion is defined on the CLOSED population lattice and holds no position
    // for an open chain, so the analyzer throws there. The rule is a CONJUNCTION
    // -- class dependence AND an open chain -- which a boolean feature set cannot
    // express, so it lives here; said here as well as at the run so the report
    // and the run agree. BOTH dependences, since 2026-09-13: `solver_ncld` now
    // diverts on `jdscaling` as well, `solver_nc_conv` folding eta into the same
    // handle, so the joint-dependent model lands on the same closed lattice.
    if (sn.has_open_classes()) {
        for (std::size_t i = 0; i < sn.nstations; ++i)
            if (static_cast<bool>(sn.stations[i].cdscaling) ||
                static_cast<bool>(sn.stations[i].jdscaling))
                return "SolverNC: class- or joint-dependent rates are solved by the convolution "
                       "of solver_nc_conv, Sauer's multichain recursion on the CLOSED population "
                       "lattice, which holds no position for an open chain; this model is open "
                       "or mixed. Use SolverMVA, SolverCTMC or SolverLDES";
    }
    // The convolution reads `nservers` only to tell a delay from a queue and
    // never reads `lldscaling`: a c-server or load-dependent station beside a
    // class-dependent one would be solved as a single fixed-rate server.
    // Refused rather than answered wrongly, the same pattern as the residual FCR
    // above. A COUNT and a CONJUNCTION, so no feature set can say it
    // (nc_method_refusal.m:347).
    {
        bool any_cd = false, any_multi = false, any_lld = false;
        for (std::size_t i = 0; i < sn.nstations; ++i) {
            if (static_cast<bool>(sn.stations[i].cdscaling) ||
                static_cast<bool>(sn.stations[i].jdscaling))
                any_cd = true;
            const double c = sn.stations[i].nservers;
            if (std::isfinite(c) && c > 1.0) any_multi = true;
            if (!sn.stations[i].lldscaling.empty()) any_lld = true;
        }
        if (any_cd && (any_multi || any_lld))
            return "SolverNC: class- or joint-dependent rates are solved by the convolution of "
                   "solver_nc_conv, which reads no server count above one and no load-dependent "
                   "rate lattice; fold the multiserver capacity into the class-dependent handle, "
                   "or use SolverMVA or SolverCTMC";
    }

    // -- PANACEA's domain ----------------------------------------------------
    // Normal usage is a property of the demands rather than of a declared
    // construct, so it has no feature name; an open chain is refused earlier by
    // the closed-population feature set of the load-dependent evaluators.
    //
    // BOTH TOKENS ARE GATED, because `pfqn_ncld` evaluates 'pana' and
    // 'panald' with the SAME `pfqn_panaceald` -- its case label covers both --
    // so on a model carrying a rate lattice the load-INDEPENDENT name reaches the
    // load-dependent expansion and throws with it. Off that lattice 'pana'
    // takes its own `pfqn_nc` arm, which warns and returns an empty constant
    // rather than throwing, so it is left alone there. CLASS-dependent scaling
    // diverts the whole model to `solver_nc_conv`, which never reads the method
    // at all -- and only class-dependent, because that is the one `solver_ncld`
    // diverts on in this port; a joint-dependent model still reaches the kernel.
    if ((m == "pana" || m == "panald") && !sn.has_open_classes()) {
        bool diverted_to_conv = false, any_lld = false;
        for (std::size_t i = 0; i < sn.nstations; ++i) {
            if (static_cast<bool>(sn.stations[i].cdscaling) ||
                static_cast<bool>(sn.stations[i].jdscaling))
                diverted_to_conv = true;
            if (!sn.stations[i].lldscaling.empty()) any_lld = true;
        }
        const bool reaches_ld_kernel = (m == "panald") || any_lld;
        if (!diverted_to_conv && reaches_ld_kernel && !nc_is_normal_usage(sn)) {
            const std::string why =
                "the model is not in normal usage, or the retained terms of the 'panald' "
                "asymptotic series do not decrease at this population, so the expansion does "
                "not apply. Use 'exact', 'clw' or an approximate load-dependent method instead.";
            if (m == "pana")
                return "SolverNC: method 'pana' reaches the load-dependent kernel on this "
                       "model, where pfqn_ncld evaluates it as 'panald', and " + why;
            return "SolverNC: " + why;
        }
        // Off the lattice 'pana' is gated for the REPORT ONLY, like 'mmint2':
        // `pfqn_panacea` returns NaN outside normal usage and `pfqn_nc` answers with
        // an empty constant, so the run renders an empty table under that name.
        // The question is asked in the Seidmann form `solver_nc` hands `pfqn_nc`.
        if (for_report && !diverted_to_conv && !reaches_ld_kernel &&
            !nc_is_normal_usage(sn, /*seidmann=*/true))
            return "SolverNC: the model is not in normal usage, so the 'pana' asymptotic "
                   "expansion does not apply (pfqn_panacea returns NaN and the analyzer an "
                   "empty table). Use 'exact', 'clw' or 'default' instead.";
    }

    // -- Birman-Kogan load concealment -----------------------------------------
    // `pfqn_bklc` solves each chain as a single-chain network on the RESIDUAL
    // capacity 1 - (sum of the other chains' utilizations) of every station. A
    // closed chain whose whole demand sits at ONE queueing station with no think
    // demand (a SelfLoopingClass, or a chain routed only there) keeps that
    // station busy all the time, so its single-chain MVA takes X = A/L and the
    // residual left to every other chain sharing the station is zero. Those
    // chains then collapse to X ~ FineTol and R ~ 1e7 (R = 6.7e7 against an exact
    // 2.0 on a repairman model with a two-job SelfLoopingClass at its queue): a
    // structural limit of the approximation, refused on both paths.
    if ((m == "lc" || m == "lc.ue") && nc_lc_concealment_degenerate(sn))
        return "SolverNC: method '" + m + "' (Birman-Kogan load concealment) does not apply: "
               "a closed chain with no think time is confined to a single queueing station "
               "shared with other chains, so that station is always busy and the residual "
               "capacity the concealment hands the other chains is zero. Use 'exact', "
               "'default' or another approximate method instead.";

    // -- the single-queueing-station recursions --------------------------------
    // Two families are stated for a model with a delay and ONE queueing station,
    // and neither can say so with a feature name: it is a COUNT, and a feature
    // set has no arithmetic. `pfqn_nc` states it for 'mmint2'/'gleint' in those
    // words and `pfqn_comomrm_ld` refuses with "The solver accepts at most a
    // single queueing station." 'comom' is the same recursion at fixed rates:
    // `pfqn_nc` refuses it on a multiclass model with more than one queue, and on
    // a single-class one the queue-length step augments the model with an
    // auxiliary class and refuses there, so the rule is the station count alone.
    //
    // The count is taken over the CLOSED chains only, and the rule is inactive
    // without a closed population, because `pfqn_nc` answers an open network with
    // the exact open formulas BEFORE its method switch -- the method name is never read
    // there, so a purely open model with three queues runs these names correctly
    // today and must go on doing so.
    // 'mmint2' and 'gleint' are gated for the REPORT ONLY: `pfqn_nc` answers them
    // with an empty constant and the caller renders a table of zeros, which is a
    // pair the report must not offer and a run the reference nonetheless performs.
    // See `for_report` above.
    if (m == "comom" || m == "comomld" || (for_report && (m == "mmint2" || m == "gleint"))) {
        const std::size_t nq = nc_closed_queueing_stations(sn);
        if (nq > 1) {
            if (m == "comomld")
                return "SolverNC: method 'comomld' is the load-dependent CoMoM recursion, and "
                       "pfqn_comomrm_ld accepts at most a single queueing station; this model has " +
                       std::to_string(nq) + ".";
            if (m == "comom")
                return "SolverNC: method 'comom' is the CoMoM recursion of pfqn_comomrm, which "
                       "accepts at most a single queueing station; this model has " +
                       std::to_string(nq) + ". Use 'default' or 'ca' for an exact normalizing "
                       "constant, or SolverJMT with method 'jmva.recal'.";
            return "SolverNC: the '" + m +
                   "' method requires a model with a delay and a single queueing station; this "
                   "model has " + std::to_string(nq) + ".";
        }
    }

    // -- 'exact' outside its domain ------------------------------------------
    if (m == "exact") {
        bool multi = false;
        for (std::size_t i = 0; i < sn.nstations; ++i)
            if (std::isfinite(sn.stations[i].nservers) && sn.stations[i].nservers > 1.0) multi = true;
        // An open or mixed multiserver model IS served exactly: the 'exact' arm
        // represents each c-server station as mu(n)=min(n,c) (multiserver_to_lld,
        // unbudgeted) and solver_ncld's mixed route solves it. Only
        // config.multiserver='seidmann' keeps the surrogate on this arm, and the
        // surrogate is not exact (nc_method_refusal.m).
        if (multi && sn.has_open_classes() &&
            detail::nc_multiserver_policy(multiserver) == "seidmann")
            return "solver_nc_analyzer: the NC solver cannot provide exact solutions for open "
                   "or mixed multiserver queueing networks under config.multiserver='seidmann'. "
                   "Remove the 'exact' option or the config.multiserver setting";
        // The fork-join fixed point hands nc_dispatch the MMT image, whose parallelism rides on
        // OPEN auxiliary classes, so the inner model is mixed (nc_method_refusal.m:462).
        if (multi && detail::has_node_type(sn, qn::NodeType::Fork))
            return "SolverNC: NC solver cannot provide exact solutions for a fork-join model with a "
                   "multiserver station: the fork-join transformation carries the parallelism as "
                   "open auxiliary classes, so the inner model is mixed. Remove the 'exact' option.";
    }
    if (m == "exact") {
        // nc_method_refusal.m: the load-dependent analyzer (reached by a scaling row
        // or, after multiserver_to_lld, by a c-server station) interpolates a
        // fractional population between its integer neighbours, which is an
        // approximation, so it refuses the exactness the caller asked for by name.
        bool scaling = false, multiserver = false, fractional = false;
        for (std::size_t i = 0; i < sn.nstations; ++i) {
            const auto& st = sn.stations[i];
            if (!st.lldscaling.empty() || static_cast<bool>(st.cdscaling) ||
                static_cast<bool>(st.jdscaling))
                scaling = true;
            if (std::isfinite(st.nservers) && st.nservers > 1.0) multiserver = true;
        }
        for (const qn::JobClass& c : sn.classes)
            if (std::isfinite(c.population) &&
                std::fabs(c.population - std::floor(c.population)) > GlobalConstants::FineTol)
                fractional = true;
        if ((scaling || multiserver) && fractional)
            return "SolverNC: NC load-dependent solver cannot provide exact solutions for "
                   "fractional populations.";
    }
    return "";
}


/**
 * The gates, the multiserver conversion and the dispatch of
 * `@@SolverNC/runAnalyzer.m`, without the metric filter.
 *
 * Kept separate so that the reported log normalizing constant comes from the
 * SAME model the metrics do: reaching the dispatch without the conversion above
 * would evaluate the constant of the Seidmann-approximated network while the
 * table reported the load-dependent one.
 *
 * A model with a Fork is solved through the shared fork-join fixed point
 * (`fj_driver.h`), which drives `nc_dispatch` as its inner solve on the
 * transformed model; a model without one runs the dispatch exactly once.
 */
template <class T>
NcSolution<T> solver_nc_solve(const qn::NetworkStruct<T>& L_in, const NcSolverOptions& opt_in) {
    check_method(opt_in.method);
    // a closed chain whose (station,class) routing has several closed sets would be
    // normalized over all of them at once; see sn_reducible_chain.h
    {
        const std::string redWhy = api::sn_reducible_chain_refusal(L_in);
        if (!redWhy.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverNC: " + redWhy);
    }
    // THE PERFECT SAMPLER, intercepted ahead of every other gate and route, as
    // `@SolverNC/runAnalyzer.m` does right after getStruct. Its own structural
    // predicate is asked FIRST, so a caller reads "the cftp method supports
    // closed models only" rather than a bare "(feature: OpenClass)", and it is
    // asked here in the run as well as in the report, so skipping the report
    // cannot bypass it. The routes below (DPS, OI, cache, loss network,
    // multiserver rewrite) have nothing to say about a balance-function draw.
    if (opt_in.method == "cftp" || opt_in.method == "cftp.approx") {
        const std::string why = solver_nc_cftp_supports(L_in);
        if (!why.empty()) throw UnsupportedError(ErrorKind{"Model"}, why);
        qn::feature_gate("SolverNC", qn::nc_feature_set(opt_in.method), L_in);
        if constexpr (num_traits<T>::has_transcendental) {
            return solver_nc_cftp_solution(solver_nc_cftp(L_in, opt_in));
        } else {
            throw UnsupportedError(ErrorKind{"Arithmetic"},
                "SolverNC(cftp): the cftp methods draw random states and form the station "
                "balance functions in the log domain, neither of which exists in exact rational "
                "arithmetic");
        }
    }
    // runAnalyzerChecks' universal feature gate, AFTER the method gate. Gated on
    // `L_in`, before multiserver_to_lld rewrites lldscaling. NC DECLARES Region,
    // so a loss network passes straight through to the imperative split below.
    qn::feature_gate("SolverNC", qn::nc_feature_set(opt_in.method), L_in);

    // SolverNC.supportsModelMethod's product-form rule, which runAnalyzer asks on the USER model: a fork-join
    // has no product form, so 'exact'/'is'/'panald' are refused before the transform below hides the fork.
    // Asked BEFORE nc_method_refusal, since NetworkSolver's support check runs ahead of runAnalyzer.
    // OI/PAS stations are exempt, as in the reference.
    if (L_in.has_fork() && (opt_in.method == "exact" || opt_in.method == "is" || opt_in.method == "panald") &&
        !L_in.has_product_form()) {
        bool oi = false;
        for (const qn::Station<T>& st : L_in.stations)
            if (st.sched == qn::SchedStrategy::OI || st.sched == qn::SchedStrategy::PAS) oi = true;
        if (!oi)
            throw UnsupportedError(ErrorKind{"Structure"},
                "SolverNC: method '" + opt_in.method + "' requires a product-form solution; use "
                "SolverCTMC for an exact answer, or 'comom', which applies Seidmann's "
                "approximation, for an approximate one");
    }

    // THE STRUCTURAL METHOD GATE, asked once and in one place.
    //
    // `nc_method_refusal` holds every rule of the form "this method has no route
    // on this model": the DPS shape, state-dependent routing, the Petri net, the
    // order-independent rank rate, the cache and loss-network tokens, PANACEA's
    // normal usage. `auto_family_refusal` asks the SAME function, which is what
    // keeps `auto_find_solver` from offering a pair that would throw here.
    {
        // for_report=false: this is the RUN, and it asks what the reference DOES
        // rather than what the report should offer. The two answers differ for
        // 'mmint2'/'gleint', which `pfqn_nc` answers with an empty constant and a
        // zero table; see `nc_method_refusal`.
        const std::string refusal =
            nc_method_refusal(L_in, opt_in.method, nc_is_slotted(opt_in), /*for_report=*/false,
                              opt_in.multiserver);
        if (!refusal.empty()) throw UnsupportedError(ErrorKind{"Structure"}, refusal);
    }

    NcSolverOptions opt = opt_in;
    qn::NetworkStruct<T> L = L_in;
    NcSolution<T> res;

    // Discrete time before every other gate: the slot lattice is a property of
    // the MODEL, not of a method, and the imperative gates below (finite
    // capacity, the multiserver-to-lldscaling rewrite, the load-dependence
    // routing) all assume a continuous time scale. `solver_nc_dt` refuses a
    // model outside the discrete-time product form rather than falling through.
    if (nc_is_slotted(opt)) return solver_nc_dt(L, opt);

    // THE STRUCTURAL FINITE-CAPACITY GATE, port of `@@SolverNC/SolverNC.m:180-188`.
    //
    // It was missing here, and its absence was not a missing message: a closed
    // two-queue model with setCapacity(1) on the second station SOLVED, and
    // reported the UNCONSTRAINED product-form answer (QLen 0.852459/1.147541,
    // the values of the same model with no buffer at all) where MATLAB, the JAR
    // and python all refuse by name. A wrong number, silently, is the failure
    // mode `check_binding_capacity` exists to stop -- SolverMVA has called it
    // since the port (`mva_check_finite_capacity`) and NC never did.
    //
    // AFTER THE SLOTTED RETURN, as in the reference: a finite buffer on a
    // Bernoulli server is the loss system of Daduna's corollary 2.8, which
    // `solver_nc_dt` solves exactly, so this gate must not see it.
    //
    // TWO EXEMPTIONS. mem.blocking represents the buffer as a censored
    // GE/GE/c/0;N queue and therefore DOES honour it. The single-station
    // M/M/1/K with tail drop is answered exactly by the `qsys_mm1k_loss` branch
    // in `nc_dispatch`, ported 2026-09-13; before that this port had no such
    // branch and the shape was refused here, while `nc_feature_set` advertised
    // FiniteCapacity for 'default'/'exact' on a route that did not exist.
    //
    // IT READS `opt.method`, NOT `resolve_method`, and the difference is not
    // cosmetic. `nc_dispatch` reaches the MEM algorithm on the literal name --
    // `if (opt.method == "mem")` -- and nothing on the solve path resolves
    // `default` into it, so exempting a `default` run because `resolve_method`
    // would have called it `mem` skips the gate and then dispatches somewhere
    // that does NOT honour the buffer. That is the very failure this gate
    // exists to stop. (The reference gates on its resolved method and its
    // analyzer reads `options.method` directly, so MATLAB has the same seam;
    // do not copy it.)
    {
        bool mem_blocking = false;
        if (opt.method == "mem") {
            const MemSupport ms = solver_nc_mem_supports(L);
            mem_blocking = ms.supported && ms.blocking;
        }
        const bool mm1k_closed_form =
            (opt.method == "default" || opt.method == "exact") && api::sn_is_mm1k_loss(L);
        // The isolated order-independent loss queue likewise (qsys_oi_loss,
        // sn_is_oi_loss), reached through the OI route (SolverNC.m).
        const bool oi_loss =
            (opt.method == "default" || opt.method == "exact") && api::sn_is_oi_loss(L);
        // The Matching node's capacity is part of its own product form (the
        // loss version of qsys_match_fcfm), so it is honoured, not ignored.
        const bool matching = sn_is_matching_model(L);
        if (!mem_blocking && !mm1k_closed_form && !oi_loss && !matching)
            qn::check_binding_capacity("SolverNC", L);
    }

    if (L.has_fork()) {
        // The transform turns the fork into a router, the join into a delay and
        // the branches into auxiliary open classes. `nc_dispatch` then sees a
        // plain mixed network, which is why none of the specialised NC routes
        // has to know about forks.
        mva::FjMmt<T> tr = mva::fj_fork_join_transform(L, opt.fork_join);
        std::vector<T> lam(tr.V.classes.size() + 1,
                           num_traits<T>::from_double(GlobalConstants::FineTol));
        mva::MvaOptions mopt;
        mopt.method = opt.method;
        mopt.tol = opt.tol;
        mopt.iter_tol = opt.iter_tol;
        mopt.iter_max = opt.iter_max;
        mopt.fork_join = opt.fork_join;
        mopt.base_has_fork = true;
        NcSolverOptions inner = opt;
        inner.base_has_fork = true;
        std::string am, wn;
        res.sol = mva::fj_fixed_point(L, tr, lam, mopt, [&inner, &am, &wn](qn::NetworkStruct<T>& V) {
            const NcSolution<T> d = nc_dispatch(V, inner);
            am = d.actualmethod;
            wn = d.warning;
            return d.sol;
        }, &res.warning);
        res.actualmethod = am;
        // the last inner solve's own warning, ahead of the fixed point's
        if (!wn.empty()) res.warning = res.warning.empty() ? wn : wn + " " + res.warning;
        return res;
    } else {
        // Closed think+DPS network -> Morrison's heavy-usage generating-function
        // expansion, the DEFAULT for that shape. Intercepted FIRST, ahead of every
        // other branch: "SchedStrategy_DPS" is now inside the solver's reach, and
        // each of the branches below would silently drop the weights and answer
        // with the egalitarian-PS network. Not a product-form route: lG is NaN.
        if (nc_is_dps_model(L)) return solver_nc_dps_analyzer(L, opt);
        // The four refusal arms that used to follow -- another method on a DPS
        // model, a DPS station outside Morrison's shape, "morrison" on a model with
        // no DPS station at all, and "sdr"/"sdr.mva" on a model declaring no
        // state-dependent routing -- moved into `nc_method_refusal` above, with
        // their wording unchanged.

        // Single-station M/M/1/K with tail drop: exact probability-based loss
        // analysis off the M/M/1/K stationary distribution (runAnalyzer.m:397).
        // Intercepted here for the same reason the loss network is: the buffer
        // makes `has_product_form` say no, so the 'exact' gate below would
        // refuse the one truncated shape that does keep a product form over its
        // single station. 'mem' asked by name never reaches this (it is claimed
        // above); every other name is refused by `nc_method_refusal`, since the
        // closed form reads none.
        // Order-independent networks (closed, open, mixed, and the isolated OI
        // loss queue) are intercepted AHEAD of the M/M/1/K closed form, as
        // `@SolverNC/runAnalyzer.m` orders them: a single-class OI loss queue is
        // also an M/M/1/K shape, and the closed form would read only mu([1]).
        // They also precede the multiserver-to-lldscaling rewrite below: an OI
        // station is multiserver but is not a plain min(n,c) load-dependent
        // station, so the rewrite would send it down a path that cannot
        // represent its rate function.
        // A Matching (FCFM) node: the exact FCFM product form (Comte 2022).
        if (sn_is_matching_model(L) && (opt.method == "default" || opt.method == "exact"))
            return solver_nc_matching_analyzer(L);
        if (nc_is_oi_model(L) && (opt.method == "default" || opt.method == "exact"))
            return solver_nc_oi_analyzer(L, opt);

        if ((opt.method == "default" || opt.method == "exact") && api::sn_is_mm1k_loss(L)) {
            const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
            const std::size_t M = L.nstations;
            const std::size_t src = mva::detail::station_of_type(L, qn::NodeType::Source);
            const std::size_t q = mva::detail::station_of_type(L, qn::NodeType::Queue);
            const std::size_t qstateful = L.stateful_of_station(q);
            const T Vq = L.visits[0](qstateful - 1, 0);
            const T lambda = T(L.rates(src - 1, 0) * Vq);
            const T mu = L.rates(q - 1, 0);
            const T rho = T(lambda / mu);
            const double Kcap = L.cap[q - 1];
            const unsigned Kint = static_cast<unsigned>(std::llround(Kcap));
            const T Ploss = qsys::qsys_mm1k_loss(lambda, mu, Kint).lossProbability;
            const T Tq = T(lambda * (one - Ploss));  // carried throughput
            T Lsys = zero;
            if (std::fabs(num_traits<T>::to_double(rho) - 1.0) < 1e-10) {
                Lsys = num_traits<T>::from_double(Kcap / 2.0);  // L'Hopital limit at rho = 1
            } else {
                // K is a capacity, so the exponent is an INTEGER: num_pow_int stays exact
                // at T = Rational, where pow(rational, rational) does not exist at all.
                const T Kp1 = num_traits<T>::from_int(static_cast<int>(Kint) + 1);
                const T rKp1 = num_pow_int(rho, Kint + 1);
                Lsys = T(rho / (one - rho) - Kp1 * rKp1 / (one - rKp1));
            }
            NcSolution<T> lout;
            mva::MvaSolution<T>& ls = lout.sol;
            ls.Q = Matrix<T>(M, 1, zero);
            ls.U = Matrix<T>(M, 1, zero);
            ls.R = Matrix<T>(M, 1, zero);
            ls.Tp = Matrix<T>(M, 1, zero);
            ls.X.assign(1, zero);
            ls.C.assign(1, zero);
            ls.method = "mm1k.loss";
            ls.iter = 1;
            ls.lG = 0.0;  // a closed form, not a convolution: no normalizing constant is formed
            ls.R(q - 1, 0) = T(Lsys / Tq);  // per-visit response time, by Little
            ls.Q(q - 1, 0) = Lsys;
            ls.U(q - 1, 0) = T(Tq / mu);  // single-server utilization
            ls.Tp(q - 1, 0) = Tq;         // carried (effective) rate
            ls.Tp(src - 1, 0) = lambda;   // offered arrival rate
            ls.X[0] = Tq;                 // system throughput = carried rate
            ls.C[0] = T(ls.R(q - 1, 0) * Vq);
            lout.actualmethod = "mm1k.loss";
            return lout;
        }

        // A loss network is intercepted above the gates below: it is judged by
        // has_product_form on the 'exact' path and its infinite server would be
        // run through the multiserver-to-lldscaling rewrite, neither of which
        // applies to a model whose only dynamics are the region's admission rule.
        if (nc_is_lossn_model(L)) return solver_nc_lossn_analyzer(L, opt).sol;

        // A stochastic Petri net takes the MDD-rec route: the reachable set
        // lives in a decision diagram and the product form supplies the rates,
        // so none of the queueing-network gates below say anything about it.
        // `spn_pf` is where a net's product-form class is decided, by name.
        for (std::size_t ind = 0; ind < L.nodes.size(); ++ind)
            if (L.nodes[ind].nodetype == lang::NodeType::Place)
                return solver_nc_spn_analyzer(L, opt).sol;

        bool multiserver = false;
        for (const qn::Station<T>& st : L.stations)
            if (std::isfinite(st.nservers) && st.nservers > 1.0) multiserver = true;
        bool anyLld = false;
        for (const qn::Station<T>& st : L.stations)
            if (!st.lldscaling.empty()) anyLld = true;

        // How this model's finite multiserver stations are represented. The
        // shipped "default" reproduces the historical dispatch exactly, so no
        // result moves unless config.multiserver is set.
        std::string ms_warning;
        const std::string ms_policy =
            detail::nc_multiserver_policy(opt.multiserver, &ms_warning);

        if (opt.method == "default") {
            // The two-station Delay-plus-multiserver shape: every SolverLN layer
            // submodel. Exact through load-dependent CoMoM when product-form,
            // Seidmann through 'comom' when not.
            if (L.nstations == 2 && !detail::has_node_type(L, qn::NodeType::Cache) &&
                detail::has_node_type(L, qn::NodeType::Delay) && multiserver) {
                if (L.has_product_form() && !anyLld) {
                    if (detail::multiserver_to_lld(L)) anyLld = true;
                } else {
                    opt.method = "comom";
                }
            } else if (ms_policy == "lld" && multiserver && !anyLld && L.has_product_form() &&
                       detail::nc_population_lattice(L) <= 6000.0) {
                // config.multiserver="lld" generalizes the exact load-dependent
                // lattice of the branch above to any closed product-form model,
                // under the same 6000-state enumeration budget. Off unless asked
                // for: with the shipped "default" policy this branch never runs
                // and the model keeps Seidmann's approximation, as it always has.
                if (detail::multiserver_to_lld(L)) anyLld = true;
            }
        } else if (opt.method == "exact" || opt.method == "is" || opt.method == "panald" ||
                   opt.method == "enum") {
            // 'is', 'panald' and 'enum' need the same model as 'exact', i.e. the
            // same multiserver conversion.
            //
            // 'is' on an OI / P&S model is the specialised sampler, not the
            // generic one: an OI station is multiserver but not min(n,c), and a
            // P&S tandem has only per-communicating-class product form, so
            // has_product_form is false and the gate below would reject it.
            // nc_is_oi_model too, not only nc_is_pas_model: the latter demands
            // that BOTH stations be OI/PAS, so a Delay + OI cycle -- the canonical
            // topology pfqn_oi_is exists to sample -- fell to the guard below.
            if (opt.method == "is" && (nc_is_pas_model(L) || nc_is_oi_model(L))) {
                // handled by solver_nc_analyzer (pfqn_pas_is / pfqn_oi_is)
            } else if (nc_is_lossn_model(L)) {
                // A LOSS NETWORK (open, one DROP region holding a single Delay)
                // IS product form -- the truncated Poisson law the residue
                // transform of solver_nc_lossn evaluates exactly under 'exact'
                // -- but any region reads as blocking, so has_product_form says
                // no. Exempted here as `nc_method_refusal` already exempts it.
            } else if (!L.has_product_form())
                throw UnsupportedError(ErrorKind{"ProductForm"},
                    "SolverNC: the '" + opt.method +
                    "' method requires the model to have a product-form solution, and this model "
                    "does not");
            // Only a GENUINE multiserver is converted: filling lldscaling with
            // ones on an all-single-server model is a semantic no-op that forces
            // the load-dependent path, whose recovery mishandles a
            // single-station-confined closed chain.
            // config.multiserver="seidmann" asks for Seidmann's approximation on
            // this arm too, so the conversion is skipped. Off by default.
            // Unbudgeted, so an open or mixed model is converted too
            // (nc_lld_from_nservers.m): solver_ncld's mixed route is exact on it.
            if (!anyLld && multiserver && ms_policy != "seidmann") {
                if (detail::multiserver_to_lld(L, /*unbudgeted=*/true)) anyLld = true;
            }
        }

        // Caches, in the reference's order: a delayed-hit retrieval system
        // first (open or closed), then the non-reentrant Source-Cache-Sink
        // model, then any other cache as an integrated caching-queueing network.
        // The order is the contract -- a retrieval cache is ALSO a cache, and a
        // Source-Cache-Sink model is also "a model with a cache node".
        if (nc_has_retrieval(L)) {
            if (detail::has_node_type(L, qn::NodeType::Source)) {
                NcRetrievalSolution<T> rr = solver_nc_retrieval_analyzer(L, opt);
                rr.sol.cache = detail::cache_metrics_of(L, rr.hitprob, rr.missprob, rr.delayedprob,
                                                        rr.latency, rr.hitproblist, rr.itemprob,
                                                        std::vector<T>());
                return rr.sol;
            }
            NcCacheqnRetrievalSolution<T> cr = solver_nc_cacheqn_retrieval_analyzer(L, opt);
            cr.sol.cache = detail::cache_metrics_of(L, cr.hitprob, cr.missprob, cr.delayedprob,
                                                    cr.latency, cr.hitproblist, Matrix<T>(),
                                                    std::vector<T>());
            return cr.sol;
        }
        if (nc_is_noreentrant_cache(L)) {
            NcCacheSolution<T> cr = solver_nc_cache_analyzer(L, opt);
            // The non-reentrant model reports the per-list hit fractions and the
            // per-item law but no scalar hit probability of its own: the hit and
            // miss columns are the row sums of `hitproblist` and its complement,
            // and `cache_metrics_of` derives them rather than leaving the total
            // row of getAvgCacheTable empty on the one branch that knows most.
            cr.sol.cache = detail::cache_metrics_of(L, cr.hitprob, cr.missprob,
                                                    std::vector<T>(), std::vector<T>(),
                                                    cr.hitproblist, cr.itemprob, cr.listcost);
            return cr.sol;
        }
        if (nc_is_cacheqn(L)) {
            const NcCacheqnSolution<T> cr = solver_nc_cacheqn_analyzer(L, opt);
            res = cr.sol;
            res.refreshed_struct.reset(new qn::NetworkStruct<T>(cr.refreshed));
            // hitprob/missprob are (ncaches x nclasses) here, one row per cache,
            // against the (K) vectors the retrieval branches return.
            res.cache = detail::cache_metrics_of_matrix(L, cr.hitprob, cr.missprob);
            // the per-item law rides in separately: this branch has one per cache
            // rather than one per model
            for (std::size_t ci = 0; ci < res.cache.caches.size() && ci < cr.itemprob.size(); ++ci)
                res.cache.caches[ci].itemprob = cr.itemprob[ci];
            for (std::size_t ci = 0; ci < res.cache.caches.size() && ci < cr.listcost.size(); ++ci)
                res.cache.caches[ci].listcost = cr.listcost[ci];
            return res;
        }

        // A region this solver cannot enforce must STOP the solve, not be
        // dropped from it. Everything below computes an unconstrained answer,
        // so a model that reaches it with a live region would be reported as
        // though the region were absent -- numbers that are not wrong for any
        // model the user described. The reference raises at the same two points
        // (`runAnalyzer.m:326,334-336`) for the same reason.
        //
        // The loss-network SHAPE with a rule other than all-DROP is named
        // separately from a region on ordinary queueing stations, because the
        // two have different remedies: the first is asking for blocking, where
        // switching the rule to DROP makes the model solvable here, while the
        // second needs a solver that carries the region as state.
        // The token gates that used to stand here -- the loss-network shape under
        // a rule other than all-DROP, a Finite Capacity Region on queueing
        // stations, "erlangfp"/"ms"/"rec" off a loss network and "rayint"/"spm"
        // with no Cache node -- moved into `nc_method_refusal`, which decides them
        // from the same struct before the dispatch begins and which
        // `auto_family_refusal` asks too; their wording is unchanged. The six
        // load-dependent evaluators on an OPEN chain are now refused by the
        // feature set instead (`nc_feature_set` drops OpenClass from them):
        // "closed population only" is a rule the registry CAN name, and naming it
        // there is what makes `auto_find_solver` drop the row rather than report
        // it runnable.

        if (anyLld || nc::detail::has_scaling(L)) {
            res = solver_ncld_analyzer(L, opt);
        } else if (opt.method == "rd" || opt.method == "nrp" || opt.method == "nrl" ||
                   opt.method == "nre" || opt.method == "comomld" || opt.method == "panald" ||
                   opt.method == "enum") {
            res = solver_ncld_analyzer(L, opt);
        } else {
            res = solver_nc_analyzer(L, opt);
        }
        // A config.multiserver value this solver does not implement was silently
        // ignored before; it now says so. Joined rather than overwriting, as the
        // analyzer warnings are.
        if (!ms_warning.empty())
            res.warning = res.warning.empty() ? ms_warning : res.warning + " " + ms_warning;
        return res;
    }
}

/**
 * Port of `@@SolverNC/runAnalyzer.m` for the `lang='matlab'` path: solve, then
 * apply the metric filter `@@NetworkSolver/getAvg` puts between the analyzer and
 * the caller.
 */
template <class T>
mva::AvgResult<T> solver_nc_avg_table(const qn::NetworkStruct<T>& L_in, const NcSolution<T>& d,
                                      const std::string& origmethod);

template <class T>
mva::AvgResult<T> solver_nc_run_analyzer(const qn::NetworkStruct<T>& L_in, const NcSolverOptions& opt_in) {
    return solver_nc_avg_table(L_in, solver_nc_solve(L_in, opt_in), opt_in.method);
}

/**
 * The metric filter half of `solver_nc_run_analyzer`, for a caller that already
 * holds the `NcSolution` and needs more of it than the table (the CLI's cftp
 * banner reads the sampled states and horizons off the same solve).
 */
template <class T>
mva::AvgResult<T> solver_nc_avg_table(const qn::NetworkStruct<T>& L_in, const NcSolution<T>& d,
                                      const std::string& origmethod) {
    const mva::MvaSolution<T>& s = d.sol;
    const std::string& actualmethod = d.actualmethod;
    const qn::NetworkStruct<T>& L = L_in;

    const std::size_t M = L.nstations, K = L.nclasses;
    std::vector<std::vector<bool>> mask(M, std::vector<bool>(K, false));
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t k = 0; k < K; ++k)
            mask[i][k] = num_traits<T>::to_double(s.R(i, k)) < 10.0 * GlobalConstants::FineTol;
    std::vector<std::vector<bool>> srcmask(M, std::vector<bool>(K, false));
    for (std::size_t i = 0; i < M; ++i)
        if (L.stations[i].nodetype == qn::NodeType::Source)
            for (std::size_t k = 0; k < K; ++k) srcmask[i][k] = true;

    mva::AvgResult<T> out;
    out.QN = mva::filter_metric(L, s.Q, mva::MetricKind::QLen, &mask);
    out.UN = mva::filter_metric(L, s.U, mva::MetricKind::Util, &mask);
    out.RN = mva::filter_metric(L, s.R, mva::MetricKind::RespT, nullptr);
    out.TN = mva::filter_metric(L, s.Tp, mva::MetricKind::Tput, nullptr);
    // Both ArvR and ResidT come from the refreshed struct when the cacheqn
    // analyzer supplied one: its cache self-switch is normalized at the ACTUAL
    // hit/miss split, so the visits back the carried rate without the over-route
    // inflation. filter_metric still keys on the base L for its topology masking.
    const qn::NetworkStruct<T>& refL = d.refreshed_struct ? *d.refreshed_struct : L;
    out.WN = mva::filter_metric(L, mva::sn_get_residt_from_respt(refL, out.RN),
                                mva::MetricKind::ResidT, nullptr);
    out.AN = mva::filter_metric(L, mva::sn_get_arvr_from_tput(refL, out.TN), mva::MetricKind::ArvR,
                                &srcmask);
    mva::apply_analyzer_arvr(out.AN, s.AN);
    // The saturated open-station rule of getAvg.m, applied AFTER out.WN as the
    // reference orders it (it sets the saturated open WN cells Inf). Without it SolverNC
    // reported the mixed formula's raw `QLen 3.05, Util 61.8` for a station
    // MATLAB and SolverMVA both call saturated (chaos seed 215).
    std::string satwarn;
    if (mva::cap_unstable_open_stations(L, out.QN, out.UN, out.RN, out.TN,
                                         &out.AN, &out.WN))
        satwarn = mva::unstable_open_warning();
    out.CN = s.C;
    out.XN = s.X;
    out.method = origmethod;
    // `runAnalyzer` reports 'default/<algorithm>' when the caller asked for the
    // default and something more specific ran, so the algorithm that produced
    // the numbers is never lost.
    out.actualmethod = (origmethod == "default" && !actualmethod.empty() &&
                        actualmethod != "default")
                           ? "default/" + actualmethod
                           : actualmethod;
    // Approximated, not refused, for the reason SolverMVA gives: a normalizing
    // constant counts a fed-back visit as an ordinary re-entry, having no way
    // to express a job that keeps its server. `@@SolverNC/runAnalyzer.m` warns
    // and solves, and this text is that warning verbatim.
    if (L.has_immediate_feedback())
        out.warning =
            "SolverNC does not handle immediate feedback (immfeed); the solver will treat "
            "self-loops as class-switching with re-queueing.";
    // A warning raised by an analyzer (the cache branch's cost-cap conditions)
    // must survive the runner; both can fire, so they are joined rather than
    // one overwriting the other.
    if (!d.warning.empty())
        out.warning = out.warning.empty() ? d.warning : out.warning + " " + d.warning;
    if (!satwarn.empty())
        out.warning = out.warning.empty() ? satwarn : out.warning + " " + satwarn;
    out.listcost = d.listcost;
    // What the cache branch measured, carried to `getAvgCacheTable` and
    // `getAvgItemTable`; empty on every model without a Cache node.
    out.cache = d.cache;
    // `runAnalyzer.m`'s last line: the log normalizing constant is stored beside
    // the average table rather than recomputed, so `getProbNormConstAggr` costs
    // the caller nothing once `getAvg` has run.
    out.lognormconst = s.lG;
    out.iter = s.iter;
    out.fj = s.fj;  // fork-join section metrics, see getAvgFJ
    out.lossn = d.lossn;  // loss-network inputs, see getAvgLinkTable
    {
        const double lg = num_traits<T>::to_double(s.lG);
        if (std::isfinite(lg))
            line::util::LineConsole::step("normalizing constant obtained: log G = %.6g", lg);
    }
    return out;
}

/** Port of `@@SolverNC/getProbNormConstAggr.m`: the log normalizing constant. */
template <class T>
double solver_nc_lognormconst(const qn::NetworkStruct<T>& L, const NcSolverOptions& opt) {
    return solver_nc_solve(L, opt).sol.lG;
}

}  // namespace nc
}  // namespace line

#endif  // LINE_SOLVERS_NC_SOLVER_NC_RUNNER_H
