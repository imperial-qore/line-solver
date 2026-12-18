/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 *
 * --api dispatch entries for the 'pfqn_b' group (see api_dispatch_detail.h).
 *
 * Conventions shared by every entry below:
 *
 *  - Argument keys are the MATLAB parameter names of matlab/src/api/pfqn/<fn>.m.
 *    Output keys are the MATLAB output names; a field the port returns beyond
 *    them keeps its C++ name.
 *
 *  - STATION, CLASS AND NODE INDICES ARE 0-BASED, exactly as the port takes and
 *    returns them and as the rest of the --api table already carries them
 *    (mc's partitions and SCC labels). They pass through unchanged.
 *
 *  - An open class in a population vector and an infinite server in a server
 *    count vector are written "Inf" (the MATLAB spelling) or -1 (the port's
 *    OPEN_CLASS / INF_SERVERS sentinel).
 *
 *  - A port whose optional trailing arguments exist only as a FULL overload
 *    next to a SHORT one takes them together: absent all, the short overload
 *    runs; given some but not all, the call is refused naming what is missing.
 *    No default value is restated here.
 *
 *  - Scalar tolerances that the port types as `double` are read as double at
 *    every arithmetic, because that is what the port consumes.
 */

#include "api_dispatch_detail.h"

#include <cctype>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/api/pfqn/pfqn_manjunath.h"
#include "line/api/pfqn/pfqn_marie.h"
#include "line/api/pfqn/pfqn_mcmc.h"
#include "line/api/pfqn/pfqn_mci.h"
#include "line/api/pfqn/pfqn_mcub.h"
#include "line/api/pfqn/pfqn_mmint2.h"
#include "line/api/pfqn/pfqn_mmsample2.h"
#include "line/api/pfqn/pfqn_momlin.h"
#include "line/api/pfqn/pfqn_mu_ms.h"
#include "line/api/pfqn/pfqn_mushift.h"
#include "line/api/pfqn/pfqn_mva_interval.h"
#include "line/api/pfqn/pfqn_mvablo.h"
#include "line/api/pfqn/pfqn_debemva.h"
#include "line/api/pfqn/pfqn_oqnrc.h"
#include "line/api/pfqn/pfqn_mvac.h"
#include "line/api/pfqn/pfqn_mvacld.h"
#include "line/api/pfqn/pfqn_mvams.h"
#include "line/api/pfqn/pfqn_mwrbb.h"
#include "line/api/pfqn/pfqn_nc.h"
#include "line/api/pfqn/pfqn_nc_sanitize.h"
#include "line/api/pfqn/pfqn_ncld.h"
#include "line/api/pfqn/pfqn_ncldmx.h"
#include "line/api/pfqn/pfqn_ncenum.h"
#include "line/api/pfqn/pfqn_nintmva.h"
#include "line/api/pfqn/pfqn_nre.h"
#include "line/api/pfqn/pfqn_nrl.h"
#include "line/api/pfqn/pfqn_oi_fnc.h"
#include "line/api/pfqn/pfqn_pam.h"
#include "line/api/pfqn/pfqn_panacea.h"
#include "line/api/pfqn/pfqn_panaceald.h"
#include "line/api/pfqn/pfqn_pbh.h"
#include "line/api/pfqn/pfqn_perm.h"
#include "line/api/pfqn/pfqn_propfair.h"
#include "line/api/pfqn/pfqn_qdamva.h"
#include "line/api/pfqn/pfqn_qdlin.h"
#include "line/api/pfqn/pfqn_qlen_joint_moments.h"
#include "line/api/pfqn/pfqn_qsa.h"
#include "line/api/pfqn/pfqn_qzgblow.h"
#include "line/api/pfqn/pfqn_qzgbup.h"
#include "line/api/pfqn/pfqn_rd.h"
#include "line/api/pfqn/pfqn_respt_ps_moments.h"
#include "line/api/pfqn/pfqn_rgf.h"
#include "line/api/pfqn/pfqn_rgfmc.h"
#include "line/api/pfqn/pfqn_scat.h"
#include "line/api/pfqn/pfqn_scb.h"
#include "line/api/pfqn/pfqn_schmidt.h"
#include "line/api/pfqn/pfqn_schmidt_ext.h"
#include "line/api/pfqn/pfqn_sdr.h"
#include "line/api/pfqn/pfqn_sens.h"
#include "line/api/pfqn/pfqn_sens_ldmx_ec.h"
#include "line/api/pfqn/pfqn_sens_linearizer.h"
#include "line/api/pfqn/pfqn_sens_mom.h"
#include "line/api/pfqn/pfqn_sens_momldmx.h"
#include "line/api/pfqn/pfqn_sens_mva.h"
#include "line/api/pfqn/pfqn_sens_mvaldmx.h"
#include "line/api/pfqn/pfqn_sens_respt.h"
#include "line/api/pfqn/pfqn_ibjb_bounds.h"
#include "line/api/pfqn/pfqn_kriz_bounds.h"
#include "line/api/pfqn/pfqn_ldsy_bounds.h"
#include "line/api/pfqn/pfqn_mvams_closed.h"
#include "line/api/pfqn/pfqn_sib.h"
#include "line/api/pfqn/pfqn_sqni.h"
#include "line/api/pfqn/pfqn_ssd.h"
#include "line/api/pfqn/pfqn_stdf.h"
#include "line/api/pfqn/pfqn_stdf_heur.h"
#include "line/api/pfqn/pfqn_tay.h"
#include "line/api/pfqn/pfqn_unique.h"
#include "line/api/pfqn/pfqn_xia.h"
#include "line/api/pfqn/pfqn_xzabalow.h"
#include "line/api/pfqn/pfqn_xzabaup.h"
#include "line/api/pfqn/pfqn_xzgsblow.h"
#include "line/api/pfqn/pfqn_xzgsbup.h"

namespace line {
namespace reg {

namespace {

// ---------------------------------------------------------------------------
// Shared readers
// ---------------------------------------------------------------------------

/**
 * Integer vector in which "Inf" (any case) or -1 stands for the port's -1
 * sentinel: OPEN_CLASS in a population, INF_SERVERS in a server count.
 */
std::vector<int> ints_with_inf(const Json& j, const std::string& where) {
    std::vector<Json> flat;
    if (!j.is_array()) {
        flat.push_back(j);
    } else {
        for (const Json& e : j) {
            if (e.is_array())
                for (const Json& f : e) flat.push_back(f);
            else
                flat.push_back(e);
        }
    }
    std::vector<int> out;
    out.reserve(flat.size());
    for (const Json& e : flat) {
        if (e.is_string()) {
            std::string s = e.get<std::string>();
            for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (s == "inf" || s == "+inf" || s == "infinity") {
                out.push_back(-1);
                continue;
            }
        }
        const std::vector<int> one = int_vector_from_json(e, where);
        if (one.size() != 1) throw InputError(where + ": expected an integer or \"Inf\"");
        if (one[0] < -1)
            throw InputError(where + ": a negative entry other than -1 has no meaning, got " +
                             std::to_string(one[0]));
        out.push_back(one[0]);
    }
    return out;
}

std::vector<int> pop_with_open(Args& a, const char* key) {
    return ints_with_inf(a.get(key), std::string("'") + key + "'");
}

std::vector<int> pop_with_open_or_empty(Args& a, const char* key) {
    const Json* v = a.opt(key);
    return v ? ints_with_inf(*v, std::string("'") + key + "'") : std::vector<int>();
}

/** Integer matrix: a list of rows (or one row, or a scalar). */
Matrix<int> int_matrix(Args& a, const char* key) {
    const Json& j = a.get(key);
    const std::string where = std::string("'") + key + "'";
    std::vector<std::vector<int> > rows;
    if (j.is_array() && !j.empty() && j[0].is_array()) {
        for (const Json& r : j) rows.push_back(int_vector_from_json(r, where));
    } else if (!(j.is_array() && j.empty())) {
        rows.push_back(int_vector_from_json(j, where));
    }
    const std::size_t m = rows.size(), n = m ? rows[0].size() : 0;
    Matrix<int> M(m, n);
    for (std::size_t i = 0; i < m; ++i) {
        if (rows[i].size() != n) throw InputError(where + ": rows have different lengths");
        for (std::size_t k = 0; k < n; ++k) M(i, k) = rows[i][k];
    }
    return M;
}

/** 0-based index list. */
std::vector<std::size_t> indices(Args& a, const char* key) {
    const std::vector<int> v = a.ints(key);
    std::vector<std::size_t> out;
    out.reserve(v.size());
    for (int x : v) {
        if (x < 0)
            throw InputError(std::string("'") + key + "' holds 0-based indices and cannot be "
                             "negative, got " + std::to_string(x));
        out.push_back(static_cast<std::size_t>(x));
    }
    return out;
}

std::vector<long> longs(Args& a, const char* key) {
    const std::vector<int> v = a.ints(key);
    return std::vector<long>(v.begin(), v.end());
}

long a_long(Args& a, const char* key) { return static_cast<long>(a.required_integer(key)); }

/** Vector of doubles, "Inf" accepted (strtod reads it). */
std::vector<double> doubles(Args& a, const char* key) { return a.vector<double>(key); }

std::vector<bool> bools(Args& a, const char* key) {
    const Json& j = a.get(key);
    std::vector<bool> out;
    auto push = [&](const Json& e) {
        if (e.is_boolean()) {
            out.push_back(e.get<bool>());
            return;
        }
        const std::vector<int> v = int_vector_from_json(e, std::string("'") + key + "'");
        for (int x : v) {
            if (x != 0 && x != 1)
                throw InputError(std::string("'") + key + "' entries must be true, false, 0 or 1");
            out.push_back(x != 0);
        }
    };
    if (j.is_array())
        for (const Json& e : j) push(e);
    else
        push(j);
    return out;
}

/**
 * How many of an ordered list of trailing optional arguments are given. A key
 * present after an absent one is refused: the port takes them positionally,
 * and filling the gap would mean restating the port's default here.
 */
std::size_t given_prefix(Args& a, const char* fn, std::initializer_list<const char*> keys) {
    std::size_t k = 0;
    bool gap = false;
    std::string missing;
    for (const char* key : keys) {
        if (a.has(key)) {
            if (gap)
                throw InputError(std::string(fn) + ": '" + key + "' is positional after " +
                                 missing + ", which must then be given as well");
            ++k;
        } else {
            if (!gap) missing = std::string("'") + key + "'";
            gap = true;
        }
    }
    return k;
}

/** All-or-nothing group of arguments taken together by the port's long form. */
bool all_or_none(Args& a, const char* fn, std::initializer_list<const char*> keys) {
    std::size_t n = 0;
    std::string names, missing;
    for (const char* key : keys) {
        names += (names.empty() ? "'" : ", '") + std::string(key) + "'";
        if (a.has(key))
            ++n;
        else
            missing += (missing.empty() ? "'" : ", '") + std::string(key) + "'";
    }
    if (n == 0) return false;
    if (n == keys.size()) return true;
    throw InputError(std::string(fn) + ": arguments " + names +
                     " are taken together by the port's long form; missing " + missing);
}

/** An `options` object with its own unknown-key check. */
class OptObj {
public:
    OptObj(Args& a, const char* key, const char* fn) : j_(a.opt(key)), fn_(fn), key_(key) {
        if (j_ && !j_->is_object())
            throw InputError(fn_ + ": '" + key_ + "' must be an object");
    }
    OptObj(const Json* j, std::string fn, std::string key) : j_(j), fn_(std::move(fn)), key_(std::move(key)) {
        if (j_ && !j_->is_object())
            throw InputError(fn_ + ": '" + key_ + "' must be an object");
    }
    bool given() const { return j_ != nullptr; }
    bool has(const char* k) const { return j_ && j_->find(k) != j_->end(); }
    const Json& get(const char* k) {
        seen_.insert(k);
        if (!has(k)) throw InputError(fn_ + ": missing required field '" + key_ + "." + k + "'");
        return *j_->find(k);
    }
    const Json* sub(const char* k) {
        seen_.insert(k);
        return has(k) ? &*j_->find(k) : nullptr;
    }
    std::string where(const char* k) const { return fn_ + ": " + key_ + "." + k; }
    template <class T>
    T number(const char* k) {
        return number_from_json<T>(get(k), where(k));
    }
    std::string text(const char* k) {
        const Json& v = get(k);
        if (!v.is_string()) throw InputError(where(k) + " must be a string");
        return v.get<std::string>();
    }
    std::size_t count(const char* k) {
        const std::vector<int> v = int_vector_from_json(get(k), where(k));
        if (v.size() != 1 || v[0] < 0)
            throw InputError(where(k) + " must be a single non-negative integer");
        return static_cast<std::size_t>(v[0]);
    }
    void done() const {
        if (!j_) return;
        for (auto it = j_->begin(); it != j_->end(); ++it)
            if (seen_.find(it.key()) == seen_.end())
                throw InputError(fn_ + ": unknown field '" + key_ + "." + it.key() + "'");
    }

private:
    const Json* j_;
    std::string fn_;
    std::string key_;
    std::set<std::string> seen_;
};

/**
 * The SolverNC option fields the pfqn_nc family reads: samples, seed and
 * options.config.{aghq_nodes, mcmc_batches, mcmc_burnin}. Each field that is
 * absent keeps NcOptions' own default.
 */
pfqn::NcOptions nc_options(OptObj& o, const char* fn) {
    pfqn::NcOptions n;
    if (o.has("samples")) n.samples = o.count("samples");
    if (o.has("seed")) n.seed = static_cast<unsigned long>(o.count("seed"));
    OptObj cfg(o.sub("config"), fn, "options.config");
    if (cfg.has("aghq_nodes")) n.aghq_nodes = cfg.count("aghq_nodes");
    if (cfg.has("mcmc_batches")) n.mcmc_batches = cfg.count("mcmc_batches");
    if (cfg.has("mcmc_burnin")) n.mcmc_burnin = cfg.number<double>("mcmc_burnin");
    cfg.done();
    return n;
}

template <class E>
E enum_of(const std::string& fn, const char* key, const std::string& value,
          std::initializer_list<std::pair<const char*, E>> table) {
    std::string low = value;
    for (char& c : low) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    std::string accepted;
    for (const auto& p : table) {
        if (low == p.first) return p.second;
        accepted += (accepted.empty() ? "" : ", ") + std::string(p.first);
    }
    throw InputError(fn + ": unknown " + key + " '" + value + "'; accepted: " + accepted);
}

std::vector<std::string> strings(Args& a, const char* key) {
    const Json& j = a.get(key);
    std::vector<std::string> out;
    if (j.is_string()) {
        out.push_back(j.get<std::string>());
        return out;
    }
    if (!j.is_array()) throw InputError(std::string("'") + key + "' must be a list of strings");
    for (const Json& e : j) {
        if (!e.is_string()) throw InputError(std::string("'") + key + "' must be a list of strings");
        out.push_back(e.get<std::string>());
    }
    return out;
}

/** Per-station discipline, "PS", "FCFS" or "INF" (SchedStrategy names). */
std::vector<pfqn::SchedStrategy> sched_list(Args& a, const char* key, const char* fn) {
    std::vector<pfqn::SchedStrategy> out;
    for (const std::string& s : strings(a, key))
        out.push_back(enum_of<pfqn::SchedStrategy>(fn, key, s,
                                                   {{"ps", pfqn::SchedStrategy::PS},
                                                    {"fcfs", pfqn::SchedStrategy::FCFS},
                                                    {"inf", pfqn::SchedStrategy::INF}}));
    return out;
}

std::vector<pfqn::AmvaSched> amva_sched_list(Args& a, const char* key, const char* fn) {
    std::vector<pfqn::AmvaSched> out;
    for (const std::string& s : strings(a, key))
        out.push_back(enum_of<pfqn::AmvaSched>(fn, key, s,
                                               {{"ps", pfqn::AmvaSched::PS},
                                                {"fcfs", pfqn::AmvaSched::FCFS},
                                                {"inf", pfqn::AmvaSched::INF}}));
    return out;
}

Json enc_idx(const std::vector<std::size_t>& v) {
    Json j = Json::array();
    for (std::size_t x : v) j.push_back(static_cast<std::uint64_t>(x));
    return j;
}

Json enc_bools(const std::vector<bool>& v) {
    Json j = Json::array();
    for (bool b : v) j.push_back(b);
    return j;
}

/** An N-d array as {"sz": extents, "data": column-major entries}, MATLAB's layout. */
template <class T>
Json enc_tensor(const moment::MomentTensor<T>& t) {
    Json j;
    j["sz"] = enc_idx(t.sz);
    j["data"] = encode_vector(t.data);
    return j;
}

// ---------------------------------------------------------------------------
// Result encoders shared by families
// ---------------------------------------------------------------------------

/** MvaResult under MATLAB's names; `lgkey` is lG or lGN as the MATLAB file says. */
template <class T>
Json mva_out(const pfqn::MvaResult<T>& r, const char* lgkey) {
    Json out;
    out["XN"] = encode_vector(r.XN);
    out["QN"] = encode_matrix(r.QN);
    out["UN"] = encode_matrix(r.UN);
    out["CN"] = encode_matrix(r.CN);
    out["G"] = encode_scalar(r.G);
    out[lgkey] = r.lG;
    return out;
}

template <class T>
Json amva_out(const pfqn::AmvaResult<T>& r, const char* itkey) {
    Json out;
    out["XN"] = encode_vector(r.XN);
    out["QN"] = encode_matrix(r.QN);
    out["UN"] = encode_matrix(r.UN);
    out["RN"] = encode_matrix(r.RN);
    out[itkey] = encode_count(r.iterations);
    out["converged"] = r.converged;
    return out;
}

template <class T>
Json linearizer_out(const pfqn::LinearizerResult<T>& r) {
    Json out;
    out["Q"] = encode_matrix(r.Q);
    out["U"] = encode_matrix(r.U);
    out["W"] = encode_matrix(r.W);
    out["C"] = encode_vector(r.C);
    out["X"] = encode_vector(r.X);
    out["totiter"] = r.totiter;
    return out;
}

template <class R>
Json schmidt_out(const R& r) {
    Json out;
    out["XN"] = encode_vector(r.XN);
    out["QN"] = encode_matrix(r.QN);
    out["UN"] = encode_matrix(r.UN);
    out["CN"] = encode_matrix(r.CN);
    return out;
}

// ---------------------------------------------------------------------------
// Normalizing constants
// ---------------------------------------------------------------------------

struct OpManjunath {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        pfqn::PfqnManjunathOptions opt;
        // MATLAB computes the per-class decomposition when a fourth output is
        // requested; JSON has no nargout, so it is asked for by name.
        if (a.has("stats")) opt.stats = a.boolean("stats", opt.stats);
        const std::size_t k = given_prefix(a, "pfqn_manjunath", {"Z", "A", "b", "sense"});
        pfqn::PfqnManjunathResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_manjunath(L, N, opt);
        } else if (k == 1) {
            const Matrix<T> Z = a.matrix<T>("Z");
            a.done();
            r = pfqn::pfqn_manjunath(L, N, Z, opt);
        } else {
            if (k < 4)
                throw InputError("pfqn_manjunath: 'A', 'b' and 'sense' describe the constraint "
                                 "rows together; give all three");
            const Matrix<T> Z = a.matrix<T>("Z");
            const Matrix<T> A = a.matrix<T>("A");
            const std::vector<long> b = longs(a, "b");
            const std::string sense = a.text("sense", "");
            a.done();
            r = pfqn::pfqn_manjunath(L, N, Z, A, b, sense, opt);
        }
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = r.lG;
        out["peak"] = encode_count(r.peak_states);
        if (r.has_stats) {
            Json s;
            s["Q"] = encode_vector(r.Q);
            s["X"] = encode_vector(r.X);
            s["U"] = encode_vector(r.U);
            s["think"] = encode_vector(r.think);
            s["blocked"] = encode_vector(r.blocked);
            s["delay"] = encode_vector(r.delay);
            out["stats"] = s;
        }
        return out;
    }
};

/**
 * pfqn_nc: options.method selects the algorithm. Without lambda and with no
 * option other than the method, the port's (L, N, Z, method) form runs; any
 * other call is its long form, whose absolute tolerance is options.tol (MATLAB
 * reads the same field for both the filter and comomrm's tolerance).
 */
struct OpNc {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector_or_empty<T>("lambda");
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = pop_with_open(a, "N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        OptObj o(a, "options", "pfqn_nc");
        if (!o.given()) throw InputError("pfqn_nc: missing required argument 'options' (with field 'method')");
        const pfqn::NcMethod method = pfqn::nc_method_of(o.text("method"));
        const bool longform = !lambda.empty() || o.has("tol") || o.has("samples") ||
                              o.has("seed") || o.has("config");
        pfqn::NcDispatchResult<T> r;
        if (!longform) {
            o.done();
            a.done();
            r = pfqn::pfqn_nc(L, N, Z, method);
        } else {
            if (!o.has("tol"))
                throw InputError("pfqn_nc: the port's long form (open classes or sampling "
                                 "options) takes the absolute tolerance options.tol explicitly");
            const T atol = o.number<T>("tol");
            pfqn::NcOptions nopt = nc_options(o, "pfqn_nc");
            nopt.tol = num_traits<T>::to_double(atol);
            o.done();
            a.done();
            r = pfqn::pfqn_nc(lambda, L, N, Z, method, atol, nopt);
        }
        Json out;
        out["lG"] = r.lG;
        out["G"] = encode_scalar(r.G);
        out["X"] = encode_vector(r.X);
        out["Q"] = encode_matrix(r.Q);
        out["method"] = r.method;
        out["valid"] = r.valid;
        return out;
    }
};

struct OpNcSanitize {
    template <class T>
    static Json run(Args& a) {
        const bool lng = all_or_none(a, "pfqn_nc_sanitize", {"lambda", "atol"});
        pfqn::NcSanitizeResult<T> r;
        if (lng) {
            const std::vector<T> lambda = a.vector_or_empty<T>("lambda");
            const Matrix<T> L = a.matrix<T>("L");
            const std::vector<int> N = pop_with_open(a, "N");
            const Matrix<T> Z = a.matrix_or_empty<T>("Z");
            const T atol = a.number<T>("atol");
            a.done();
            r = pfqn::pfqn_nc_sanitize(lambda, L, N, Z, atol);
        } else {
            const Matrix<T> L = a.matrix<T>("L");
            const std::vector<int> N = pop_with_open(a, "N");
            const Matrix<T> Z = a.matrix_or_empty<T>("Z");
            a.done();
            r = pfqn::pfqn_nc_sanitize(L, N, Z);
        }
        Json out;
        out["lambda"] = encode_vector(r.lambda);
        out["L"] = encode_matrix(r.L);
        out["N"] = encode_ints(r.N);
        out["Z"] = encode_matrix(r.Z);
        out["lGremaind"] = r.lGremaind;
        out["Gremaind"] = encode_scalar(r.Gremaind);
        out["classIndex"] = enc_idx(r.classIndex);
        return out;
    }
};

struct OpNcld {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        OptObj o(a, "options", "pfqn_ncld");
        pfqn::NcldResult<T> r;
        if (!o.given()) {
            a.done();
            r = pfqn::pfqn_ncld(L, N, Z, mu);
        } else {
            const std::string method = o.text("method");
            const T atol = o.number<T>("tol");
            pfqn::NcOptions nopt = nc_options(o, "pfqn_ncld");
            nopt.tol = num_traits<T>::to_double(atol);
            o.done();
            a.done();
            r = pfqn::pfqn_ncld(L, N, Z, mu, method, atol, nopt);
        }
        Json out;
        out["lG"] = r.lG;
        out["G"] = encode_scalar(r.G);
        out["method"] = r.method;
        return out;
    }
};

struct OpNcldmx {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = pop_with_open(a, "N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        OptObj o(a, "options", "pfqn_ncldmx");
        pfqn::NcldmxResult<T> r;
        if (!o.given()) {
            a.done();
            r = pfqn::pfqn_ncldmx(lambda, D, N, Z, mu);
        } else {
            const std::string method = o.text("method");
            const T atol = o.number<T>("tol");
            pfqn::NcOptions nopt = nc_options(o, "pfqn_ncldmx");
            nopt.tol = num_traits<T>::to_double(atol);
            o.done();
            a.done();
            r = pfqn::pfqn_ncldmx(lambda, D, N, Z, mu, method, atol, nopt);
        }
        Json out;
        out["lG"] = r.lG;
        out["G"] = encode_scalar(r.G);
        out["lGopen"] = r.lGopen;
        out["Gopen"] = encode_scalar(r.Gopen);
        out["XN"] = encode_vector(r.XN);
        out["QN"] = encode_matrix(r.QN);
        out["EC"] = encode_matrix(r.EC);
        return out;
    }
};

/**
 * pfqn_ncenum: direct summation of the mixed limited load-dependent product
 * form. Double only: the sum is formed in the log domain with running-max
 * rescaling, which an exact arithmetic would not use. N carries open chains as
 * Inf; Z, mu and cutoff may be omitted (no delay, load-independent, no open
 * chain), and cutoff is a scalar or a stations x chains matrix.
 */
struct OpNcenum {
    static Json run(Args& a) {
        const std::vector<double> lambda = a.vector<double>("lambda");
        const Matrix<double> L = a.matrix<double>("L");
        const std::vector<int> N = pop_with_open(a, "N");
        const std::vector<double> Z = a.vector_or_empty<double>("Z");
        const Matrix<double> mu = a.matrix_or_empty<double>("mu");
        const Matrix<double> cm = a.matrix_or_empty<double>("cutoff");
        a.done();
        std::vector<std::vector<double>> cutoff(cm.rows(), std::vector<double>(cm.cols()));
        for (std::size_t i = 0; i < cm.rows(); ++i)
            for (std::size_t j = 0; j < cm.cols(); ++j) cutoff[i][j] = cm(i, j);
        const pfqn::NcenumResult<double> r = pfqn::pfqn_ncenum(lambda, L, N, Z, mu, cutoff);
        Json out;
        out["lG"] = r.lG;
        out["XN"] = encode_vector(r.XN);
        out["QN"] = encode_matrix(r.QN);
        out["QZ"] = encode_vector(r.QZ);
        return out;
    }
};

struct OpPerm {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> A = a.matrix<T>("A");
        const std::vector<int> m = a.ints("m");
        a.done();
        Json out;
        out["val"] = encode_scalar(pfqn::pfqn_perm(A, m));
        return out;
    }
};

struct OpMmint2 {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> Z = a.vector<T>("Z");
        a.done();
        const pfqn::MmintResult<T> r = pfqn::pfqn_mmint2(L, N, Z);
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = encode_scalar(r.lG);
        return out;
    }
};

/** pfqn_nre / pfqn_nrl / pfqn_nrp: lG from (L, N, Z, alpha). */
template <class T>
using NrFn = T (*)(const Matrix<T>&, const std::vector<T>&, const std::vector<T>&,
                   const Matrix<T>&);

template <template <class> class F>
struct OpNr {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> Z = a.vector<T>("Z");
        const Matrix<T> alpha = a.matrix<T>("alpha");
        a.done();
        Json out;
        out["lG"] = encode_scalar(F<T>::call(L, N, Z, alpha));
        return out;
    }
};
template <class T>
struct NreCall {
    static T call(const Matrix<T>& L, const std::vector<T>& N, const std::vector<T>& Z,
                  const Matrix<T>& al) {
        return pfqn::pfqn_nre(L, N, Z, al);
    }
};
template <class T>
struct NrlCall {
    static T call(const Matrix<T>& L, const std::vector<T>& N, const std::vector<T>& Z,
                  const Matrix<T>& al) {
        return pfqn::pfqn_nrl(L, N, Z, al);
    }
};
template <class T>
struct NrpCall {
    static T call(const Matrix<T>& L, const std::vector<T>& N, const std::vector<T>& Z,
                  const Matrix<T>& al) {
        return pfqn::pfqn_nrp(L, N, Z, al);
    }
};

struct OpOiFnc {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> Phi = a.vector<T>("Phi");
        const std::vector<int> N = a.ints("N");
        a.unsupported("f", "the per-state function f is a callable, which has no JSON "
                           "representation; call pfqn_oi_fnc from the library for that case");
        a.done();
        const pfqn::OiFncResult<T> r = pfqn::pfqn_oi_fnc(Phi, N);
        Json out;
        out["Psi"] = encode_vector(r.Psi);
        out["mu"] = encode_vector(r.mu);
        out["stride"] = enc_idx(r.stride);
        return out;
    }
};

struct OpPanacea {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::PanaceaResult<T> r;
        if (a.has("terms")) {
            const int terms = a.required_integer("terms");
            a.done();
            r = pfqn::pfqn_panacea(L, N, Z, terms);
        } else {
            a.done();
            r = pfqn::pfqn_panacea(L, N, Z);
        }
        Json out;
        out["Gn"] = encode_scalar(r.G);
        out["lGn"] = encode_scalar(r.lG);
        out["normalUsage"] = r.normalUsage;
        return out;
    }
};

struct OpPanaceald {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        pfqn::PanaceaLdResult<T> r;
        if (a.has("terms")) {
            const int terms = a.required_integer("terms");
            a.done();
            r = pfqn::pfqn_panaceald(L, N, Z, mu, terms);
        } else {
            a.done();
            r = pfqn::pfqn_panaceald(L, N, Z, mu);
        }
        Json out;
        out["Gn"] = encode_scalar(r.G);
        out["lGn"] = encode_scalar(r.lG);
        out["normalUsage"] = r.normalUsage;
        out["reason"] = r.reason ? std::string(r.reason) : std::string();
        return out;
    }
};

struct OpPropfair {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> Z = a.vector<T>("Z");
        a.done();
        const pfqn::PropfairResult<T> r = pfqn::pfqn_propfair(L, N, Z);
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = encode_scalar(r.lG);
        out["Xasy"] = encode_vector(r.Xasy);
        return out;
    }
};

struct OpRd {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        OptObj o(a, "options", "pfqn_rd");
        pfqn::RdResult<T> r;
        if (!o.given()) {
            a.done();
            r = pfqn::pfqn_rd(L, N, Z, mu);
        } else {
            const double tol = o.number<double>("tol");
            const pfqn::NcMethod method = pfqn::nc_method_of(o.text("method"));
            o.done();
            a.done();
            r = pfqn::pfqn_rd(L, N, Z, mu, tol, method);
        }
        Json out;
        out["lGN"] = r.lGN;
        out["Cgamma"] = encode_scalar(r.Cgamma);
        return out;
    }
};

struct OpRgf {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        pfqn::RgfResult<T> r;
        if (a.has("Z")) {
            const T Z = a.number<T>("Z");
            a.done();
            r = pfqn::pfqn_rgf(L, N, Z);
        } else {
            a.done();
            r = pfqn::pfqn_rgf(L, N);
        }
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = encode_scalar(r.lG);
        out["lg"] = encode_vector(r.lg);
        return out;
    }
};

struct OpRgfmc {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        OptObj o(a, "options", "pfqn_rgfmc");
        pfqn::RgfmcResult<T> r;
        if (!o.given()) {
            a.done();
            r = pfqn::pfqn_rgfmc(L, N, Z);
        } else {
            const T tol = o.number<T>("tol");
            const std::size_t maxterms = o.count("maxterms");
            const T maxcancel = o.number<T>("maxcancel");
            o.done();
            a.done();
            r = pfqn::pfqn_rgfmc(L, N, Z, tol, maxterms, maxcancel);
        }
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = encode_scalar(r.lG);
        return out;
    }
};

struct OpXia {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        const std::vector<T> s = a.vector<T>("s");
        a.done();
        Json out;
        out["lGasy"] = encode_scalar(pfqn::pfqn_xia(L, N, s));
        return out;
    }
};

// ---------------------------------------------------------------------------
// MVA family
// ---------------------------------------------------------------------------

struct OpMvams {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = pop_with_open(a, "N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        pfqn::MvaResult<T> r;
        if (a.has("mi")) {
            const std::vector<int> mi = a.ints("mi");
            if (!a.has("S"))
                throw InputError("pfqn_mvams: the port's form with 'mi' also takes 'S'");
            const std::vector<int> S = pop_with_open(a, "S");
            a.done();
            r = pfqn::pfqn_mvams(lambda, L, N, Z, mi, S);
        } else if (a.has("S")) {
            const std::vector<int> S = pop_with_open(a, "S");
            a.done();
            r = pfqn::pfqn_mvams(lambda, L, N, Z, S);
        } else {
            a.done();
            r = pfqn::pfqn_mvams(lambda, L, N, Z);
        }
        return mva_out(r, "lG");
    }
};

struct OpMvamx {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = pop_with_open(a, "N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const std::vector<int> mi = a.ints_or_empty("mi");
        a.done();
        return mva_out(pfqn::pfqn_mvamx(lambda, D, N, Z, mi), "lGN");
    }
};

struct OpMvaldmx {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = pop_with_open(a, "N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        a.done();
        return mva_out(pfqn::pfqn_mvaldmx(lambda, D, N, Z, mu), "lGN");
    }
};

struct OpMvaldms {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = pop_with_open(a, "N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const std::vector<int> S = pop_with_open(a, "S");
        a.done();
        return mva_out(pfqn::pfqn_mvaldms(lambda, D, N, Z, S), "lGN");
    }
};

struct OpMvald {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        pfqn::MvaLdResult<T> r;
        if (a.has("stabilize")) {
            const bool st = a.boolean("stabilize", false);
            a.done();
            r = pfqn::pfqn_mvald(L, N, Z, mu, st);
        } else {
            a.done();
            r = pfqn::pfqn_mvald(L, N, Z, mu);
        }
        Json out;
        out["XN"] = encode_vector(r.XN);
        out["QN"] = encode_matrix(r.QN);
        out["UN"] = encode_vector(r.UN);
        out["CN"] = encode_vector(r.CN);
        out["lGN"] = r.lG;
        out["G"] = encode_scalar(r.G);
        out["isNumStable"] = r.isNumStable;
        out["pi"] = encode_matrix(r.PI);
        out["WN"] = encode_matrix(r.WN);
        return out;
    }
};

struct OpDebemva {
    template <class T>
    static Json run(Args& a) {
        const long N = a_long(a, "N");
        const std::vector<T> S = a.vector<T>("S");
        const Matrix<T> P = a.matrix<T>("P");
        const std::vector<double> K = doubles(a, "K");
        const std::vector<bool> isdelay = bools(a, "isdelay");
        const std::size_t k = given_prefix(a, "pfqn_debemva", {"tol", "iter_max"});
        pfqn::DebemvaResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_debemva(N, S, P, K, isdelay);
        } else if (k == 1) {
            const double tol = a.number<double>("tol");
            a.done();
            r = pfqn::pfqn_debemva(N, S, P, K, isdelay, tol);
        } else {
            const double tol = a.number<double>("tol");
            const long iter_max = a_long(a, "iter_max");
            a.done();
            r = pfqn::pfqn_debemva(N, S, P, K, isdelay, tol, iter_max);
        }
        Json out;
        out["X"] = encode_vector(r.X);
        out["Q"] = encode_vector(r.Q);
        out["U"] = encode_vector(r.U);
        out["R"] = encode_vector(r.R);
        out["BT"] = encode_vector(r.BT);
        out["z"] = encode_vector(r.z);
        out["theta"] = r.theta;
        out["iter"] = r.iter;
        out["converged"] = r.converged;
        return out;
    }
};

struct OpOqnrc {
    static Json run(Args& a) {
        const std::vector<double> lam = a.vector<double>("lam");
        const Matrix<double> A = a.matrix<double>("A");
        const Matrix<double> S = a.matrix<double>("S");
        const Matrix<double> SCV = a.matrix<double>("SCV");
        const std::vector<double> nservers = doubles(a, "nservers");
        const std::vector<bool> isps = bools(a, "isps");
        const std::vector<double> poolv = doubles(a, "pool");  // 1-based, as in MATLAB
        const std::vector<double> Ncapv = doubles(a, "Ncap");
        const bool waitq = a.boolean("waitq", true);
        const double tol = a.has("tol") ? a.number<double>("tol") : 1e-8;
        const long iter_max = a.has("iter_max") ? a_long(a, "iter_max") : 1000L;
        a.done();
        std::vector<int> pool, Ncap;
        for (double v : poolv) pool.push_back(static_cast<int>(v) - 1);
        for (double v : Ncapv) Ncap.push_back(static_cast<int>(v));
        const pfqn::OqnrcResult r =
            pfqn::pfqn_oqnrc(lam, A, S, SCV, nservers, isps, pool, Ncap, waitq, tol, static_cast<int>(iter_max));
        Json out;
        out["Q"] = encode_matrix(r.Q);
        out["T"] = encode_matrix(r.T);
        out["U"] = encode_matrix(r.U);
        out["R"] = encode_matrix(r.R);
        out["X"] = encode_vector(r.X);
        out["Qext"] = encode_vector(r.Qext);
        out["Ploss"] = encode_vector(r.Ploss);
        out["iter"] = r.iter;
        return out;
    }
};

struct OpMvablo {
    template <class T>
    static Json run(Args& a) {
        const long N = a_long(a, "N");
        const std::vector<T> S = a.vector<T>("S");
        const Matrix<T> P = a.matrix<T>("P");
        const std::vector<double> K = doubles(a, "K");
        const std::vector<bool> isdelay = bools(a, "isdelay");
        const std::size_t k = given_prefix(a, "pfqn_mvablo", {"tol", "iter_max"});
        pfqn::MvabloResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_mvablo(N, S, P, K, isdelay);
        } else if (k == 1) {
            const double tol = a.number<double>("tol");
            a.done();
            r = pfqn::pfqn_mvablo(N, S, P, K, isdelay, tol);
        } else {
            const double tol = a.number<double>("tol");
            const int iter_max = a.required_integer("iter_max");
            a.done();
            r = pfqn::pfqn_mvablo(N, S, P, K, isdelay, tol, iter_max);
        }
        Json out;
        out["X"] = encode_vector(r.X);
        out["Q"] = encode_vector(r.Q);
        out["U"] = encode_vector(r.U);
        out["R"] = encode_vector(r.R);
        out["BT"] = encode_matrix(r.BT);
        out["iter"] = r.iter;
        out["converged"] = r.converged;
        return out;
    }
};

struct OpMvac {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        pfqn::MvacResult<T> r;
        if (a.has("Z")) {
            const Matrix<T> Z = a.matrix<T>("Z");
            a.done();
            r = pfqn::pfqn_mvac(L, N, Z);
        } else {
            a.done();
            r = pfqn::pfqn_mvac(L, N);
        }
        Json out;
        out["XN"] = encode_vector(r.X);
        out["QN"] = encode_matrix(r.Q);
        out["UN"] = encode_matrix(r.U);
        out["CN"] = encode_matrix(r.C);
        return out;
    }
};

struct OpMvacld {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const Matrix<T> Z = a.matrix<T>("Z");
        pfqn::MvacldResult<T> r;
        if (a.has("mu")) {
            const Matrix<T> mu = a.matrix<T>("mu");
            a.done();
            r = pfqn::pfqn_mvacld(L, N, Z, mu);
        } else {
            a.done();
            r = pfqn::pfqn_mvacld(L, N, Z);
        }
        Json out;
        out["XN"] = encode_vector(r.X);
        out["QN"] = encode_matrix(r.Q);
        out["UN"] = encode_vector(r.U);
        out["CN"] = encode_vector(r.C);
        out["pij"] = encode_matrix(r.pij);
        return out;
    }
};

struct OpNintmva {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const T N = a.number<T>("N");
        pfqn::NintMvaResult<T> r;
        if (a.has("Z")) {
            const T Z = a.number<T>("Z");
            a.done();
            r = pfqn::pfqn_nintmva(L, N, Z);
        } else {
            a.done();
            r = pfqn::pfqn_nintmva(L, N);
        }
        Json out;
        out["X"] = encode_scalar(r.X);
        out["Q"] = encode_vector(r.Q);
        out["U"] = encode_vector(r.U);
        out["R"] = encode_vector(r.R);
        return out;
    }
};

struct OpMvaInterval {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        a.done();
        // MATLAB: a scalar is a thin interval [x x].
        if (N.size() != 1 && N.size() != 2)
            throw InputError("pfqn_mva_interval: 'N' must be [nlo nup] or a scalar");
        if (Z.size() != 1 && Z.size() != 2)
            throw InputError("pfqn_mva_interval: 'Z' must be [zlo zup] or a scalar");
        const pfqn::MvaIntervalResult<T> r =
            pfqn::pfqn_mva_interval(L, N.front(), N.back(), Z.front(), Z.back());
        Json out;
        out["X"] = Json::array({encode_scalar(r.Xlo), encode_scalar(r.Xup)});
        out["Q"] = encode_matrix(r.Q);
        out["U"] = encode_matrix(r.U);
        out["R"] = encode_matrix(r.R);
        out["Rtot"] = Json::array({encode_scalar(r.Rtot_lo), encode_scalar(r.Rtot_up)});
        out["Qtot"] = Json::array({encode_scalar(r.Qtot_lo), encode_scalar(r.Qtot_up)});
        return out;
    }
};

struct OpMomlin {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::MomlinResult<T> r;
        if (all_or_none(a, "pfqn_momlin", {"tol", "maxiter"})) {
            const T tol = a.number<T>("tol");
            const int maxiter = a.required_integer("maxiter");
            a.done();
            r = pfqn::pfqn_momlin(L, N, Z, tol, maxiter);
        } else {
            a.done();
            r = pfqn::pfqn_momlin(L, N, Z);
        }
        Json out;
        out["Q"] = encode_matrix(r.Q);
        out["X"] = encode_vector(r.X);
        out["U"] = encode_matrix(r.U);
        out["R"] = encode_matrix(r.R);
        out["QVar"] = encode_matrix(r.QVar);
        // (M x R x M x R) covariance, column-major as MATLAB stores it.
        Json qc;
        qc["sz"] = Json::array({r.M, r.Rc, r.M, r.Rc});
        qc["data"] = encode_vector(r.QCov);
        out["QCov"] = qc;
        out["dQ"] = encode_vector(r.dQ);
        return out;
    }
};

// ---------------------------------------------------------------------------
// Approximate MVA
// ---------------------------------------------------------------------------

struct OpQsa {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::size_t k =
            given_prefix(a, "pfqn_qsa", {"Z", "type", "tol", "maxiter", "levels"});
        pfqn::AmvaResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_qsa(L, N);
        } else if (k == 1) {
            const std::vector<T> Z = a.vector<T>("Z");
            a.done();
            r = pfqn::pfqn_qsa(L, N, Z);
        } else {
            const std::vector<T> Z = a.vector<T>("Z");
            const std::vector<pfqn::AmvaSched> type = amva_sched_list(a, "type", "pfqn_qsa");
            if (k == 2) {
                a.done();
                r = pfqn::pfqn_qsa(L, N, Z, type);
            } else if (k == 3) {
                const double tol = a.number<double>("tol");
                a.done();
                r = pfqn::pfqn_qsa(L, N, Z, type, tol);
            } else if (k == 4) {
                const double tol = a.number<double>("tol");
                const std::size_t maxiter = a.count("maxiter");
                a.done();
                r = pfqn::pfqn_qsa(L, N, Z, type, tol, maxiter);
            } else {
                const double tol = a.number<double>("tol");
                const std::size_t maxiter = a.count("maxiter");
                const int levels = a.required_integer("levels");
                a.done();
                r = pfqn::pfqn_qsa(L, N, Z, type, tol, maxiter, levels);
            }
        }
        Json out;
        out["Q"] = encode_matrix(r.QN);
        out["U"] = encode_matrix(r.UN);
        out["W"] = encode_matrix(r.RN);
        out["X"] = encode_vector(r.XN);
        out["totiter"] = encode_count(r.iterations);
        out["converged"] = r.converged;
        return out;
    }
};

struct OpQdamva {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> Z = a.vector<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        const Matrix<T> Q0 = a.matrix<T>("Q0");
        const std::size_t k = given_prefix(a, "pfqn_qdamva", {"tol", "maxiter"});
        pfqn::QdAmvaResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_qdamva(L, N, Z, mu, Q0);
        } else if (k == 1) {
            const double tol = a.number<double>("tol");
            a.done();
            r = pfqn::pfqn_qdamva(L, N, Z, mu, Q0, tol);
        } else {
            const double tol = a.number<double>("tol");
            const std::size_t maxiter = a.count("maxiter");
            a.done();
            r = pfqn::pfqn_qdamva(L, N, Z, mu, Q0, tol, maxiter);
        }
        Json out;
        out["Q"] = encode_matrix(r.Q);
        out["X"] = encode_matrix(r.X);
        out["U"] = encode_matrix(r.U);
        out["iter"] = encode_count(r.iter);
        out["R"] = encode_matrix(r.R);
        return out;
    }
};

struct OpQdlin {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::QdLinResult<T> r;
        const bool ld = all_or_none(a, "pfqn_qdlin", {"mu", "nservers"});
        const std::size_t k = given_prefix(a, "pfqn_qdlin", {"tol", "maxiter", "wtol"});
        Matrix<T> mu;
        std::vector<double> ns;
        if (ld) {
            mu = a.matrix<T>("mu");
            ns = doubles(a, "nservers");
        }
        double tol = 0, wtol = 0;
        std::size_t maxiter = 0;
        if (k >= 1) tol = a.number<double>("tol");
        if (k >= 2) maxiter = a.count("maxiter");
        if (k >= 3) wtol = a.number<double>("wtol");
        a.done();
        if (ld) {
            if (k == 0) r = pfqn::pfqn_qdlin(L, N, Z, mu, ns);
            else if (k == 1) r = pfqn::pfqn_qdlin(L, N, Z, mu, ns, tol);
            else if (k == 2) r = pfqn::pfqn_qdlin(L, N, Z, mu, ns, tol, maxiter);
            else r = pfqn::pfqn_qdlin(L, N, Z, mu, ns, tol, maxiter, wtol);
        } else {
            if (k == 0) r = pfqn::pfqn_qdlin(L, N, Z);
            else if (k == 1) r = pfqn::pfqn_qdlin(L, N, Z, tol);
            else if (k == 2) r = pfqn::pfqn_qdlin(L, N, Z, tol, maxiter);
            else r = pfqn::pfqn_qdlin(L, N, Z, tol, maxiter, wtol);
        }
        Json out;
        out["Q"] = encode_matrix(r.Q);
        out["U"] = encode_matrix(r.U);
        out["R"] = encode_matrix(r.R);
        out["X"] = encode_matrix(r.X);
        out["C"] = encode_matrix(r.C);
        out["iter"] = encode_count(r.iter);
        return out;
    }
};

struct OpPam {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::size_t k = given_prefix(a, "pfqn_pam", {"Z", "variant"});
        pfqn::AmvaResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_pam(L, N);
        } else {
            const std::vector<T> Z = a.vector<T>("Z");
            if (k == 1) {
                a.done();
                r = pfqn::pfqn_pam(L, N, Z);
            } else {
                const pfqn::PamVariant v = enum_of<pfqn::PamVariant>(
                    "pfqn_pam", "variant", a.text("variant", ""),
                    {{"pamb", pfqn::PamVariant::Basic},
                     {"pami", pfqn::PamVariant::Improved},
                     {"pamt", pfqn::PamVariant::Two}});
                a.done();
                r = pfqn::pfqn_pam(L, N, Z, v);
            }
        }
        return amva_out(r, "iterations");
    }
};

struct OpTay {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        const std::size_t k = given_prefix(a, "pfqn_tay", {"Z", "tol", "maxiter", "QN0"});
        pfqn::AmvaResult<T> r;
        if (k == 0) {
            a.done();
            r = pfqn::pfqn_tay(L, N);
        } else {
            const std::vector<T> Z = a.vector<T>("Z");
            if (k == 1) {
                a.done();
                r = pfqn::pfqn_tay(L, N, Z);
            } else if (k == 2) {
                const double tol = a.number<double>("tol");
                a.done();
                r = pfqn::pfqn_tay(L, N, Z, tol);
            } else if (k == 3) {
                const double tol = a.number<double>("tol");
                const std::size_t maxiter = a.count("maxiter");
                a.done();
                r = pfqn::pfqn_tay(L, N, Z, tol, maxiter);
            } else {
                const double tol = a.number<double>("tol");
                const std::size_t maxiter = a.count("maxiter");
                const Matrix<T> QN0 = a.matrix<T>("QN0");
                a.done();
                r = pfqn::pfqn_tay(L, N, Z, tol, maxiter, QN0);
            }
        }
        return amva_out(r, "it");
    }
};

struct OpScat {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const bool lng = all_or_none(a, "pfqn_scat", {"type", "tol", "maxiter", "QN0"});
        pfqn::LinearizerResult<T> r;
        if (lng) {
            const Matrix<T> Z = a.matrix<T>("Z");
            const std::vector<pfqn::SchedStrategy> type = sched_list(a, "type", "pfqn_scat");
            const double tol = a.number<double>("tol");
            const int maxiter = a.required_integer("maxiter");
            const Matrix<T> QN0 = a.matrix_or_empty<T>("QN0");
            a.done();
            r = pfqn::pfqn_scat(L, N, Z, type, tol, maxiter, QN0);
        } else if (a.has("Z")) {
            const Matrix<T> Z = a.matrix<T>("Z");
            a.done();
            r = pfqn::pfqn_scat(L, N, Z);
        } else {
            a.done();
            r = pfqn::pfqn_scat(L, N);
        }
        return linearizer_out(r);
    }
};

struct OpSchmidt {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = a.ints("N");
        const Matrix<int> S = int_matrix(a, "S");
        const std::vector<pfqn::SchedStrategy> sched = sched_list(a, "sched", "pfqn_schmidt");
        pfqn::SchmidtResult<T> r;
        if (a.has("v")) {
            const Matrix<T> v = a.matrix<T>("v");
            a.done();
            r = pfqn::pfqn_schmidt(D, N, S, sched, v);
        } else {
            a.done();
            r = pfqn::pfqn_schmidt(D, N, S, sched);
        }
        return schmidt_out(r);
    }
};

struct OpSchmidtExt {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = a.ints("N");
        const Matrix<int> S = int_matrix(a, "S");
        const std::vector<pfqn::SchedStrategy> sched = sched_list(a, "sched", "pfqn_schmidt_ext");
        a.done();
        return schmidt_out(pfqn::pfqn_schmidt_ext(D, N, S, sched));
    }
};

struct OpMarie {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        const Matrix<T> scv = a.matrix<T>("scv");
        pfqn::MarieResult<T> r;
        if (all_or_none(a, "pfqn_marie", {"tol", "maxiter", "nservers"})) {
            const double tol = a.number<double>("tol");
            const int maxiter = a.required_integer("maxiter");
            const std::vector<int> ns = a.ints("nservers");
            a.done();
            r = pfqn::pfqn_marie(L, N, Z, scv, tol, maxiter, ns);
        } else {
            a.done();
            r = pfqn::pfqn_marie(L, N, Z, scv);
        }
        Json out;
        out["X"] = encode_vector(r.X);
        out["Q"] = encode_matrix(r.Q);
        out["U"] = encode_matrix(r.U);
        out["C"] = encode_matrix(r.C);
        out["it"] = r.it;
        if (r.cds.empty()) {
            out["mu"] = encode_matrix(r.mu);
        } else {
            Json mu = Json::array();
            for (const auto& c : r.cds) {
                Json e;
                e["N"] = encode_ints(c.N);
                e["muCox"] = encode_vectors(c.muCox);
                e["muExp"] = encode_vectors(c.muExp);
                mu.push_back(e);
            }
            out["mu"] = mu;
        }
        return out;
    }
};

/** pfqn_stdf and pfqn_stdf_heur share their signature and result. */
template <bool Heur>
struct OpStdf {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const std::vector<int> S = a.ints("S");
        const std::vector<std::size_t> fcfs = indices(a, "fcfsNodes");
        const Matrix<T> rates = a.matrix<T>("rates");
        const std::vector<T> tset = a.vector<T>("tset");
        a.done();
        const pfqn::StdfResult<T> r = Heur
                                          ? pfqn::pfqn_stdf_heur(L, N, Z, S, fcfs, rates, tset)
                                          : pfqn::pfqn_stdf(L, N, Z, S, fcfs, rates, tset);
        Json rd = Json::array();
        for (const auto& row : r.RD) rd.push_back(encode_matrices(row));
        Json out;
        out["RD"] = rd;
        out["tset"] = encode_vector(r.tset);
        out["isNumStable"] = r.isNumStable;
        return out;
    }
};

struct OpSqni {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> L = a.vector<T>("L");
        const std::vector<T> Z = a.vector<T>("Z");
        a.done();
        const pfqn::SqniResult<T> r = pfqn::pfqn_sqni(N, L, Z);
        Json out;
        out["Q"] = encode_vector(r.Q);
        out["U"] = encode_vector(r.U);
        out["X"] = encode_vector(r.X);
        return out;
    }
};

struct OpSdr {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> S = a.matrix<T>("S");
        const Matrix<T> xi = a.matrix<T>("xi");
        const std::vector<std::size_t> N = indices(a, "N");
        OptObj o(a, "sdr", "pfqn_sdr");
        if (!o.given()) throw InputError("pfqn_sdr: missing required argument 'sdr'");
        pfqn::SdrStruct sdr;
        auto idx = [&](const char* k) {
            const std::vector<int> v = int_vector_from_json(o.get(k), o.where(k));
            std::vector<std::size_t> out;
            for (int x : v) {
                if (x < 0) throw InputError(o.where(k) + " cannot be negative");
                out.push_back(static_cast<std::size_t>(x));
            }
            return out;
        };
        sdr.entry = o.count("entry");
        sdr.departure = o.count("departure");
        {
            const Json& br = o.get("branch");
            if (!br.is_array()) throw InputError(o.where("branch") + " must be a list of index lists");
            for (std::size_t b = 0; b < br.size(); ++b) {
                std::vector<std::size_t> blk;
                if (!br[b].is_null())
                    for (int x : int_vector_from_json(br[b], o.where("branch"))) {
                        if (x < 0) throw InputError(o.where("branch") + " cannot be negative");
                        blk.push_back(static_cast<std::size_t>(x));
                    }
                sdr.branch.push_back(blk);
            }
        }
        sdr.entryOf = idx("entryOf");
        sdr.departureOf = idx("departureOf");
        sdr.level = idx("level");
        sdr.C = vector_from_json<double>(o.get("C"), o.where("C"));
        sdr.d = matrix_from_json<double>(o.get("d"), o.where("d"));
        o.done();
        pfqn::SdrResult<T> r;
        if (a.has("alpha")) {
            const Matrix<T> alpha = a.matrix<T>("alpha");
            a.done();
            r = pfqn::pfqn_sdr(S, xi, N, sdr, alpha);
        } else {
            a.done();
            r = pfqn::pfqn_sdr(S, xi, N, sdr);
        }
        Json out;
        out["Q"] = encode_matrix(r.QN);
        out["X"] = encode_matrix(r.XN);
        out["U"] = encode_matrix(r.UN);
        out["R"] = encode_matrix(r.RN);
        out["G"] = encode_scalar(r.G);
        return out;
    }
};

// ---------------------------------------------------------------------------
// Bounds
// ---------------------------------------------------------------------------

/** Scalar-throughput bounds of signature (L, N, Z) -> T; Key is the MATLAB output name. */
template <template <class> class F>
struct OpXzBound {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const T N = a.number<T>("N");
        const T Z = a.number<T>("Z");
        a.done();
        Json out;
        out[F<T>::key] = encode_scalar(F<T>::call(L, N, Z));
        return out;
    }
};
template <class T>
struct XzAbaLow {
    static constexpr const char* key = "XN";
    static T call(const std::vector<T>& L, const T& N, const T& Z) { return pfqn::pfqn_xzabalow(L, N, Z); }
};
template <class T>
struct XzAbaUp {
    static constexpr const char* key = "XN";
    static T call(const std::vector<T>& L, const T& N, const T& Z) { return pfqn::pfqn_xzabaup(L, N, Z); }
};
template <class T>
struct XzGsbLow {
    static constexpr const char* key = "X";
    static T call(const std::vector<T>& L, const T& N, const T& Z) { return pfqn::pfqn_xzgsblow(L, N, Z); }
};
template <class T>
struct XzGsbUp {
    static constexpr const char* key = "X";
    static T call(const std::vector<T>& L, const T& N, const T& Z) { return pfqn::pfqn_xzgsbup(L, N, Z); }
};

template <bool Up>
struct OpQzgb {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const T N = a.number<T>("N");
        const T Z = a.number<T>("Z");
        const std::size_t i = a.count("i");
        a.done();
        Json out;
        out["Qgb"] = encode_scalar(Up ? pfqn::pfqn_qzgbup(L, N, Z, i)
                                      : pfqn::pfqn_qzgblow(L, N, Z, i));
        return out;
    }
};

struct OpSsd {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const T N = a.number<T>("N");
        const T Z = a.number<T>("Z");
        pfqn::SsdBounds<T> r;
        if (a.has("nservers")) {
            const std::vector<T> ns = a.vector<T>("nservers");
            a.done();
            r = pfqn::pfqn_ssd(L, N, Z, ns);
        } else {
            a.done();
            r = pfqn::pfqn_ssd(L, N, Z);
        }
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        return out;
    }
};

struct OpMcub {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<T> N = a.vector<T>("N");
        pfqn::McubBounds<T> r;
        if (a.has("Z")) {
            const std::vector<T> Z = a.vector<T>("Z");
            a.done();
            r = pfqn::pfqn_mcub(L, N, Z);
        } else {
            a.done();
            r = pfqn::pfqn_mcub(L, N);
        }
        Json out;
        out["Xub"] = encode_vector(r.Xub);
        out["Xlb"] = encode_vector(r.Xlb);
        return out;
    }
};

struct OpMwrbb {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> V = a.matrix<T>("V");
        const Matrix<T> S = a.matrix<T>("S");
        const std::vector<T> N = a.vector<T>("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::MwrbbBounds<T> r;
        if (all_or_none(a, "pfqn_mwrbb", {"sched", "prio"})) {
            std::vector<pfqn::MwrbbSched> sched;
            for (int c : a.ints("sched")) {
                if (c < 0 || c > 4)
                    throw InputError("pfqn_mwrbb: 'sched' codes are 0=FIFO, 1=PS, 2=non-preemptive "
                                     "priority, 3=preemptive priority, 4=ABA; got " +
                                     std::to_string(c));
                sched.push_back(static_cast<pfqn::MwrbbSched>(c));
            }
            const std::vector<int> prio = a.ints("prio");
            a.done();
            r = pfqn::pfqn_mwrbb(V, S, N, Z, sched, prio);
        } else {
            a.done();
            r = pfqn::pfqn_mwrbb(V, S, N, Z);
        }
        Json out;
        out["Xlo"] = encode_vector(r.Xlo);
        out["Xup"] = encode_vector(r.Xup);
        out["Wlo"] = encode_matrix(r.Wlo);
        return out;
    }
};

struct OpPbh {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        const T Z = a.number<T>("Z");
        pfqn::PbhBounds<T> r;
        if (a.has("level")) {
            const int level = a.required_integer("level");
            a.done();
            r = pfqn::pfqn_pbh(L, N, Z, level);
        } else {
            a.done();
            r = pfqn::pfqn_pbh(L, N, Z);
        }
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        out["Qlo"] = encode_vector(r.Qlo);
        out["Qhi"] = encode_vector(r.Qhi);
        return out;
    }
};

struct OpSib {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        const T Z = a.number<T>("Z");
        pfqn::SibBounds<T> r;
        if (a.has("level")) {
            const int level = a.required_integer("level");
            a.done();
            r = pfqn::pfqn_sib(L, N, Z, level);
        } else {
            a.done();
            r = pfqn::pfqn_sib(L, N, Z);
        }
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        out["Wlo"] = encode_scalar(r.Wlo);
        out["Whi"] = encode_scalar(r.Whi);
        return out;
    }
};

/** [XN,QN,UN,CN,lG,P0] = pfqn_mvams_closed(L, N, Z, mi, S). */
struct OpMvamsClosed {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const Matrix<T> Z = a.matrix_or_empty<T>("Z");
        const std::vector<T> mi = a.vector_or_empty<T>("mi");
        const std::vector<int> S = pop_with_open_or_empty(a, "S");
        a.done();
        const pfqn::MvamsClosedResult<T> r = pfqn::pfqn_mvams_closed(L, N, Z, mi, S, true);
        Json out;
        out["XN"] = encode_vector(r.XN);
        out["QN"] = encode_matrix(r.QN);
        out["UN"] = encode_vector(r.UN);
        out["CN"] = encode_matrix(r.CN);
        out["lG"] = r.lG;
        out["P0"] = encode_vector(r.P0);
        return out;
    }
};

/** [Xlo,Xhi,info] = pfqn_kriz_bounds(L, N, Z, level). */
struct OpKrizBounds {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        const T Z = a.has("Z") ? a.number<T>("Z") : num_traits<T>::from_int(0);
        const int level = a.integer("level", 0);
        a.done();
        const pfqn::KrizBounds<T> r = pfqn::pfqn_kriz_bounds(L, N, Z, level);
        Json info;
        info["Ys_lo"] = encode_scalar(r.info.Ys_lo);
        info["Ys_hi"] = encode_scalar(r.info.Ys_hi);
        info["Ye"] = encode_scalar(r.info.Ye);
        info["Yes"] = encode_scalar(r.info.Yes);
        info["Xab"] = encode_scalar(r.info.Xab);
        // NaN at level 0 in MATLAB, spelled "NaN" as elsewhere in this layer
        info["Ylo_i"] = r.info.has_level ? encode_scalar(r.info.Ylo_i) : Json("NaN");
        info["Yhi_i"] = r.info.has_level ? encode_scalar(r.info.Yhi_i) : Json("NaN");
        info["level"] = r.info.level;
        info["B"] = encode_scalar(r.info.B);
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        out["info"] = info;
        return out;
    }
};

/** [Xlo,Xhi] = pfqn_ibjb_bounds(L, N, Z). */
struct OpIbjbBounds {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        const T Z = a.has("Z") ? a.number<T>("Z") : num_traits<T>::from_int(0);
        a.done();
        const pfqn::IbjbBounds<T> r = pfqn::pfqn_ibjb_bounds(L, N, Z);
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        return out;
    }
};

/** [Xlo,Xhi,info] = pfqn_ldsy_bounds(L, N, Z, mu). */
struct OpLdsyBounds {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const int N = a.required_integer("N");
        const T Z = a.has("Z") ? a.number<T>("Z") : num_traits<T>::from_int(0);
        const Matrix<T> mu = a.matrix_or_empty<T>("mu");
        a.done();
        const pfqn::LdsyBounds<T> r = pfqn::pfqn_ldsy_bounds(L, N, Z, mu);
        // NaN where MATLAB has NaN, spelled "NaN" as elsewhere in this layer
        const auto opt = [](bool has, const T& v) { return has ? encode_scalar(v) : Json("NaN"); };
        Json info;
        info["thm31_lo"] = opt(r.info.has_thm31_lo, r.info.thm31_lo);
        info["thm31_hi"] = opt(r.info.has_thm31_hi, r.info.thm31_hi);
        info["thm32_lo"] = opt(r.info.has_thm32_lo, r.info.thm32_lo);
        info["thm33_lo"] = opt(r.info.has_thm33_lo, r.info.thm33_lo);
        info["thm33_hi"] = opt(r.info.has_thm33_hi, r.info.thm33_hi);
        info["thm42_lo"] = opt(r.info.has_thm42_lo, r.info.thm42_lo);
        info["sec42_bjb"] = opt(r.info.has_sec42_bjb, r.info.sec42_bjb);
        info["sec42_hi"] = opt(r.info.has_sec42_hi, r.info.sec42_hi);
        info["Kopt"] = r.info.Kopt > 0 ? Json(r.info.Kopt) : Json("NaN");
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        out["info"] = info;
        return out;
    }
};

struct OpScb {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> L = a.vector<T>("L");
        const long N = a_long(a, "N");
        a.done();
        const pfqn::ScbBounds<T> r = pfqn::pfqn_scb(L, N);
        Json out;
        out["Xlo"] = encode_scalar(r.Xlo);
        out["Xhi"] = encode_scalar(r.Xhi);
        out["Ulo"] = encode_vector(r.Ulo);
        out["Uhi"] = encode_vector(r.Uhi);
        return out;
    }
};

struct OpScbgap {
    template <class T>
    static Json run(Args& a) {
        const long N = a_long(a, "N");
        const long K = a_long(a, "K");
        T e;
        if (all_or_none(a, "pfqn_scbgap", {"r", "undominated"})) {
            const long r = a_long(a, "r");
            const bool und = a.boolean("undominated", false);
            a.done();
            e = pfqn::pfqn_scbgap<T>(N, K, r, und);
        } else {
            a.done();
            e = pfqn::pfqn_scbgap<T>(N, K);
        }
        Json out;
        out["e"] = encode_scalar(e);
        return out;
    }
};

struct OpUsumbound {
    template <class T>
    static Json run(Args& a) {
        const long R = a_long(a, "R");
        const long K = a_long(a, "K");
        const long N = a_long(a, "N");
        a.done();
        Json out;
        out["Umax"] = encode_scalar(pfqn::pfqn_usumbound<T>(R, K, N));
        return out;
    }
};

struct OpMinclasses {
    template <class T>
    static Json run(Args& a) {
        const T Usum = a.number<T>("Usum");
        const long K = a_long(a, "K");
        const long N = a_long(a, "N");
        a.done();
        Json out;
        out["Rmin"] = static_cast<long long>(pfqn::pfqn_minclasses(Usum, K, N));
        return out;
    }
};

// ---------------------------------------------------------------------------
// Small structural helpers
// ---------------------------------------------------------------------------

struct OpUnique {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        pfqn::UniqueResult<T> r;
        if (all_or_none(a, "pfqn_unique", {"mu", "gamma"})) {
            const Matrix<T> mu = a.matrix_or_empty<T>("mu");
            const Matrix<T> gamma = a.matrix_or_empty<T>("gamma");
            a.done();
            r = pfqn::pfqn_unique(L, mu, gamma);
        } else {
            a.done();
            r = pfqn::pfqn_unique(L);
        }
        Json out;
        out["L_unique"] = encode_matrix(r.L);
        out["mu_unique"] = encode_matrix(r.mu);
        out["gamma_unique"] = encode_matrix(r.gamma);
        out["mi"] = encode_ints(r.mi);
        out["mapping"] = enc_idx(r.mapping);
        return out;
    }
};

struct OpMushift {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> mu = a.matrix<T>("mu");
        const std::vector<std::size_t> iset = indices(a, "iset");
        a.done();
        Json out;
        out["mushifted"] = encode_matrix(pfqn::pfqn_mushift(mu, iset));
        return out;
    }
};

struct OpMuMs {
    template <class T>
    static Json run(Args& a) {
        const int N = a.required_integer("N");
        const int m = a.required_integer("m");
        const int c = a.required_integer("c");
        a.done();
        Json out;
        out["mu"] = encode_vector(pfqn::pfqn_mu_ms<T>(N, m, c));
        return out;
    }
};

// ---------------------------------------------------------------------------
// Sensitivities and moments
// ---------------------------------------------------------------------------

struct OpSens {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::SensResult<T> r;
        if (a.has("mi")) {
            const std::vector<int> mi = a.ints("mi");
            a.done();
            r = pfqn::pfqn_sens(L, N, Z, mi);
        } else {
            a.done();
            r = pfqn::pfqn_sens(L, N, Z);
        }
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["CN"] = encode_matrix(r.CN);
        Json ps = Json::array();
        for (const auto& p : r.params) {
            Json e;
            e["type"] = std::string(1, p.type);
            e["station"] = p.station;
            e["class"] = static_cast<std::uint64_t>(p.cls);
            ps.push_back(e);
        }
        s["params"] = ps;
        s["dX"] = encode_matrix(r.dX);
        s["dQ"] = encode_matrices(r.dQ);
        s["dU"] = encode_matrices(r.dU);
        s["dR"] = encode_matrices(r.dR);
        s["QCov"] = encode_matrix(r.QCov);
        s["QVar"] = encode_matrix(r.QVar);
        s["QTotVar"] = encode_vector(r.QTotVar);
        s["QCovAsym"] = encode_scalar(r.QCovAsym);
        Json out;
        out["sens"] = s;
        return out;
    }
};

struct OpSensLdmxEc {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const Matrix<T> mu = a.matrix<T>("mu");
        a.done();
        const pfqn::SensLdmxEcResult<T> r = pfqn::pfqn_sens_ldmx_ec(lambda, D, mu);
        Json out;
        out["EC"] = encode_matrix(r.EC);
        out["E"] = encode_matrix(r.E);
        out["Eprime"] = encode_matrix(r.Eprime);
        out["Lo"] = encode_vector(r.Lo);
        out["dEC"] = encode_matrix(r.dEC);
        out["dE"] = encode_matrix(r.dE);
        out["dEprime"] = encode_matrix(r.dEprime);
        return out;
    }
};

struct OpSensLinearizer {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::SensLinearizerResult<T> r;
        if (all_or_none(a, "pfqn_sens_linearizer", {"tol", "maxiter"})) {
            const T tol = a.number<T>("tol");
            const unsigned maxiter = a.uinteger("maxiter");
            a.done();
            r = pfqn::pfqn_sens_linearizer(L, N, Z, &tol, maxiter);
        } else {
            a.done();
            r = pfqn::pfqn_sens_linearizer(L, N, Z);
        }
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["WN"] = encode_matrix(r.WN);
        s["m"] = encode_vector(r.m);
        s["dm"] = encode_matrix(r.dm);
        s["d2m"] = encode_vector(r.d2m);
        s["Cov"] = encode_matrix(r.Cov);
        s["Var"] = encode_vector(r.Var);
        s["M2"] = encode_vector(r.M2);
        s["M3"] = encode_vector(r.M3);
        s["Skew"] = encode_vector(r.Skew);
        s["CovAsym"] = encode_scalar(r.CovAsym);
        s["iter"] = r.iter;
        Json out;
        out["res"] = s;
        return out;
    }
};

struct OpSensMom {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::SensMomResult<T> r;
        if (all_or_none(a, "pfqn_sens_mom", {"mi", "groups"})) {
            const std::vector<int> mi = a.ints_or_empty("mi");
            const std::vector<int> groups = a.ints_or_empty("groups");
            a.done();
            r = pfqn::pfqn_sens_mom(L, N, Z, mi, groups);
        } else {
            a.done();
            r = pfqn::pfqn_sens_mom(L, N, Z);
        }
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["CN"] = encode_matrix(r.CN);
        s["m"] = encode_matrix(r.m);
        s["d2m"] = encode_matrix(r.d2m);
        s["Cov"] = encode_matrix(r.Cov);
        s["dm"] = encode_matrix(r.dm);
        s["Var"] = encode_matrix(r.Var);
        s["M2"] = encode_matrix(r.M2);
        s["M3"] = encode_matrix(r.M3);
        s["Skew"] = encode_matrix(r.Skew);
        s["CovAsym"] = encode_scalar(r.CovAsym);
        Json out;
        out["mom"] = s;
        return out;
    }
};

struct OpSensMva {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::SensMvaResult<T> r;
        if (a.has("mi")) {
            const std::vector<int> mi = a.ints("mi");
            a.done();
            r = pfqn::pfqn_sens_mva(L, N, Z, mi);
        } else {
            a.done();
            r = pfqn::pfqn_sens_mva(L, N, Z);
        }
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["CN"] = encode_matrix(r.CN);
        s["QCov"] = encode_matrices(r.QCov);
        s["QVar"] = encode_matrix(r.QVar);
        s["QTotVar"] = encode_vector(r.QTotVar);
        s["QCovAsym"] = encode_scalar(r.QCovAsym);
        Json out;
        out["mom"] = s;
        return out;
    }
};

struct OpSensMvaldmx {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = pop_with_open(a, "N");
        const std::vector<T> Z = a.vector<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        a.done();
        const pfqn::SensMvaldmxResult<T> r = pfqn::pfqn_sens_mvaldmx(lambda, D, N, Z, mu);
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["CN"] = encode_matrix(r.CN);
        s["QCov"] = encode_matrices(r.QCov);
        s["QCovFull"] = encode_matrix(r.QCovFull);
        s["QVar"] = encode_matrix(r.QVar);
        s["QTotVar"] = encode_vector(r.QTotVar);
        s["QCovAsym"] = encode_scalar(r.QCovAsym);
        Json out;
        out["mom"] = s;
        return out;
    }
};

struct OpSensMomldmx {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> lambda = a.vector<T>("lambda");
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = pop_with_open(a, "N");
        const std::vector<T> Z = a.vector<T>("Z");
        const Matrix<T> mu = a.matrix<T>("mu");
        const std::vector<int> groups = a.ints_or_empty("groups");
        a.done();
        const pfqn::SensMomResult<T> r = pfqn::pfqn_sens_momldmx(lambda, D, N, Z, mu, groups);
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["CN"] = encode_matrix(r.CN);
        s["m"] = encode_matrix(r.m);
        s["d2m"] = encode_matrix(r.d2m);
        s["Cov"] = encode_matrix(r.Cov);
        s["dm"] = encode_matrix(r.dm);
        s["Var"] = encode_matrix(r.Var);
        s["M2"] = encode_matrix(r.M2);
        s["M3"] = encode_matrix(r.M3);
        s["Skew"] = encode_matrix(r.Skew);
        s["CovAsym"] = encode_scalar(r.CovAsym);
        Json out;
        out["mom"] = s;
        return out;
    }
};

struct OpSensRespt {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> S = a.vector<T>("S");
        const Matrix<T> V = a.matrix<T>("V");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::SensResptResult<T> r;
        if (all_or_none(a, "pfqn_sens_respt", {"b", "tmax"})) {
            const std::vector<int> b = a.ints("b");
            const int tmax = a.required_integer("tmax");
            a.done();
            r = pfqn::pfqn_sens_respt(S, V, N, Z, b, tmax);
        } else {
            a.done();
            r = pfqn::pfqn_sens_respt(S, V, N, Z);
        }
        Json s;
        s["XN"] = encode_vector(r.XN);
        s["QN"] = encode_matrix(r.QN);
        s["UN"] = encode_matrix(r.UN);
        s["W"] = encode_matrix(r.W);
        s["WM"] = encode_matrices(r.WM);
        s["WVar"] = encode_matrix(r.WVar);
        s["WSkew"] = encode_matrix(r.WSkew);
        s["m"] = encode_vector(r.m);
        s["Var"] = encode_vector(r.Var);
        s["p"] = encode_matrix(r.p);
        s["Wresid"] = encode_matrix(r.Wresid);
        Json out;
        out["res"] = s;
        return out;
    }
};

struct OpQlenJointMoments {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector<T>("Z");
        a.unsupported("lGsrc", "the injected log G source is a callable, which has no JSON "
                               "representation; omit it to have pfqn_nc supply log G");
        std::vector<std::pair<std::size_t, std::size_t> > pairs;
        if (a.has("pairs")) {
            const Matrix<int> P = int_matrix(a, "pairs");
            if (!P.empty() && P.cols() != 2)
                throw InputError("pfqn_qlen_joint_moments: 'pairs' must be a P x 2 matrix of "
                                 "0-based (station, class) indices");
            for (std::size_t p = 0; p < P.rows(); ++p) {
                if (P(p, 0) < 0 || P(p, 1) < 0)
                    throw InputError("pfqn_qlen_joint_moments: 'pairs' holds 0-based indices");
                pairs.emplace_back(static_cast<std::size_t>(P(p, 0)),
                                   static_cast<std::size_t>(P(p, 1)));
            }
        }
        const bool lng = all_or_none(a, "pfqn_qlen_joint_moments", {"route", "options"});
        pfqn::QlenJointMomentsResult<T> r;
        if (lng) {
            const pfqn::QlenJointRoute route = enum_of<pfqn::QlenJointRoute>(
                "pfqn_qlen_joint_moments", "route", a.text("route", ""),
                {{"auto", pfqn::QlenJointRoute::Auto},
                 {"tail", pfqn::QlenJointRoute::Tail},
                 {"pmf", pfqn::QlenJointRoute::Pmf}});
            OptObj o(a, "options", "pfqn_qlen_joint_moments");
            const pfqn::NcMethod method = pfqn::nc_method_of(o.text("method"));
            pfqn::NcOptions nopt = nc_options(o, "pfqn_qlen_joint_moments");
            if (o.has("tol")) nopt.tol = o.number<double>("tol");
            o.done();
            a.done();
            r = pfqn::pfqn_qlen_joint_moments(L, N, Z, pairs, route,
                                              pfqn::QlenJointLgSource<T>(), method, nopt);
        } else {
            a.done();
            r = a.has("pairs") ? pfqn::pfqn_qlen_joint_moments(L, N, Z, pairs)
                               : pfqn::pfqn_qlen_joint_moments(L, N, Z);
        }
        Json out;
        out["tail"] = enc_tensor(r.tail);
        out["binomial"] = enc_tensor(r.binomial);
        out["factorial"] = enc_tensor(r.factorial);
        out["raw"] = enc_tensor(r.raw);
        out["central"] = enc_tensor(r.central);
        out["cumulant"] = enc_tensor(r.cumulant);
        out["mean"] = encode_vector(r.mean);
        out["cov"] = encode_matrix(r.cov);
        Json info;
        info["route"] = r.route;
        info["points"] = encode_count(r.points);
        info["served"] = encode_count(r.served);
        info["evals"] = encode_count(r.evals);
        info["exact"] = r.exact;
        Json pj = Json::array();
        for (const auto& p : r.pairs)
            pj.push_back(Json::array({static_cast<std::uint64_t>(p.first),
                                      static_cast<std::uint64_t>(p.second)}));
        info["pairs"] = pj;
        info["dims"] = enc_idx(r.dims);
        out["info"] = info;
        return out;
    }
};

struct OpResptPsMoments {
    template <class T>
    static Json run(Args& a) {
        const std::vector<T> S = a.vector<T>("S");
        const std::vector<long> N = longs(a, "N");
        const std::vector<T> Z = a.vector<T>("Z");
        pfqn::ResptPsMomentsResult<T> r;
        if (a.has("method")) {
            const pfqn::ResptPsRoute m = enum_of<pfqn::ResptPsRoute>(
                "pfqn_respt_ps_moments", "method", a.text("method", ""),
                {{"auto", pfqn::ResptPsRoute::Auto},
                 {"exact", pfqn::ResptPsRoute::Exact},
                 {"asymptotic", pfqn::ResptPsRoute::Asymptotic}});
            a.done();
            r = pfqn::pfqn_respt_ps_moments(S, N, Z, m);
        } else {
            a.done();
            r = pfqn::pfqn_respt_ps_moments(S, N, Z);
        }
        Json o;
        Json ms = Json::array();
        for (pfqn::ResptPsMethod m : r.method) {
            switch (m) {
                case pfqn::ResptPsMethod::None: ms.push_back("none"); break;
                case pfqn::ResptPsMethod::Exact: ms.push_back("exact"); break;
                case pfqn::ResptPsMethod::Asymptotic: ms.push_back("asymptotic"); break;
                case pfqn::ResptPsMethod::Unavailable: ms.push_back("unavailable"); break;
            }
        }
        o["method"] = ms;
        o["c0"] = encode_vector(r.c0);
        o["c1"] = encode_vector(r.c1);
        o["alpha"] = encode_vector(r.alpha);
        o["nstates"] = encode_vector(r.nstates);
        o["expansionParam"] = encode_scalar(r.expansionParam);
        Json out;
        out["W"] = encode_vector(r.W);
        out["W2"] = encode_vector(r.W2);
        out["out"] = o;
        return out;
    }
};


// ---------------------------------------------------------------------------
// Seeded Monte Carlo estimators: the port draws from a caller-owned
// pfqn::McRng, which the JSON form names by a required seed (required_seed).
// ---------------------------------------------------------------------------

/**
 * pfqn_mcmc(L, N, Z, s, options): MATLAB's [X, Q, ci]. options carries
 * samples (1e5), seed (required) and config.mcmc_batches (30) and
 * config.mcmc_burnin (0.1); s lists servers per station, Inf for a delay.
 */
struct OpMcmc {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector_or_empty<T>("Z");
        const std::vector<double> sv = a.vector_or_empty<double>("s");
        const Json* oj = a.opt("options");
        a.done();
        if (!oj)
            throw InputError("pfqn_mcmc: options.seed is required; the port draws from a seeded "
                             "generator and has no session RNG to fall back on");
        Args op(*oj, "pfqn_mcmc options");
        const std::size_t samples = op.count("samples", 100000);
        std::size_t nbatches = pfqn::MCMC_DEFAULT_BATCHES;
        double burnin = pfqn::MCMC_DEFAULT_BURNIN;
        if (const Json* cj = op.opt("config")) {
            Args cfg(*cj, "pfqn_mcmc options.config");
            nbatches = cfg.count("mcmc_batches", nbatches);
            burnin = cfg.scalar<double>("mcmc_burnin", burnin);
            cfg.done();
        }
        const std::uint64_t seed = required_seed(op, "pfqn_mcmc", "options.seed");
        op.done();
        pfqn::McRng rng(seed);
        const pfqn::McmcResult<T> r = pfqn::pfqn_mcmc(L, N, Z, sv, samples, nbatches, burnin, rng);
        Json ci;
        ci["Xse"] = encode_vector(r.Xse);
        ci["Xlo"] = encode_vector(r.Xlo);
        ci["Xhi"] = encode_vector(r.Xhi);
        ci["Qse"] = encode_matrix(r.Qse);
        ci["Qlo"] = encode_matrix(r.Qlo);
        ci["Qhi"] = encode_matrix(r.Qhi);
        ci["batches"] = encode_count(r.batches);
        ci["samples"] = encode_count(r.samples);
        ci["burnin"] = encode_count(r.burnin);
        Json out;
        out["X"] = encode_vector(r.X);
        out["Q"] = encode_matrix(r.Q);
        out["ci"] = ci;
        return out;
    }
};

/**
 * pfqn_mci(D, N, Z, I, variant, seed): Monte Carlo integration estimate of
 * [G, lG]. The port returns the estimate, not MATLAB's third output lZ (the
 * per-sample log values), so lZ is not in the result.
 */
struct OpMci {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> D = a.matrix<T>("D");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector_or_empty<T>("Z");
        const std::size_t I = a.count("I", 100000);
        std::string v = a.text("variant", "imci");
        for (char& c : v) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        pfqn::MciVariant variant;
        if (v == "imci") variant = pfqn::MciVariant::Imci;
        else if (v == "mci") variant = pfqn::MciVariant::Mci;
        else if (v == "rm") variant = pfqn::MciVariant::Rm;
        else if (v == "amci") variant = pfqn::MciVariant::Amci;
        else if (v == "lhsmci") variant = pfqn::MciVariant::Lhsmci;
        else throw InputError("pfqn_mci: variant must be one of imci, mci, rm, amci, lhsmci; got '" +
                              v + "'");
        pfqn::McRng rng(required_seed(a, "pfqn_mci"));
        a.done();
        const pfqn::NcResult<T> r = pfqn::pfqn_mci(D, N, Z, I, variant, rng);
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = encode_scalar(r.lG);
        return out;
    }
};

/** pfqn_mmsample2(L, N, Z, samples, seed): McKenna-Mitra sampling estimate. */
struct OpMmsample2 {
    template <class T>
    static Json run(Args& a) {
        const Matrix<T> L = a.matrix<T>("L");
        const std::vector<int> N = a.ints("N");
        const std::vector<T> Z = a.vector_or_empty<T>("Z");
        const std::size_t samples = a.count("samples", 100000);
        pfqn::McRng rng(required_seed(a, "pfqn_mmsample2"));
        a.done();
        const pfqn::NcResult<T> r = pfqn::pfqn_mmsample2(L, N, Z, samples, rng);
        Json out;
        out["G"] = encode_scalar(r.G);
        out["lG"] = encode_scalar(r.lG);
        return out;
    }
};

}  // namespace

void register_api_pfqn_b(DispatchTable& t) {
    t["pfqn_manjunath"] = make<OpManjunath>();
    t["pfqn_marie"] = make<NeedsTranscendental<OpMarie> >();
    t["pfqn_stdf"] = make<NeedsTranscendental<OpStdf<false> > >();
    t["pfqn_stdf_heur"] = make<NeedsTranscendental<OpStdf<true> > >();
    t["pfqn_mvams"] = make<OpMvams>();
    t["pfqn_mvablo"] = make<OpMvablo>();
    t["pfqn_oqnrc"] = make<DoubleOnly<OpOqnrc> >();
    t["pfqn_debemva"] = make<OpDebemva>();
    t["pfqn_mvald"] = make<OpMvald>();
    t["pfqn_mvamx"] = make<OpMvamx>();
    t["pfqn_mvaldmx"] = make<OpMvaldmx>();
    t["pfqn_mvaldms"] = make<OpMvaldms>();
    t["pfqn_xzabalow"] = make<OpXzBound<XzAbaLow> >();
    t["pfqn_xzabaup"] = make<OpXzBound<XzAbaUp> >();
    t["pfqn_xzgsblow"] = make<NeedsTranscendental<OpXzBound<XzGsbLow> > >();
    t["pfqn_xzgsbup"] = make<NeedsTranscendental<OpXzBound<XzGsbUp> > >();
    t["pfqn_qzgblow"] = make<OpQzgb<false> >();
    t["pfqn_qzgbup"] = make<OpQzgb<true> >();
    t["pfqn_ssd"] = make<OpSsd>();
    t["pfqn_unique"] = make<OpUnique>();
    t["pfqn_mushift"] = make<OpMushift>();
    t["pfqn_qsa"] = make<NeedsTranscendental<OpQsa> >();
    t["pfqn_qdamva"] = make<NeedsTranscendental<OpQdamva> >();
    t["pfqn_qdlin"] = make<NeedsTranscendental<OpQdlin> >();
    t["pfqn_schmidt"] = make<NeedsTranscendental<OpSchmidt> >();
    t["pfqn_schmidt_ext"] = make<NeedsTranscendental<OpSchmidtExt> >();
    t["pfqn_mu_ms"] = make<OpMuMs>();
    t["pfqn_nc"] = make<OpNc>();
    t["pfqn_nc_sanitize"] = make<OpNcSanitize>();
    t["pfqn_ncld"] = make<OpNcld>();
    t["pfqn_ncldmx"] = make<OpNcldmx>();
    t["pfqn_ncenum"] = make<DoubleOnly<OpNcenum> >();
    t["pfqn_perm"] = make<OpPerm>();
    t["pfqn_mcub"] = make<OpMcub>();
    t["pfqn_mmint2"] = make<NeedsTranscendental<OpMmint2> >();
    t["pfqn_mwrbb"] = make<OpMwrbb>();
    t["pfqn_nre"] = make<NeedsTranscendental<OpNr<NreCall> > >();
    t["pfqn_nrl"] = make<NeedsTranscendental<OpNr<NrlCall> > >();
    t["pfqn_nrp"] = make<NeedsTranscendental<OpNr<NrpCall> > >();
    t["pfqn_oi_fnc"] = make<OpOiFnc>();
    t["pfqn_panacea"] = make<NeedsTranscendental<OpPanacea> >();
    t["pfqn_panaceald"] = make<NeedsTranscendental<OpPanaceald> >();
    t["pfqn_pbh"] = make<OpPbh>();
    t["pfqn_propfair"] = make<NeedsTranscendental<OpPropfair> >();
    t["pfqn_sens"] = make<OpSens>();
    t["pfqn_sens_ldmx_ec"] = make<OpSensLdmxEc>();
    t["pfqn_sens_linearizer"] = make<NeedsTranscendental<OpSensLinearizer> >();
    t["pfqn_sens_mom"] = make<OpSensMom>();
    t["pfqn_sens_momldmx"] = make<OpSensMomldmx>();
    t["pfqn_sens_mva"] = make<NeedsTranscendental<OpSensMva> >();
    t["pfqn_sens_mvaldmx"] = make<OpSensMvaldmx>();
    t["pfqn_sens_respt"] = make<OpSensRespt>();
    t["pfqn_scb"] = make<OpScb>();
    t["pfqn_scbgap"] = make<OpScbgap>();
    t["pfqn_usumbound"] = make<OpUsumbound>();
    t["pfqn_minclasses"] = make<OpMinclasses>();
    t["pfqn_sib"] = make<NeedsTranscendental<OpSib> >();
    t["pfqn_mvams_closed"] = make<OpMvamsClosed>();
    t["pfqn_kriz_bounds"] = make<NeedsTranscendental<OpKrizBounds> >();
    t["pfqn_ibjb_bounds"] = make<OpIbjbBounds>();
    t["pfqn_ldsy_bounds"] = make<OpLdsyBounds>();
    t["pfqn_sqni"] = make<NeedsTranscendental<OpSqni> >();
    t["pfqn_rd"] = make<NeedsTranscendental<OpRd> >();
    t["pfqn_rgf"] = make<NeedsTranscendental<OpRgf> >();
    t["pfqn_rgfmc"] = make<NeedsTranscendental<OpRgfmc> >();
    t["pfqn_nintmva"] = make<OpNintmva>();
    t["pfqn_qlen_joint_moments"] = make<NeedsTranscendental<OpQlenJointMoments> >();
    t["pfqn_respt_ps_moments"] = make<NeedsTranscendental<OpResptPsMoments> >();
    t["pfqn_momlin"] = make<NeedsTranscendental<OpMomlin> >();
    t["pfqn_mva_interval"] = make<OpMvaInterval>();
    t["pfqn_mvac"] = make<OpMvac>();
    t["pfqn_mvacld"] = make<OpMvacld>();
    t["pfqn_pam"] = make<OpPam>();
    t["pfqn_scat"] = make<NeedsTranscendental<OpScat> >();
    t["pfqn_sdr"] = make<OpSdr>();
    t["pfqn_tay"] = make<NeedsTranscendental<OpTay> >();
    t["pfqn_xia"] = make<NeedsTranscendental<OpXia> >();
    t["pfqn_mcmc"] = make<NeedsTranscendental<OpMcmc> >();
    t["pfqn_mci"] = make<NeedsTranscendental<OpMci> >();
    t["pfqn_mmsample2"] = make<NeedsTranscendental<OpMmsample2> >();
}

void register_library_only_pfqn_b(LibraryOnlyTable& t) {
    const std::string oirate =
        "the per-station service rates are callables of the station state "
        "(std::function), which have no JSON representation.";
    t["pfqn_oi_insvc"] = "the in-service rate oirate is a callable of the station state "
                         "(std::function), which has no JSON representation.";
    t["pfqn_mvajd"] = oirate;
    t["pfqn_mvaoi"] = oirate;
    t["pfqn_mvaoi_marg"] = oirate;
    t["pfqn_ncoi"] = oirate;
    t["pfqn_oi_mixed"] = "the order-independent rate mu is a callable of the per-class count "
                         "vector (std::function), which has no JSON representation.";
    t["pfqn_oi_open"] = t["pfqn_oi_mixed"];
    t["pfqn_oi_respt"] = t["pfqn_oi_mixed"];
    t["pfqn_ncjd"] = oirate;
    t["pfqn_pas_nc"] = oirate;
    t["pfqn_oi_is"] = "the per-station rates are callables (std::function), which have no JSON "
                      "representation.";
    t["pfqn_pas_is"] = t["pfqn_oi_is"];
}

}  // namespace reg
}  // namespace line
