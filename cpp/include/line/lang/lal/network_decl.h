/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_NETWORK_DECL_H
#define LINE_LANG_LAL_NETWORK_DECL_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the declarative queueing-network, layered and
 * random-environment subset (`lal/network.py`, `lal/layered.py` and
 * `lal/environment.py`).
 *
 * Each line is one declaration, split by the POSIX shell-word rules of
 * Python's `shlex.split(line, comments=True)`: names are words, a quoted
 * string may carry blanks, and an unquoted `#` starts a comment. The compiler
 * builds native C++ models through their own builders and evaluates no code:
 *
 *   - `build_network` gives a `qn::Network<double>`;
 *   - `build_layered` gives a `LayeredModel` around an `lqn::LqnBuilder<double>`;
 *   - `build_environment` gives an `env::Environment<double>` whose stages are
 *     fresh builds of a base network with one service rate overridden.
 *
 * Every error is an `InputError` whose message starts with `line N:`, as the
 * reference wraps its `ValueError`, except the post-pass checks (unknown
 * parameters, routing probabilities, mixed route/link), which the reference
 * also raises without a line number. A declaration that has no counterpart in
 * this port is refused with `LINE:unsupported:LAL_<construct>`.
 */

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/dist_fitters.h"
#include "line/lang/distributions.h"
#include "json.hpp"
#include "line/lang/lal/core.h"
#include "line/lang/lal/markov.h"
#include "line/lang/lang_types.h"
#include "line/lang/lqn/lqn_builder.h"
#include "line/lang/lqn/lqn_reader.h"
#include "line/lang/prior.h"
#include "line/lang/qn/environment.h"
#include "line/lang/qn/network_builder.h"
#include "line/util/error.h"

namespace line {
namespace lal {

/** One declaration: its 1-based source line and its shell words. */
using Declaration = std::pair<std::size_t, std::vector<std::string>>;

/** `NetworkSpec`: the network name and the declarations after the header line. */
struct NetworkSpec {
    std::string name;
    std::vector<Declaration> declarations;
};

namespace decl_detail {

/**
 * `shlex.split(line, comments=True)`: POSIX words with `'...'`, `"..."` and
 * backslash escapes, adjacent pieces concatenated, `#` outside quotes ending
 * the line. Throws `value_error` with shlex's own messages.
 */
inline std::vector<std::string> shell_words(const std::string& line) {
    std::vector<std::string> out;
    std::string tok;
    bool in_word = false;  // a token is open (possibly an empty quoted one)
    enum { WS, WORD, SQ, DQ } st = WS;
    for (std::size_t k = 0; k < line.size(); ++k) {
        const char c = line[k];
        switch (st) {
            case WS:
            case WORD:
                if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
                    if (in_word) out.push_back(tok);
                    tok.clear();
                    in_word = false;
                    st = WS;
                } else if (c == '#') {
                    if (in_word) out.push_back(tok);
                    return out;
                } else if (c == '\\') {
                    if (k + 1 >= line.size()) throw value_error("No escaped character");
                    tok += line[++k];
                    in_word = true;
                    st = WORD;
                } else if (c == '\'') {
                    in_word = true;
                    st = SQ;
                } else if (c == '"') {
                    in_word = true;
                    st = DQ;
                } else {
                    tok += c;
                    in_word = true;
                    st = WORD;
                }
                break;
            case SQ:
                if (c == '\'') st = WORD;
                else tok += c;
                break;
            case DQ:
                if (c == '"') {
                    st = WORD;
                } else if (c == '\\' && k + 1 < line.size() && (line[k + 1] == '"' || line[k + 1] == '\\')) {
                    tok += line[++k];
                } else if (c == '\\' && k + 1 >= line.size()) {
                    throw value_error("No closing quotation");
                } else {
                    tok += c;
                }
                break;
        }
    }
    if (st == SQ || st == DQ) throw value_error("No closing quotation");
    if (in_word) out.push_back(tok);
    return out;
}

/** The nonblank lines of `text`, numbered from 1 as `str.splitlines()` numbers them. */
inline std::vector<Declaration> split_rows(const std::string& text) {
    std::vector<Declaration> rows;
    std::size_t number = 0, start = 0;
    while (start <= text.size()) {
        std::size_t end = text.find_first_of("\r\n", start);
        const bool last = end == std::string::npos;
        if (last) end = text.size();
        if (last && start == text.size()) break;  // splitlines drops the empty tail
        ++number;
        const std::string line = text.substr(start, end - start);
        std::vector<std::string> words;
        try {
            words = shell_words(line);
        } catch (const InputError& e) {
            throw value_error("line " + std::to_string(number) + ": " + e.what());
        }
        if (!words.empty()) rows.push_back(Declaration(number, words));
        if (last) break;
        start = end + ((text[end] == '\r' && end + 1 < text.size() && text[end + 1] == '\n') ? 2 : 1);
    }
    return rows;
}

/** Python `float(token)`: the whole word must be a number (`inf` and `nan` included). */
inline double to_float(const std::string& s) {
    std::size_t i = 0, j = s.size();
    while (i < j && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    while (j > i && std::isspace(static_cast<unsigned char>(s[j - 1]))) --j;
    const std::string t = s.substr(i, j - i);
    if (t.empty()) throw value_error("could not convert string to float: '" + s + "'");
    const char* b = t.c_str();
    char* e = nullptr;
    const double v = std::strtod(b, &e);
    if (e != b + t.size() || (t.size() > 1 && (t[0] == '0') && (t[1] == 'x' || t[1] == 'X')))
        throw value_error("could not convert string to float: '" + s + "'");
    return v;
}

/** Python `int(token)`: an optionally signed run of decimal digits. */
inline long to_int(const std::string& s) {
    std::size_t i = 0, j = s.size();
    while (i < j && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    while (j > i && std::isspace(static_cast<unsigned char>(s[j - 1]))) --j;
    std::size_t k = i;
    if (k < j && (s[k] == '+' || s[k] == '-')) ++k;
    bool digits = k < j;
    for (std::size_t m = k; m < j; ++m)
        if (!std::isdigit(static_cast<unsigned char>(s[m]))) digits = false;
    if (!digits) throw value_error("invalid literal for int() with base 10: '" + s + "'");
    return std::stol(s.substr(i, j - i));
}

/** A nonnegative count, `int(token)` then checked for a sign. */
inline std::size_t to_count(const std::string& s, const std::string& what) {
    const long v = to_int(s);
    if (v < 0) throw value_error(what + " must be nonnegative");
    return static_cast<std::size_t>(v);
}

/** `getattr(SchedStrategy, name)` over the strategies this port enumerates. */
inline lang::SchedStrategy sched_by_name(const std::string& name) {
    static const std::map<std::string, lang::SchedStrategy> table = [] {
        std::map<std::string, lang::SchedStrategy> m;
        for (int v = 0; v <= 40; ++v) {
            const lang::SchedStrategy s = static_cast<lang::SchedStrategy>(v);
            std::string t = lang::sched_to_text(s);
            if (t == "none") continue;
            for (char& c : t) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            m[t] = s;
        }
        m["LAS"] = lang::SchedStrategy::LAS;
        m["FCFSPRIO"] = lang::SchedStrategy::HOL;  // the reference's alias of HOL
        return m;
    }();
    const auto it = table.find(name);
    if (it == table.end()) throw value_error("unknown scheduling strategy " + name);
    return it->second;
}

/** `getattr(RoutingStrategy, name)`. */
inline lang::RoutingStrategy routing_by_name(const std::string& name) {
    static const std::map<std::string, lang::RoutingStrategy> table = {
        {"RAND", lang::RoutingStrategy::RAND},       {"PROB", lang::RoutingStrategy::PROB},
        {"RROBIN", lang::RoutingStrategy::RROBIN},   {"WRROBIN", lang::RoutingStrategy::WRROBIN},
        {"JSQ", lang::RoutingStrategy::JSQ},         {"FIRING", lang::RoutingStrategy::FIRING},
        {"KCHOICES", lang::RoutingStrategy::SQ},     {"SQ", lang::RoutingStrategy::SQ},
        {"SDR", lang::RoutingStrategy::SDR},         {"DISABLED", lang::RoutingStrategy::DISABLED}};
    const auto it = table.find(name);
    if (it == table.end()) throw value_error("unknown routing strategy " + name);
    return it->second;
}

/** `getattr(ReplacementStrategy, name)`. */
inline lang::ReplacementStrategy replacement_by_name(const std::string& name) {
    static const std::map<std::string, lang::ReplacementStrategy> table = {
        {"RR", lang::ReplacementStrategy::RR},       {"FIFO", lang::ReplacementStrategy::FIFO},
        {"SFIFO", lang::ReplacementStrategy::SFIFO}, {"LRU", lang::ReplacementStrategy::LRU},
        {"HLRU", lang::ReplacementStrategy::HLRU},   {"CLIMB", lang::ReplacementStrategy::CLIMB},
        {"QLRU", lang::ReplacementStrategy::QLRU}};
    const auto it = table.find(name);
    if (it == table.end()) throw value_error("unknown replacement strategy " + name);
    return it->second;
}

/**
 * The LINE repository root, the base a relative trace path falls back to:
 * `$LINE_ROOT` when set, else five levels above this header
 * (`cpp/include/line/lang/lal/`), which is the reference's `parents[3]` of
 * `python/line_solver/lal/network.py`.
 */
inline std::filesystem::path repo_root() {
    if (const char* env = std::getenv("LINE_ROOT"))
        if (*env) return std::filesystem::path(env);
    std::filesystem::path p = std::filesystem::absolute(std::filesystem::path(__FILE__));
    for (int k = 0; k < 6; ++k) p = p.parent_path();
    return p;
}

/** `_trace_path`: as given, else relative to the repository root; then made absolute. */
inline std::string trace_path(const std::string& name) {
    namespace fs = std::filesystem;
    fs::path p(name);
    if (!p.is_absolute() && !fs::exists(p)) {
        const fs::path alt = repo_root() / p;
        if (fs::exists(alt)) p = alt;
    }
    return fs::weakly_canonical(fs::absolute(p)).string();
}

/**
 * `Replayer(path).fit_aph()`: the population mean and variance and the
 * bias-corrected sample skewness (scipy `skew(bias=False)`) of the trace,
 * matched by `APH.fitCentral`.
 */
inline lang::Distrib<double> replayer_fit_aph(const std::string& path) {
    const Replayer rep(path);
    const std::vector<double>& x = rep.trace;
    const double n = static_cast<double>(x.size());
    double mean = 0.0;
    for (double v : x) mean += v;
    mean /= n;
    double m2 = 0.0, m3 = 0.0;
    for (double v : x) {
        const double d = v - mean;
        m2 += d * d;
        m3 += d * d * d;
    }
    m2 /= n;
    m3 /= n;
    if (!(x.size() > 2) || !(m2 > 0.0))
        throw value_error("Replayer.fit_aph: the trace needs three distinct samples to fix a skewness");
    const double g1 = m3 / std::pow(m2, 1.5);
    const double skew = g1 * std::sqrt(n * (n - 1.0)) / (n - 2.0);
    return lang::aph_fit_central(mean, m2, skew);
}

/** `numpy.linspace(lo, hi, count)`, endpoint included and pinned. */
inline std::vector<double> linspace(double lo, double hi, std::size_t count) {
    std::vector<double> y(count);
    if (count == 0) return y;
    if (count == 1) {
        y[0] = lo;
        return y;
    }
    const double step = (hi - lo) / static_cast<double>(count - 1);
    for (std::size_t i = 0; i < count; ++i) y[i] = static_cast<double>(i) * step + lo;
    y[count - 1] = hi;
    return y;
}

/** The refusal of a construct this port does not carry: `LINE:unsupported:LAL_<kind>`. */
[[noreturn]] inline void unsupported(const std::string& kind, const std::string& what) {
    throw UnsupportedError(ErrorKind("LAL_" + kind), what);
}

/** A vector or matrix argument written as JSON, e.g. `[[-2,1],[0,-3]]` (`_matrix_arg`). */
inline nlohmann::json json_arg(const std::string& token) {
    try {
        const nlohmann::json j = nlohmann::json::parse(token);
        if (j.is_array()) return j;
    } catch (const std::exception&) {
    }
    throw value_error("expected a JSON vector or matrix, got '" + token + "'");
}

inline std::vector<double> vector_arg(const std::string& token) {
    const nlohmann::json j = json_arg(token);
    std::vector<double> v;
    for (const auto& x : j) {
        if (!x.is_number()) throw value_error("expected a JSON vector or matrix, got '" + token + "'");
        v.push_back(x.get<double>());
    }
    return v;
}

inline Matrix<double> matrix_arg(const std::string& token) {
    const nlohmann::json j = json_arg(token);
    if (j.empty()) throw value_error("expected a JSON vector or matrix, got '" + token + "'");
    if (!j.front().is_array()) {
        // a vector is a one-row matrix, as numpy reads it
        Matrix<double> m(1, j.size(), 0.0);
        for (std::size_t c = 0; c < j.size(); ++c) m(0, c) = j[c].get<double>();
        return m;
    }
    const std::size_t cols = j.front().size();
    Matrix<double> m(j.size(), cols, 0.0);
    for (std::size_t r = 0; r < j.size(); ++r) {
        if (!j[r].is_array() || j[r].size() != cols)
            throw value_error("expected a JSON vector or matrix, got '" + token + "'");
        for (std::size_t c = 0; c < cols; ++c) m(r, c) = j[r][c].get<double>();
    }
    return m;
}

/**
 * Build one of the Markovian laws LAL admits from a declaration
 * (`markovian_distribution`): `exp RATE`, `erlang RATE PHASES`,
 * `erlang_mean_order MEAN PHASES`, `hyperexp P RATE1 RATE2`, `ph ALPHA T`,
 * `aph ALPHA T`, `coxian RATES PROBS`, `map D0 D1`, `mmpp2 L0 L1 S0 S1`,
 * `mmap D0 D1 D11 ... D1K`, `bmap D0 D1 ... DB`, `mph ALPHA S EXITS`,
 * `immediate now` and `disabled`. Matrices are JSON. Nullopt for any other
 * declaration.
 */
template <class Numeric>
std::optional<lang::Distrib<double>> markovian_distribution(const std::string& dist,
                                                            const std::vector<std::string>& args,
                                                            Numeric numeric) {
    const std::size_t n = args.size();
    if (dist == "exp" && n == 1) return lang::Distrib<double>::exp_rate(numeric(args[0]));
    if (dist == "erlang" && n == 2) return lang::Distrib<double>(Erlang(numeric(args[0]), to_count(args[1], "Erlang order")));
    if (dist == "erlang_mean_order" && n == 2)
        return lang::erlang_fit_mean_order(numeric(args[0]), to_count(args[1], "Erlang order"));
    if (dist == "hyperexp" && n == 3)
        return lang::Distrib<double>(HyperExp(numeric(args[0]), numeric(args[1]), numeric(args[2])));
    if (dist == "ph" && n == 2) return lang::Distrib<double>(PH(vector_arg(args[0]), matrix_arg(args[1])));
    if (dist == "aph" && n == 2) return lang::Distrib<double>(APH(vector_arg(args[0]), matrix_arg(args[1])));
    if (dist == "coxian" && n == 2) return lang::Distrib<double>(Coxian(vector_arg(args[0]), vector_arg(args[1])));
    if (dist == "map" && n == 2) return lang::Distrib<double>(MAP(matrix_arg(args[0]), matrix_arg(args[1])));
    if (dist == "mmpp2" && n == 4) {
        const double l0 = numeric(args[0]), l1 = numeric(args[1]), s0 = numeric(args[2]), s1 = numeric(args[3]);
        const Matrix<double> D0{{-l0 - s0, s0}, {s1, -l1 - s1}};
        const Matrix<double> D1{{l0, 0.0}, {0.0, l1}};
        lang::Distrib<double> d = lang::Distrib<double>::map_dist(D0, D1, lang::ProcessType::MMPP2);
        lang::dist_refresh_moments(d);
        return d;
    }
    if (dist == "mmap" && n >= 3) {
        std::vector<Matrix<double>> marks;
        for (std::size_t k = 2; k < n; ++k) marks.push_back(matrix_arg(args[k]));
        lang::Distrib<double> d = lang::Distrib<double>::mmap(matrix_arg(args[0]), marks);
        lang::dist_refresh_moments(d);
        return d;
    }
    if (dist == "bmap" && n >= 2) {
        std::vector<Matrix<double>> blocks;
        for (const std::string& a : args) blocks.push_back(matrix_arg(a));
        lang::Distrib<double> d = lang::Distrib<double>::bmap(blocks);
        lang::dist_refresh_moments(d);
        return d;
    }
    if (dist == "mph" && n == 3) {
        const Matrix<double> e = matrix_arg(args[2]);
        std::vector<std::vector<double>> exits;
        for (std::size_t r = 0; r < e.rows(); ++r) {
            std::vector<double> row;
            for (std::size_t c = 0; c < e.cols(); ++c) row.push_back(e(r, c));
            exits.push_back(row);
        }
        lang::Distrib<double> d = lang::Distrib<double>::mph(vector_arg(args[0]), matrix_arg(args[1]), exits);
        lang::dist_refresh_moments(d);
        return d;
    }
    if (dist == "immediate" && n == 1 && args[0] == "now") return lang::Distrib<double>::immediate();
    if (dist == "disabled" && n == 0) return lang::Distrib<double>::disabled_dist();
    return std::nullopt;
}

/** A network build plus the name maps the environment compiler needs. */
struct BuiltNetwork {
    qn::Network<double> model;
    std::map<std::string, std::size_t> nodes;    ///< name -> 1-based node index
    std::map<std::string, std::size_t> classes;  ///< name -> 1-based class index
    explicit BuiltNetwork(const std::string& name) : model(name) {}
};

template <class Map>
std::size_t lookup(const Map& m, const std::string& name, const char* what) {
    const auto it = m.find(name);
    if (it == m.end()) throw value_error(std::string("unknown ") + what + " " + name);
    return it->second;
}

/** Mode lookup, keyed by (transition, mode); the message names the pair. */
template <class Map>
std::size_t lookup(const Map& m, const std::pair<std::string, std::string>& key, const char* what) {
    const auto it = m.find(key);
    if (it == m.end())
        throw value_error(std::string("unknown ") + what + " ('" + key.first + "', '" + key.second + "')");
    return it->second;
}

inline BuiltNetwork build_network_impl(const NetworkSpec& spec, const std::map<std::string, double>& parameters) {
    std::map<std::string, double> values(parameters);
    std::set<std::string> declared;
    auto numeric = [&](const std::string& token) -> double {
        const auto it = values.find(token);
        if (it != values.end()) return it->second;
        if (token.size() > 2 && token.compare(0, 2, "1-") == 0) {
            const auto jt = values.find(token.substr(2));
            if (jt != values.end()) return 1.0 - jt->second;
        }
        return to_float(token);
    };
    BuiltNetwork out(spec.name);
    qn::Network<double>& model = out.model;
    std::map<std::string, std::string> node_kind;  // name -> declared type word
    struct Route {
        std::string c1, c2, n1, n2;
        double prob;
    };
    std::vector<Route> routes;
    std::vector<std::pair<std::string, std::string>> links;
    struct Dispatch {
        std::string node, cls, strategy;
    };
    std::vector<Dispatch> dispatches;
    struct RegionSpec {
        std::string node;
        long capacity, class_capacity;
    };
    std::vector<RegionSpec> regions;
    std::map<std::pair<std::string, std::string>, std::size_t> modes;
    std::size_t max_class = 0;
    auto node_of = [&](const std::string& n) { return lookup(out.nodes, n, "node"); };
    auto class_of = [&](const std::string& n) { return lookup(out.classes, n, "class"); };

    for (const Declaration& row : spec.declarations) {
        const std::size_t line = row.first;
        const std::vector<std::string>& w = row.second;
        try {
            const std::string& kind = w[0];
            if (kind == "param" && w.size() == 3) {
                if (declared.count(w[1])) throw value_error("duplicate parameter");
                declared.insert(w[1]);
                const double v = to_float(w[2]);
                values.emplace(w[1], v);  // setdefault: a caller's value wins
            } else if (kind == "node" && w.size() >= 3) {
                const std::string& name = w[1];
                const std::string& typ = w[2];
                const std::vector<std::string> options(w.begin() + 3, w.end());
                if (out.nodes.count(name)) throw value_error("duplicate node " + name);
                std::size_t idx = 0;
                if (typ == "source" && options.empty()) idx = model.add_source(name);
                else if (typ == "sink" && options.empty()) idx = model.add_sink(name);
                else if (typ == "delay" && options.empty()) idx = model.add_delay(name);
                else if (typ == "router" && options.empty()) idx = model.add_router(name);
                else if (typ == "place" && options.size() <= 1)
                    idx = options.empty() ? model.add_place(name) : model.add_place(name, sched_by_name(options[0]));
                else if (typ == "transition" && options.empty()) idx = model.add_transition(name);
                else if (typ == "cache" && options.size() == 3) {
                    qn::CacheParam<double> par;
                    par.nitems = to_count(options[0], "cache item count");
                    par.itemcap = std::vector<int>(1, static_cast<int>(to_int(options[1])));
                    par.replacestrat = replacement_by_name(options[2]);
                    idx = model.add_cache(name, par);
                } else if (typ == "queue" && (options.size() == 1 || options.size() == 2)) {
                    idx = model.add_queue(name, sched_by_name(options[0]));
                    if (options.size() == 2) model.set_number_of_servers(idx, static_cast<double>(to_int(options[1])));
                } else {
                    throw value_error("invalid node declaration");
                }
                out.nodes[name] = idx;
                node_kind[name] = typ;
            } else if (kind == "class" && (w.size() == 3 || w.size() == 5)) {
                const std::string& name = w[1];
                const std::string& typ = w[2];
                if (out.classes.count(name)) throw value_error("duplicate class " + name);
                std::size_t idx = 0;
                if (typ == "open" && w.size() == 3) idx = model.add_open_class(name);
                else if (typ == "closed" && w.size() == 5)
                    idx = model.add_closed_class(name, static_cast<double>(to_int(w[3])), node_of(w[4]));
                else throw value_error("invalid class declaration");
                out.classes[name] = idx;
                if (idx > max_class) max_class = idx;
            } else if ((kind == "arrival" || kind == "service") && w.size() >= 5) {
                const std::string& dist = w[3];
                const std::vector<std::string> args(w.begin() + 4, w.end());
                lang::Distrib<double> d;
                const std::optional<lang::Distrib<double>> md = markovian_distribution(dist, args, to_float);
                if (md) {
                    d = *md;
                } else if (dist == "prior_gaussian" && args.size() == 5) {
                    const double lo = to_float(args[0]), hi = to_float(args[1]);
                    const std::size_t count = to_count(args[2], "prior grid size");
                    const double mean = to_float(args[3]), sd = to_float(args[4]);
                    const std::vector<double> rates = linspace(lo, hi, count);
                    std::vector<double> probs(rates.size());
                    double total = 0.0;
                    for (std::size_t i = 0; i < rates.size(); ++i) {
                        const double z = (rates[i] - mean) / sd;
                        probs[i] = std::exp(-0.5 * z * z);
                        total += probs[i];
                    }
                    std::vector<lang::Distrib<double>> alts;
                    for (std::size_t i = 0; i < rates.size(); ++i) {
                        probs[i] /= total;
                        alts.push_back(lang::Distrib<double>::exp_rate(rates[i]));
                    }
                    d = lang::prior_discrete(alts, probs);
                } else if (dist == "replayer_aph" && args.size() == 1) {
                    d = replayer_fit_aph(trace_path(args[0]));
                } else if (dist == "replayer" && args.size() == 1) {
                    d = Replayer(trace_path(args[0]));
                } else {
                    throw value_error("unsupported distribution");
                }
                const std::size_t node = node_of(w[1]), cls = class_of(w[2]);
                if (kind == "arrival") {
                    if (node_kind[w[1]] != "source")
                        throw value_error("'" + node_kind[w[1]] + "' node " + w[1] + " has no set_arrival");
                    model.set_arrival(node, cls, d);
                } else {
                    model.set_service(node, cls, d);
                }
            } else if (kind == "route" && w.size() == 6) {
                routes.push_back(Route{w[1], w[2], w[3], w[4], numeric(w[5])});
            } else if (kind == "completes" && w.size() == 3) {
                if (w[2] != "true" && w[2] != "false") throw value_error("completes requires true or false");
                model.set_class_completes(class_of(w[1]), w[2] == "true");
            } else if (kind == "cache_read_zipf" && w.size() == 5) {
                const std::size_t node = node_of(w[1]), cls = class_of(w[2]);
                model.set_cache_read(node, cls,
                                     lang::Distrib<double>::zipf(to_float(w[3]), to_count(w[4], "Zipf item count")));
            } else if (kind == "cache_read_discrete" && w.size() > 3) {
                std::vector<double> p;
                double total = 0.0;
                for (std::size_t k = 3; k < w.size(); ++k) {
                    p.push_back(to_float(w[k]));
                    total += p.back();
                }
                for (double& v : p) v /= total;
                const std::size_t node = node_of(w[1]), cls = class_of(w[2]);
                model.set_cache_read(node, cls, lang::Distrib<double>::discrete_sampler(p, std::vector<double>()));
            } else if ((kind == "cache_hit" || kind == "cache_miss") && w.size() == 4) {
                const std::size_t node = node_of(w[1]), r = class_of(w[2]), s = class_of(w[3]);
                if (kind == "cache_hit") model.set_cache_hit_class(node, r, s);
                else model.set_cache_miss_class(node, r, s);
            } else if (kind == "cache_retrieval" && w.size() == 5) {
                model.set_retrieval_system(node_of(w[1]), class_of(w[2]), class_of(w[3]), node_of(w[4]));
            } else if (kind == "mode" && (w.size() == 4 || w.size() == 5)) {
                const std::string& timing = w[3];
                const std::size_t node = node_of(w[1]);
                const std::size_t mode = model.add_mode(node, w[2]);
                modes[std::make_pair(w[1], w[2])] = mode;
                const std::vector<std::string> margs(w.begin() + 4, w.end());
                const std::optional<lang::Distrib<double>> md =
                    timing != "immediate" ? markovian_distribution(timing, margs, to_float)
                                          : std::optional<lang::Distrib<double>>();
                if (timing == "immediate" && w.size() == 4)
                    model.set_mode_timing(node, mode, lang::TimingStrategy::IMMEDIATE);
                else if (md)
                    model.set_mode_distribution(node, mode, *md);
                else throw value_error("invalid mode timing");
            } else if ((kind == "enable" || kind == "inhibit" || kind == "fire") && w.size() == 6) {
                const std::size_t node = node_of(w[1]);
                const std::size_t mode = lookup(modes, std::make_pair(w[1], w[2]), "mode");
                const std::size_t cls = class_of(w[3]), place = node_of(w[4]);
                const double value = static_cast<double>(to_int(w[5]));
                if (kind == "enable") model.set_enabling_conditions(node, mode, cls, place, value);
                else if (kind == "inhibit") model.set_inhibiting_conditions(node, mode, cls, place, value);
                else model.set_firing_outcome(node, mode, cls, place, value);
            } else if (kind == "weight" && w.size() == 4) {
                const std::size_t node = node_of(w[1]);
                model.set_firing_weight(node, lookup(modes, std::make_pair(w[1], w[2]), "mode"), to_float(w[3]));
            } else if (kind == "state" && w.size() >= 3) {
                std::vector<double> tokens;
                for (std::size_t k = 2; k < w.size(); ++k) tokens.push_back(static_cast<double>(to_int(w[k])));
                const std::size_t node = node_of(w[1]);
                if (node_kind[w[1]] != "place")
                    unsupported("state", "line " + std::to_string(line) + ": state " + w[1] +
                                ": only a place's initial marking is carried; the initial state of a '" +
                                node_kind[w[1]] + "' node has no builder counterpart in this port "
                                "(set_state_prior would also replace the state space)");
                model.set_initial_marking(node, tokens);
            } else if (kind == "link" && w.size() == 3) {
                links.push_back(std::make_pair(w[1], w[2]));
            } else if (kind == "dispatch" && w.size() == 4) {
                dispatches.push_back(Dispatch{w[1], w[2], w[3]});
            } else if (kind == "region" && w.size() == 4) {
                regions.push_back(RegionSpec{w[1], to_int(w[2]), to_int(w[3])});
            } else {
                throw value_error("unknown or invalid declaration '" + kind + "'");
            }
        } catch (const UnsupportedError&) {
            throw;
        } catch (const Error& e) {
            throw value_error("line " + std::to_string(line) + ": " + e.what());
        }
    }
    std::vector<std::string> unknown;
    for (const auto& kv : parameters)
        if (!declared.count(kv.first)) unknown.push_back(kv.first);
    if (!unknown.empty()) {
        std::string msg = "unknown parameters: [";
        for (std::size_t k = 0; k < unknown.size(); ++k) msg += (k ? ", '" : "'") + unknown[k] + "'";
        throw value_error(msg + "]");
    }
    qn::RoutingMatrix<double> routing = model.init_routing_matrix();
    for (const Route& r : routes) {
        if (!(0.0 <= r.prob && r.prob <= 1.0)) throw value_error("routing probability must be in [0, 1]");
        routing.set(class_of(r.c1), class_of(r.c2), node_of(r.n1), node_of(r.n2), r.prob);
    }
    if (!routes.empty() && !links.empty()) throw value_error("route and link declarations cannot be mixed");
    if (!routes.empty()) model.link(routing);
    if (!links.empty()) {
        // `add_link` records connectivity only, and a node with no explicit
        // strategy splits uniformly over its links for every class: the
        // RAND strategy over a connection-only matrix.
        qn::RoutingMatrix<double> conn = model.init_routing_matrix();
        std::set<std::size_t> origins;
        for (const auto& l : links) {
            const std::size_t a = node_of(l.first), b = node_of(l.second);
            origins.insert(a);
            for (const auto& c : out.classes) conn.set(c.second, c.second, a, b, 1.0);
        }
        for (std::size_t a : origins)
            for (const auto& c : out.classes) model.set_routing(a, c.second, lang::RoutingStrategy::RAND);
        model.link(conn);
    }
    for (const Dispatch& d : dispatches)
        model.set_routing(node_of(d.node), class_of(d.cls), routing_by_name(d.strategy));
    for (const RegionSpec& rg : regions) {
        std::vector<double> class_max(max_class, -1.0);
        std::vector<lang::DropStrategy> rule(max_class, lang::DropStrategy::WAITQ);
        for (const auto& c : out.classes) {
            class_max[c.second - 1] = static_cast<double>(rg.class_capacity);
            rule[c.second - 1] = lang::DropStrategy::DROP;
        }
        model.add_region(std::vector<std::size_t>(1, node_of(rg.node)), class_max,
                         static_cast<double>(rg.capacity), rule);
    }
    // LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
    check_network(model.raw_struct());
    return out;
}

}  // namespace decl_detail

/** `parse_network(text)`: the header `network NAME` and the declarations after it. */
inline NetworkSpec parse_network(const std::string& text) {
    const std::vector<Declaration> rows = decl_detail::split_rows(text);
    if (rows.empty() || rows[0].second.size() != 2 || rows[0].second[0] != "network")
        throw value_error("Expected network NAME as first declaration");
    NetworkSpec spec;
    spec.name = rows[0].second[1];
    spec.declarations.assign(rows.begin() + 1, rows.end());
    return spec;
}

/**
 * `build_network(spec, parameters)`: the native network the declarations
 * describe. `parameters` overrides `param` defaults; naming a parameter the
 * spec does not declare is an error.
 */
inline qn::Network<double> build_network(const NetworkSpec& spec,
                                         const std::map<std::string, double>& parameters = {}) {
    return decl_detail::build_network_impl(spec, parameters).model;
}

/**
 * A layered model built by `build_layered`. `LqnBuilder` carries no name, so
 * the name rides beside it and is stamped on the `LqnModel` it hands out.
 */
struct LayeredModel {
    std::string name;
    lqn::LqnBuilder<double> builder;

    /** The raw model with its name, as `LayeredNetwork` would hold it. */
    lqn::LqnModel<double> model() const {
        lqn::LqnModel<double> m = builder.model();
        m.name = name;
        return m;
    }
    /** `getStruct()`. */
    lqn::LqnStruct<double> get_struct() const { return lqn::lqn_finalize(model()); }
};

/** `build_layered(text)`: processors, tasks, entries, activities and their calls. */
inline LayeredModel build_layered(const std::string& text) {
    const std::vector<Declaration> rows = decl_detail::split_rows(text);
    if (rows.empty() || rows[0].second.size() != 2 || rows[0].second[0] != "layered")
        throw value_error("expected layered NAME");
    LayeredModel out;
    out.name = rows[0].second[1];
    lqn::LqnBuilder<double>& b = out.builder;
    std::map<std::string, std::string> objects;  // name -> processor|task|entry|activity
    auto require = [&](const std::string& n, const char* kind) {
        const auto it = objects.find(n);
        if (it == objects.end()) throw value_error("'" + n + "'");
        if (it->second != kind)
            throw value_error("'" + n + "' is a " + it->second + ", not a " + kind);
    };
    for (std::size_t k = 1; k < rows.size(); ++k) {
        const std::size_t line = rows[k].first;
        const std::vector<std::string>& w = rows[k].second;
        try {
            if (w[0] == "processor" && w.size() == 4) {
                const long mult = decl_detail::to_int(w[2]);
                b.processor(w[1], static_cast<double>(mult), decl_detail::sched_by_name(w[3]));
                objects[w[1]] = "processor";
            } else if (w[0] == "task" && w.size() == 5) {
                const double mult = decl_detail::to_float(w[2]);
                const lang::SchedStrategy s = decl_detail::sched_by_name(w[3]);
                require(w[4], "processor");
                b.task(w[1], mult, s, w[4]);
                objects[w[1]] = "task";
            } else if (w[0] == "think" && w.size() == 3) {
                require(w[1], "task");
                b.think_time(w[1], lang::Distrib<double>::exp_mean(decl_detail::to_float(w[2])));
            } else if (w[0] == "entry" && w.size() == 3) {
                require(w[2], "task");
                b.entry(w[1], w[2]);
                objects[w[1]] = "entry";
            } else if (w[0] == "activity" && w.size() == 4) {
                const lang::Distrib<double> d = lang::Distrib<double>::exp_mean(decl_detail::to_float(w[3]));
                require(w[2], "task");
                b.activity(w[1], d, w[2]);
                objects[w[1]] = "activity";
            } else if (w[0] == "bind" && w.size() == 3) {
                require(w[1], "activity");
                require(w[2], "entry");
                b.bound_to(w[1], w[2]);
            } else if (w[0] == "call" && w.size() == 4) {
                require(w[1], "activity");
                require(w[2], "entry");
                b.sync_call(w[1], w[2], decl_detail::to_float(w[3]));
            } else if (w[0] == "reply" && w.size() == 3) {
                require(w[1], "activity");
                require(w[2], "entry");
                b.replies_to(w[1], w[2]);
            } else {
                throw value_error("unknown or invalid declaration");
            }
        } catch (const UnsupportedError&) {
            throw;
        } catch (const Error& e) {
            throw value_error("line " + std::to_string(line) + ": " + e.what());
        }
    }
    check_layered(out.get_struct(), out.name);
    return out;
}

/**
 * `build_environment(text, base)`: one stage per `stage NAME CATEGORY NODE
 * CLASS RATE`, each a fresh build of the `base` network text with the service
 * of CLASS at NODE replaced by Exp(RATE), and `switch FROM TO RATE` for the
 * exponential stage transitions.
 */
inline env::Environment<double> build_environment(const std::string& text, const std::string& base) {
    const std::vector<Declaration> rows = decl_detail::split_rows(text);
    if (rows.empty() || rows[0].second.size() != 2 || rows[0].second[0] != "environment")
        throw value_error("expected environment NAME");
    std::size_t nstages = 0;
    for (std::size_t k = 1; k < rows.size(); ++k)
        if (rows[k].second[0] == "stage") ++nstages;
    env::Environment<double> e(rows[0].second[1], nstages);
    std::map<std::string, std::size_t> by_name;
    for (std::size_t k = 1; k < rows.size(); ++k) {
        const std::size_t line = rows[k].first;
        const std::vector<std::string>& w = rows[k].second;
        try {
            if (w[0] == "stage" && w.size() == 6) {
                if (by_name.count(w[1])) throw value_error("duplicate stage");
                decl_detail::BuiltNetwork stage = decl_detail::build_network_impl(parse_network(base), {});
                const std::size_t node = decl_detail::lookup(stage.nodes, w[3], "node");
                const std::size_t cls = decl_detail::lookup(stage.classes, w[4], "class");
                stage.model.set_service(node, cls, lang::Distrib<double>::exp_rate(decl_detail::to_float(w[5])));
                const std::size_t idx = by_name.size();
                by_name[w[1]] = idx;
                e.set_stage(idx, w[1], w[2], stage.model.get_struct());
            } else if (w[0] == "switch" && w.size() == 4) {
                const std::size_t from = decl_detail::lookup(by_name, w[1], "stage");
                const std::size_t to = decl_detail::lookup(by_name, w[2], "stage");
                e.add_transition(from, to, lang::Distrib<double>::exp_rate(decl_detail::to_float(w[3])));
            } else {
                throw value_error("invalid declaration");
            }
        } catch (const UnsupportedError&) {
            throw;
        } catch (const Error& ex) {
            throw value_error("line " + std::to_string(line) + ": " + ex.what());
        }
    }
    check_environment(e);
    return e;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_NETWORK_DECL_H
