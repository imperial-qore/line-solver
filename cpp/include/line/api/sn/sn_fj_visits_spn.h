/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_SN_SN_FJ_VISITS_SPN_H
#define LINE_API_SN_SN_FJ_VISITS_SPN_H

/**
 * @file
 * @ingroup api_sn
 * Fork-join node visit ratios, via the auxiliary closed SPN.
 *
 * Port of matlab/src/api/sn/sn_fj_visits_spn.m (twins: `SnFjVisitsSpn.java`,
 * `python/line_solver/api/sn/sn_fj_visits_spn.py`).
 *
 * WHAT IT COMPUTES. For each chain, one auxiliary net per closed set of parent
 * states, carrying ONE parent token: a Place per (node, class), a routing
 * probability as a mode rate, a Fork as one mode per fan-out realisation, and a
 * Join that consumes the realisation's ticket together with every sibling it
 * emitted. The place throughputs, read against the chain's reference station,
 * are the visits per parent cycle. `sn_fj_visits_spn` returns the ARRIVALS per
 * node (a Join carries its task inflow), as the MATLAB, JAR and Python functions
 * of the same name do; `sn_fj_visits_spn_chains` also returns the departures
 * per stateful node and the per-chain status.
 *
 * RETIRED 2026-12-05: the 2026-08-01 closed form (1 outside a fork-join region,
 * 1/B inside, 0 at a Fork or Join) and its `fj_spn_structure` classifier, which
 * this header kept under the public name after the single-token net had replaced
 * it in the other three codebases.
 */

#include <cmath>
#include <cstddef>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "line/api/mc/ctmc_solve.h"
#include "line/api/mc/ctmc_solve_reducible.h"
#include "line/api/sn/sn_get_refstat_chain.h"
#include "line/lang/qn/network_struct.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/line_warning.h"
#include "line/util/matrix.h"

namespace line {
namespace api {

// ---------------------------------------------------------------------------
// THE SINGLE-TOKEN NET (2026-12-01). Port of the construction in
// matlab/src/api/sn/sn_fj_visits_spn.m: one net per closed set of parent
// states of a chain, carrying ONE parent token, so the net follows a single job
// through the fork-join structure and its place throughputs, read against the
// reference station, ARE the visits per parent cycle. Unlike the mean-flow rule
// (every visited station carries 1) it is exact under routing choices, loops
// and bypasses inside a branch, partial forks, random and per-link task counts,
// nesting and class switching. The net is solved on its marking graph with
// ctmc_solve; no solver is involved, which is what lets it live in api/sn.
//
// ARITHMETIC: double. The marking chain is solved in floating point and the
// visits are converted to T on the way out.
// ---------------------------------------------------------------------------

/** What the single-token net of one chain produced. */
template <class T>
struct FjTokenVisits {
    Matrix<T> nodevisits;  ///< ARRIVALS per parent cycle, nnodes x nclasses (a Join carries its task inflow)
    Matrix<T> visits;      ///< DEPARTURES per parent cycle, nstateful x nclasses (a Join releases one parent)
    std::string status;    ///< "ok", "empty", or the reason the net could not be solved
};

namespace fjtokdetail {

struct Mode {
    double rate;
    std::vector<std::pair<std::size_t, int> > ins, outs;
    bool inh;
    Mode() : rate(1.0), inh(false) {}
};

struct Net {
    std::vector<std::string> places;
    std::vector<Mode> modes;
    std::size_t place(const std::string& name) {
        for (std::size_t k = 0; k < places.size(); ++k)
            if (places[k] == name) return k;
        places.push_back(name);
        return places.size() - 1;
    }
    bool has(const std::string& name) const {
        for (std::size_t k = 0; k < places.size(); ++k)
            if (places[k] == name) return true;
        return false;
    }
};

inline std::string nm(const char* tag, std::size_t i, std::size_t r) {
    return std::string(tag) + std::to_string(i) + "_" + std::to_string(r);
}

template <class T>
bool is_type(const qn::NetworkStruct<T>& sn, std::size_t i, qn::NodeType t) {
    return sn.nodes[i].nodetype == t;
}

template <class T>
std::string in_name(const qn::NetworkStruct<T>& sn, std::size_t i, std::size_t r) {
    return nm(is_type(sn, i, qn::NodeType::Join) ? "A" : "N", i, r);
}

template <class T>
std::string out_name(const qn::NetworkStruct<T>& sn, std::size_t i, std::size_t r) {
    return nm(is_type(sn, i, qn::NodeType::Join) ? "O" : "N", i, r);
}

/** Per class, the 0-based class it spawns at a station it leaves (sn.classspawn), K when none. */
template <class T>
std::vector<std::size_t> spawn_of(const qn::NetworkStruct<T>& sn) {
    std::vector<std::size_t> sp(sn.nclasses, sn.nclasses);
    for (std::size_t r = 0; r < sn.nclasses && r < sn.classes.size(); ++r)
        if (sn.classes[r].spawn >= 1 && sn.classes[r].spawn <= sn.nclasses) sp[r] = sn.classes[r].spawn - 1;
    return sp;
}

/** Per node, whether it is a station: a spawn fires on a SERVICE completion. */
template <class T>
std::vector<bool> station_nodes(const qn::NetworkStruct<T>& sn) {
    std::vector<bool> st(sn.nodes.size(), false);
    for (std::size_t k = 0; k < sn.station_to_node.size(); ++k)
        if (sn.station_to_node[k] >= 1 && sn.station_to_node[k] <= sn.nodes.size()) st[sn.station_to_node[k] - 1] = true;
    return st;
}

/** States (node, class), 0-based, a parent token starting at (i0, r0), and the tokens it spawns, can occupy. */
template <class T>
std::vector<std::vector<bool> > component(const qn::NetworkStruct<T>& sn, std::size_t i0, std::size_t r0,
                                          const std::vector<std::size_t>& spawn, const std::vector<bool>& isst) {
    const std::size_t I = sn.nodes.size(), K = sn.nclasses;
    std::vector<std::vector<bool> > seen(I, std::vector<bool>(K, false));
    std::vector<std::pair<std::size_t, std::size_t> > todo(1, std::make_pair(i0, r0));
    while (!todo.empty()) {
        const std::pair<std::size_t, std::size_t> x = todo.back();
        todo.pop_back();
        if (seen[x.first][x.second]) continue;
        seen[x.first][x.second] = true;
        for (std::size_t y = 0; y < I * K; ++y)
            if (num_traits<T>::to_double(sn.rtnodes(x.first * K + x.second, y)) > 0.0)
                todo.push_back(std::make_pair(y / K, y % K));
        if (spawn[x.second] < K && isst[x.first]) todo.push_back(std::make_pair(x.first, spawn[x.second]));
        if (is_type(sn, x.first, qn::NodeType::Fork))
            // the parent reappears at the paired Join in ITS class
            for (std::size_t p = 0; p < sn.fj.size(); ++p)
                if (sn.fj[p].first == x.first + 1) todo.push_back(std::make_pair(sn.fj[p].second - 1, x.second));
    }
    return seen;
}

/** (ntasks, prob) pairs for the link Fork f -> node j in class r, ascending in ntasks. */
template <class T>
std::map<int, double> link_dist(const qn::NetworkStruct<T>& sn, std::size_t f, std::size_t r, std::size_t j) {
    std::map<int, double> base;
    double pr = 1.0;
    int n = static_cast<int>(std::floor((sn.nodes[f].tasks_per_link >= 1.0 ? sn.nodes[f].tasks_per_link : 1.0) + 0.5));
    const qn::ForkParam<T>* fp = sn.fork_param_of(f + 1);
    if (fp != 0) {
        const bool haveDist = j < fp->fan_out_dist.size() && r < fp->fan_out_dist[j].size() &&
                              !fp->fan_out_dist[j][r].disabled;
        if (haveDist) {
            const lang::Distrib<T>& d = fp->fan_out_dist[j][r];
            for (std::size_t e = 0; e < d.params.size(); ++e) {
                const double q = num_traits<T>::to_double(d.params[e]);
                if (!(q > 0.0)) continue;
                const double x = d.trace.empty() ? static_cast<double>(e + 1) : num_traits<T>::to_double(d.trace[e]);
                base[static_cast<int>(std::floor(x + 0.5))] += q;
            }
        } else if (j < fp->fan_out_link.rows() && r < fp->fan_out_link.cols()) {
            n = static_cast<int>(std::floor(num_traits<T>::to_double(fp->fan_out_link(j, r)) + 0.5));
        }
        if (j < fp->fan_out_prob.rows() && r < fp->fan_out_prob.cols())
            pr = num_traits<T>::to_double(fp->fan_out_prob(j, r));
    }
    if (base.empty()) base[n] = 1.0;
    std::map<int, double> out;
    for (std::map<int, double>::const_iterator it = base.begin(); it != base.end(); ++it) out[it->first] += it->second * pr;
    if (pr < 1.0) out[0] += 1.0 - pr;
    return out;
}

/** Stationary place throughputs of the net, from its marking graph. */
inline std::string token_game(const Net& net, std::size_t startPlace, std::vector<double>* tput) {
    const std::size_t maxStates = 10000;
    const std::size_t P = net.places.size();
    std::size_t kidx = P;
    for (std::size_t k = 0; k < P; ++k)
        if (net.places[k] == "Kill") kidx = k;
    std::vector<int> m0(P, 0);
    m0[startPlace] = 1;
    std::map<std::vector<int>, std::size_t> states;
    std::vector<std::vector<int> > order;
    states[m0] = 0;
    order.push_back(m0);
    struct Edge {
        std::size_t from, to, mode;
    };
    std::vector<Edge> edges;
    for (std::size_t h = 0; h < order.size(); ++h) {
        const std::vector<int> mk = order[h];
        for (std::size_t q = 0; q < net.modes.size(); ++q) {
            const Mode& md = net.modes[q];
            if (!(md.rate > 0.0)) continue;
            if (md.inh && kidx < P && mk[kidx] >= 1) continue;
            std::vector<int> nx = mk;
            for (std::size_t a = 0; a < md.ins.size(); ++a) nx[md.ins[a].first] -= md.ins[a].second;
            bool enabled = true;
            for (std::size_t k = 0; k < P; ++k)
                if (nx[k] < 0) enabled = false;
            if (!enabled) continue;
            for (std::size_t b = 0; b < md.outs.size(); ++b) nx[md.outs[b].first] += md.outs[b].second;
            std::map<std::vector<int>, std::size_t>::const_iterator it = states.find(nx);
            std::size_t at;
            if (it == states.end()) {
                if (order.size() >= maxStates)
                    return "more than " + std::to_string(maxStates) + " markings (unbounded net?)";
                at = order.size();
                states[nx] = at;
                order.push_back(nx);
            } else {
                at = it->second;
            }
            Edge e;
            e.from = h;
            e.to = at;
            e.mode = q;
            edges.push_back(e);
        }
    }
    const std::size_t n = order.size();
    Matrix<double> Q(n, n, 0.0);
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const double r = net.modes[edges[e].mode].rate;
        Q(edges[e].from, edges[e].to) += r;
        Q(edges[e].from, edges[e].from) -= r;
    }
    // A dead marking is absorbing, so the chain has no unique stationary vector
    // and ctmc_solve's linear system is singular as soon as there are two of
    // them. The token starts in marking 0, so the limit from there is the one
    // meant, as in sn_fj_visits_spn.m: a chain that always dies gives zero
    // throughput everywhere and the caller reports "deadlock".
    bool dead = false;
    for (std::size_t h = 0; h < n; ++h) {
        if (Q(h, h) == 0.0) {
            dead = true;
            break;
        }
    }
    std::vector<double> pi;
    if (dead) {
        std::vector<double> pi0(n, 0.0);
        pi0[0] = 1.0;
        pi = mc::ctmc_solve_reducible(Q, pi0).pi;
    } else {
        pi = mc::ctmc_solve(Q);
    }
    tput->assign(P, 0.0);
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const Mode& md = net.modes[edges[e].mode];
        const double flow = pi[edges[e].from] * md.rate;
        for (std::size_t a = 0; a < md.ins.size(); ++a) (*tput)[md.ins[a].first] += flow * md.ins[a].second;
    }
    return "ok";
}

/** Build and solve the net of one component; nv/dep are I x K, row-major. */
template <class T>
std::string solve_component(const qn::NetworkStruct<T>& sn, std::size_t i0, std::size_t r0,
                            const std::vector<std::vector<bool> >& seen, std::size_t anchor,
                            const std::vector<std::size_t>& inchain0, std::vector<double>* nv,
                            std::vector<double>* dep, const std::vector<std::size_t>& spawn,
                            const std::vector<bool>& isst) {
    const std::size_t I = sn.nodes.size(), K = sn.nclasses;
    Net net;
    struct Ticket {
        std::size_t join, cls;
        std::string name;
        int ntot;
    };
    std::vector<Ticket> tickets;
    std::vector<std::pair<std::string, std::string> > pend;   // pending place -> target place
    std::vector<std::pair<std::string, std::string> > defer;  // continuation of a spawn -> target place
    bool kill = false;
    for (std::size_t i = 0; i < I; ++i)
        for (std::size_t r = 0; r < K; ++r)
            if (seen[i][r]) {
                net.place(in_name(sn, i, r));
                net.place(out_name(sn, i, r));
            }
    for (std::size_t i = 0; i < I; ++i) {
        for (std::size_t r = 0; r < K; ++r) {
            if (!seen[i][r]) continue;
            std::vector<std::pair<std::size_t, std::size_t> > dests;
            std::vector<double> dprob;
            for (std::size_t y = 0; y < I * K; ++y) {
                const double p = num_traits<T>::to_double(sn.rtnodes(i * K + r, y));
                if (p > 0.0) {
                    dests.push_back(std::make_pair(y / K, y % K));
                    dprob.push_back(p);
                }
            }
            if (is_type(sn, i, qn::NodeType::Join)) {
                // an arrival in class r joins the common waiting place
                Mode ta;
                ta.ins.push_back(std::make_pair(net.place(in_name(sn, i, r)), 1));
                ta.outs.push_back(std::make_pair(net.place("W" + std::to_string(i)), 1));
                ta.outs.push_back(std::make_pair(net.place("Ctl"), 1));
                net.modes.push_back(ta);
            }
            if (!is_type(sn, i, qn::NodeType::Fork) && spawn[r] < K && isst[i]) {
                // the spawned token walks; the continuation is deferred until
                // the surplus token it adds (Kill) has died
                kill = true;
                for (std::size_t k = 0; k < dests.size(); ++k) {
                    const std::string tgt = in_name(sn, dests[k].first, dests[k].second);
                    const std::string dn = "D" + tgt;
                    Mode md;
                    md.rate = dprob[k];
                    md.ins.push_back(std::make_pair(net.place(out_name(sn, i, r)), 1));
                    md.outs.push_back(std::make_pair(net.place(in_name(sn, i, spawn[r])), 1));
                    md.outs.push_back(std::make_pair(net.place(dn), 1));
                    md.outs.push_back(std::make_pair(net.place("Kill"), 1));
                    net.modes.push_back(md);
                    bool known = false;
                    for (std::size_t z = 0; z < defer.size(); ++z)
                        if (defer[z].first == dn) known = true;
                    if (!known) defer.push_back(std::make_pair(dn, tgt));
                }
                continue;
            }
            if (!is_type(sn, i, qn::NodeType::Fork)) {
                for (std::size_t k = 0; k < dests.size(); ++k) {
                    Mode md;
                    md.rate = dprob[k];
                    // inh marks the Sink's wrap to the Source, held back while a
                    // sibling of a join-less fork is still to be absorbed
                    md.inh = is_type(sn, i, qn::NodeType::Sink);
                    md.ins.push_back(std::make_pair(net.place(out_name(sn, i, r)), 1));
                    md.outs.push_back(std::make_pair(net.place(in_name(sn, dests[k].first, dests[k].second)), 1));
                    net.modes.push_back(md);
                }
                continue;
            }
            bool hasJoin = false;
            std::size_t jn = 0, njn = 0;
            for (std::size_t p = 0; p < sn.fj.size(); ++p)
                if (sn.fj[p].first == i + 1) {
                    if (!hasJoin) jn = sn.fj[p].second - 1;
                    hasJoin = true;
                    ++njn;
                }
            if (njn > 1) return "fork with several joins";
            std::vector<std::vector<std::pair<int, double> > > dists;
            std::size_t nreal = 1;
            for (std::size_t k = 0; k < dests.size(); ++k) {
                const std::map<int, double> d = link_dist(sn, i, r, dests[k].first);
                dists.push_back(std::vector<std::pair<int, double> >(d.begin(), d.end()));
                nreal *= dists.back().size();
            }
            for (std::size_t q = 0; q < nreal; ++q) {
                // the q-th realisation: one (count, prob) pair per link
                std::size_t rem = q;
                double prob = 1.0;
                int ntot = 0;
                Mode md;
                md.ins.push_back(std::make_pair(net.place(out_name(sn, i, r)), 1));
                for (std::size_t k = 0; k < dests.size(); ++k) {
                    const std::pair<int, double>& e = dists[k][rem % dists[k].size()];
                    rem /= dists[k].size();
                    prob *= e.second;
                    ntot += e.first;
                    if (e.first > 0) {
                        // CONTROL: siblings wait in a pending place and move one
                        // at a time (Ctl + tokens in motion = 1)
                        const std::string tgt = in_name(sn, dests[k].first, dests[k].second);
                        const std::string pn = "P" + tgt;
                        md.outs.push_back(std::make_pair(net.place(pn), e.first));
                        bool known = false;
                        for (std::size_t z = 0; z < pend.size(); ++z)
                            if (pend[z].first == pn) known = true;
                        if (!known) pend.push_back(std::make_pair(pn, tgt));
                    }
                }
                md.outs.push_back(std::make_pair(net.place("Ctl"), 1));
                if (hasJoin) {
                    Ticket tk;
                    tk.join = jn;
                    tk.cls = r;
                    tk.ntot = ntot;
                    tk.name = "K" + std::to_string(i) + "_" + std::to_string(r) + "_" + std::to_string(q);
                    md.outs.push_back(std::make_pair(net.place(tk.name), 1));
                    tickets.push_back(tk);
                } else if (ntot > 1) {
                    // no join closes this fork: all siblings but one die at the Sink
                    kill = true;
                    md.outs.push_back(std::make_pair(net.place("Kill"), ntot - 1));
                }
                md.rate = prob;
                if (prob > 0.0) net.modes.push_back(md);
            }
        }
    }
    for (std::size_t t = 0; t < tickets.size(); ++t) {
        const Ticket& tk = tickets[t];
        double req = -1.0;
        const typename std::map<std::size_t, typename qn::NetworkStruct<T>::JoinDecl>::const_iterator jd =
            sn.joindecl.find(tk.join + 1);
        if (jd != sn.joindecl.end() && jd->second.strategy != lang::JoinStrategy::STD && jd->second.quorum > 0.0)
            req = jd->second.quorum;
        if (tk.ntot < (req > 1.0 ? req : 1.0)) continue;  // the join can never fire on this realisation
        Mode md;
        md.ins.push_back(std::make_pair(net.place(tk.name), 1));
        md.ins.push_back(std::make_pair(net.place("Ctl"), 1));
        md.ins.push_back(std::make_pair(net.place("W" + std::to_string(tk.join)), tk.ntot));
        md.outs.push_back(std::make_pair(net.place(nm("O", tk.join, tk.cls)), 1));
        net.modes.push_back(md);
    }
    if (kill) {
        // a surplus token dies at the Sink or at a node it cannot leave
        bool anySink = false;
        for (std::size_t i = 0; i < I; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                if (!seen[i][r]) continue;
                bool end = is_type(sn, i, qn::NodeType::Sink);
                if (!end && !is_type(sn, i, qn::NodeType::Fork) && !is_type(sn, i, qn::NodeType::Join)) {
                    double rowsum = 0.0;
                    for (std::size_t y = 0; y < I * K; ++y) rowsum += num_traits<T>::to_double(sn.rtnodes(i * K + r, y));
                    end = !(rowsum > 0.0);
                }
                if (end) {
                    Mode md;
                    md.ins.push_back(std::make_pair(net.place(out_name(sn, i, r)), 1));
                    md.ins.push_back(std::make_pair(net.place("Kill"), 1));
                    md.outs.push_back(std::make_pair(net.place("Ctl"), 1));
                    net.modes.push_back(md);
                    anySink = true;
                }
            }
        if (!anySink) return "surplus tokens with no Sink or end node to die at";
    }
    for (std::size_t z = 0; z < pend.size(); ++z) {
        Mode md;
        md.ins.push_back(std::make_pair(net.place(pend[z].first), 1));
        md.ins.push_back(std::make_pair(net.place("Ctl"), 1));
        md.outs.push_back(std::make_pair(net.place(pend[z].second), 1));
        net.modes.push_back(md);
    }
    for (std::size_t z = 0; z < defer.size(); ++z) {
        Mode md;
        md.inh = true;  // released only once no surplus token is left
        md.ins.push_back(std::make_pair(net.place(defer[z].first), 1));
        md.ins.push_back(std::make_pair(net.place("Ctl"), 1));
        md.outs.push_back(std::make_pair(net.place(defer[z].second), 1));
        net.modes.push_back(md);
    }
    if (!kill)
        for (std::size_t q = 0; q < net.modes.size(); ++q) net.modes[q].inh = false;

    std::vector<double> tput;
    const std::string st = token_game(net, net.place(out_name(sn, i0, r0)), &tput);
    if (st != "ok") return st;
    double ref = 0.0;
    for (std::size_t k = 0; k < inchain0.size(); ++k)
        if (seen[anchor][inchain0[k]]) ref += tput[net.place(out_name(sn, anchor, inchain0[k]))];
    if (!std::isfinite(ref) || ref < 1e-12) return "deadlock";
    for (std::size_t i = 0; i < I; ++i)
        for (std::size_t r = 0; r < K; ++r) {
            if (!seen[i][r]) continue;
            (*nv)[i * K + r] = tput[net.place(in_name(sn, i, r))] / ref;
            (*dep)[i * K + r] = tput[net.place(out_name(sn, i, r))] / ref;
        }
    return "ok";
}

}  // namespace fjtokdetail

/** One FjTokenVisits per chain, from the single-token net. */
template <class T>
std::vector<FjTokenVisits<T> > sn_fj_visits_spn_chains(const qn::NetworkStruct<T>& sn) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t I = sn.nodes.size(), K = sn.nclasses, C = sn.nchains;
    const std::size_t SF = sn.stateful_nodes.size();
    const std::vector<std::size_t> refstatchain = api::sn_get_refstat_chain(sn);
    const std::vector<double> njobs = sn.njobs();
    const std::vector<std::size_t> spawn = fjtokdetail::spawn_of(sn);
    const std::vector<bool> isst = fjtokdetail::station_nodes(sn);
    std::vector<FjTokenVisits<T> > out(C);
    for (std::size_t c = 0; c < C; ++c) {
        FjTokenVisits<T>& res = out[c];
        res.nodevisits = Matrix<T>(I, K, zero);
        res.visits = Matrix<T>(SF, K, zero);
        res.status = "ok";
        std::vector<std::size_t> inchain0;
        if (c < sn.inchain.size())
            for (std::size_t k = 0; k < sn.inchain[c].size(); ++k) inchain0.push_back(sn.inchain[c][k] - 1);
        const bool wired = sn.rtnodes.rows() == I * K && sn.rtnodes.cols() == I * K;
        if (inchain0.empty() || !wired || refstatchain[c] == 0 || refstatchain[c] > sn.station_to_node.size()) {
            res.status = "empty";
            continue;
        }
        const std::size_t anchor = sn.station_to_node[refstatchain[c] - 1] - 1;
        // one net per closed set of parent states: under parent-class release a
        // chain can split into classes that never exchange a parent
        std::vector<std::vector<bool> > covered(I, std::vector<bool>(K, false));
        std::vector<std::pair<std::size_t, std::size_t> > starts;
        std::vector<std::vector<std::vector<bool> > > seens;
        std::vector<double> weights;
        for (std::size_t k = 0; k < inchain0.size(); ++k) {
            const std::size_t r = inchain0[k];
            const std::size_t rs = sn.classes[r].refstat;
            if (rs == 0 || rs > sn.station_to_node.size()) continue;
            const std::size_t i0 = sn.station_to_node[rs - 1] - 1;
            double rowsum = 0.0;
            for (std::size_t y = 0; y < I * K; ++y) rowsum += num_traits<T>::to_double(sn.rtnodes(i0 * K + r, y));
            if (covered[i0][r] || !(rowsum > 0.0)) continue;
            const std::vector<std::vector<bool> > seen = fjtokdetail::component(sn, i0, r, spawn, isst);
            double w = 0.0;
            for (std::size_t q = 0; q < inchain0.size(); ++q) {
                const std::size_t rq = inchain0[q];
                const std::size_t rsq = sn.classes[rq].refstat;
                if (rsq == 0 || rsq > sn.station_to_node.size()) continue;
                const std::size_t iq = sn.station_to_node[rsq - 1] - 1;
                if (seen[iq][rq] && !covered[iq][rq] && std::isfinite(njobs[rq])) w += njobs[rq];
            }
            for (std::size_t i = 0; i < I; ++i)
                for (std::size_t s = 0; s < K; ++s)
                    if (seen[i][s]) covered[i][s] = true;
            starts.push_back(std::make_pair(i0, r));
            seens.push_back(seen);
            weights.push_back(w);
        }
        // a closed chain with no job of its own (one fed only by classspawn)
        // has no parent to follow; its spawner's net walks it
        bool closed = true;
        double pop = 0.0;
        for (std::size_t k = 0; k < inchain0.size(); ++k) {
            if (std::isfinite(njobs[inchain0[k]])) pop += njobs[inchain0[k]];
            else closed = false;
        }
        if (starts.empty() || (closed && !(pop > 0.0))) {
            res.status = "empty";
            continue;
        }
        double wtot = 0.0;
        for (std::size_t k = 0; k < weights.size(); ++k) wtot += weights[k];
        std::vector<double> nv(I * K, 0.0), dep(I * K, 0.0);
        for (std::size_t k = 0; k < starts.size(); ++k) {
            if (wtot > 0.0 && !(weights[k] > 0.0)) continue;  // no job starts here: its share is zero
            std::vector<double> nvk(I * K, 0.0), depk(I * K, 0.0);
            const std::string st = fjtokdetail::solve_component(sn, starts[k].first, starts[k].second, seens[k],
                                                                anchor, inchain0, &nvk, &depk, spawn, isst);
            if (st != "ok") {
                res.status = st;
                nv.assign(I * K, 0.0);
                dep.assign(I * K, 0.0);
                break;
            }
            const double share = wtot > 0.0 ? weights[k] / wtot : 1.0 / static_cast<double>(starts.size());
            for (std::size_t x = 0; x < I * K; ++x) {
                nv[x] += share * nvk[x];
                dep[x] += share * depk[x];
            }
        }
        for (std::size_t i = 0; i < I; ++i)
            for (std::size_t s = 0; s < K; ++s) res.nodevisits(i, s) = num_traits<T>::from_double(nv[i * K + s]);
        for (std::size_t isf = 0; isf < SF; ++isf)
            for (std::size_t s = 0; s < K; ++s)
                res.visits(isf, s) = num_traits<T>::from_double(dep[(sn.stateful_nodes[isf] - 1) * K + s]);
    }
    return out;
}

/**
 * Per-chain node visits from the single-token net: one (nnodes x nclasses)
 * matrix per chain of ARRIVALS per parent cycle (a Join carries its task
 * inflow), as `sn_fj_visits_spn.m`'s first output, `SnFjVisitsSpn.snFjVisitsSpn`
 * and Python `sn_fj_visits_spn` return it. A chain with no parent to follow
 * ("empty") is all zeros; a chain whose net cannot be solved raises, with the
 * message and the unclassified id (`LINE:Error`) the JAR and Python raise.
 */
template <class T>
std::vector<Matrix<T> > sn_fj_visits_spn(const qn::NetworkStruct<T>& sn) {
    const std::vector<FjTokenVisits<T> > res = sn_fj_visits_spn_chains(sn);
    std::vector<Matrix<T> > out;
    out.reserve(res.size());
    for (std::size_t c = 0; c < res.size(); ++c) {
        if (res[c].status != "ok" && res[c].status != "empty")
            throw Error("sn_fj_visits_spn: chain " + std::to_string(c) + ": " + res[c].status);
        out.push_back(res[c].nodevisits);
    }
    return out;
}

/**
 * Overwrite sn.visits of every chain that crosses a Fork with the departures
 * per parent cycle. A chain whose net cannot be solved keeps the visits it had
 * and a warning is queued.
 */
template <class T>
void sn_fj_visits_spn_apply(qn::NetworkStruct<T>& sn) {
    if (sn.isfjaugmented) return;
    const std::size_t I = sn.nodes.size(), K = sn.nclasses;
    bool anyFork = false;
    for (std::size_t i = 0; i < I; ++i)
        if (sn.nodes[i].nodetype == qn::NodeType::Fork) anyFork = true;
    if (!anyFork) return;
    const std::vector<FjTokenVisits<T> > res = sn_fj_visits_spn_chains(sn);
    for (std::size_t c = 0; c < res.size() && c < sn.visits.size(); ++c) {
        if (res[c].status == "empty") continue;
        if (res[c].status != "ok") {
            util::LineWarnings::add("sn_fj_visits_spn",
                                    "chain " + std::to_string(c + 1) + " keeps the mean-flow visits (" + res[c].status + ")");
            continue;
        }
        bool crosses = false;
        for (std::size_t i = 0; i < I; ++i)
            if (sn.nodes[i].nodetype == qn::NodeType::Fork)
                for (std::size_t s = 0; s < K; ++s)
                    if (num_traits<T>::to_double(res[c].nodevisits(i, s)) > 0.0) crosses = true;
        if (!crosses) continue;
        Matrix<T>& v = sn.visits[c];
        if (v.rows() != res[c].visits.rows() || v.cols() != K) continue;
        for (std::size_t k = 0; k < sn.inchain[c].size(); ++k) {
            const std::size_t s = sn.inchain[c][k] - 1;
            for (std::size_t isf = 0; isf < v.rows(); ++isf) v(isf, s) = res[c].visits(isf, s);
        }
    }
}

}  // namespace api
}  // namespace line

#endif  // LINE_API_SN_SN_FJ_VISITS_SPN_H
