/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_LDES_LDES_SPN_H
#define LINE_SOLVERS_LDES_LDES_SPN_H

/**
 * @file
 * @ingroup line_solvers
 * The Petri-net layer of the native LDES engine: Places and Transitions.
 *
 * A PLACE holds tokens per class and a TRANSITION moves them. A mode of a
 * transition is ENABLED when every input place holds at least its enabling
 * count and no inhibiting count is met; firing consumes the enabling tokens and
 * deposits the firing counts.
 *
 * IMMEDIATE MODES FIRE BEFORE ANY TIMED ONE, and among themselves in priority
 * order, weighted at equal priority. That is not an optimization: an immediate
 * transition takes zero time, so a marking that enables one is not a marking
 * the net ever rests in, and letting a timed mode fire from it would visit a
 * state the model does not have.
 *
 * THE FIRING RATE MAY DEPEND ON THE MARKING. `firingdep` multiplies the mode's
 * nominal rate by g(marking), and the clock has to be RESAMPLED whenever the
 * marking changes, not merely scaled: an exponential clock drawn under one
 * rate and left to run carries the old rate into the new marking.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <tuple>
#include <utility>
#include <vector>

#include "line/lang/lang_types.h"

namespace line {
namespace ldes {
namespace engine {

/**
 * One mode of a transition, resolved to what the event loop needs.
 *
 * THE ARC VECTORS ARE INDEXED BY (place slot, class), flattened `p * K + r`,
 * and the marking handed to `spn_enabled` and `spn_fire` uses the same layout.
 * A Petri net whose arcs carry a class is a COLOURED net and its behaviour is
 * not that of the class-summed one: a mode needing two Class1 tokens must not
 * be enabled by two Class2 tokens sitting at the same place.
 */
struct SpnMode {
    std::vector<double> enabling;   ///< per (place, class), tokens required
    std::vector<double> inhibiting; ///< per (place, class), tokens that block (inf = never)
    std::vector<double> firing;     ///< per (place, class), tokens moved on a firing
    double servers = 1.0;
    double priority = 0.0;
    double weight = 1.0;
    bool immediate = false;
    double rate = 1.0;              ///< nominal firing rate of a timed mode
    std::function<double(const std::vector<double>&)> dep;  ///< marking multiplier
    /**
     * Output arcs to NODES THAT ARE NOT PLACES, (node, class, count): a Sink takes the
     * token out of the net, a Queue or a Fork receives it as a job, as `routeTokenFromTransition`.
     */
    std::vector<std::tuple<std::size_t, std::size_t, double>> exits;
};

/** One Transition node. */
struct SpnTransition {
    std::size_t node = 0;
    std::vector<SpnMode> modes;
    std::vector<std::size_t> places;  ///< the place NODES its modes reference, in order
    std::vector<double> fired;        ///< per mode
};

/**
 * True when `m` is enabled by the marking `tok`, which is indexed the same way
 * as the mode's own vectors -- (place slot, class), flattened.
 *
 * An INHIBITING arc is a bound, not a requirement: the mode is blocked once the
 * place reaches the count IN THAT CLASS, and an infinite count never blocks.
 */
inline bool spn_enabled(const SpnMode& m, const std::vector<double>& tok) {
    for (std::size_t p = 0; p < m.enabling.size() && p < tok.size(); ++p)
        if (tok[p] < m.enabling[p]) return false;
    for (std::size_t p = 0; p < m.inhibiting.size() && p < tok.size(); ++p)
        if (std::isfinite(m.inhibiting[p]) && m.inhibiting[p] > 0.0 && tok[p] >= m.inhibiting[p])
            return false;
    return true;
}

/** The rate of a timed mode under the current marking. */
inline double spn_rate(const SpnMode& m, const std::vector<double>& tok) {
    double r = m.rate;
    if (m.dep) {
        const double g = m.dep(tok);
        r *= (g > 0.0) ? g : 0.0;
    }
    return r;
}

/**
 * The clocks an enabled timed mode runs at once: min(servers, enabling degree), the degree being
 * the floor over its input arcs of tokens over weight on the FULL marking, as the CTMC's
 * State.afterGlobalEvent counts them. A mode with no input arc runs one clock.
 */
inline double spn_active_servers(const SpnMode& m, const std::vector<double>& tok) {
    double degree = std::numeric_limits<double>::infinity();
    for (std::size_t p = 0; p < m.enabling.size() && p < tok.size(); ++p)
        if (m.enabling[p] > 0.0) degree = std::min(degree, std::floor(tok[p] / m.enabling[p]));
    if (!std::isfinite(degree)) return 1.0;
    return std::min(m.servers, degree);
}

/** Move the tokens of one firing: consume the enabling counts, deposit the firing ones. */
inline void spn_fire(const SpnMode& m, std::vector<double>& tok) {
    for (std::size_t p = 0; p < m.enabling.size() && p < tok.size(); ++p)
        tok[p] -= m.enabling[p];
    for (std::size_t p = 0; p < m.firing.size() && p < tok.size(); ++p) tok[p] += m.firing[p];
}

/**
 * Pick the IMMEDIATE mode to fire next, among the enabled immediate modes of
 * EVERY transition: they form one conflict set, as in MATLAB `spn_fireable`
 * ("only the enabled immediate events of the highest firing priority may fire
 * (a larger firingprio is more urgent)") and the Java engine's
 * `checkAndFireTransitions`. The LARGEST priority wins, then the ties are
 * resolved at random in proportion to their weights.
 *
 * Returns (transition, mode), or (-1, -1) when no immediate mode is enabled.
 * `draw()` supplies one uniform in [0, 1) and is called ONLY when two or more
 * modes compete, so a marking with a single candidate consumes no draw. When
 * every competing weight is zero the first candidate in node order fires.
 */
template <class Draw>
inline std::pair<int, int> spn_pick_immediate(const std::vector<SpnTransition>& trs,
                                              const std::vector<double>& tok, Draw&& draw) {
    double best_prio = -std::numeric_limits<double>::infinity();
    bool any = false;
    for (const SpnTransition& tr : trs)
        for (const SpnMode& m : tr.modes)
            if (m.immediate && spn_enabled(m, tok)) {
                if (!any || m.priority > best_prio) best_prio = m.priority;
                any = true;
            }
    if (!any) return std::make_pair(-1, -1);
    std::vector<std::pair<int, int>> cand;
    double total = 0.0;
    for (std::size_t t = 0; t < trs.size(); ++t)
        for (std::size_t k = 0; k < trs[t].modes.size(); ++k) {
            const SpnMode& m = trs[t].modes[k];
            if (m.immediate && m.priority == best_prio && spn_enabled(m, tok)) {
                cand.push_back(std::make_pair(static_cast<int>(t), static_cast<int>(k)));
                total += m.weight;
            }
        }
    if (cand.size() == 1 || !(total > 0.0)) return cand.front();
    const double x = draw() * total;
    double acc = 0.0;
    for (const std::pair<int, int>& c : cand) {
        acc += trs[static_cast<std::size_t>(c.first)].modes[static_cast<std::size_t>(c.second)].weight;
        if (x < acc) return c;
    }
    return cand.back();
}

}  // namespace engine
}  // namespace ldes
}  // namespace line

#endif  // LINE_SOLVERS_LDES_LDES_SPN_H
