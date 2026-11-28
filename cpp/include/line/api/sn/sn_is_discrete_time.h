/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_SN_SN_IS_DISCRETE_TIME_H
#define LINE_API_SN_SN_IS_DISCRETE_TIME_H

/**
 * @file
 * @ingroup api_sn
 * Port of matlab/src/api/sn/sn_is_discrete_time.m.
 *
 * Decides whether every interarrival and service law of a model lives on the
 * slot lattice {slotLength, 2*slotLength, ...}, which is what lets SolverMAM
 * take the discrete-time (Q-MAM) path instead of the continuous one.
 *
 * The slot length is the LATTICE UNIT: a law keeps the meaning it has in every
 * other solver, and is admitted when each of its samples is a positive multiple
 * of d, which is the rule the LDES slotted engine enforces. Geometric (support
 * {1,2,...}), DMAP and DiscreteUniform (integral bounds) step in whole time
 * units, so they are on the lattice exactly when 1/d is an integer; Det(v) is on
 * it when v/d is a positive integer. Immediate is deliberately not a lattice
 * law: a zero interval is not a point of {d,2d,...}.
 *
 * Under timescale "auto" a model whose laws are all Det is NOT discrete-time,
 * even when every value is a whole number of slots: D/D/c is a continuous-time
 * model with a continuous-time answer, and only a Geometric, DiscreteUniform or
 * DMAP says that the model was written per slot. An explicit "discrete" (or
 * slotted=true) still admits it. The request itself is read through
 * `solvers::slotted_request`, the resolver NC, MAM and LDES share.
 *
 * The test reads `procid`, `rates` and `scv` and NOT the fitted `proc`
 * matrices: by the time a solver sees the struct a Geometric has already been
 * converted to a CONTINUOUS MAP, so the lattice is no longer visible there. A
 * DMAP is the exception, its (D0,D1) having MAP shape it survives verbatim.
 * For the same reason this test must run BEFORE any phase-type conversion.
 *
 * ARITHMETIC: field, with one square root in the DiscreteUniform width. Every
 * other test is a comparison, so the family instantiates under Rational apart
 * from that branch, which needs a real square root.
 */

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>

#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/num/number.h"
#include "line/solvers/slotted_request.h"
#include "line/util/error.h"

namespace line {
namespace api {

/** Which laws the model carries, and why it was refused when it was. */
struct DiscreteTimeInfo {
    bool has_lattice = false;     ///< some law lives on the slot lattice
    bool has_continuous = false;  ///< some law does not
    bool mixed = false;           ///< both, so no single time scale fits
    bool has_dmap = false;        ///< a DMAP is present, which has no continuous reading
    bool has_intrinsic = false;   ///< a Geometric, DMAP or DiscreteUniform is present
    std::string reason;           ///< empty when the model is discrete-time
};

/** How the caller may override the automatic decision. */
struct DiscreteTimeOptions {
    /** "auto", "discrete" or "continuous". */
    std::string timescale = "auto";
    /** `options.config.slotted`: true asks for the discrete time scale. */
    bool slotted = false;
    /** Slot length in model time units: the lattice unit, never a rescale of a law. */
    double slotlength = 1.0;
};

namespace detail {

/**
 * Integral bounds of a DiscreteUniform recovered from its mean and SCV, using
 * var = ((hi-lo+1)^2-1)/12. Returns false when the SCV is not usable.
 */
inline bool duniform_bounds(double mean_slots, double scv, double* lo, double* hi) {
    if (!std::isfinite(scv) || scv < 0) return false;
    const double var_slots = scv * mean_slots * mean_slots;
    const double width = std::sqrt(std::max(0.0, 12 * var_slots + 1)) - 1;
    *lo = std::round(mean_slots - width / 2);
    *hi = std::round(mean_slots + width / 2);
    return true;
}

/** printf-style %g of a double, for the diagnostic messages. */
inline std::string dt_fmt(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%g", v);
    return buf;
}

/** Reason for a whole-time-unit law on a lattice that does not divide one unit. */
inline std::string off_lattice_reason(const char* family, std::size_t ist, std::size_t r,
                                      double slot_length) {
    return std::string(family) + " at station " + std::to_string(ist + 1) + " class " +
           std::to_string(r + 1) +
           " steps in whole time units, which are not multiples of the slot length " +
           dt_fmt(slot_length) + ". A slot length d admits it only when 1/d is an integer.";
}

}  // namespace detail

/**
 * True when every law of `sn` is lattice-valued on `slot_length`.
 *
 * `slot_length` receives the slot in model time units and `info` the diagnosis.
 * A DMAP mixed with continuous laws is an ERROR rather than a `false`: its
 * (D0,D1) are probability matrices, so the continuous machinery would form
 * inv(-D0) where the law needs inv(I-D0) and return a wrong number in silence.
 */
template <class T>
bool sn_is_discrete_time(const qn::NetworkStruct<T>& sn, const DiscreteTimeOptions& options,
                         double* slot_length, DiscreteTimeInfo* info) {
    using lang::ProcessType;

    const solvers::SlottedRequest req =
        solvers::slotted_request(options.timescale, options.slotted, options.slotlength);
    const std::string& timescale = req.mode;
    const double d = req.slot_length;

    *slot_length = d;
    *info = DiscreteTimeInfo();
    if (timescale == "continuous") return false;

    const double tol = 1e-12;
    // Geometric, DiscreteUniform and DMAP step in whole time units: they are on
    // the lattice {d,2d,...} exactly when one time unit is a whole number of slots.
    const double unit_slots = 1.0 / d;
    const bool unit_on_lattice =
        std::round(unit_slots) >= 1 &&
        std::abs(unit_slots - std::round(unit_slots)) <= tol * std::max(1.0, unit_slots);
    for (std::size_t ist = 0; ist < sn.nstations; ++ist)
        for (std::size_t r = 0; r < sn.nclasses; ++r) {
            const ProcessType pt = sn.procid(ist + 1, r + 1);
            if (pt == ProcessType::DISABLED || pt == ProcessType::NONE) continue;
            if (sn.disabled[ist][r]) continue;
            const double rate = num_traits<T>::to_double(sn.rates(ist, r));
            if (!std::isfinite(rate) || rate <= 0) continue;  // no interval law here
            const double mean_time = 1.0 / rate;
            const double mean_slots = mean_time / d;
            const std::string where =
                " at station " + std::to_string(ist + 1) + " class " + std::to_string(r + 1);

            if (pt == ProcessType::GEOMETRIC) {
                // mean 1/p time units; p in (0,1] is recovered exactly from the mean
                info->has_lattice = true;
                info->has_intrinsic = true;
                if (mean_time < 1 - tol) {
                    info->has_continuous = true;
                    info->reason = "Geometric" + where + " has mean " + detail::dt_fmt(mean_time) +
                                   ", below the minimum of its support {1,2,...}.";
                } else if (!unit_on_lattice) {
                    info->has_continuous = true;
                    info->reason = detail::off_lattice_reason("Geometric", ist, r, d);
                }
            } else if (pt == ProcessType::DMAP) {
                info->has_lattice = true;
                info->has_dmap = true;
                info->has_intrinsic = true;
                if (!unit_on_lattice) {
                    info->has_continuous = true;
                    info->reason = detail::off_lattice_reason("DMAP", ist, r, d);
                }
            } else if (pt == ProcessType::DUNIFORM) {
                info->has_lattice = true;
                info->has_intrinsic = true;
                double lo = 0, hi = 0;
                const bool ok = detail::duniform_bounds(
                    mean_time, num_traits<T>::to_double(sn.scv(ist, r)), &lo, &hi);
                if (!ok || lo < 1 - tol) {
                    info->has_continuous = true;
                    info->reason = "DiscreteUniform" + where + " spans [" + detail::dt_fmt(lo) +
                                   "," + detail::dt_fmt(hi) +
                                   "], which is not contained in {1,2,...}.";
                } else if (!unit_on_lattice) {
                    info->has_continuous = true;
                    info->reason = detail::off_lattice_reason("DiscreteUniform", ist, r, d);
                }
            } else if (pt == ProcessType::DET) {
                if (std::abs(mean_slots - std::round(mean_slots)) <= tol * std::max(1.0, mean_slots) &&
                    std::round(mean_slots) >= 1) {
                    info->has_lattice = true;
                } else {
                    // a Det off the lattice is what makes the model continuous
                    info->has_continuous = true;
                    info->reason = "Det" + where + " is " + detail::dt_fmt(mean_time) +
                                   ", which is not a positive multiple of the slot length " +
                                   detail::dt_fmt(d) + ".";
                }
            } else {
                info->has_continuous = true;
            }
        }

    info->mixed = info->has_lattice && info->has_continuous;

    if (timescale == "discrete") {
        if (info->mixed)
            throw InputError("sn_is_discrete_time: a discrete time scale was requested "
                             "(options.config.slotted or timescale='discrete') but the model "
                             "mixes lattice and non-lattice laws. " +
                             info->reason);
        if (!info->has_lattice)
            throw InputError("sn_is_discrete_time: a discrete time scale was requested "
                             "(options.config.slotted or timescale='discrete') but no "
                             "interarrival or service law is lattice-valued on a slot of " +
                             detail::dt_fmt(d) + ". " + info->reason);
        return true;
    }

    // A model of Det laws alone is a continuous-time model (D/D/c) unless the
    // caller says otherwise: auto needs a law that was written per slot.
    const bool bool_out = info->has_lattice && !info->has_continuous && info->has_intrinsic;
    if (!bool_out && info->has_dmap)
        throw InputError("sn_is_discrete_time: the model mixes a DMAP with continuous-time laws. "
                         "A DMAP is only defined on a slotted time scale, so no solver can "
                         "interpret this model: " +
                         info->reason);
    if (!bool_out && info->reason.empty() && info->mixed)
        info->reason = "the model mixes lattice-valued and continuous laws";
    return bool_out;
}

}  // namespace api
}  // namespace line

#endif  // LINE_API_SN_SN_IS_DISCRETE_TIME_H
