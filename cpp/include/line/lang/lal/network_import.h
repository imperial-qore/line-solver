/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_NETWORK_IMPORT_H
#define LINE_LANG_LAL_NETWORK_IMPORT_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the private import of one stationary MAP/MMAP
 * process from a LINE network struct.
 *
 * `Composition.from_network_ctmc` and the public `Agent.from_network_process`
 * were removed on 2026-11-15: a LINE model now enters a composition by
 * embedding it (`Composition::add`), which reads SolverCTMC's own generator
 * node by node. The process import survives as an internal constructor of
 * `detail::Records` (records.h), forwarded here under its former name.
 */

#include <optional>
#include <string>
#include <vector>

#include "line/lang/lal/builder.h"
#include "line/lang/qn/network_struct.h"

namespace line {
namespace lal {
namespace detail {

/**
 * One stationary MAP/MMAP process of a LINE network struct
 * (`_Records.from_network_process`). `station` and `jobclass` are zero-based;
 * a marked source is imported from its first-mark carrier with one label per
 * mark; with no labels a MAP is labelled `arrival`.
 */
inline Agent agent_from_network_process(const std::string& name, const qn::NetworkStruct<double>& sn,
                                        std::size_t station, std::size_t jobclass,
                                        const std::optional<std::vector<std::string>>& labels = std::nullopt,
                                        std::size_t initial = 0) {
    return Records::from_network_process(name, sn, station, jobclass, labels, initial);
}

}  // namespace detail
}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_NETWORK_IMPORT_H
