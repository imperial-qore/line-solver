/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_RETRIAL_POLICY_H
#define LINE_API_QSYS_QSYS_RETRIAL_POLICY_H

/**
 * @file
 * @ingroup api_qsys
 * The retrial policy shared by the qsys retrial functions (MATLAB RetrialPolicy).
 */

namespace line {
namespace qsys {

/** Retrial admission policy (RetrialPolicy in MATLAB). */
enum class RetrialPolicy {
    LINEAR,   ///< each orbiting customer retries at rate alpha (orbit rate i*alpha)
    CONSTANT  ///< the orbit retries at rate alpha whenever it is non-empty
};

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_RETRIAL_POLICY_H
