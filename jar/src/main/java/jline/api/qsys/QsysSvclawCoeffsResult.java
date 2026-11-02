/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.io.Serializable;

/**
 * Return value of {@link Qsys_svclaw_coeffs}: the outputs [cn, Smean] of
 * {@code qsys_svclaw_coeffs.m}, plus the truncation residual |1 - sum(cn)|.
 */
public final class QsysSvclawCoeffsResult implements Serializable {

    private static final long serialVersionUID = 1L;

    /** c_n = E[exp(-theta*S)*(theta*S)^n/n!] for n = 0..N. */
    public double[] cn;
    /** Mean service time S. */
    public double Smean;
    /** |1 - sum_n c_n|, the certificate of the truncation. */
    public double residual;
}
