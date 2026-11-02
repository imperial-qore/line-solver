/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import static jline.io.InputOutput.line_warning;

/**
 * Uniformization coefficients of a service-time descriptor, shared by the qsys
 * functions that take the law exactly rather than as a PH fit
 * ({@link Qsys_mapg1k}, {@link Qsys_mgck_sync}).
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_svclaw_coeffs.m}. For any matrix M
 * with I + M/theta nonnegative, E[exp(M*S)] = sum_n cn(n) (I + M/theta)^n.
 * sum_n c_n = 1 exactly, which both sets the truncation order and certifies it;
 * a residual above 1e-6 warns and the coefficients are returned anyway, as in
 * the reference.
 *
 * <p>The coefficients are built by the recursions of
 * {@code Qsys_mapg1k.serviceCoefficients} (negative binomial, Poisson and the
 * PH running row) rather than from log-gamma; they agree with the reference to
 * rounding. As in the reference, cn holds nmax+1 terms when the initial order
 * guess reaches the cap nmax, and at most nmax otherwise.
 */
public final class Qsys_svclaw_coeffs {

    private Qsys_svclaw_coeffs() {
    }

    /**
     * @param svc     service-time descriptor
     * @param theta   uniformization rate
     * @param tol     truncation tolerance on |1 - sum(cn)|
     * @param nmaxCap cap on the number of coefficients
     * @return cn, the mean service time and the truncation residual
     */
    public static QsysSvclawCoeffsResult qsys_svclaw_coeffs(QsysServiceLaw svc, double theta,
                                                            double tol, int nmaxCap) {
        Qsys_mapg1k.ServiceCoefficients sc = Qsys_mapg1k.serviceCoefficients(svc, theta, tol, nmaxCap);
        if (sc.residual > 1e-6) {
            line_warning("qsys_svclaw_coeffs", "Uniformization series truncated at n=" + (sc.cn.length - 1)
                    + " with residual " + sc.residual + "; increase nmax.");
        }
        QsysSvclawCoeffsResult r = new QsysSvclawCoeffsResult();
        r.cn = sc.cn;
        r.Smean = sc.mean;
        r.residual = sc.residual;
        return r;
    }
}
