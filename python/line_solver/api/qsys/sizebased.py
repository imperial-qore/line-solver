"""
Size-based preemptive scheduling policies for M/G/1 queues.

Thin wrappers for SRPT, PSJF, FB/LAS, SETF and LRPT around the canonical
ports in :mod:`line_solver.api.qsys.scheduling` (the module the package
exports). This module used to carry its own copies, which had fallen behind
MATLAB (PSJF/FB/SETF evaluated a single job of size 1/mu_k, LRPT took a
class-priority surrogate for cs != 1). The formulas follow:

    A. Wierman and M. Harchol-Balter, "Classifying scheduling policies with
    respect to unfairness in an M/GI/1", SIGMETRICS 2003.

Key algorithms:
    qsys_mg1_srpt: Shortest Remaining Processing Time
    qsys_mg1_psjf: Preemptive Shortest Job First
    qsys_mg1_fb: Feedback / Least Attained Service (LAS)
    qsys_mg1_lrpt: Longest Remaining Processing Time
"""

import numpy as np
from typing import Tuple, Union, List
from line_solver.api.io.errors import LineNumericalError, LineNumericalValueError

def qsys_mg1_srpt(
    lambda_vals: Union[np.ndarray, List[float]],
    mu_vals: Union[np.ndarray, List[float]],
    cs_vals: Union[np.ndarray, List[float]]
) -> Tuple[np.ndarray, float]:
    """Compute mean response time for M/G/1/SRPT queue.

    Thin wrapper around the canonical Schrage-Miller implementation in
    :mod:`line_solver.api.qsys.scheduling` (the single source of truth exported
    by the package). SRPT always serves the job with the smallest remaining
    processing time; the per-class mean response time is obtained by
    integrating the Schrage-Miller conditional response time E[T(x)] against
    each class job-size density. See scheduling.qsys_mg1_srpt for details.

    Args:
        lambda_vals: Array of arrival rates per class
        mu_vals: Array of service rates per class
        cs_vals: Array of coefficients of variation per class (cs=1 for exponential)

    Returns:
        Tuple[np.ndarray, float]: (W, rho) with W the per-class mean response
            times (original class order) and rho = Q/(1+Q), Q = sum(lambda.*W).
    """
    from .scheduling import qsys_mg1_srpt as _canonical
    return _canonical(lambda_vals, mu_vals, cs_vals)

def qsys_mg1_psjf(
    lambda_vals: Union[np.ndarray, List[float]],
    mu_vals: Union[np.ndarray, List[float]],
    cs_vals: Union[np.ndarray, List[float]]
) -> Tuple[np.ndarray, float]:
    """
    Compute mean response time for M/G/1/PSJF queue.

    Under PSJF (Preemptive Shortest Job First), priority is based on a job's
    original size (not remaining size). Jobs with smaller original sizes
    always preempt jobs with larger sizes.

    Classification (Wierman-Harchol-Balter 2003):
        PSJF is "Always Unfair" - some job size is treated unfairly under
        all loads and all service distributions.

    For PSJF, the mean response time for a job of size x is:
        E[T(x)]^PSJF = (lambda * integral_0^x t^2*f(t)dt) / (2*(1-rho(x))^2)
                       + x / (1 - rho(x))

    Args:
        lambda_vals: Array of arrival rates per class
        mu_vals: Array of service rates per class
        cs_vals: Array of coefficients of variation per class

    Returns:
        Tuple[np.ndarray, float]: (W, rho) where W is the vector of mean
            response times per class, and rho is the modified utilization.

    References:
        A. Wierman and M. Harchol-Balter, SIGMETRICS 2003, Section 3.2.

    Example:
        >>> W, rho = qsys_mg1_psjf([0.3, 0.2], [1.0, 0.5], [1.0, 1.0])
    """
    from .scheduling import qsys_mg1_psjf as _canonical
    return _canonical(lambda_vals, mu_vals, cs_vals)

def qsys_mg1_fb(
    lambda_vals: Union[np.ndarray, List[float]],
    mu_vals: Union[np.ndarray, List[float]],
    cs_vals: Union[np.ndarray, List[float]]
) -> Tuple[np.ndarray, float]:
    """
    Compute mean response time for M/G/1/FB (Feedback/LAS) queue.

    Under FB/LAS (Feedback / Least Attained Service), the job with the
    least attained service (smallest age) receives priority. This is an
    age-based policy where priority depends on how much service a job
    has received, not its original or remaining size.

    Also known as Least Attained Service (LAS) or Shortest Elapsed Time (SET).

    Classification (Wierman-Harchol-Balter 2003):
        FB is "Always Unfair" - some job size is treated unfairly under
        all loads and all service distributions. However, FB approximates
        SRPT for heavy-tailed distributions and is practical since job
        sizes need not be known in advance.

    For FB, the mean response time for a job of size x is:
        E[T(x)]^FB = (lambda * integral_0^x t*F_bar(t)dt) / (1-rho_x)^2
                     + x / (1 - rho_x)

    Args:
        lambda_vals: Array of arrival rates per class
        mu_vals: Array of service rates per class
        cs_vals: Array of coefficients of variation per class

    Returns:
        Tuple[np.ndarray, float]: (W, rho) where W is the vector of mean
            response times per class, and rho is the modified utilization.

    References:
        A. Wierman and M. Harchol-Balter, SIGMETRICS 2003, Section 3.3.

    Example:
        >>> W, rho = qsys_mg1_fb([0.3, 0.2], [1.0, 0.5], [1.0, 1.0])
    """
    from .scheduling import qsys_mg1_fb as _canonical
    return _canonical(lambda_vals, mu_vals, cs_vals)

def qsys_mg1_setf(
    lambda_vals: Union[np.ndarray, List[float]],
    mu_vals: Union[np.ndarray, List[float]],
    cs_vals: Union[np.ndarray, List[float]]
) -> Tuple[np.ndarray, float]:
    """
    Compute mean response time for M/G/1/SETF queue.

    Under SETF (Shortest Elapsed Time First), priority is based on a job's
    attained service (elapsed processing time), but unlike FB/LAS, jobs
    are not preempted. Once a job starts service, it runs to completion.

    SETF is the non-preemptive version of FB/LAS scheduling.

    A waiting job has never been served, so every waiting job has attained
    service 0 and the ranking reduces to arrival order: SETF on one server is
    FCFS, and E[T_k] = lambda*E[X^2]/(2*(1-rho)) + E[S_k] (Pollaczek-Khinchine).
    Thin wrapper around scheduling.qsys_mg1_setf, the canonical port of
    MATLAB qsys_mg1_setf.m.

    Args:
        lambda_vals: Array of arrival rates per class
        mu_vals: Array of service rates per class
        cs_vals: Array of coefficients of variation per class

    Returns:
        Tuple[np.ndarray, float]: (W, rho) where W is the vector of mean
            response times per class, and rho is the modified utilization.

    References:
        - M. Nuyens and A. Wierman, "The Foreground-Background queue: A survey",
          Performance Evaluation, 2008.
        - A. Wierman and M. Harchol-Balter, SIGMETRICS 2003.

    Example:
        >>> W, rho = qsys_mg1_setf([0.3, 0.2], [1.0, 0.5], [1.0, 1.0])
    """
    from .scheduling import qsys_mg1_setf as _canonical
    return _canonical(lambda_vals, mu_vals, cs_vals)

def qsys_mg1_lrpt(
    lambda_vals: Union[np.ndarray, List[float]],
    mu_vals: Union[np.ndarray, List[float]],
    cs_vals: Union[np.ndarray, List[float]]
) -> Tuple[np.ndarray, float]:
    """
    Compute mean response time for M/G/1/LRPT queue.

    Under LRPT (Longest Remaining Processing Time), at any given point,
    the processor is shared evenly among all jobs with the longest
    remaining processing time. This is a remaining-size based policy
    that prioritizes large jobs.

    Classification (Wierman-Harchol-Balter 2003):
        LRPT is "Always Unfair" - for all finite job sizes y,
        E[S(y)]^LRPT > 1/(1-rho) under any service distribution.

    For LRPT, the expected slowdown for a job of size x is:
        E[S(x)]^LRPT = 1/(1-rho) + lambda*E[X^2] / (2*x*(1-rho)^2)

    Therefore the expected response time is:
        E[T(x)]^LRPT = x/(1-rho) + lambda*E[X^2] / (2*(1-rho)^2)

    Args:
        lambda_vals: Array of arrival rates per class
        mu_vals: Array of service rates per class
        cs_vals: Array of coefficients of variation per class

    Returns:
        Tuple[np.ndarray, float]: (W, rho) where W is the vector of mean
            response times per class, and rho is the modified utilization.

    References:
        A. Wierman and M. Harchol-Balter, SIGMETRICS 2003, Section 3.2.

    Example:
        >>> W, rho = qsys_mg1_lrpt([0.3, 0.2], [1.0, 0.5], [1.0, 1.0])
    """
    from .scheduling import qsys_mg1_lrpt as _canonical
    return _canonical(lambda_vals, mu_vals, cs_vals)
