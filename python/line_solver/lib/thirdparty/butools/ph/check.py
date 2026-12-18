# -*- coding: utf-8 -*-
"""
Created on Sun Aug 24 15:31:04 2014

@author: gabor
"""

import numpy as np
import scipy.linalg as la
# Use local butools implementations instead of external package
from .. import checkPrecision, verbose
from ..mc.check import CheckGenerator, CheckProbVector
# Create butools-like namespace for backward compatibility
# The package itself, so that its flags (checkInput, checkPrecision, verbose)
# are read when used; a class copying them here froze them at import time.
from ... import butools

def CheckPHRepresentation (alpha, A, prec=None):
    """
    Checks if the given vector and matrix define a valid phase-
    type representation.
    
    Parameters
    ----------
    alpha : matrix, shape (1,M)
        Initial vector of the phase-type distribution to check
    A : matrix, shape (M,M)
        Transient generator of the phase-type distribution to
        check
    prec : double, optional
        Numerical precision. The default value is 1e-14.
    
    Returns
    -------
    r : bool
        True, if vector alpha is a probability vector and matrix
        A is a transient generator, and they have the same size.
    """

    if prec==None:
        prec=butools.checkPrecision

    if len(alpha.shape)<2:
        if butools.verbose:
            print("CheckPHRepresentation: Initial vector must be a matrix of size (1,N)!")
        return False
    
    if alpha.shape[1]!=A.shape[0]:
        if butools.verbose:
            print("CheckPHRepresentation: The vector and the matrix have different sizes!")
        return False

    if not CheckGenerator(A,True,prec) or not CheckProbVector(alpha,True,prec):
        return False

    return True

def CheckMERepresentation (alpha, A, prec=None):
    """
    Checks if the given vector and matrix define a valid matrix-
    exponential representation.
    
    Parameters
    ----------
    alpha : matrix, shape (1,M)
        Initial vector of the matrix-exponential distribution 
        to check
    A : matrix, shape (M,M)
        Matrix parameter of the matrix-exponential distribution
        to check
    prec : double, optional
        Numerical precision. The default value is 1e-14.
    
    Returns
    -------
    r : bool
        True, if the matrix is a square matrix, the vector and 
        the matrix have the same size, the dominant eigenvalue
        is negative and real
    
    Notes
    -----
    This procedure does not check the positivity of the density!
    Call 'CheckMEPositiveDensity' if it is needed, but keep in
    mind that it can be time-consuming, while this procedure
    is fast.
    """

    if prec==None:
        prec=butools.checkPrecision

    if len(alpha.shape)<2:
        if butools.verbose:
            print("CheckMERepresentation: Initial vector must be a matrix of size (1,N)!")
        return False

    if A.shape[0]!=A.shape[1]:
        if butools.verbose:
            print("CheckMERepresentation: The matrix is not a square matrix!")
        return False

    if alpha.shape[1]!=A.shape[0]:
        if butools.verbose:
            print("CheckMERepresentation: The vector and the matrix have different sizes!")
        return False

    if np.sum(alpha)<-prec*alpha.size or np.sum(alpha)>1.0+prec*alpha.size:
        if butools.verbose:
            print("CheckMERepresentation: The sum of the vector elements is less than zero or greater than one!")
        return False

    ev = la.eigvals(A)

    if np.max(np.real(ev))>=prec:
        if butools.verbose:
            print("CheckMERepresentation: There is an eigenvalue of the matrix with non-negative real part!")
        return False
    
    ix = np.argsort(np.abs(np.real(ev)))
    maxev = ev[ix[0]]

    # The dominant real part need not be attained by a single eigenvalue, and
    # the sort above breaks such a tie arbitrarily. A concentrated matrix
    # exponential of order 2n+1 puts its whole spectrum on the line Re = -mu1,
    # so the arbitrary pick returns a complex eigenvalue and the test below
    # rejects a valid ME even though the real eigenvalue -mu1 is equally
    # dominant. Among the eigenvalues attaining the dominant real part, prefer
    # a real one: "the dominant eigenvalue is real" is a statement about the
    # spectrum, not about which tied eigenvalue the sort happened to return.
    # This only widens the accepted set, and only in the tied case, which
    # BuTools itself reports as a warning rather than a rejection below.
    domre = abs(np.real(maxev))
    domtol = max(prec, 1e-8 * domre)
    tied = ev[np.abs(np.abs(np.real(ev)) - domre) <= domtol]
    realtied = tied[np.abs(np.imag(tied)) <= domtol]
    if realtied.size > 0:
        maxev = np.real(realtied[0])

    if not np.isreal(maxev):
        if butools.verbose:
            print("CheckMERepresentation: The dominant eigenvalue of the matrix is not real!")
        return False

    if np.sum(np.abs(ev)==abs(maxev)) > 1 and butools.verbose:
        print ("CheckMERepresentation warning: There are more than one eigenvalue with the same absolute value as the largest eigenvalue!")

    return True
    
