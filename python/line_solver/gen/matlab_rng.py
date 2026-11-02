"""
MATLAB-faithful random draws for the model generators.

Every draw comes from numpy's global legacy MT19937 stream, which after
``np.random.seed(s)`` is the stream MATLAB yields after ``rng(s)``: ``rand`` is
``random_sample``, ``randi([lo,hi])`` is ``lo-1+ceil((hi-lo+1)*rand)`` (a
degenerate range still consumes a draw) and ``randperm(n)`` is the stable sort
order of ``rand(1,n)``. Checked against MATLAB R2026a on 2026-10-13.
"""

import math
from typing import List

import numpy as np


def rand() -> float:
    """One MATLAB ``rand`` draw."""
    return float(np.random.random_sample())


def randi(lo: int, hi: int) -> int:
    """MATLAB ``randi([lo, hi])``."""
    return int(lo) - 1 + int(math.ceil((int(hi) - int(lo) + 1) * rand()))


def randperm(n: int) -> List[int]:
    """MATLAB ``randperm(n)``, returned 0-based."""
    u = np.array([rand() for _ in range(n)])
    return np.argsort(u, kind='stable').tolist()


def randfixedsum(n: int, s: float, a: float, b: float) -> np.ndarray:
    """
    One column of Roger Stafford's ``randfixedsum(n,1,s,a,b)``, the MATLAB
    original in ``matlab/lib/thirdparty/randfixedsum.m`` transcribed with its
    draw order: ``rand(n-1,1)`` twice, then ``rand(n,1)`` for the permutation.
    """
    s = (s - n * a) / (b - a)
    k = max(min(int(math.floor(s)), n - 1), 0)
    s = max(min(s, k + 1), k)
    s1 = s - np.arange(k, k - n, -1, dtype=float)
    s2 = np.arange(k + n, k, -1, dtype=float) - s
    realmax = np.finfo(float).max
    tiny = 2.0 ** -1074
    w = np.zeros((n, n + 1))
    w[0, 1] = realmax
    t = np.zeros((max(n - 1, 0), n))
    for i in range(2, n + 1):
        tmp1 = w[i - 2, 1:i + 1] * s1[0:i] / i
        tmp2 = w[i - 2, 0:i] * s2[n - i:n] / i
        w[i - 1, 1:i + 1] = tmp1 + tmp2
        tmp3 = w[i - 1, 1:i + 1] + tiny
        tmp4 = s2[n - i:n] > s1[0:i]
        t[i - 2, 0:i] = (tmp2 / tmp3) * tmp4 + (1 - tmp1 / tmp3) * (~tmp4)
    x = np.zeros(n)
    rt = [rand() for _ in range(n - 1)]
    rs = [rand() for _ in range(n - 1)]
    j = k + 1
    sm = 0.0
    pr = 1.0
    for i in range(n - 1, 0, -1):
        e = 1.0 if rt[n - i - 1] <= t[i - 1, j - 1] else 0.0
        sx = rs[n - i - 1] ** (1.0 / i)
        sm = sm + (1 - sx) * pr * s / (i + 1)
        pr = sx * pr
        x[n - i - 1] = sm + pr * e
        s = s - e
        j = j - int(e)
    x[n - 1] = sm + pr * s
    p = randperm(n)
    return (b - a) * x[p] + a
