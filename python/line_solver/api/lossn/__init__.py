"""
Loss Network Analysis Algorithms.

Native Python implementations for analyzing loss networks
using Erlang formulas and related methods.

Key algorithms:
    lossn_manjunath: Manjunath-Sikdar transform, exact normalization constant
    lossn_rec: exact normalization constant by MDD-rec, integral A and C not needed
    lossn_erlangfp: Erlang fixed-point algorithm for loss networks
    lossn_mci: Monte Carlo importance-sampling summation (Ross-Wang)
    lossn_kr: Kaufman-Roberts recursion for a multirate link
    lossn_kr_dim: smallest link capacity meeting blocking targets
    lossn_kr_asy: critical-loading normal approximation of a link
    lossn_asy: large-capacity (Kelly) limit of a loss network
    lossn_links: per-link blocking and occupancy of a loss network
    lossn_revsens: revenue sensitivities and implied costs
    erlang_b: Erlang B blocking probability
    erlang_c: Erlang C delay probability
"""

from .erlang import (
    lossn_erlangfp,
    erlang_b,
    erlang_c,
)
from .mci import lossn_mci
from .manjunath import lossn_manjunath
from .rec import lossn_rec
from .kr import (
    lossn_kr,
    lossn_kr_dim,
    lossn_kr_asy,
)
from .asy import lossn_asy
from .links import lossn_links
from .revsens import lossn_revsens

__all__ = [
    'lossn_erlangfp',
    'erlang_b',
    'erlang_c',
    'lossn_mci',
    'lossn_manjunath',
    'lossn_rec',
    'lossn_kr',
    'lossn_kr_dim',
    'lossn_kr_asy',
    'lossn_asy',
    'lossn_links',
    'lossn_revsens',
]
