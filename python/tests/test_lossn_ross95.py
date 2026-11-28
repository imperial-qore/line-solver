"""
Validate the multirate link, asymptotic, per-link and revenue-sensitivity
functions of the lossn API against the worked examples of K. W. Ross,
"Multiservice Loss Models for Broadband Telecommunication Networks",
Springer, 1995, and against exact references.

Port of matlab/src/api/lossn/test_lossn_ross95.m: the same 41 checks with the
same tolerances (T1 is parametrized over the three capacities), plus a
SolverNC run of the 'asy' method and getAvgLinkTable on a loss network.
"""

import itertools

import numpy as np
import pytest
from scipy.special import gammaln

from line_solver.api.lossn import (
    lossn_asy,
    lossn_erlangfp,
    lossn_kr,
    lossn_kr_asy,
    lossn_kr_dim,
    lossn_links,
    lossn_manjunath,
    lossn_revsens,
)


def erlangB_ref(rho, C):
    B = 1.0
    for n in range(1, C + 1):
        B = rho * B / (n + rho * B)
    return B


def enum_G(nu, A, C):
    """Normalization constant by enumeration of the box {0..N_1} x ... x {0..N_R}."""
    nu = np.asarray(nu, dtype=float)
    A = np.asarray(A, dtype=float)
    C = np.asarray(C, dtype=float)
    if np.any(C < 0):
        return 0.0
    R = nu.size
    N = [int(np.floor(np.min(C[A[:, k] > 0] / A[A[:, k] > 0, k]))) for k in range(R)]
    S = np.array(list(itertools.product(*[range(n + 1) for n in N])), dtype=float)
    feas = np.all(S @ A.T <= C[None, :], axis=1)
    Sf = S[feas]
    return float(np.sum(np.exp(Sf @ np.log(nu) - np.sum(gammaln(Sf + 1), axis=1))))


B_SIZES = np.array([1, 6, 24])
EB = erlangB_ref(8, 10)

# Ross's star network: 4 links, 6 narrowband (size 1) and 6 wideband (size 5) routes
_PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
A_STAR = np.zeros((4, 12))
for _p, (_i, _j) in enumerate(_PAIRS):
    A_STAR[[_i, _j], _p] = 1
    A_STAR[[_i, _j], _p + 6] = 5
C_STAR = np.array([90.0, 100.0, 110.0, 120.0])
NU_STAR = np.concatenate([15 * np.ones(6), 3 * np.ones(6)])

NU2 = np.array([3.0, 1.5])
A2 = np.array([[1.0, 1.0], [1.0, 2.0]])
C2 = np.array([4.0, 5.0])
W2 = np.array([1.0, 2.0])


# ---------------------------------------------------------------
# T1: Ross Table 2.2, Kaufman-Roberts and the critical-loading
# approximation. b = [1 6 24], rho_k = C/(3 b_k), so alpha = 0.
# The approximate value 1.88 printed for C=10, b=24 exceeds 1 and is
# returned capped at 1.
# ---------------------------------------------------------------
T1_CASES = [
    (10, [0.073, 0.467, 1.000], [0.078, 0.471, 1.000]),
    (100, [0.022, 0.135, 0.544], [0.025, 0.149, 0.596]),
    (1000, [0.008, 0.046, 0.183], [0.008, 0.047, 0.188]),
]


@pytest.mark.parametrize("C,exact,approx", T1_CASES)
def test_T1_exact_blocking_matches_table(C, exact, approx):
    rho = C / (3 * B_SIZES)
    _, B, _ = lossn_kr(rho, B_SIZES, C)
    assert np.max(np.abs(B - np.array(exact))) < 5e-4 + 1e-12


@pytest.mark.parametrize("C,exact,approx", T1_CASES)
def test_T1_approximate_blocking_matches_table(C, exact, approx):
    rho = C / (3 * B_SIZES)
    Ba, _, _, _ = lossn_kr_asy(rho, B_SIZES, C)
    assert np.max(np.abs(Ba - np.array(approx))) < 5e-4 + 1e-12


@pytest.mark.parametrize("C,exact,approx", T1_CASES)
def test_T1_alpha_zero_sigma2(C, exact, approx):
    rho = C / (3 * B_SIZES)
    _, alpha, sigma, _ = lossn_kr_asy(rho, B_SIZES, C)
    assert abs(alpha) < 1e-12 and abs(sigma ** 2 - 31 / 3) < 1e-12


@pytest.mark.parametrize("C,exact,approx", T1_CASES)
def test_T1_q_normalized_qlen(C, exact, approx):
    rho = C / (3 * B_SIZES)
    q, B, QLen = lossn_kr(rho, B_SIZES, C)
    assert abs(np.sum(q) - 1) < 1e-12 and q.size == C + 1 \
        and np.max(np.abs(QLen - rho * (1 - B))) < 1e-12


# ---------------------------------------------------------------
# T2: single class reduces to Erlang B; zero-size and oversize classes
# ---------------------------------------------------------------
def test_T2_unit_class_equals_erlang_b():
    _, B, _ = lossn_kr([8, 2, 1], [1, 0, 11], 10)
    assert abs(B[0] - EB) < 1e-12


def test_T2_zero_size_never_oversize_always_blocked():
    _, B, _ = lossn_kr([8, 2, 1], [1, 0, 11], 10)
    assert B[1] == 0 and B[2] == 1


# ---------------------------------------------------------------
# T3: dimensioning returns the smallest feasible capacity
# ---------------------------------------------------------------
def test_T3_dimensioning():
    rho = 1000 / (3 * B_SIZES)
    target = np.array([0.01, 0.05, 0.2])
    Cd, Bd = lossn_kr_dim(rho, B_SIZES, target)
    _, Bprev, _ = lossn_kr(rho, B_SIZES, Cd - 1)
    _, Bat, _ = lossn_kr(rho, B_SIZES, Cd)
    assert Cd == 989
    # T3 C is the smallest feasible
    assert np.all(Bd <= target) and np.any(Bprev > target)
    # T3 B equals the recursion at C
    assert np.max(np.abs(Bd - Bat)) < 1e-12


def test_T3_erlang_b_inverse():
    Cd1, _ = lossn_kr_dim(8, 1, EB)
    assert Cd1 == 10


# ---------------------------------------------------------------
# T4: Kelly limit. Underloaded network: zero loss. Single link at
# load 1.5 C: loss -> 1/3. Scaled exact loss approaches the limit.
# ---------------------------------------------------------------
def test_T4_underloaded_star_zero_loss():
    QL, L, a, _ = lossn_asy(NU_STAR, A_STAR, C_STAR)
    assert np.all(L == 0) and np.all(a == 0) and np.max(np.abs(QL - NU_STAR)) == 0


def test_T4_single_link():
    _, L1, a1, _ = lossn_asy(15, 1, 10)
    assert abs(L1[0] - 1 / 3) < 1e-12 and abs(a1[0] - 1 / 3) < 1e-12


def test_T4_complementary_slackness_and_route_loss():
    QL3, L3, a3, _ = lossn_asy(3 * NU_STAR, A_STAR, C_STAR)
    slack = A_STAR @ QL3 - C_STAR
    # T4 complementary slackness at 3x load
    assert np.all(slack <= 1e-8) and np.all(np.abs(slack[a3 > 0]) < 1e-8)
    # T4 route loss from link blocking
    assert np.max(np.abs(L3 - (1 - np.prod((1 - a3[:, None]) ** A_STAR, axis=0)))) < 1e-12


def test_T4_heavy_traffic_convergence():
    # Both links strictly overloaded (a = 1 - 1/sqrt(2) each, loss 1/2), so
    # the exact loss of the N-scaled network converges at rate O(1/N)
    nuS = np.array([2.0, 1.0])
    AS = np.array([[1.0, 2.0], [1.0, 0.0]])
    CS = np.array([2.0, 1.0])
    _, Llim, _, _ = lossn_asy(nuS, AS, CS)
    _, Lex60, _, _ = lossn_manjunath(60 * nuS, AS, 60 * CS)
    _, Lex120, _, _ = lossn_manjunath(120 * nuS, AS, 120 * CS)
    # T4 Kelly limit loss 1/2
    assert np.max(np.abs(Llim - 0.5)) < 1e-12
    # T4 exact loss converges to the Kelly limit
    assert np.max(np.abs(Llim - Lex120)) < 0.01 \
        and np.max(np.abs(Llim - Lex120)) < 0.6 * np.max(np.abs(Llim - Lex60))


def test_T4_zero_capacity_link():
    _, Ld, ad, _ = lossn_asy([1, 1], [[1, 0], [1, 1]], [0, 2])
    assert np.array_equal(Ld, [1, 0]) and ad[0] == 1


# ---------------------------------------------------------------
# T5: per-link blocking and occupancy
# ---------------------------------------------------------------
def _eref():
    Gref = enum_G(NU2, A2, C2)
    Eref = np.zeros((2, 2))
    for j in range(2):
        for r in range(2):
            Cj = C2.copy()
            Cj[j] -= A2[j, r]
            Eref[j, r] = 1 - enum_G(NU2, A2, Cj) / Gref
    return Eref


def test_T5_exact_E_matches_enumeration():
    Ee, _, _, _ = lossn_links(NU2, A2, C2, 'exact')
    assert np.max(np.abs(Ee - _eref())) < 1e-10
    assert np.max(np.abs(Ee - np.array([[0.250774, 0.250774], [0.250774, 0.529412]]))) < 5e-7


def test_T5_rec_agrees_with_exact():
    Ee, Oe, Le, _ = lossn_links(NU2, A2, C2, 'exact')
    Er, Or, Lr, _ = lossn_links(NU2, A2, C2, 'rec')
    assert np.max(np.abs(Er - Ee)) < 1e-10 and np.max(np.abs(Or - Oe)) < 1e-10 \
        and np.max(np.abs(Lr - Le)) < 1e-10


def test_T5_loss_and_occupancy_consistent():
    _, Oe, Le, Qe = lossn_links(NU2, A2, C2, 'exact')
    _, Lm, _, _ = lossn_manjunath(NU2, A2, C2)
    assert np.max(np.abs(Le - Lm)) < 1e-12 and np.max(np.abs(Oe - A2 @ Qe)) < 1e-12


def test_T5_route_loss_at_least_link_blocking():
    Ee, _, Le, _ = lossn_links(NU2, A2, C2, 'exact')
    assert np.all(Le >= np.max(Ee, axis=0) - 1e-12)


def test_T5_single_link_E_is_erlang_b():
    E1, _, L1l, _ = lossn_links(8, 1, 10, 'exact')
    assert abs(E1[0, 0] - EB) < 1e-12 and abs(L1l[0] - EB) < 1e-12


def test_T5_erlangfp_E_is_the_fixed_point():
    Ef, _, Lf, _ = lossn_links(NU2, A2, C2, 'erlangfp')
    _, Lfp, Efp, _ = lossn_erlangfp(NU2, A2, C2)
    assert np.array_equal(Ef, Efp) and np.array_equal(Lf, Lfp)


def test_T5_mci_E_near_exact():
    Ee, _, Le, _ = lossn_links(NU2, A2, C2, 'exact')
    Em, _, Lmc, _ = lossn_links(NU2, A2, C2, 'mci', {'samples': 2e5, 'seed': 1})
    assert np.max(np.abs(Em - Ee)) < 0.01 and np.max(np.abs(Lmc - Le)) < 0.01


def test_T5_asy_E_from_link_blocking():
    Ea, _, _, _ = lossn_links(NU2, A2, C2, 'asy')
    _, _, aa, _ = lossn_asy(NU2, A2, C2)
    ref = 1 - (1 - aa[:, None]) ** A2 * (A2 > 0) - (A2 == 0)
    assert np.max(np.abs(Ea - ref)) < 1e-12


# ---------------------------------------------------------------
# T6: revenue sensitivity, exact methods against central differences
# ---------------------------------------------------------------
def _central_differences():
    h = 1e-5
    fd = np.zeros(2)
    for k in range(2):
        npl = NU2.copy()
        npl[k] += h
        nmi = NU2.copy()
        nmi[k] -= h
        fd[k] = (W2 @ lossn_manjunath(npl, A2, C2)[0] - W2 @ lossn_manjunath(nmi, A2, C2)[0]) / (2 * h)
    return fd


def test_T6_exact_dW_matches_finite_differences():
    dW, _, _, _, _ = lossn_revsens(NU2, A2, C2, W2, 'exact')
    assert np.max(np.abs(dW - _central_differences())) < 1e-7
    assert np.max(np.abs(dW - np.array([0.217140009, 0.3773447459]))) < 1e-9


def test_T6_rec_agrees_with_exact():
    dW, c, W, clink, _ = lossn_revsens(NU2, A2, C2, W2, 'exact')
    dWr, cr, Wr, clinkr, _ = lossn_revsens(NU2, A2, C2, W2, 'rec')
    diffs = np.concatenate([dWr - dW, cr - c, [Wr - W], (clinkr - clink).ravel()])
    assert np.max(np.abs(diffs)) < 1e-10


def test_T6_theorem_5_11_identity():
    dW, c, W, _, _ = lossn_revsens(NU2, A2, C2, W2, 'exact')
    _, _, Le, Qe = lossn_links(NU2, A2, C2, 'exact')
    assert abs(W - W2 @ Qe) < 1e-12 and np.max(np.abs(dW - (1 - Le) * (W2 - c))) < 1e-12


def test_T6_mci():
    dW, c, W, clink, _ = lossn_revsens(NU2, A2, C2, W2, 'exact')
    _, cm, Wm, clm, cim = lossn_revsens(NU2, A2, C2, W2, 'mci', {'samples': 4e5, 'seed': 3})
    CI = cim['revsensCI']
    # T6 exact dW inside the mci interval
    assert np.all((CI[:, 0] <= dW + 1e-3) & (dW - 1e-3 <= CI[:, 1]))
    # T6 mci revenue and implied costs near exact
    assert abs(Wm - W) < 0.01 and np.max(np.abs(cm - c)) < 0.05 \
        and np.max(np.abs(clm - clink)) < 0.05


def test_T6_class_that_never_fits():
    dWx, cx, _, _, _ = lossn_revsens([1, 1], [[1, 3]], [2], [1, 1], 'exact')
    assert dWx[1] == 0 and np.isnan(cx[1])


# ---------------------------------------------------------------
# T7: Ross Table 5.1, approximate revenue sensitivities of the star
# network from the Erlang fixed point (eqs. 5.20-5.21). Narrowband
# classes reproduce the printed column to its two decimals; the
# wideband classes land within 0.03 of it.
# ---------------------------------------------------------------
WSTAR = np.array([1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 3.0, 3.6, 4.2, 4.8, 5.4, 6.0])
BOOK = np.array([0.34, 0.66, 0.94, 1.12, 1.41, 1.76, -0.29, 0.64, 1.51, 2.00, 3.02, 4.44])


def test_T7_ross_table_5_1():
    dWfp = lossn_revsens(NU_STAR, A_STAR, C_STAR, WSTAR, 'erlangfp')[0]
    # T7 narrowband classes match
    assert np.max(np.abs(dWfp[:7] - BOOK[:7])) < 0.005 + 1e-12
    # T7 all classes within 0.03
    assert np.max(np.abs(dWfp - BOOK)) < 0.03
    # T7 negative sensitivity of the first wideband class
    assert dWfp[6] < 0
    # MATLAB values to three decimals
    matlab = np.array([0.342, 0.662, 0.944, 1.122, 1.412, 1.757,
                       -0.294, 0.657, 1.535, 1.982, 3.010, 4.417])
    assert np.max(np.abs(dWfp - matlab)) < 5e-4 + 1e-12


# ---------------------------------------------------------------
# SolverNC: 'asy' on a loss network and getAvgLinkTable
# ---------------------------------------------------------------
def _tut15_model():
    from line_solver import Network, Source, Delay, Sink, OpenClass, Exp
    model = Network('LossNetwork')
    source = Source(model, 'Source')
    delay = Delay(model, 'Delay')
    sink = Sink(model, 'Sink')
    c1 = OpenClass(model, 'Class1')
    c2 = OpenClass(model, 'Class2')
    source.setArrival(c1, Exp(0.3))
    source.setArrival(c2, Exp(0.2))
    delay.setService(c1, Exp(1.0))
    delay.setService(c2, Exp(0.8))
    P = model.initRoutingMatrix()
    P.set(c1, c1, source, delay, 1.0)
    P.set(c1, c1, delay, sink, 1.0)
    P.set(c2, c2, source, delay, 1.0)
    P.set(c2, c2, delay, sink, 1.0)
    model.link(P)
    region = model.addRegion([delay])
    region.setGlobalMaxJobs(5)
    region.setClassMaxJobs(c1, 3)
    region.setClassMaxJobs(c2, 3)
    region.setDropRule(c1, True)
    region.setDropRule(c2, True)
    return model


@pytest.mark.parametrize("method", ['exact', 'asy'])
def test_solver_nc_link_table(method):
    from line_solver import SolverNC
    model = _tut15_model()
    solver = SolverNC(model, method=method)
    solver.getAvgTable()
    assert solver.getMethodUsed() == 'lossn.' + method
    T = solver.getAvgLinkTable()
    assert list(T.columns) == ['Link', 'JobClass', 'Capacity', 'Demand', 'Occupancy',
                               'LinkBlocking', 'RouteLoss']
    assert len(T) == 4
    assert list(T['Link']) == ['GlobalMaxJobs', 'GlobalMaxJobs',
                               'ClassMaxJobs:Class1', 'ClassMaxJobs:Class2']
    nu = np.array([0.3, 0.2 / 0.8])
    A = np.array([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
    E, Occ, Loss, _ = lossn_links(nu, A, [5, 3, 3], method)
    assert np.allclose(T['LinkBlocking'], [E[0, 0], E[0, 1], E[1, 0], E[2, 1]], atol=1e-12)
    assert np.allclose(T['RouteLoss'], [Loss[0], Loss[1], Loss[0], Loss[1]], atol=1e-12)
    assert np.allclose(T['Occupancy'], [Occ[0], Occ[0], Occ[1], Occ[2]], atol=1e-12)
    assert solver.get_avg_link_table().to_dict('list') == T.to_dict('list')


def test_solver_nc_lossn_refuses_unknown_method():
    # A name the loss-network analyzer has no branch for is refused by name,
    # not answered with the residue transform under that name (as in MATLAB).
    from line_solver import SolverNC
    solver = SolverNC(_tut15_model(), method='comom')
    ok, reason = solver.supportsModelMethod('comom')
    assert not ok and 'has no route on a loss network' in reason
    with pytest.raises(Exception, match='has no route on a loss network'):
        solver.getAvgTable()
    for name in ('default', 'exact', 'ms', 'erlangfp', 'asy', 'rec', 'mci'):
        assert solver.supportsModelMethod(name)[0], name
