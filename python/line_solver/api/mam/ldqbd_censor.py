"""
Stationary distribution of connected LDQBDs by successive censoring.

Native Python port of matlab/src/api/mam/ldqbd_censor.m, implementing the
successive censoring algorithm of Baer, Al Hanbali, Boucherie and van
Ommeren, "A successive censoring algorithm for a system of connected
LDQBD-processes", Annals of Operations Research 310:389-410, 2022.

The state space of a finite CTMC is split into S sets, each a level-dependent
QBD on its own; set s has levels 1..L_s and level l of set s has
``phases[s][l]`` phases. States are ordered by (set, level, phase). Transitions
between sets are arbitrary. Sets 1..S-1 are censored out in turn,

    Q^{k+1}_{ij} = Q^k_{ij} + Q^k_{ik} (-Q^k_{kk})^{-1} Q^k_{kj},   i, j > k,

the remaining LDQBD is solved by level reduction, and the vector is expanded
back with pi_k = (sum_{i>k} pi_i Q^k_{ik}) (-Q^k_{kk})^{-1}. Each transient
LDQBD is factored once by block-tridiagonal LU; the inverse is never formed.

The method applies when every censored diagonal block Q^k_{kk} stays block
tridiagonal by level; otherwise LINE:unsupported:Structure is raised (a
different order of the sets may succeed, Remark 2 of the paper).
"""

from dataclasses import dataclass
from typing import List, Optional, Sequence

import numpy as np
import scipy.sparse as sp

from line_solver.api.io.errors import (LineInputError, LineNumericalError,
                                       LineUnsupportedError)


@dataclass
class LdqbdCensorResult:
    """Result of ldqbd_censor.

    Attributes:
        pi: Stationary distribution, a 1-D array in the ordering of Q.
        pi_cells: pi_cells[s][l] is the stationary vector of level l of set s.
    """
    pi: np.ndarray
    pi_cells: List[List[np.ndarray]]


class _Factor:
    """Block-tridiagonal LU of M = -Q_kk: S on the diagonal, G below, U above.

    M is sparse and only its level blocks are made dense, as MATLAB's
    full(M(ix,ix)): densifying the whole of M costs n^2 where the blocks cost
    sum_l p_l^2.
    """

    def __init__(self, M, P: Sequence[int], k: int, last_singular: bool):
        M = sp.csr_matrix(M)
        L = len(P)
        off = np.concatenate(([0], np.cumsum(P)))
        self.ix = [np.arange(off[l], off[l + 1]) for l in range(L)]
        self.S: List[np.ndarray] = [None] * L
        self.G: List[Optional[np.ndarray]] = [None] * L
        self.U: List[Optional[np.ndarray]] = [None] * L
        for l in range(L):
            D = M[off[l]:off[l + 1], off[l]:off[l + 1]].toarray()
            if l > 0:
                W = M[off[l]:off[l + 1], off[l - 1]:off[l]].toarray()
                self.G[l] = np.linalg.solve(self.S[l - 1].T, W.T).T
                D = D - self.G[l] @ self.U[l - 1]
            if l < L - 1:
                self.U[l] = M[off[l]:off[l + 1], off[l + 1]:off[l + 2]].toarray()
            self.S[l] = D
            if (l < L - 1 or not last_singular) and _rcond(D) < np.finfo(float).eps:
                raise LineNumericalError(
                    'ldqbd_censor: the Schur complement of level %d of set %d is singular; '
                    'the chain may be reducible.' % (l + 1, k + 1),
                    error_id='LINE:numerical:Singular')

    def colsolve(self, Y: np.ndarray) -> np.ndarray:
        """X = M^{-1} Y."""
        L = len(self.ix)
        X = np.zeros_like(Y)
        Z = [None] * L
        Z[0] = Y[self.ix[0], :]
        for l in range(1, L):
            Z[l] = Y[self.ix[l], :] - self.G[l] @ Z[l - 1]
        X[self.ix[L - 1], :] = np.linalg.solve(self.S[L - 1], Z[L - 1])
        for l in range(L - 2, -1, -1):
            X[self.ix[l], :] = np.linalg.solve(self.S[l], Z[l] - self.U[l] @ X[self.ix[l + 1], :])
        return X

    def rowsolve(self, y: np.ndarray) -> np.ndarray:
        """x = y M^{-1}."""
        L = len(self.ix)
        x = np.zeros_like(y)
        w = [None] * L
        w[0] = np.linalg.solve(self.S[0].T, y[self.ix[0]])
        for l in range(1, L):
            w[l] = np.linalg.solve(self.S[l].T, y[self.ix[l]] - w[l - 1] @ self.U[l - 1])
        x[self.ix[L - 1]] = w[L - 1]
        for l in range(L - 2, -1, -1):
            x[self.ix[l]] = w[l] - x[self.ix[l + 1]] @ self.G[l + 1]
        return x


def _rcond(A: np.ndarray) -> float:
    if A.size == 0:
        return 1.0
    try:
        return 1.0 / np.linalg.cond(A, 1)
    except np.linalg.LinAlgError:
        return 0.0


def _check(Qkk, P: Sequence[int], k: int) -> None:
    """Raise if Qkk is not block tridiagonal by level."""
    lev = np.repeat(np.arange(1, len(P) + 1), P)
    C = sp.coo_matrix(Qkk)
    mask = C.data != 0
    r, c = C.row[mask], C.col[mask]
    bad = np.nonzero(np.abs(lev[r] - lev[c]) > 1)[0]
    if bad.size > 0:
        b = bad[0]
        raise LineUnsupportedError(
            'ldqbd_censor: set %d is not block tridiagonal by level after censoring out the sets '
            'before it (transition from level %d to level %d); successive censoring does not '
            'apply in this set order.' % (k + 1, lev[r[b]], lev[c[b]]),
            error_id='LINE:unsupported:Structure')


def ldqbd_censor(Q, phases: Sequence[Sequence[int]], tol: float = 1e-10) -> LdqbdCensorResult:
    """Stationary distribution of a chain of connected LDQBDs by successive censoring.

    Args:
        Q: Infinitesimal generator (dense array or scipy sparse matrix),
            ordered by (set, level, phase).
        phases: phases[s][l] is the number of phases of level l of set s.
        tol: Relative tolerance on the generator row sums.

    Returns:
        LdqbdCensorResult with the stationary vector and its per-level split.

    Raises:
        LineInputError: malformed Q or phases.
        LineUnsupportedError: LINE:unsupported:Structure if a censored set is
            not block tridiagonal by level in this set order.
        LineNumericalError: LINE:numerical:Singular on a singular block.
    """
    if phases is None or len(phases) == 0:
        raise LineInputError('ldqbd_censor: phases must give one vector of phase counts per set.',
                             error_id='LINE:input:Argument')
    ph: List[List[int]] = []
    for s, P in enumerate(phases):
        P = list(np.atleast_1d(np.asarray(P)).ravel())
        if len(P) == 0 or any(p < 1 or p != int(p) for p in P):
            raise LineInputError('ldqbd_censor: phases[%d] must be a non-empty vector of positive '
                                 'integers.' % s, error_id='LINE:input:Argument')
        ph.append([int(p) for p in P])
    S = len(ph)
    nset = [sum(P) for P in ph]
    n = sum(nset)
    Q = sp.csr_matrix(Q, dtype=float)
    if Q.shape[0] != Q.shape[1]:
        raise LineInputError('ldqbd_censor: Q must be square.', error_id='LINE:input:Argument')
    if Q.shape[0] != n:
        raise LineInputError('ldqbd_censor: Q has order %d but the phase counts add up to %d.'
                             % (Q.shape[0], n), error_id='LINE:input:Argument')
    scale = max(1.0, float(np.max(np.abs(Q.diagonal()))) if n > 0 else 1.0)
    if float(np.max(np.abs(np.asarray(Q.sum(axis=1)).ravel()))) > tol * scale:
        raise LineInputError('ldqbd_censor: the rows of Q must sum to zero.',
                             error_id='LINE:input:Argument')
    off = (Q - sp.diags(Q.diagonal())).tocsr()
    if off.data.size > 0 and np.any(off.data < 0):
        raise LineInputError('ldqbd_censor: the off-diagonal entries of Q must be nonnegative.',
                             error_id='LINE:input:Argument')

    # successive censoring of sets 1..S-1
    facs: List[Optional[_Factor]] = [None] * S
    QBk: List = [None] * S
    Qr = Q.tolil()
    for k in range(S - 1):
        nk = nset[k]
        Qr = Qr.tocsr()
        Qkk = Qr[:nk, :nk]
        _check(Qkk, ph[k], k)
        facs[k] = _Factor(-Qkk, ph[k], k, False)
        QkB = Qr[:nk, nk:]
        QBk[k] = Qr[nk:, :nk].tocsr()
        Qn = Qr[nk:, nk:].tolil()
        cols = np.nonzero(np.asarray((QkB != 0).sum(axis=0)).ravel())[0]
        rows = np.nonzero(np.asarray((QBk[k] != 0).sum(axis=1)).ravel())[0]
        if cols.size > 0 and rows.size > 0:
            X = facs[k].colsolve(QkB[:, cols].toarray())
            upd = QBk[k][rows, :] @ X
            blk = Qn[np.ix_(rows, cols)].toarray() + upd
            Qn[np.ix_(rows, cols)] = blk
        Qr = Qn

    # intermediate step: level reduction on the last LDQBD
    Qr = Qr.tocsr()
    _check(Qr, ph[S - 1], S - 1)
    f = _Factor(-Qr, ph[S - 1], S - 1, True)
    L = len(ph[S - 1])
    A = f.S[L - 1].copy()
    A[:, 0] = 1.0
    e1 = np.zeros(ph[S - 1][L - 1])
    e1[0] = 1.0
    x = np.zeros(nset[S - 1])
    x[f.ix[L - 1]] = np.linalg.solve(A.T, e1)
    for l in range(L - 2, -1, -1):
        x[f.ix[l]] = -x[f.ix[l + 1]] @ f.G[l + 1]

    # expansion back through sets S-1..1
    pB = x
    for k in range(S - 2, -1, -1):
        y = np.asarray(QBk[k].T @ pB).ravel()
        pB = np.concatenate((facs[k].rowsolve(y), pB))
    pi = pB / pB.sum()

    pi_cells: List[List[np.ndarray]] = []
    pos = 0
    for P in ph:
        cells = []
        for p in P:
            cells.append(pi[pos:pos + p].copy())
            pos += p
        pi_cells.append(cells)
    return LdqbdCensorResult(pi=pi, pi_cells=pi_cells)


__all__ = ['ldqbd_censor', 'LdqbdCensorResult']
