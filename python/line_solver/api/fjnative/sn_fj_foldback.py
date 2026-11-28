"""
Fold auxiliary-class metrics back into original classes (native fork-join).

Port of matlab/src/api/fj/sn_fj_foldback.m.
"""

import numpy as np


def sn_fj_foldback(QN, UN, RN, TN, CN, XN, fjclassmap, Korig):
    """
    Fold the auxiliary-class columns of the average metrics computed on an
    FJ tag-augmented struct (ModelAdapter.fjtag) back into the original
    classes: queue lengths, utilizations and throughputs of the sibling
    classes are exact aggregates of the original class they were forked
    from; response times are recomputed by Little's law after folding.

    QN,UN,RN,TN are (nstations x Kaug); CN,XN are (1 x Kaug); the outputs
    retain only the first Korig columns.
    """
    QN = np.array(QN, dtype=float, copy=True)
    UN = np.array(UN, dtype=float, copy=True)
    RN = np.array(RN, dtype=float, copy=True)
    TN = np.array(TN, dtype=float, copy=True)
    CN = np.atleast_2d(np.array(CN, dtype=float, copy=True))
    XN = np.atleast_2d(np.array(XN, dtype=float, copy=True))

    fjclassmap = np.asarray(fjclassmap).ravel()
    Kaug = len(fjclassmap)
    # (station, class) cells that absorbed a sibling column: only there is the
    # solver's own response time no longer the class's, and Little's law over
    # the folded QN/TN is recomputed. Elsewhere the solver's value stands, which
    # matters where it is NOT QN/TN: a station holding servers for synchronous
    # calls counts the call in QN while the job is at the callee and excludes
    # that time from RN.
    folded = np.zeros(QN.shape, dtype=bool)
    for a in range(Kaug):
        r = int(fjclassmap[a])
        # fjclassmap stores the 0-based original class of each auxiliary
        # class, or -1 for original classes (python 0-based convention;
        # MATLAB uses 0 as the "original" sentinel over 1-based indices).
        if r >= 0:
            folded[:, r] |= (QN[:, a] != 0) | (TN[:, a] != 0)
            QN[:, r] = QN[:, r] + QN[:, a]
            UN[:, r] = UN[:, r] + UN[:, a]
            TN[:, r] = TN[:, r] + TN[:, a]

    QN = QN[:, :Korig]
    UN = UN[:, :Korig]
    TN = TN[:, :Korig]
    RNin = RN
    RN = np.zeros_like(QN)
    for r in range(Korig):
        for ist in range(QN.shape[0]):
            if not folded[ist, r] and ist < RNin.shape[0] and r < RNin.shape[1]:
                RN[ist, r] = RNin[ist, r]
            elif TN[ist, r] > 0:
                RN[ist, r] = QN[ist, r] / TN[ist, r]

    # system metrics are measured on the original class columns only
    CN = CN[:, :Korig]
    XN = XN[:, :Korig]

    return QN, UN, RN, TN, CN, XN
