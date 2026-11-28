"""
afterEvent handler for stateful Fork nodes (FJ-augmented structs only).

Port of matlab/src/lang/+State/afterEventFork.m.
"""

import numpy as np
from ...constants import EventType


def after_event_fork(sn, ind, event, job_class, space_buf, space_srv, space_var,
                     is_simulation=False):
    """
    Handle afterEvent logic for stateful Fork nodes (FJ-augmented structs
    only, see ModelAdapter.fjtag). The fork state is a per-class count of
    parent jobs momentarily held before the fork firing. Arrivals are
    buffered here; the atomic multi-branch emission is not a DEP event but
    a fork firing synchronization (sn.fjsync) handled by after_fj_event.

    Returns (outspace, outrate, outprob).
    """
    space_srv = np.atleast_2d(np.array(space_srv, dtype=float))
    space_var = np.atleast_2d(np.array(space_var, dtype=float)) if np.size(space_var) else \
        np.zeros((space_srv.shape[0], 0))

    outspace = np.zeros((0, 0))
    outrate = np.zeros((0, 0))
    outprob = np.ones((1, 1))

    if event == EventType.ARV:
        srv = space_srv.copy()
        # An OPEN chain's fork-join section is truncated at its tag pool: a
        # parent arriving while that many already wait for a tag is not held
        # (the CTMC cutoff, ModelAdapter.fjtag).
        if not np.isfinite(float(np.asarray(sn.njobs).ravel()[job_class])):
            T = _tag_pool(sn, job_class)
            if T is not None:
                keep = srv[:, job_class] < T
                if not np.any(keep):
                    return outspace, outrate, outprob
                srv = srv[keep]
                space_var = space_var[keep] if space_var.shape[0] == keep.size else space_var
        srv[:, job_class] = srv[:, job_class] + 1
        outspace = np.hstack([srv, space_var]) if space_var.shape[1] > 0 else srv
        # passive action, rate is unspecified
        outrate = -1.0 * np.ones((outspace.shape[0], 1))
        outprob = np.ones((outspace.shape[0], 1))
    elif event == EventType.DEP:
        # departures from a Fork are never generated as regular syncs
        # (see refreshSync); they occur only through sn.fjsync firings
        pass

    if is_simulation and outspace.shape[0] > 1:
        tot_rate = np.sum(outrate)
        cum_rate = np.cumsum(outrate) / tot_rate
        firing_ctr = int(np.sum(np.random.rand() > cum_rate.ravel()))
        firing_ctr = min(firing_ctr, outspace.shape[0] - 1)
        outspace = outspace[firing_ctr:firing_ctr + 1, :]
        outrate = np.array([[tot_rate]])
        outprob = outprob[firing_ctr:firing_ctr + 1, :]

    return outspace, outrate, outprob


def _tag_pool(sn, job_class):
    """Tag-pool size of class ``job_class`` at the Fork that holds it, or None."""
    param = getattr(sn, 'nodeparam', None) or {}
    for p in (param.values() if isinstance(param, dict) else []):
        fj = p.get('fj') if isinstance(p, dict) else None
        if fj is None or 'auxmatrix' not in fj:
            continue
        aux = fj['auxmatrix']
        if job_class < len(aux) and aux[job_class] is not None and 'classes' in fj \
                and job_class in fj['classes']:
            return int(np.asarray(aux[job_class]).shape[1])
    return None
