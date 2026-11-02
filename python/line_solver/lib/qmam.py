"""
QMAM (Queueing Markov Analytical Methods) solvers.

Provides analytical solutions for specialized queueing systems:
- MAP/MAP/1 continuous-time queues
- MAP/M/c multiserver queues
- MMAP[K]/PH[K]/1 multiclass queues
- PH/PH/1 phase-type queues
- RAP/RAP/1 rational arrival process queues
- MAP/D/c continuous-time queues with deterministic service
- Discrete-time MAP/MAP/1, PH/PH/1, MMAP[K]/PH[K]/1, MMAP[K]/SM[K]/1 and SM[K]/PH[K]/1 queues
- Sylvester equation solvers

Each lib_qmam_* function takes the positional arguments of its Q-MAM MATLAB original (and JAR twin in
jline.lib.qmam) and returns that function's outputs as a tuple, computed by the native ports in
line_solver.lib.thirdparty.qmam. Options are keyword arguments named after the MATLAB ones.
"""

from .thirdparty.qmam import (
    MAPMAP1Options, q_ct_map_map_1, q_ct_map_m_c, q_ct_mmapk_phk_1, q_ct_ph_ph_1, q_rap_rap_1, q_sylvest,
    q_ct_map_d_c, q_dt_map_map_1, q_dt_ph_ph_1, q_dt_mmapk_phk_1, q_dt_mmapk_smk_1, q_dt_smk_phk_1,
)


# ========== MAP/MAP/1 QUEUE ==========

def lib_qmam_ct_map_map_1_steady_state(C0, C1, D0, D1, mode='SylvesCR', max_num_comp=1000, verbose=0):
    """MAP/MAP/1/FCFS queue, as Q_CT_MAP_MAP_1(C0,C1,D0,D1).

    Args:
        C0, C1 (array-like): MAP arrival process (ma x ma)
        D0, D1 (array-like): MAP service process (ms x ms)
        mode (str): 'Sylves'/'Direct' for the T iteration, optionally with the QBD solver ('CR', 'LR')
        max_num_comp (int): Maximum number of queue length components
        verbose (int): Print the accumulated mass every verbose levels

    Returns:
        tuple: (ql, soj_alpha, wait_alpha, Smat), ql[i] = Prob[i customers]; the sojourn and waiting times are
        PH(soj_alpha, Smat) and PH(wait_alpha, Smat)
    """
    res = q_ct_map_map_1(C0, C1, D0, D1, MAPMAP1Options(mode=mode, max_num_comp=max_num_comp, verbose=verbose))
    return res.queue_length, res.soj_alpha, res.wait_alpha, res.S_mat


# ========== MAP/M/c QUEUE ==========

def lib_qmam_ct_map_m_c_steady_state(D0, D1, mu, c, mode='SylvesCR', max_num_comp=1000, verbose=0, mean_q=False):
    """MAP/M/c/FCFS queue, as Q_CT_MAP_M_C(D0,D1,mu,c).

    Args:
        D0, D1 (array-like): MAP arrival process
        mu (float): Service rate of each server
        c (int): Number of servers
        mode, max_num_comp, verbose: as in lib_qmam_ct_map_map_1_steady_state
        mean_q (bool): Also return MATLAB's fourth output meanQ

    Returns:
        tuple: (ql, wait_alpha, Smat); the waiting time is the defective PH(wait_alpha, Smat). With mean_q,
        (ql, wait_alpha, Smat, meanQ) where meanQ = {'L': mean number in system, 'Lq': mean number in queue}
    """
    res = q_ct_map_m_c(D0, D1, mu, c, mode=mode, max_num_comp=max_num_comp, verbose=verbose)
    if mean_q:
        return res.queue_length, res.wait_alpha, res.S_mat, {'L': res.mean_L, 'Lq': res.mean_Lq}
    return res.queue_length, res.wait_alpha, res.S_mat


# ========== MMAP[K]/PH[K]/1 QUEUE ==========

def lib_qmam_ct_mmapk_phk_1_steady_state(D0, D, alpha, S, mode='Sylves', max_num_comp=1000, verbose=0):
    """MMAP[K]/PH[K]/1/FCFS queue, as Q_CT_MMAPK_PHK_1(D0,D,alpha,S).

    Args:
        D0 (array-like): MMAP[K] hidden-transition matrix
        D (list): The K marked matrices D_k
        alpha (list): The K service PH initial row vectors
        S (list): The K service PH sub-generators
        mode (str): 'Sylves' or 'Direct'
        max_num_comp, verbose: as in lib_qmam_ct_map_map_1_steady_state

    Returns:
        tuple: (ql, qlT, soj_alpha, wait_alpha, Smat) with ql the K per-type queue length vectors, qlT the
        overall one, soj_alpha/wait_alpha K+1 alpha vectors (per type, then overall) of PH laws sharing Smat
    """
    res = q_ct_mmapk_phk_1(D0, D, alpha, S, mode=mode, max_num_comp=max_num_comp, verbose=verbose)
    return res.ql_per_type, res.ql_total, res.soj_alpha, res.wait_alpha, res.S_mat


# ========== PH/PH/1 QUEUE ==========

def lib_qmam_ct_ph_ph_1_steady_state(alpha, T, beta, S, max_num_comp=1000, verbose=0):
    """PH/PH/1/FCFS queue, as Q_CT_PH_PH_1(alpha,T,beta,S).

    Args:
        alpha, T (array-like): Inter-arrival PH (1 x ma row vector, ma x ma sub-generator)
        beta, S (array-like): Service PH (1 x ms row vector, ms x ms sub-generator)
        max_num_comp, verbose: as in lib_qmam_ct_map_map_1_steady_state

    Returns:
        tuple: (ql, wait_alpha, wait_T); the waiting time is PH(wait_alpha, wait_T)
    """
    res = q_ct_ph_ph_1(alpha, T, beta, S, max_num_comp=max_num_comp, verbose=verbose)
    return res.queue_length, res.wait_alpha, res.wait_T


# ========== RAP/RAP/1 QUEUE ==========

def lib_qmam_ct_rap_rap_1_steady_state(C0, C1, D0, D1, mode='CR', max_num_comp=50, verbose=0):
    """RAP/RAP/1/FCFS queue, as Q_RAP_RAP_1(C0,C1,D0,D1).

    Args:
        C0, C1 (array-like): Arrival RAP
        D0, D1 (array-like): Service RAP
        mode (str): QBD solver ('CR')
        max_num_comp (int): Maximum number of queue length components (Q-MAM default 50)
        verbose (int): Print the accumulated mass every verbose levels

    Returns:
        ndarray: ql, ql[i] = Prob[i customers]
    """
    return q_rap_rap_1(C0, C1, D0, D1, mode=mode, max_num_comp=max_num_comp, verbose=verbose)


# ========== MAP/D/c QUEUE ==========

def lib_qmam_ct_map_d_c_steady_state(D0, D1, s, c, max_num_comp=1000, verbose=0, opt_nsf_ght=None, num_steps=1):
    """MAP/D/c/FCFS queue, as Q_CT_MAP_D_C(D0,D1,s,c).

    Args:
        D0, D1 (array-like): MAP arrival process
        s (float): Deterministic service time
        c (int): Number of servers
        max_num_comp, verbose: as in lib_qmam_ct_map_map_1_steady_state
        opt_nsf_ght (dict): Keyword options of NSF_GHT
        num_steps (int): Points per interval [(k-1)*s, k*s) at which the waiting time cdf is evaluated

    Returns:
        tuple: (ql, wt), ql[i] = Prob[i customers in the queue], wt[i] = Prob[waiting time <= i*s/num_steps]
    """
    res = q_ct_map_d_c(D0, D1, s, c, max_num_comp=max_num_comp, verbose=verbose, opt_nsf_ght=opt_nsf_ght,
                       num_steps=num_steps)
    return res.queue_length, res.wait


# ========== DISCRETE-TIME QUEUES ==========

def lib_qmam_dt_map_map_1_steady_state(C0, C1, D0, D1, mode='CR', max_num_comp=1000, verbose=0, **opts):
    """Discrete-time MAP/MAP/1/FCFS queue, as Q_DT_MAP_MAP_1(C0,C1,D0,D1).

    Args:
        C0, C1 (array-like): Discrete-time MAP arrival process
        D0, D1 (array-like): Discrete-time MAP service process
        mode (str): QBD solver, 'CR', 'FI', 'IS', 'LR' or 'NI'
        max_num_comp, verbose: as in lib_qmam_ct_map_map_1_steady_state
        **opts: opt_qbd_cr, opt_qbd_fi, ... keyword options of the QBD solver

    Returns:
        tuple: (ql, wait, soj), pmfs of the number in system and of the waiting and sojourn times in slots
    """
    res = q_dt_map_map_1(C0, C1, D0, D1, mode=mode, max_num_comp=max_num_comp, verbose=verbose, **opts)
    return res.queue_length, res.wait, res.soj


def lib_qmam_dt_ph_ph_1_steady_state(alpha, T, beta, S, max_num_comp=1000, verbose=0):
    """Discrete-time PH/PH/1/FCFS queue, as Q_DT_PH_PH_1(alpha,T,beta,S).

    Returns:
        tuple: (ql, wait, soj), as lib_qmam_dt_map_map_1_steady_state
    """
    res = q_dt_ph_ph_1(alpha, T, beta, S, max_num_comp=max_num_comp, verbose=verbose)
    return res.queue_length, res.wait, res.soj


def lib_qmam_dt_mmapk_phk_1_steady_state(D0, D, alpha, S, mode='CR', max_num_comp=1000, verbose=0, **opts):
    """Discrete-time MMAP[K]/PH[K]/1/FCFS queue, as Q_DT_MMAPK_PHK_1(D0,D,alpha,S).

    Returns:
        tuple: (ql, qlT, wait, waitT, soj, sojT), per-type lists and overall pmfs
    """
    res = q_dt_mmapk_phk_1(D0, D, alpha, S, mode=mode, max_num_comp=max_num_comp, verbose=verbose, **opts)
    return res.queue_length, res.queue_length_total, res.wait, res.wait_total, res.soj, res.soj_total


def lib_qmam_dt_mmapk_smk_1_steady_state(D0, D, C, mode='CR', max_num_comp=1000, verbose=0, **opts):
    """Discrete-time MMAP[K]/SM[K]/1/FCFS queue, as Q_DT_MMAPK_SMK_1(D0,D,C).

    Returns:
        tuple: (wait, waitT, soj, sojT), per-type lists and overall pmfs
    """
    res = q_dt_mmapk_smk_1(D0, D, C, mode=mode, max_num_comp=max_num_comp, verbose=verbose, **opts)
    return res.wait, res.wait_total, res.soj, res.soj_total


def lib_qmam_dt_smk_phk_1_steady_state(D, alpha, S, mode='CR', max_num_comp=1000, verbose=0, opt_gim1_r=None):
    """Discrete-time SM[K]/PH[K]/1/FCFS queue, as Q_DT_SMK_PHK_1(D,alpha,S).

    As in the reference, GIM1_R takes its algorithm from opt_gim1_r[0] (e.g. ['CR']), which is therefore required.

    Returns:
        tuple: (ql, qlT, wait, waitT, soj, sojT), per-type lists and overall pmfs
    """
    res = q_dt_smk_phk_1(D, alpha, S, mode=mode, max_num_comp=max_num_comp, verbose=verbose, opt_gim1_r=opt_gim1_r)
    return res.queue_length, res.queue_length_total, res.wait, res.wait_total, res.soj, res.soj_total


# ========== SYLVESTER SOLVER ==========

def lib_qmam_sylvester_solve(U, T, B):
    """Solve X*kron(A,I) + B*X = -I, as Q_Sylvest(U,T,B).

    Args:
        U (array-like): Unitary factor of the complex Schur form kron(A,I) = U*T*U'
        T (array-like): Upper-triangular factor of that Schur form
        B (array-like): Square matrix B

    Returns:
        ndarray: Real solution X
    """
    return q_sylvest(U, T, B)
