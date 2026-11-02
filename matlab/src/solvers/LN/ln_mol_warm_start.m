function resid = ln_mol_warm_start(self)
% RESID = LN_MOL_WARM_START(SELF)
%
% options.config.warmstart='mol': seed the layered fixed point of SolverLN SELF
% with the Method of Layers' solution (LQN_MOL), the second starting point
% beside warmstart='nlp'. Both price a station by QD-AMVA, the program by
% rooting its stationarity conditions in one shot and LQN_MOL by sweeping
% software then hardware submodels until the state settles.
%
% LQN_MOL carries the vectors the iterate is made of under the same names
% (servt, residt, callservt), so they are copied; the surrogate delays are
% rebuilt with SolverLN's own law from LQN_MOL's busy-thread counts, since its
% own thinkt is the Z of a submodel, a different convention. Its scope is
% narrower than the program's: activity graphs, second phases, asynchronous and
% forwarding calls, caches, setup times, replication, admission constraints and
% open arrivals are refused by LQN_MOL, by name.
%
% The seed is built to ITS OWN tolerance, read from options.config:
% mol_iter_max (200), mol_iter_tol (1e-6), mol_relax_factor (0.5). SolverLN's
% iter_tol is a stopping rule for a different iteration and would hand over a
% state still two digits out. RESID is LQN_MOL's final residual. Twin of python
% ln_mol_warm_start.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

mopt = struct('iter_max', 200, 'iter_tol', 1e-6, 'relax_factor', 0.5);
c = struct();
if isstruct(self.options) && isfield(self.options, 'config') && isstruct(self.options.config)
    c = self.options.config;
end
if isfield(c, 'mol_iter_max') && ~isempty(c.mol_iter_max)
    mopt.iter_max = floor(double(c.mol_iter_max));
end
if isfield(c, 'mol_iter_tol') && ~isempty(c.mol_iter_tol)
    mopt.iter_tol = double(c.mol_iter_tol);
end
if isfield(c, 'mol_relax_factor') && ~isempty(c.mol_relax_factor)
    mopt.relax_factor = double(c.mol_relax_factor);
end

lqn = self.lqn;
[QN, UN, ~, TN, info] = lqn_mol(lqn, mopt);

% ENTRY-ONLY IS WHAT MAKES THIS A COPY: each entry binds one activity executed
% once per invocation, so the activity's service, residence and utilization are
% the entry's own
for eidx = lqn.eshift + (1:lqn.nentries)
    aidx = lqn.actsof{eidx}(1);
    x = TN(eidx);
    self.servt(eidx) = info.servt(eidx);
    self.residt(eidx) = info.servt(eidx);
    self.tput(eidx) = x;
    self.servt(aidx) = info.servt(eidx);
    self.residt(aidx) = info.residt(eidx);
    self.tput(aidx) = x;
    self.util(aidx) = UN(eidx);
end
for tidx = lqn.tshift + (1:lqn.ntasks)
    self.tput(tidx) = TN(tidx);
end
for cidx = 1:lqn.ncalls
    y = full(lqn.callproc_mean(cidx));
    if isnan(y)
        y = 0;
    end
    self.callservt(cidx) = info.callservt(cidx);
    self.callresidt(cidx) = y * info.callservt(cidx);
end
for i = 1:lqn.nidx
    if self.servt(i) > 0
        self.servtproc{i} = Exp.fitMean(self.servt(i));
    end
end
for cidx = 1:lqn.ncalls
    if self.callservt(cidx) > 0
        self.callservtproc{cidx} = Exp.fitMean(self.callservt(cidx));
    end
end

% the surrogate delays, SolverLN's law at LQN_MOL's busy threads: QN at a task
% is sum_e X(e)*S(e), the threads its entries hold
for tidx = lqn.tshift + (1:lqn.ntasks)
    x = TN(tidx);
    if x <= GlobalConstants.Zero
        continue
    end
    busy = QN(tidx);
    z = lqn_ref_thinktime(lqn, tidx);
    if ~isfinite(z) || z < 0
        z = 0;
    end
    mult = full(lqn.mult(tidx));
    if mult == 0
        mult = 1;
    end
    njobs = max(self.njobs(tidx, :));
    if lqn.sched(tidx) == SchedStrategy.INF || ~isfinite(mult)
        val = (njobs - busy) / x - z;
    else
        val = njobs * abs(1.0 - busy / max(1.0, mult)) / x - z;
    end
    self.thinkt(tidx) = max(GlobalConstants.Zero, max(0.0, val) + lqn_setup_charge(self, lqn, tidx));
    if self.thinkt(tidx) + z > 0
        self.thinktproc{tidx} = Exp.fitMean(self.thinkt(tidx) + z);
    end
end

ln_warm_start_commit(self);
resid = info.resid;
end
