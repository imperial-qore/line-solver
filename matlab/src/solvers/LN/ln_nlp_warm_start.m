function obj = ln_nlp_warm_start(self)
% OBJ = LN_NLP_WARM_START(SELF)
%
% options.config.warmstart='nlp': seed the layered fixed point of SolverLN SELF
% with the QD-AMVA program's solution (LN_NLP_PROGRAM).
%
% This is not a method but a STARTING POINT. The layers, the layer solvers and
% the iteration are the layered method's own; only the state they begin from
% changes, from the model's bare host demands to the program's answer. The
% iteration then converges to ITS fixed point, not the program's, so the answer
% is the layered one and only the path to it is short. converged() drops
% iter_min for a run seeded this way: that floor keeps a cold iterate from
% reading an early plateau as convergence, and a warm one starts past it.
%
% OBJ is the program's objective at its solution, for the caller to log. A model
% the program cannot express raises LINE:unsupported:NlpExport, by name, rather
% than falling back to a cold start reported as warm. Twin of python
% ln_nlp_warm_start.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[P, ~, ~, x] = ln_nlp_program(self);
seedTimes(self, P, x);
seedThinkTimes(self, P, x);
ln_warm_start_commit(self);
obj = P.objective(x);
end

function v = blk(P, x, name)
v = x(P.OFFSET.(name) + (1:P.BLOCKS{strcmp(P.BLOCKS(:, 1), name), 2}));
end

function seedTimes(self, P, x)
% An activity's SERVICE time is its whole execution, host residence plus the
% calls it dispatches; its RESIDENCE is the host part alone per invocation of
% the entry, so it carries the visits.
lqn = self.lqn;
Xe = blk(P, x, 'Xe'); Xa = blk(P, x, 'Xa');
W = blk(P, x, 'W'); S = blk(P, x, 'S'); R = blk(P, x, 'R');
for a = 1:P.NA
    idx = lqn.ashift + a;
    st = W(a);
    for c = P.CALLS_OF_ACT{a}
        st = st + P.CALL_MEAN(c) * R(c);
    end
    self.servt(idx) = st;
    self.residt(idx) = P.ACT_VISITS(a) * W(a);
    self.tput(idx) = Xa(a);
    h = P.TASK_HOST(P.ACT_TASK(a));
    busy = P.ACT_DEMAND(a) * Xa(a);
    if P.HOST_DELAY(h)
        self.util(idx) = busy;
    else
        self.util(idx) = busy / P.HOST_MAXMULT(h);
    end
end
for e = 1:P.NE
    idx = lqn.eshift + e;
    self.servt(idx) = S(e);
    self.residt(idx) = S(e);
    self.tput(idx) = Xe(e);
end
for t = 1:P.NT
    self.tput(lqn.tshift + t) = sum(Xe(P.ENTRIES_OF_TASK{t}));
end
for c = 1:P.NC
    self.callservt(c) = R(c);
    self.callresidt(c) = P.CALL_MEAN(c) * R(c);
end
for i = 1:lqn.nidx
    if self.servt(i) > 0
        self.servtproc{i} = Exp.fitMean(self.servt(i));
    end
end
for c = 1:lqn.ncalls
    if self.callservt(c) > 0
        self.callservtproc{c} = Exp.fitMean(self.callservt(c));
    end
end
end

function seedThinkTimes(self, P, x)
% The surrogate client delays, which a starting point is MADE of: updateThinkTimes
% has no layer result to read them from yet. The law is its own, idle threads
% over throughput less the declared think time, at the program's busy threads:
% BC(c) = X(c)*SA(e) is call c's hold on its callee, BR(r) the threads reference
% task r holds.
lqn = self.lqn;
BC = blk(P, x, 'BC'); BR = blk(P, x, 'BR');
for t = 1:P.NT
    idx = lqn.tshift + t;
    X = self.tput(idx);
    if X <= GlobalConstants.Zero
        continue
    end
    ri = find(P.REF_TASKS == t, 1);
    if ~isempty(ri)
        busy = BR(ri);
    else
        busy = sum(BC(P.CALLS_INTO_TASK{t}));
    end
    z = P.TASK_THINK(t);
    mult = P.TASK_MULT(t);
    % the POPULATION IS THE LAYER'S, not the task's multiplicity: an infinite
    % server holds as many threads as can reach it
    njobs = max(self.njobs(idx, :));
    if lqn.sched(idx) == SchedStrategy.INF || isinf(mult)
        val = (njobs - busy) / X - z;
    else
        val = njobs * abs(1.0 - busy / mult) / X - z;
    end
    self.thinkt(idx) = max(GlobalConstants.Zero, max(0.0, val) + lqn_setup_charge(self, lqn, idx));
    if self.thinkt(idx) + z > 0
        self.thinktproc{idx} = Exp.fitMean(self.thinkt(idx) + z);
    end
end
end
