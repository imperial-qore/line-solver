function ln_warm_start_commit(self)
% LN_WARM_START_COMMIT(SELF) Push a seeded iterate into the layers of SolverLN SELF.
%
% The same laws the tail of post() pushes, from a warm start's solution instead
% of from an iteration: updateLayers, then a refresh of every layer model and a
% reset of its solver. updateRoutingProbabilities is NOT among them, because the
% call frequencies it writes are already right at construction and it reads a
% layer result that does not exist yet; iteration 1 runs it normally. Marks the
% run warm-started, which drops iter_min from converged()'s stopping test.
% Shared by LN_NLP_WARM_START and LN_MOL_WARM_START.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

self.updateLayers(0);
for e = 1:self.nlayers
    switch self.solvers{e}.name
        case {'SolverMVA', 'SolverNC'}
            switch self.lnmethod
                case {'moment3', 'srvn.ph', 'flat.ph'}
                    % a phase-type service law, whose phases a rate-only
                    % refresh would drop
                    self.ensemble{e}.refreshProcesses();
                otherwise
                    self.ensemble{e}.refreshRates();
            end
        otherwise
            self.ensemble{e}.refreshProcesses();
    end
    self.solvers{e}.reset();
end
self.warmstarted = true;
end
