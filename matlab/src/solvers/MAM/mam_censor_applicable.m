function [tf, reason, statesMax] = mam_censor_applicable(sn, options)
% [TF, REASON, STATESMAX] = MAM_CENSOR_APPLICABLE(SN, OPTIONS)
%
% Screen for the 'censor' method of SolverMAM before its chain is built: TF is
% false, and REASON says why, when the worst-case CTMC state space of SN is
% above options.config.censor_states_max (default 10000). STATESMAX is that
% cap, which SOLVER_MAM_CENSOR applies again to the chain it generates.
%
% The method solves SolverCTMC's chain with dense level blocks, so its cost is
% bounded by the size of the chain. The screen prices the chain with
% CTMC_STATE_SPACE_LOGSIZE, the estimate SolverCTMC.isStateSpaceTractable uses,
% after SN_NONMARKOV_TOPH as there, and at the cutoff the analyzer installs
% (6000^(1/(M*K)) for an open model with no finite cutoff). The estimate is
% never below the generated chain, so a model the screen passes is never
% refused by the analyzer's own check for size; a model it refuses may still
% have a smaller chain, which a caller naming the method gets to try.
%
% Twins: JAR Solver_mam_censor.applicable, python censor_applicable.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

statesMax = 10000;
if isfield(options, 'config') && isfield(options.config, 'censor_states_max') ...
        && ~isempty(options.config.censor_states_max)
    statesMax = options.config.censor_states_max;
end
tf = true;
reason = '';
if any(isinf(sn.njobs)) && isinf(options.cutoff)
    options.cutoff = ceil(6000^(1/(sn.nstations*sn.nclasses)));
end
try
    snp = sn_nonmarkov_toph(sn, options);
    logN = ctmc_state_space_logsize(snp, options);
catch
    % An estimator failure is not a refusal: the analyzer runs its own check
    % on the chain it generates and reports the real error.
    return
end
% a state count is an integer: half a state of slack keeps round-off in the
% log-size from refusing a chain of exactly statesMax states
if logN > log(statesMax + 0.5)
    tf = false;
    reason = sprintf(['The censor method solves chains of at most ' ...
        'options.config.censor_states_max = %d states, and the worst-case state space ' ...
        'of this model is about %.3g states. Raise the cap, lower options.cutoff, or use ' ...
        'SolverCTMC.'], statesMax, exp(logN));
end
end
