function pollingRequirePH(pinfo)
% POLLINGREQUIREPH(PINFO) - Refuse a polling station whose switchover legs are
% not all phase-type.
%
% Called by the state-space walkers (State.afterEventStation, solver_ssa_nrm)
% before they read swD0/swD1. State.pollingInfo sizes a non-Markovian leg (Det,
% Uniform, Gamma, ...) as one placeholder phase so that the model stays
% buildable for the solvers that read the law itself, and records it in
% pinfo.nonPH; it has no matrices for a generator or a jump chain to walk.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isempty(pinfo) && isfield(pinfo,'nonPH') && any(pinfo.nonPH)
    line_error('LINE:unsupported:NonExponential', mfilename, 'Polling switchover distributions must be phase-type or Markovian.');
end
if ~isempty(pinfo) && isfield(pinfo,'tNonPH') && any(pinfo.tNonPH)
    line_error('LINE:unsupported:NonExponential', mfilename, ['Polling visit timers must be phase-type or Markovian in a state-space solver; ' ...
        'approximate a deterministic timer by an Erlang (e.g. Erlang.fitMeanAndOrder(T, 10)), or use LDES.']);
end
end
