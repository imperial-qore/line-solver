function [ok, reason] = ssa_fluid_refusal(sn, method)
% [OK, REASON] = SSA_FLUID_REFUSAL(SN, METHOD)
% Whether SolverSSA can simulate this Fluid Stochastic Petri Net under METHOD.
%
% A FLUID NET RUNS ON THE NRM PETRI RUNNER ONLY. Its levels move continuously
% between firings, so the simulator is a piecewise-deterministic Markov process:
% the runner keeps one clock per timed mode over the marking, and the levels,
% their guard crossings and their bound hits ride beside those clocks as
% scheduled non-firing events (SOLVER_SSA_NRM_SPN). The serial engine walks the
% State arms of the queueing stations and has no level to move, so 'serial' is
% refused by name and 'default'/'parallel' run the NRM. A net the NRM's reaction
% builder cannot read (a non-exponential firing) has no engine left, and is
% refused with the reason the builder would give. A marking-dependent firing or
% flow rate is read by the runner, segment by segment.
%
% Parameters:
%   sn     - NetworkStruct
%   method - options.method
%
% Returns:
%   ok     - true when the net holds no fluid, or holds fluid and METHOD can run it
%   reason - the refusal, empty when OK
%
% See also SN_FLUID_REFUSAL, SSA_FIRINGDEP_REFUSAL, SSA_NRM_GUARDS.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = true;
reason = '';
if ~sn_has_fluid_places(sn)
    return
end
[ok, reason] = sn_fluid_refusal(sn);
if ~ok
    reason = ['SolverSSA: ', reason];
    return
end
if any(strcmp(method, {'serial', 'ssa'}))
    ok = false;
    reason = ['SolverSSA: the model is a fluid stochastic Petri net (Place.setFluid), whose levels only ' ...
        'the NRM Petri runner moves. Use options.method=''nrm'' or ''default''.'];
    return
end
if any(sn.nodetype ~= NodeType.Place & sn.nodetype ~= NodeType.Transition & ...
        sn.nodetype ~= NodeType.Source & sn.nodetype ~= NodeType.Sink)
    ok = false;
    reason = ['SolverSSA: a fluid stochastic Petri net may hold only Place, Transition, Source and Sink ' ...
        'nodes; the NRM Petri runner has no hand-off between a level and a queueing station.'];
    return
end
g = ssa_nrm_guards(sn);
if ~g.spn
    ok = false;
    reason = ['SolverSSA: the fluid net has a non-exponential firing or Source arrival, or an infinite ' ...
        'marking, which the NRM Petri runner (the only engine that moves fluid levels) has no form for.'];
end
end
