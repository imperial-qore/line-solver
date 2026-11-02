function [ok, reason] = ssa_firingdep_refusal(sn)
% [OK, REASON] = SSA_FIRINGDEP_REFUSAL(SN)
% Whether the NRM engine of SolverSSA can answer a Petri net whose firing
% rates depend on the marking (Transition.setFiringRateDependence).
%
% IT CANNOT, AND SAYS SO BY NAME. The NRM builds one constant-propensity
% reaction per timed mode, so the g(marking) multiplier has no place in it and
% answering with the nominal rate would be a wrong number under the caller's
% own method name. The SERIAL engine does apply it: State.afterGlobalEvent
% scales the mode's firing rate by firingdep{m}(ep_space) on the state it is
% leaving, the same code and the same marking matrix SolverCTMC uses, so the
% refusal is confined to the NRM (as in C++, ssa_check_firingdep).
%
% ONE PREDICATE, FOUR CALLERS: SSA_NRM_GUARDS stores it as g.firingdep, so
% 'default' and 'parallel' do not prefer the NRM on such a net and run the
% serial engine; SSA_NRM_REFUSAL answers with it so model.help does not offer
% ssa.nrm; solver_ssa_analyzer raises with it under an explicit 'nrm', and the
% NRM reaction builder does on the enableChecks=false path.
%
% A FLUID NET IS EXEMPT. Its runner (SPNFLUIDRUN) recomputes every propensity
% at each segment, and the marking is constant within a segment, so it applies
% g(marking) exactly, on the same input-place marking the serial engine reads.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = true;
reason = '';
if sn_has_fluid_places(sn)
    return
end
for ind = 1:sn.nnodes
    if sn.nodetype(ind) ~= NodeType.Transition
        continue
    end
    np = sn.nodeparam{ind};
    if ~isfield(np, 'firingdep') || isempty(np.firingdep)
        continue
    end
    for m = 1:min(np.nmodes, numel(np.firingdep))
        if ~isempty(np.firingdep{m})
            ok = false;
            reason = sprintf(['SolverSSA: transition ''%s'' mode %d uses a marking-dependent ' ...
                'firing rate (setFiringRateDependence), which the NRM does not support: it ' ...
                'builds one constant-propensity reaction per timed mode and never evaluates ' ...
                'the handle. Ask for method=''serial'', which applies it, or use SolverCTMC ' ...
                'or SolverLDES.'], sn.nodenames{ind}, m);
            return
        end
    end
end
end
