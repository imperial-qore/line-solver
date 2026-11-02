function [ok, reason] = sn_fluid_refusal(sn)
% [OK, REASON] = SN_FLUID_REFUSAL(SN)
%
% The structural rules of a Fluid Stochastic Petri Net, shared by every solver
% that declares FluidPlace. A fluid place holds a level, not tokens, so a token
% arc on it, an initial token marking or a Source routed into it is refused; a
% fluid arc must name a fluid place; an immediate mode carries no flow, since it
% runs for zero time; and only an exponential clock can be re-timed by a level.
%
% Parameters:
%   sn - NetworkStruct
%
% Returns:
%   ok     - true when no rule is broken (always true for a net with no fluid)
%   reason - the refusal, empty when OK
%
% See also SN_HAS_FLUID_PLACES, FLUID_PETRI_APPLICABLE.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
reason = '';
fluid = false(1, sn.nnodes);
for ind = find(sn.nodetype == NodeType.Place)'
    fluid(ind) = sn_is_fluid_place(sn, ind);
end
for ind = find(fluid)
    ist = sn.nodeToStation(ind);
    if ~isempty(sn.state) && numel(sn.state) >= ist && ~isempty(sn.state{ist}) && any(sn.state{ist}(:) > 0)
        reason = sprintf(['fluid place %s holds an initial token marking; a fluid place holds a level, set ' ...
            'with setFluidLevel'], sn.nodenames{ind});
        return
    end
    for src = find(sn.nodetype == NodeType.Source)'
        if sn.connmatrix(src, ind)
            reason = sprintf(['Source %s is routed into fluid place %s; a fluid place receives fluid only ' ...
                'through setFluidRate and setFluidImpulse'], sn.nodenames{src}, sn.nodenames{ind});
            return
        end
    end
end
for ind = find(sn.nodetype == NodeType.Transition)'
    np = sn.nodeparam{ind};
    if ~isfield(np, 'fluidrate')
        continue
    end
    for m = 1:np.nmodes
        mname = np.modenames{m};
        for arc = {'enabling', 'inhibiting', 'firing'}
            A = np.(arc{1}){m};
            % an absent inhibitor arc is stored as Inf, not 0
            hit = find(any(isfinite(A(fluid, :)) & A(fluid, :) ~= 0, 2), 1);
            if ~isempty(hit)
                fi = find(fluid);
                reason = sprintf(['mode %s of transition %s has a token %s arc on fluid place %s; a fluid ' ...
                    'place is read through setFluidGuard and moved through setFluidRate/setFluidImpulse'], ...
                    mname, sn.nodenames{ind}, arc{1}, sn.nodenames{fi(hit)});
                return
            end
        end
        isimm = np.timing(m) == TimingStrategy.IMMEDIATE;
        if isimm && ~isempty(np.fluidrate{m})
            reason = sprintf(['immediate mode %s of transition %s carries a fluid flow; an immediate mode ' ...
                'runs for zero time, so its flow moves nothing. Use setFluidImpulse'], mname, sn.nodenames{ind});
            return
        end
        named = [np.fluidrate{m}(:,1); np.fluidguard{m}(:,1); np.fluidimpulse{m}(:,1)];
        if ~isempty(np.fluiddep{m})
            named = [named; [np.fluiddep{m}.node]'];
        end
        fld = struct('node',{},'fun',{},'read',{});
        if isfield(np, 'fluidflowdep')
            fld = np.fluidflowdep{m};
        end
        for t = 1:numel(fld)
            if ~any(np.fluidrate{m}(:,1) == fld(t).node)
                reason = sprintf(['mode %s of transition %s has a fluid flow dependence on place %s but no ' ...
                    'flow into or out of it; set the flow with setFluidRate first'], mname, ...
                    sn.nodenames{ind}, sn.nodenames{fld(t).node});
                return
            end
            rd = fld(t).read;
            if any(sn.nodetype(rd) ~= NodeType.Place) || any(fluid(rd))
                reason = sprintf(['mode %s of transition %s has a fluid flow dependence reading a node that ' ...
                    'is not a token place; a flow multiplier reads the marking, and a level is read by setFluidRateDependence'], ...
                    mname, sn.nodenames{ind});
                return
            end
        end
        bad = named(~fluid(named));
        if ~isempty(bad)
            reason = sprintf(['mode %s of transition %s has a fluid arc on place %s, which is not a fluid ' ...
                'place; declare it with setFluid(true)'], mname, sn.nodenames{ind}, sn.nodenames{bad(1)});
            return
        end
        if ~isempty(np.fluiddep{m}) && np.firingprocid(m) ~= ProcessType.toId(ProcessType.EXP)
            reason = sprintf(['mode %s of transition %s has a fluid rate dependence on a non-exponential ' ...
                'firing time; only an exponential clock can be re-timed by the level'], mname, sn.nodenames{ind});
            return
        end
    end
end
ok = true;
end

