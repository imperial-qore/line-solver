function bool = sn_has_fluid_places(sn)
% BOOL = SN_HAS_FLUID_PLACES(SN)
%
% Whether the model is a Fluid Stochastic Petri Net: it holds a fluid place
% (Place.setFluid) or a transition mode with a fluid arc (setFluidRate,
% setFluidGuard, setFluidImpulse, setFluidRateDependence).
%
% Parameters:
%   sn - NetworkStruct
%
% Returns:
%   bool - true when any fluid construct is declared

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = false;
for ind = 1:sn.nnodes
    if numel(sn.nodeparam) < ind || ~isstruct(sn.nodeparam{ind})
        continue
    end
    np = sn.nodeparam{ind};
    switch sn.nodetype(ind)
        case NodeType.Place
            if isfield(np, 'fluid') && ~isempty(np.fluid) && np.fluid
                bool = true;
                return
            end
        case NodeType.Transition
            fields = {'fluidrate', 'fluidguard', 'fluidimpulse', 'fluiddep', 'fluidflowdep'};
            for f = 1:numel(fields)
                if isfield(np, fields{f}) && any(cellfun(@(c) ~isempty(c), np.(fields{f})))
                    bool = true;
                    return
                end
            end
    end
end
end
