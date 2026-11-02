function bool = sn_is_fluid_place(sn, ind)
% BOOL = SN_IS_FLUID_PLACE(SN, IND)
%
% Whether node IND is a FLUID place (Place.setFluid), i.e. holds one real level
% instead of a token count per class.
%
% Parameters:
%   sn  - NetworkStruct
%   ind - node index
%
% Returns:
%   bool - true for a fluid place
%
% See also FLUID_PETRI_TERMS, SN_HAS_FLUID_PLACES.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = sn.nodetype(ind) == NodeType.Place && numel(sn.nodeparam) >= ind && ...
    isstruct(sn.nodeparam{ind}) && isfield(sn.nodeparam{ind}, 'fluid') && ...
    ~isempty(sn.nodeparam{ind}.fluid) && sn.nodeparam{ind}.fluid;
end
