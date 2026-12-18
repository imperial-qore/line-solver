%{ @file sn_get_refstat_chain.m
 %  @brief Returns the visit-normalization anchor station of each chain
 %
 %  @author LINE Development Team
%}

%{
 % @brief Returns the visit-normalization anchor station of each chain
 %
 % @details
 % Classes within a chain may each declare their own reference station: the
 % station at which that class's throughput X(k) and cycle time C(k) are
 % observed. Chain-level quantities, by contrast, need a single station to
 % gauge the chain visit ratios against, because Vchain is defined only up to
 % a scale factor. This function fixes that gauge, so that every consumer of
 % Vchain, Lchain and Xchain agrees on where the chain is being measured.
 %
 % The anchor is the reference class's station when the chain declares a
 % reference class, and otherwise the station of the chain's first class.
 % Per-station metrics (Q, U, R, T) are invariant to this choice; the chain
 % system throughput Xchain and cycle time Cchain are reported at it.
 %
 % @par Syntax:
 % @code
 % refstatchain = sn_get_refstat_chain(sn)
 % refstatchain = sn_get_refstat_chain(sn, inchain)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>sn<td>Network structure
 % <tr><td>inchain<td>(optional) Cell array of class indices per chain; defaults to sn.inchain
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>refstatchain<td>(nchains,1) anchor station index of each chain, 0 for an empty chain
 % </table>
%}
function refstatchain = sn_get_refstat_chain(sn, inchain)
if nargin < 2 || isempty(inchain)
    inchain = sn.inchain;
end
C = length(inchain);
refstatchain = zeros(C,1);
for c=1:C
    if isempty(inchain{c})
        continue
    end
    if isfield(sn,'refclass') && length(sn.refclass) >= c && sn.refclass(c) > 0
        refstatchain(c) = sn.refstat(sn.refclass(c));
    else
        refstatchain(c) = sn.refstat(inchain{c}(1));
    end
end
end
