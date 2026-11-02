%{ @file sn_zero_capacity.m
 %  @brief Finds the closed chains trapped at a zero-capacity station
 %
 %  @author LINE Development Team
%}

%{
 % @brief Finds the closed chains trapped at a zero-capacity station
 %
 % @details
 % A station with zero servers never completes a job, nor does one that
 % serves a class at rate zero (an infinite mean service time, which is how a
 % layer above a zero-capacity LQN element sees it). A closed chain that
 % visits one therefore ends, in steady state, with its whole population
 % parked there: zero throughput everywhere, an infinite response time at
 % that station, and no load on any other. The remaining chains are
 % unaffected, since a trapped job holds no other resource, so a model with
 % such chains is solved as the model without them. A rate-zero class at a
 % finite-server station shared with a live chain would hold servers forever,
 % so that case is refused.
 %
 % @par Syntax:
 % @code
 % [deadstat, reason] = sn_zero_capacity(sn)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>sn<td>Network structure
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>deadstat<td>1 x nchains: the zero-capacity station trapping chain c, 0 if none
 % <tr><td>reason<td>Non-empty when the model has no steady state of this form: an
 %   open class reaches a zero-capacity station, or a chain visits two of them
 % </table>
%}
function [deadstat, reason] = sn_zero_capacity(sn)
deadstat = zeros(1, sn.nchains);
reason = '';
stalled = sn.rates == 0 | repmat(sn.nservers(:) == 0, 1, sn.nclasses); % M x K
if ~any(stalled(:))
    return
end
for c = 1:sn.nchains
    inchain = find(sn.chains(c,:));
    V = sn.visits{c}(sn.stationToStateful, inchain) > 0;
    hit = find(any(V & stalled(:, inchain), 2))';
    if isempty(hit)
        continue
    end
    if any(isinf(sn.njobs(inchain)))
        reason = sprintf(['Station %s has zero capacity and is visited by an open class, which ' ...
            'accumulates there without bound: the model has no steady state.'], sn.nodenames{sn.stationToNode(hit(1))});
        return
    end
    if numel(hit) > 1
        reason = sprintf(['Chain %d visits %d stations with zero capacity (%s): its jobs are trapped ' ...
            'at all of them and how they divide depends on the initial state.'], c, numel(hit), ...
            strjoin(sn.nodenames(sn.stationToNode(hit)), ', '));
        return
    end
    deadstat(c) = hit;
end
for i = unique(deadstat(deadstat > 0))
    if sn.nservers(i) == 0 || isinf(sn.nservers(i))
        continue
    end
    for c = find(deadstat ~= i)
        inchain = find(sn.chains(c,:));
        if any(sn.visits{c}(sn.stationToStateful(i), inchain) > 0)
            reason = sprintf(['Station %s serves a class at rate zero and is shared with a chain ' ...
                'that is not trapped there: the stalled jobs would hold its servers forever.'], ...
                sn.nodenames{sn.stationToNode(i)});
            return
        end
    end
end
end
