function [bool, reason] = ag_inf_supports(sn)
% [BOOL, REASON] = AG_INF_SUPPORTS(SN)
%
% @brief Can the RCAT decomposition serve the infinite-server stations of
%        this model?
%
% EVERY RCAT COMPONENT IS A SINGLE-SERVER QBD: build_rcat (solver_ag) gives
% each (station, class) pair a level-INDEPENDENT completion block
% kron(I, D1^s) and never reads sn.sched or sn.nservers, so a Delay, or any
% station scheduled INF, is decomposed as an M/PH/1 queue. Left as it is, that
% is exact only when the component never holds more than one job, i.e. when the
% class is closed with a population of one: then the level is 0 or 1 and a
% single-server chain IS the infinite-server chain.
%
% A CLOSED CHAIN IS CONDITIONED, AND THE CONDITIONING READS SN.SCHED.
% closed_chain_condition (solver_ag) replaces the chain's marginals with the
% product form restricted to its population, giving an infinite server the
% level masses rho^n / n! (ag_closed_chain_layout kind 'inf'), so a closed
% class of any population is served correctly at an INF station when its chain
% is conditioned. That needs (a) no station of the chain that the layout
% marks BLOCKED, and (b) no signal class in the model, since a negative or
% catastrophe action reaching the chain makes the conditioning step skip it
% (this gate sees only sn, so it refuses whenever a signal class exists;
% closed_chain_condition raises if it would still skip such a chain).
%
% AN OPEN CLASS IS STILL REFUSED: nothing conditions it, so the component
% serves at mu where the station serves at n*mu, and the answer is that of a
% different model.
%
% A self-looping class is exempt: it never leaves its reference station, and
% solver_ag reports it from sn.njobs directly (QN = N, UN = N at an INF
% station), which is exact.
%
% ONE PREDICATE, TWO CALLERS: SolverAG.supportsModelMethod answers with it and
% solver_ag raises with it, so model.help cannot offer what the run refuses.
% The registry cannot state the rule because 'Delay' and 'SchedStrategy_INF'
% ARE declared; what decides is the population behind them.
%
% @param sn NetworkStruct of the model
% @return bool true when every INF station may be decomposed (or conditioned)
% @return reason the refusal, or '' when BOOL is true

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = true;
reason = '';
isslc = false(1, sn.nclasses);
if isfield(sn, 'isslc') && ~isempty(sn.isslc)
    isslc = logical(sn.isslc(:)');
end
layout = [];
for ist = 1:sn.nstations
    if sn.sched(ist) ~= SchedStrategy.INF
        continue
    end
    for r = 1:sn.nclasses
        if isslc(r) || isnan(sn.rates(ist, r)) || sn.rates(ist, r) <= 0
            continue
        end
        % the CHAIN population decides: under class switching a class may
        % start with no job of its own and still bring the chain's to the station
        c = find(sn.chains(:, r) > 0, 1);
        Nc = sum(sn.njobs(sn.chains(c, :) > 0));
        if isinf(Nc)
            bool = false;
            reason = sprintf(['SolverAG decomposes every station into a single-server component ' ...
                '(build_rcat never reads sn.nservers), and only a closed chain is conditioned back ' ...
                'onto the infinite server, so the infinite-server station %d cannot serve the open ' ...
                'class %d. Use SolverMVA, SolverNC or SolverCTMC.'], ist, r);
            return
        end
        if Nc <= 1
            continue
        end
        if any(sn.issignal)
            bool = false;
            reason = sprintf(['SolverAG serves the infinite-server station %d for the closed class %d ' ...
                '(chain population %g) only by conditioning its chain on the population, and a signal ' ...
                'class in the model can make that step skip the chain, leaving a single-server ' ...
                'component in its place. Use SolverMVA, SolverNC or SolverCTMC.'], ist, r, Nc);
            return
        end
        if isempty(layout)
            layout = ag_closed_chain_layout(sn);
        end
        e = find([layout.chain] == c, 1);
        if isempty(e) || ~isempty(layout(e).blocked)
            why = 'its chain is not conditioned on its population';
            if ~isempty(e)
                why = layout(e).blocked{1};
            end
            bool = false;
            reason = sprintf(['SolverAG serves the infinite-server station %d for the closed class %d ' ...
                '(chain population %g) only by conditioning its chain on the population, which it cannot ' ...
                'do here: %s. Use SolverMVA, SolverNC or SolverCTMC.'], ist, r, Nc, why);
            return
        end
    end
end
end
