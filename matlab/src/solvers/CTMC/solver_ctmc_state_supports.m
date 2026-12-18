function [bool, reason] = solver_ctmc_state_supports(sn, solverName)
% [BOOL, REASON] = SOLVER_CTMC_STATE_SUPPORTS(SN, SOLVERNAME)
%
% @brief Can the State machinery (lang/+State) serve the impatience laws
%        this model declares?
%
% The rules of State.afterEventStation that a feature name cannot state,
% asked as a predicate rather than raised. The explicit-generator methods of
% SolverCTMC and BOTH engines of SolverSSA drive the same afterEvent code
% (the serial engine directly, the NRM through its own propensities, which
% read sn.retrialMu as a memoryless rate), so each solver used to carry a
% copy of these tests at the top of its analyzer (solver_ctmc.m,
% solver_ssa.m) and nothing above them asked: model.help offered
% ctmc.default and every ssa.* row on a model with a phase-type patience,
% and each then raised. ONE BODY, FOUR CALLERS: the two analyzers, which
% raise, and the two supportsModelMethod gates, which answer.
%
% What it refuses, and why the registry cannot: Reneging, Balking and Retrial
% are DECLARED by both solvers, and the rules are about the LAW behind them,
% i.e. reneging with a non-exponential patience, balking outside
% QUEUE_LENGTH, a non-exponential retrial delay, a finite maxAttempts, an
% abandonment from the orbit (no afterEvent has one), a
% retrial station serving more than one class.
%
% The multi-server DPS/GPS station afterEventStation also refuses is NOT a
% rule here: Queue.setNumServers refuses it at construction, so no built
% model carries one and the analyzer's own raise is the only guard it needs.
%
% @param sn NetworkStruct of the model
% @param solverName 'SolverCTMC' or 'SolverSSA', named in the refusal
% @return bool true when the model may run
% @return reason the refusal, or '' when BOOL is true

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = false;
if nargin < 2 || isempty(solverName)
    solverName = 'SolverCTMC';
end
% see _kb/06-solver-catalog.md (CTMC section, support gates) for rationale
% RENEGE fires at (waiting jobs) * impatienceMu with no per-job patience phase,
% so the law must be EXPONENTIAL, not merely Markovian (sn_patience_exp_refusal)
% A Matching (FCFM) station is the exception: its word keeps a patience phase
% per waiting job (State.afterEventStationMatching), so any Markovian law runs.
reason = '';
for ist = 1:sn.nstations
    for r = 1:sn.nclasses
        if sn.sched(ist) == SchedStrategy.FCFM
            reason = sn_patience_refusal(sn, ist, r);
        else
            reason = sn_patience_exp_refusal(sn, ist, r);
        end
        if ~isempty(reason)
            break
        end
    end
    if ~isempty(reason)
        break
    end
end
if ~isempty(reason)
    reason = [reason ' Use SolverLDES or SolverJMT for any other patience.'];
    return
end
% The word of a Matching (FCFM) station is enumerated up to its capacity.
fcfm = find(sn.sched(:)' == SchedStrategy.FCFM & isinf(sn.cap(:)'), 1);
if ~isempty(fcfm)
    reason = sprintf(['%s needs a finite capacity at Matching node %s (setCap). ' ...
        'Use SolverNC for the infinite-buffer product form.'], solverName, sn.nodenames{sn.stationToNode(fcfm)});
    return
end
if isfield(sn,'balkingStrategy') && ~isempty(sn.balkingStrategy)
    badBalk = (sn.balkingStrategy~=0) & (sn.balkingStrategy~=BalkingStrategy.QUEUE_LENGTH);
    if any(badBalk(:))
        reason = sprintf('%s supports only QUEUE_LENGTH balking. Use SolverLDES or SolverJMT for wait-time-based balking.', solverName);
        return
    end
end
% A BMAP is declared for its ARRIVAL use (a Source emitting batches,
% solver_ctmc_bmap_batches). As a SERVICE it is a bulk server (BMSP), which
% completes several jobs per firing and which the state machinery does not
% represent.
if isfield(sn,'procid') && ~isempty(sn.procid)
    for ii = 1:size(sn.procid,1)
        if sn.nodetype(sn.stationToNode(ii)) == NodeType.Source
            continue
        end
        if any(sn.procid(ii,:) == ProcessType.BMAP)
            reason = sprintf(['%s does not model a BMAP service (a bulk server completing a batch ' ...
                'per firing) at %s. Use SolverLDES.'], solverName, sn.nodenames{sn.stationToNode(ii)});
            return
        end
    end
end
if isfield(sn,'retrialProc') && ~isempty(sn.retrialProc)
    hasRetrial = ~cellfun(@isempty, sn.retrialProc);
    if any(hasRetrial(:))
        if any(hasRetrial(:) & (sn.retrialType(:)~=ProcessType.EXP))
            reason = sprintf('%s supports only exponential (memoryless) retrial delay. Use SolverLDES for a non-exponential retrial delay (SolverMAM requires an exponential one too).', solverName);
            return
        end
        % A finite maxAttempts (> 0; 0 and -1 mean unlimited, as in LDES) is an
        % attempt-level block of the CTMC (solver_ctmc_attempts), served for an
        % OPEN class under the LINEAR policy with persistent customers and no
        % orbital search. SolverSSA keeps refusing it.
        finite = hasRetrial & (sn.retrialMaxAttempts > 0);
        if any(finite(:))
            reason = sub_finite_attempts_refusal(sn, finite, solverName);
            if ~isempty(reason)
                return
            end
        end
        % The state machinery has no orbit-abandonment event, so an orbit
        % impatience would be dropped and the plain retrial queue answered.
        if isfield(sn,'orbitImpatience') && ~isempty(sn.orbitImpatience) ...
                && any(hasRetrial(:) & ~cellfun(@isempty, sn.orbitImpatience(:)))
            reason = sprintf('%s does not model abandonment from the retrial orbit (setOrbitImpatience). Use SolverMAM or SolverLDES.', solverName);
            return
        end
        % A retrial orbit is enumerated per single populated class; reject a
        % retrial station that serves more than one class.
        for ii = find(any(hasRetrial,2))'
            served = 0;
            for rr = 1:sn.nclasses
                if ~isempty(sn.proc{ii}{rr}) && ~any(any(isnan(sn.proc{ii}{rr}{1})))
                    served = served + 1;
                end
            end
            if served > 1
                reason = sprintf('%s supports retrial only for single-class stations. Use SolverLDES for multi-class retrial.', solverName);
                return
            end
        end
    end
end
bool = true;
reason = '';
end

function reason = sub_finite_attempts_refusal(sn, finite, solverName)
% Why a finite-attempt retrial cannot be served, or '' (solver_ctmc_attempts)
reason = '';
if ~strcmp(solverName, 'SolverCTMC')
    reason = sprintf(['%s supports only unlimited retrials (maxAttempts=-1). Use SolverCTMC or SolverLDES ' ...
        'for a finite maxAttempts.'], solverName);
    return
end
[ists, rs] = find(finite);
for q = 1:numel(ists)
    ist = ists(q); r = rs(q);
    name = sn.nodenames{sn.stationToNode(ist)};
    if isfinite(sn.njobs(r))
        reason = sprintf(['%s cannot lose closed-class jobs after their last retrial at %s: the chain would ' ...
            'empty. A finite maxAttempts needs an open class.'], solverName, name);
        return
    end
    if isfield(sn,'retrialPolicy') && ~isempty(sn.retrialPolicy) && size(sn.retrialPolicy,1) >= ist ...
            && size(sn.retrialPolicy,2) >= r && sn.retrialPolicy(ist,r) == RetrialPolicy.CONSTANT
        reason = sprintf(['%s serves a finite maxAttempts only under the LINEAR retrial policy at %s: the ' ...
            'CONSTANT policy retries the oldest orbiting job. Use SolverLDES.'], solverName, name);
        return
    end
    if isfield(sn,'orbitPersistProb') && ~isempty(sn.orbitPersistProb) && sn.orbitPersistProb(ist,r) < 1
        reason = sprintf(['%s does not combine a finite maxAttempts with non-persistent customers at %s. ' ...
            'Use SolverLDES.'], solverName, name);
        return
    end
    if isfield(sn,'orbitSearchProb') && ~isempty(sn.orbitSearchProb) && sn.orbitSearchProb(ist,r) > 0
        reason = sprintf('%s does not combine a finite maxAttempts with orbital search at %s. Use SolverLDES.', ...
            solverName, name);
        return
    end
end
end
