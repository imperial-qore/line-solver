function [tf, reason, par] = mam_sync_applicable(sn, options)
% [TF, REASON, PAR] = MAM_SYNC_APPLICABLE(SN, OPTIONS)
%
% Can the 'sync.faster' / 'sync.slower' methods of SolverMAM answer this
% model? REASON is '' when they can and otherwise names what does not fit.
% PAR carries what QSYS_MGCK_SYNC needs: lambda, c, K, svc, nphases and the
% Source and Queue station indices.
%
% THE RULE IS A SHAPE: the synchronous approximation is a model of one
% M/G/c/K station, so the network must be a single open class with one
% Source (Poisson) and one FCFS Queue with a finite capacity and the drop
% rule, every completion leaving the network. The service law must be one the
% embedded chain can take exactly: deterministic, or phase type. The
% synchronous phase expansion (options.config.sync_phases >= 1) needs it
% deterministic.
%
% ONE PREDICATE, THREE CALLERS: SolverMAM.supportsModelMethod, the analyzer arm
% and solver_mam_sync.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
par = struct();
if nargin < 2 || ~isfield(options, 'config') || ~isfield(options.config, 'sync_phases') ...
        || isempty(options.config.sync_phases)
    nph = 0;
else
    nph = options.config.sync_phases;
end
if ~isscalar(nph) || nph < 0 || floor(nph) ~= nph
    reason = 'options.config.sync_phases must be a non-negative integer.';
    return
end
if sn.nclasses ~= 1 || isfinite(sn.njobs(1))
    reason = 'The sync methods require a single open class.';
    return
end
srcIdx = find(sn.sched == SchedStrategy.EXT);
qIdx = find(sn.sched ~= SchedStrategy.EXT);
if sn.nstations ~= 2 || numel(srcIdx) ~= 1 || numel(qIdx) ~= 1
    reason = 'The sync methods require exactly one Source and one Queue station.';
    return
end
if sn.sched(qIdx) ~= SchedStrategy.FCFS
    reason = sprintf(['The sync methods require an FCFS queue; the station uses %s. ' ...
        'The synchronous approximation is a model of the M/G/c/K FIFO queue.'], ...
        SchedStrategy.toText(sn.sched(qIdx)));
    return
end
if sn.procid(srcIdx, 1) ~= ProcessType.EXP || (isfield(sn, 'phases') && ~isempty(sn.phases) ...
        && sn.phases(srcIdx, 1) > 1)
    reason = 'The sync methods require Poisson (exponential) arrivals.';
    return
end
% every completion at the queue leaves the network: no feedback to the queue
P = sn.rt;
qrow = (qIdx-1)*sn.nclasses + 1;
if P(qrow, qrow) > 0
    reason = 'The sync methods do not support feedback: every completion must leave the network.';
    return
end
if (isfield(sn, 'hassetup') && ~isempty(sn.hassetup) && sn.hassetup(qIdx)) || ...
        (isfield(sn, 'lldscaling') && ~isempty(sn.lldscaling) && any(sn.lldscaling(qIdx, :) ~= 1))
    reason = 'The sync methods do not support setup times or load dependence.';
    return
end
c = sn.nservers(qIdx);
K = sn.cap(qIdx);
if ~isfinite(c) || c < 1
    reason = 'The sync methods require a finite number of servers.';
    return
end
if ~isfinite(K)
    reason = ['The sync methods require a finite capacity: the synchronous approximation ' ...
        'is an M/G/c/K model. Set Queue.setCapacity(K).'];
    return
end
if K < c
    reason = 'The sync methods require a capacity no smaller than the number of servers.';
    return
end
if ~isempty(sn.droprule) && sn.droprule(qIdx, 1) ~= DropStrategy.DROP
    reason = sprintf('The sync methods require the drop rule at the finite buffer; the station uses %s.', ...
        DropStrategy.toText(sn.droprule(qIdx, 1)));
    return
end
% the declared law: sn_nonmarkov_toph retags a non-Markovian fit, only DET survives
if isfield(sn, 'procidDeclared') && ~isempty(sn.procidDeclared)
    pid = sn.procidDeclared(qIdx, 1);
else
    pid = sn.procid(qIdx, 1);
end
phLaws = [ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP, ProcessType.PH, ...
    ProcessType.APH, ProcessType.COXIAN, ProcessType.COX2];
if pid == ProcessType.DET
    svc = struct('type', 'det', 'd', 1/sn.rates(qIdx, 1));
elseif any(pid == phLaws)
    if nph > 0
        reason = ['The synchronous phase expansion (options.config.sync_phases >= 1) requires ' ...
            'a deterministic service time.'];
        return
    end
    proc = sn.proc{qIdx}{1};
    svc = struct('type', 'ph', 'alpha', map_pie(proc), 'T', proc{1});
else
    reason = sprintf(['The sync methods take a deterministic or phase-type service time; ' ...
        'the station declares %s.'], ProcessType.toText(pid));
    return
end
par.lambda = sn.rates(srcIdx, 1);
par.c = c;
par.K = K;
par.svc = svc;
par.nphases = nph;
par.srcIdx = srcIdx;
par.qIdx = qIdx;
tf = true;
reason = '';
end
