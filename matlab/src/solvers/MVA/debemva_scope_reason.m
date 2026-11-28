function [reason, kind] = debemva_scope_reason(sn)
% [REASON, KIND] = DEBEMVA_SCOPE_REASON(SN)
% Why method 'debemva' cannot solve SN, or '' when it can. KIND is the error
% kind (LINE:unsupported:<KIND>) of the refusal. One predicate, read by
% SolverMVA.supportsDebemva (the support gate) and by solver_debemva at run time.
%
% Scope of debeMVA (de Nitto Persone and Di Lonardo, Perform. Eval. 131,
% 2019): a closed single-class network of single-server FCFS queues with
% exponential service and finite capacities under Blocking-After-Service,
% plus infinite-server delays of any service distribution. Every buffer that
% can bind (capacity below the population) must block its feeders BAS-style.
% Unlike MVABLO, a delay may feed a finite buffer (the paper's own healthcare
% model does), but a delay may not have a binding capacity of its own.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

reason = '';
kind = '';
alt = ' Use SolverCTMC or SolverJMT instead.';
if any(isinf(sn.njobs))
    reason = ['debeMVA is defined for closed networks only; this model has an open class.' alt];
    kind = 'OpenClass';
    return
end
if sn.nclasses ~= 1 || sn.nchains ~= 1
    reason = sprintf(['debeMVA supports a single closed class; this model has %d classes ' ...
        '(class switching included).%s'], sn.nclasses, alt);
    kind = 'MultiClass';
    return
end
if sn.nclosedjobs <= 0
    reason = ['debeMVA requires a positive closed population.' alt];
    kind = 'ClosedClass';
    return
end
if any(sn.nodetype == NodeType.Fork) || any(sn.nodetype == NodeType.Join)
    reason = ['debeMVA does not support fork-join.' alt];
    kind = 'Fork';
    return
end
if sn.nstateful ~= sn.nstations
    reason = ['debeMVA supports networks whose stateful nodes are all stations (queues and delays).' alt];
    kind = 'Node';
    return
end
if ~isempty(sn.lldscaling) || ~isempty(sn.cdscaling) || ~isempty(sn.jdscaling)
    reason = ['debeMVA does not support load-, class- or joint-dependent service.' alt];
    kind = 'LoadDependence';
    return
end
isdelay = sn.sched == SchedStrategy.INF;
for i = 1:sn.nstations
    if ~isdelay(i) && sn.sched(i) ~= SchedStrategy.FCFS
        reason = sprintf(['debeMVA supports FCFS queues and INF delays; station %s is %s.%s'], ...
            sn.nodenames{sn.stationToNode(i)}, SchedStrategy.toText(sn.sched(i)), alt);
        kind = 'Scheduling';
        return
    end
    if ~isdelay(i) && sn.nservers(i) ~= 1
        reason = sprintf('debeMVA supports single-server queues; station %s has %d servers.%s', ...
            sn.nodenames{sn.stationToNode(i)}, sn.nservers(i), alt);
        kind = 'MultiServer';
        return
    end
    if ~isdelay(i) && sn.procid(i,1) ~= ProcessType.EXP
        reason = sprintf('debeMVA requires exponential service at queues; station %s is not exponential.%s', ...
            sn.nodenames{sn.stationToNode(i)}, alt);
        kind = 'Distribution';
        return
    end
end
N = sn.nclosedjobs;
for i = find(isdelay(:) & isfinite(sn.cap(:)) & sn.cap(:) < N)'
    reason = sprintf(['debeMVA treats a delay as never full; station %s has capacity %d below ' ...
        'the population.%s'], sn.nodenames{sn.stationToNode(i)}, sn.cap(i), alt);
    kind = 'FiniteCapacity';
    return
end
binding = ~isdelay & isfinite(sn.cap(:)) & sn.cap(:) < N;
rt = sn.rt;
dr = sn.droprule;
if isempty(dr)
    dr = DropStrategy.WAITQ * ones(sn.nstations,1);
end
for i = find(binding)'
    % BAS declared on the buffer itself (destination form) or on a station
    % feeding it (upstream form); judged from droprule and rt so that the four
    % codebases agree without sn.isbasdestination, which python fills lazily
    isf = sn.stationToStateful(i);
    isbas = dr(i,1) == DropStrategy.BAS;
    for j = 1:sn.nstations
        if ~isbas && dr(j,1) == DropStrategy.BAS && rt(sn.stationToStateful(j), isf) > 0
            isbas = true;
        end
    end
    if ~isbas
        reason = sprintf(['debeMVA models Blocking-After-Service only; the finite buffer of ' ...
            'station %s has no BAS drop rule.%s'], sn.nodenames{sn.stationToNode(i)}, alt);
        kind = 'FiniteCapacity';
        return
    end
end
end
