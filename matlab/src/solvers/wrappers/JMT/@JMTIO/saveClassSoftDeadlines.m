function [simDoc, node] = saveClassSoftDeadlines(self, simDoc, node, ind)
% [SIMDOC, NODE] = SAVECLASSSOFTDEADLINES(SIMDOC, NODE, NODEIDX)
%
% Writes the per-class due dates an EDD or EDF buffer is ordered by, as the
% <classSoftDeadlines> child of <node> that SIMmodeldefinition.xsd puts ahead
% of the sections. jmt.engine.simEngine.SimLoader parses its element children
% positionally into a double[] and hands it to Queue.setSoftDeadlines, and
% Queue.process then stamps each arriving job with softDeadlines(classId) plus
% the current time. The ORDER therefore has to be the order saveClasses.m
% emits <userClass> in, since that is what fixes JobClass.getId, which is why
% the same getExportableClasses filter is applied here.
%
% WHICH STATIONS GET THE ELEMENT. Every EDD or EDF station, whose buffer is
% ordered by it, and every other station that serves at least one class with a
% finite deadline (decision of 2026-12-06, TODO "JMT station Tard"). No other
% put strategy reads the array for ordering, but the station-level Tardiness
% measure does: JMT measures it against the job's current-station soft
% deadline, which without the element stays at its initial -1.0 (or at the
% value the last EDD station stamped), so class B at an FCFS queue read 24365
% against a response time of about 3. With the element, every station measures
% Tard against arrival at that station plus the class deadline, as SolverLDES
% does. A Source is skipped: it serves no job and its input section is not a
% JMT Queue, the only section SimLoader hands the array to.
%
% The deadline is RELATIVE to arrival AT THE STATION, since the engine adds
% the current time on arrival. That is the same reading as the reference
% SolverLDES, whose Solver_ssj sets absoluteDeadline to
% ssjSim.time() + classDeadline(r) at each arriveAtQueue, so the two engines
% agree on what sn.classdeadline means rather than only on its name.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

sn = self.getStruct;
if ~sn.isstation(ind)
    return
end
ist = sn.nodeToStation(ind);
sched = sn.sched(ist);
if sched == SchedStrategy.EDD || sched == SchedStrategy.EDF
    % The same predicate SolverJMT.supportsModelMethod asks through
    % jmtMethodRefusal, so the gate that decides whether to OFFER a JSIM method
    % and this writer cannot answer differently.
    reason = jmtDeadlineRefusal(sn);
    if ~isempty(reason)
        line_error('LINE:unsupported:Structure', mfilename, reason);
    end
else
    if sn.nodetype(ind) == NodeType.Source
        return
    end
    % served here (rate not NaN, the test jmtDeadlineRefusal applies) with a
    % finite deadline
    servedWithDeadline = ~isnan(sn.rates(ist,:)) & isfinite(sn.classdeadline(:)');
    if ~any(servedWithDeadline)
        return
    end
end

exportClasses = self.getExportableClasses();
deadlinesNode = simDoc.createElement('classSoftDeadlines');
for r = 1:sn.nclasses
    if ~exportClasses(r)
        continue;
    end
    if isfinite(sn.classdeadline(r))
        deadline = sn.classdeadline(r);
    else
        % At an EDD or EDF station jmtDeadlineRefusal has already refused
        % every class this station SERVES without a deadline, so the slot is
        % never read. At any other station a class without a deadline keeps no
        % Tard measure (saveMetrics writes it only for classes with one), so
        % the slot orders nothing and is measured by nothing. 0.0 is the value
        % saveClasses.m already writes for an absent deadline.
        deadline = 0;
    end
    deadlineNode = simDoc.createElement('softDeadline');
    deadlineNode.appendChild(simDoc.createTextNode(sprintf('%.12f', deadline)));
    deadlinesNode.appendChild(deadlineNode);
end
node.appendChild(deadlinesNode);
end
