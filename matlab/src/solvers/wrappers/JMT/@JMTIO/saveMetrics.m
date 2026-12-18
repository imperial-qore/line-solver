function [simElem, simDoc] = saveMetrics(self, simElem, simDoc)
% [SIMELEM, SIMDOC] = SAVEMETRICS(SIMELEM, SIMDOC)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isempty(self.handles)
    self.model.getAvgHandles();  % Create handles on model
    self.handles = self.model.handles;  % Copy to JMTIO
end
handles = self.handles;
[simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.Q);
[simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.U);
[simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.R);
[simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.T);
[simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.A);
%[simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.W);
% JMT ResidT is inconsistently defined with LINE's on some
% difficult class switching cases, hence we recompute it at the
% level of the NetworkSolver class to preserve consistency.

% Save tardiness metrics, ONLY for the classes that declare a finite
% deadline. JMT measures station tardiness against the job's current station
% soft deadline, which stays at its initial -1.0 wherever <classSoftDeadlines>
% is absent, so for a class without a deadline it read now+1 and grew with the
% clock; system tardiness is measured against the <userClass softDeadline>
% attribute, which saveClasses writes as 0.0 for such a class, so it read the
% system response time. A class without a deadline has zero tardiness by
% definition and keeps the 0 getResults initializes, without asking JMT.
sn = self.getStruct;
hasDeadline = isfinite(sn.classdeadline(:)');
if isfield(handles,'Tard') && ~isempty(handles.Tard) && any(hasDeadline)
    [simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.Tard(:, hasDeadline));
end
if isfield(handles,'SysTard') && ~isempty(handles.SysTard) && any(hasDeadline)
    [simElem, simDoc] = saveMetric(self, simElem, simDoc, handles.SysTard(:, hasDeadline));
end

% Save FCR (blocking region) metrics
[simElem, simDoc] = saveFCRMetrics(self, simElem, simDoc);

% Save fork-join section metrics (FJRespT, FJQLen) of every Fork/Join pair
[simElem, simDoc] = saveFJMetrics(self, simElem, simDoc);

% Save Cache Hit Rate metrics for Cache nodes
[simElem, simDoc] = saveCacheHitRateMetrics(self, simElem, simDoc);
end

function [simElem, simDoc] = saveCacheHitRateMetrics(self, simElem, simDoc)
% Request Cache Hit Rate metrics for each Cache node
sn = self.getStruct;
model = self.model;

for ind = 1:sn.nnodes
    if sn.nodetype(ind) == NodeType.Cache
        nodeName = sn.nodenames{ind};
        hitclass = sn.nodeparam{ind}.hitclass;

        % Request Cache Hit Rate for each class that has a hit class defined
        for r = 1:length(hitclass)
            if hitclass(r) > 0
                hitClassName = sn.classnames{hitclass(r)};

                performanceNode = simDoc.createElement('measure');
                performanceNode.setAttribute('alpha', num2str(1 - self.simConfInt, 2));
                performanceNode.setAttribute('name', sprintf('CacheHitRate_%s_%s', nodeName, hitClassName));
                performanceNode.setAttribute('nodeType', 'station');
                performanceNode.setAttribute('precision', num2str(self.simMaxRelErr, 2));
                performanceNode.setAttribute('referenceNode', nodeName);
                performanceNode.setAttribute('referenceUserClass', hitClassName);
                performanceNode.setAttribute('type', 'Cache Hit Rate');
                performanceNode.setAttribute('verbose', 'false');
                simElem.appendChild(performanceNode);
            end
        end
    end
end
end



function [simElem, simDoc] = saveFJMetrics(self, simElem, simDoc)
% Request JMT's 'Fork Join Response Time' and 'Fork Join Number of Customers'
% at the Fork of every Fork/Join pair, for each class that visits the Fork.
% JMT keeps the section list in the Fork's input section and closes a job's
% entry when its Join fires, so both measure the whole fork-join section.
sn = self.getStruct;
if ~isfield(sn, 'fj') || isempty(sn.fj) || ~any(sn.fj(:))
    return
end
forks = unique(find(any(sn.fj, 2)))';
for f = forks
    nodeName = sn.nodenames{f};
    for r = 1:sn.nclasses
        c = find(sn.chains(:, r), 1);
        if isempty(c) || sn.nodevisits{c}(f, r) <= 0
            continue
        end
        className = sn.classnames{r};
        types = {'Fork Join Response Time', 'Fork Join Number of Customers'};
        tags = {'FJRespT', 'FJQLen'};
        for m = 1:numel(types)
            performanceNode = simDoc.createElement('measure');
            performanceNode.setAttribute('alpha', num2str(1 - self.simConfInt, 2));
            performanceNode.setAttribute('name', sprintf('%s_%s_%s', tags{m}, nodeName, className));
            performanceNode.setAttribute('nodeType', 'station');
            performanceNode.setAttribute('precision', num2str(self.simMaxRelErr, 2));
            performanceNode.setAttribute('referenceNode', nodeName);
            performanceNode.setAttribute('referenceUserClass', className);
            performanceNode.setAttribute('type', types{m});
            performanceNode.setAttribute('verbose', 'false');
            simElem.appendChild(performanceNode);
        end
    end
end
end
