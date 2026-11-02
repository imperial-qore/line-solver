function sn = getEvalStruct(self, nodes)
% SN = GETEVALSTRUCT(NODES)
%
% Struct for evaluating the model at candidate demands. An Exp(NaN) "to be
% estimated" service compiles to DISABLED with a NaN rate, which the visit
% computation reads as a class that cannot reach the station: on an open model
% every visit then collapses to zero and any solver returns zero metrics. The
% placeholders at NODES (a node or a cell array of nodes) are given a unit mean while the struct is built, then
% restored; visits do not depend on the rate value, and the estimators write
% the demands they evaluate into sn through sn_set_service.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
% This code is released under the 3-Clause BSD License.

if ~iscell(nodes)
    nodes = {nodes};
end
held = {};
for n = 1:numel(nodes)
    svc = nodes{n}.getService;
    for r = 1:numel(svc)
        if ~isempty(svc{r}) && ~isa(svc{r}, 'Disabled') && isnan(svc{r}.getMean)
            svc{r}.setMean(1);
            held{end+1} = svc{r}; %#ok<AGROW>
        end
    end
end
if ~isempty(held)
    self.model.reset;
end
sn = self.model.getStruct(false);
for h = 1:numel(held)
    held{h}.setMean(NaN);
end
if ~isempty(held)
    self.model.reset;
end
end
