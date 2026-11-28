function LinkTable = getAvgLinkTable(self)
% LINKTABLE = GETAVGLINKTABLE()
%
% Per-link measures of a loss network solved by SolverNC: an open model whose
% single Delay sits in one DROP finite capacity region. Each constraint row of
% the region admission rule A n <= C is a link:
%   GlobalMaxJobs        the region's global job cap,
%   GlobalMaxMemory      its memory budget weighted by the class sizes,
%   ClassMaxJobs:<class> a per-class job cap,
%   Constraint<k>        the k-th linear constraint of setConstraint.
% One row per link and job class that uses it, with columns
%   Capacity      C_j,
%   Demand        A(j,r), the units a class-r job takes on link j,
%   Occupancy     mean number of busy units of link j (all classes),
%   LinkBlocking  probability that link j alone lacks room for a class-r job,
%                 1 - G(C - A(j,r) e_j)/G(C) under the exact methods,
%   RouteLoss     probability that a class-r job is dropped by the region.
% The measures come from LOSSN_LINKS with the method of the last run
% ('exact', 'rec', 'erlangfp', 'asy' or 'mci'). Empty for any other model.
%
% See also LOSSN_LINKS, SOLVER_NC_LOSSN_ANALYZER
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
% The result recorder captures the returned table with the solver that produced
% it (off unless LineResultRecorder.enable was called), as the other getAvg*Table
% views do; python records the same 'link' view.
[scope, scopeGuard] = LineResultRecorder.enter(); %#ok<ASGLU>
LinkTable = getAvgLinkTable_impl(self);
LineResultRecorder.capture(scope, self, 'link', LinkTable);
end

function LinkTable = getAvgLinkTable_impl(self)
% GETAVGLINKTABLE_IMPL Implementation of GETAVGLINKTABLE; see the wrapper above.
if ~self.hasResults
    self.getAvg();
end
Link = {};
JobClass = {};
Capacity = [];
Demand = [];
Occupancy = [];
LinkBlocking = [];
RouteLoss = [];
if isstruct(self.result) && isfield(self.result, 'LossN') && ~isempty(self.result.LossN)
    info = self.result.LossN;
    [E, Occ, Loss] = lossn_links(info.nu, info.A, info.C, info.method, info.options);
    sn = self.model.getStruct();
    for j = 1:size(info.A, 1)
        for r = 1:size(info.A, 2)
            if info.A(j, r) > 0
                Link{end+1,1} = info.links{j}; %#ok<AGROW>
                JobClass{end+1,1} = sn.classnames{r}; %#ok<AGROW>
                Capacity(end+1,1) = info.C(j); %#ok<AGROW>
                Demand(end+1,1) = info.A(j, r); %#ok<AGROW>
                Occupancy(end+1,1) = Occ(j); %#ok<AGROW>
                LinkBlocking(end+1,1) = E(j, r); %#ok<AGROW>
                RouteLoss(end+1,1) = Loss(r); %#ok<AGROW>
            end
        end
    end
end
LinkTable = Table(Link, JobClass, Capacity, Demand, Occupancy, LinkBlocking, RouteLoss);
LinkTable = IndexedTable(LinkTable);
end
