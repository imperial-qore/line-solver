function [Tard, SysTard] = getAvgTard(self)
% [TARD, SYSTARD] = GETAVGTARD()
%
% Mean tardiness max(0, T - D_r) against the class deadline D_r set with
% JobClass.setDeadline (sn.classdeadline). TARD is stations x classes, the
% per-visit tardiness at each station; SYSTARD is 1 x classes, the tardiness
% of the end-to-end system response time.
%
% Solvers that compute them: JMT (measured on the sample path) and MVA,
% which returns the exact value of Hafizoglu, Gel and Keskinocak (2013)
% for a single open priority queue with exponential service at a common
% rate (QSYS_MMC_PRIO_TARDINESS). Every other solver, and a model without
% deadlines, returns empty matrices.
%
% See also QSYS_MMC_PRIO_TARDINESS, JobClass.setDeadline
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

Tard = [];
SysTard = [];
if ~self.hasResults
    self.getAvg();
end
if ~isstruct(self.result) || ~isfield(self.result, 'Avg')
    return
end
if isfield(self.result.Avg, 'Tard')
    Tard = self.result.Avg.Tard;
end
if isfield(self.result.Avg, 'SysTard')
    SysTard = self.result.Avg.SysTard;
end
end
