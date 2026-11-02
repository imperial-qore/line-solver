function [QN,UN,RN,TN,CN,XN,totiter] = solver_mam_sync(sn, options)
% [QN,UN,RN,TN,CN,XN,TOTITER] = SOLVER_MAM_SYNC(SN, OPTIONS)
%
% The 'sync.faster' and 'sync.slower' methods: the synchronous approximation
% of an M/G/c/K station with dual bounds, QSYS_MGCK_SYNC, on the shape
% MAM_SYNC_APPLICABLE accepts. 'sync.faster' returns lower bounds on the mean
% queue length, response time and loss probability, 'sync.slower' upper ones;
% options.config.sync_phases selects the phase expansion.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[ok, why, par] = mam_sync_applicable(sn, options);
if ~ok
    line_error('LINE:unsupported:Structure', mfilename, why);
end
variant = options.method(numel('sync.')+1:end);
r = qsys_mgck_sync(par.lambda, par.c, par.K, par.svc, variant, 'nphases', par.nphases);
line_debug(options, 'Using %s: Q=%.6g, R=%.6g, ploss=%.4g, %d states', r.analyzer, ...
    r.meanQueueLength, r.meanSojournTime, r.lossProbability, r.stateSpaceSize);

M = sn.nstations;
K = sn.nclasses;
QN = zeros(M, K); UN = zeros(M, K); RN = zeros(M, K); TN = zeros(M, K);
CN = zeros(1, K); XN = zeros(1, K);
TN(par.srcIdx, 1) = r.throughput;
QN(par.qIdx, 1) = r.meanQueueLength;
UN(par.qIdx, 1) = r.utilization;
RN(par.qIdx, 1) = r.meanSojournTime;
TN(par.qIdx, 1) = r.throughput;
XN(1) = r.throughput;
CN(1) = r.meanSojournTime;
totiter = 1;
end
