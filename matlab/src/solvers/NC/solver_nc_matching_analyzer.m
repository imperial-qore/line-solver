function [QN,UN,RN,TN,CN,XN,lG,runtime,iter,method,match] = solver_nc_matching_analyzer(sn, options) %#ok<INUSD>
% [QN,UN,RN,TN,CN,XN,LG,RUNTIME,ITER,METHOD,MATCH] = SOLVER_NC_MATCHING_ANALYZER(SN, OPTIONS)
%
% Exact analysis of an open model Source -> Matching -> Sink, the FCFM
% stochastic matching model of Comte (2022), through QSYS_MATCH_FCFM: the
% order-independent product form over the independent sets of the
% compatibility graph, renormalized over the words of length <= cap when the
% node has a finite capacity.
%
% Measures at the Matching station (row QIST):
%   QN(r) mean number of waiting class-r jobs
%   TN(r) rate at which class-r jobs leave matched
%   RN(r) QN(r) / accepted class-r arrival rate (0 for an immediate match)
%   UN    0 (no server)
% The Source row carries the offered rates. When the node has no capacity
% and the stability condition NCond fails, QN and RN are Inf (getAvg
% convention) and lG is Inf. MATCH is the QSYS_MATCH_FCFM result struct.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
tstart = tic;
why = sn_matching_refusal(sn);
if ~isempty(why)
    line_error('LINE:unsupported:Structure', mfilename, why);
end
[~, qist] = sn_is_matching_model(sn);
srcist = find(sn.nodetype(sn.stationToNode) == NodeType.Source);
M = sn.nstations;
K = sn.nclasses;
lam = sn.rates(srcist, :);
lam(~isfinite(lam) | lam < 0) = 0;
ind = sn.stationToNode(qist);
G = sn.nodeparam{ind}.compatibility;
match = qsys_match_fcfm(lam, G, sn.cap(qist));

QN = zeros(M, K); UN = zeros(M, K); RN = zeros(M, K); TN = zeros(M, K);
TN(srcist, :) = lam;
% UN stays 0: the node has no server
if match.stable
    QN(qist, :) = match.Q;
    TN(qist, :) = match.X;
    RN(qist, :) = match.W;
    lG = log(match.Z);
else
    QN(qist, lam > 0) = Inf;
    RN(qist, lam > 0) = Inf;
    TN(qist, lam > 0) = NaN;   % the matched rate of an overloaded class is not lambda
    lG = Inf;
    line_warning(mfilename, ['The Matching node is unstable: the arrival rates violate NCond ' ...
        '(lambda(I) < lambda(N(I)) for every independent set I of classes). Set a capacity with setCap.\n']);
end
CN = RN;
XN = TN(qist, :);
runtime = toc(tstart);
iter = 1;
method = 'matching';
end
