%{
%{
 % @file pfqn_mvams_ilock.m
 % @brief MVA entry point for models carrying the interlocked-flow correction.
%}
%}

%{
%{
 % @brief MVA entry point for models carrying the interlocked-flow correction.
 % @fn pfqn_mvams_ilock(lambda, L, N, Z, mi, S, IL)
 % @param lambda Arrival rate vector.
 % @param L Service demand matrix.
 % @param N Population vector.
 % @param Z Think time vector.
 % @param mi Queue replication factors (default: ones).
 % @param S Number of servers per station (default: ones).
 % @param IL Interlock matrix (R x R), see PFQN_MVA_ILOCK.
 % @return XN System throughput.
 % @return QN Mean queue lengths.
 % @return UN Utilization.
 % @return CN Residence times (M x R).
 % @return lG Always NaN.
%}
%}
function [XN,QN,UN,CN,lG]=pfqn_mvams_ilock(lambda,L,N,Z,mi,S,IL)
% [XN,QN,UN,CN,LOGG]=PFQN_MVAMS_ILOCK(LAMBDA,L,N,Z,MI,S,IL)
%
% The interlock is defined only for closed single-server models, so this is the
% one shape accepted here; anything else is refused rather than served without
% the correction. Models with no interlock go to PFQN_MVAMS.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[M,R]=size(L); % get number of queues (M) and classes (R)
hasOpenClasses = false;
for r = 1:R
    if isinf(N(r))
        hasOpenClasses = true;
    end
end
if nargin<7 || isempty(IL)
    line_error(mfilename,'an interlock matrix is required; use pfqn_mvams for the standard arrival theorem');
end
if nargin<6 %~exist('S','var')
    S = ones(M,1);
end
if nargin<5 %~exist('mi','var')
    mi = ones(M,1);
end
if nargin<4 %~exist('Z','var')
    Z = zeros(1,R);
end

hasMultiServer = false;
for ist = 1:M
    if isfinite(S(ist)) && S(ist) > 1
        hasMultiServer = true;
        break;
    end
end
if hasOpenClasses || hasMultiServer
    line_error(mfilename,'the interlock correction is available in exact MVA for closed single-server models only; use an AMVA method for this model.');
end
if any(lambda ~= 0)
    line_error(mfilename,'the interlock correction is available in exact MVA for closed single-server models only; use an AMVA method for this model.');
end

% An infinite-server row is a delay: its residence time is its demand whatever
% the queue, so it is folded into the think time and the interlocked recursion
% runs on the queueing rows only, as PFQN_MVAMS_CLOSED treats an Inf server
% count. Its rows are rebuilt afterwards: C = L, Q = X*L and, as in the
% PFQN_MVAMS contract U(i,r) = X(r)*L(i,r)/S(i), U = 0.
infRows = isinf(S(:))';
if any(infRows)
    if isvector(Z) && size(Z,2)~=R
        Z = Z(:)';
    end
    Z = sum([Z; L(infRows,:)],1);
    mi = mi(:);
    [XNq,QNq,UNq,CNq,lG] = pfqn_mva_ilock(L(~infRows,:),N,Z,mi(~infRows),IL);
    XN = XNq;
    if isempty(XN)
        QN = QNq; UN = UNq; CN = CNq;
        return
    end
    nInf = sum(infRows);
    QN = zeros(M,R); UN = zeros(M,R); CN = zeros(M,R);
    QN(~infRows,:) = QNq;
    UN(~infRows,:) = UNq;
    CN(~infRows,:) = CNq;
    CN(infRows,:) = L(infRows,:);
    QN(infRows,:) = repmat(XN(:)',nInf,1) .* L(infRows,:);
else
    [XN,QN,UN,CN,lG] = pfqn_mva_ilock(L,N,Z,mi,IL);
end
end
