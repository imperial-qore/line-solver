%{
%{
 % @file pfqn_mvams.m
 % @brief General-purpose MVA for mixed networks with multiserver nodes.
%}
%}

%{
%{
 % @brief General-purpose MVA for mixed networks with multiserver nodes.
 % @fn pfqn_mvams(lambda, L, N, Z, mi, S)
 % @param lambda Arrival rate vector.
 % @param L Service demand matrix.
 % @param N Population vector.
 % @param Z Think time vector.
 % @param mi Queue replication factors (default: ones).
 % @param S Number of servers per station (default: ones).
 % @return XN System throughput.
 % @return QN Mean queue lengths.
 % @return UN Per-class utilization (M x R), U(i,r) = X(r)*L(i,r)/S(i), on every branch.
 % @return CN Residence times (M x R), as in PFQN_MVA.
 % @return lG Logarithm of normalizing constant.
%}
%}
function [XN,QN,UN,CN,lG]=pfqn_mvams(lambda,L,N,Z,mi,S)
% [XN,QN,UN,CN,LOGG]=PFQN_MVAMS(LAMBDA,L,N,Z,MI,S)
%
% Standard arrival theorem throughout. For the interlocked-flow correction of
% Franks (1999), Ch. 4, Eq. (4.7), call PFQN_MVAMS_ILOCK instead.

% this is a general purpose script to handle mixed qns with multi-server nodes
% S(i) number of servers in station i
[M,R]=size(L); % get number of queues (M) and classes (R)
Ntot = 0;
hasOpenClasses = false;
for r = 1:R
    if isinf(N(r))
        hasOpenClasses = true;
    else
        Ntot = Ntot + N(r);
    end
end
if nargin<6 %~exist('S','var')
    S = ones(M,1);
end
if nargin<5 %~exist('mi','var')
    mi = ones(M,1);
end
if isempty(Z)
    Z = zeros(1,R);
elseif size(Z,1) > 1
    % Sum think times across multiple delay stations
    Z = sum(Z,1);
end
hasMultiServer = false;
for ist = 1:M
    if isfinite(S(ist)) && S(ist) > 1
        hasMultiServer = true;
        break;
    end
end

if ~hasMultiServer % if no multi-server nodes
    if hasOpenClasses % open or mixed model
        [XN,QN,UN,CN,lG] = pfqn_mvamx(lambda,L,N,Z,mi);
    else % closed model
        [XN,QN,UN,CN,lG] = pfqn_mva(L,N,Z,mi);
    end
else % if the model has multi-server nodes
    if hasOpenClasses % open or mixed model
        if max(mi) == 1
            lG = NaN; % NC not available in this case
            [XN,QN,UN,CN] = pfqn_mvaldms(lambda,L,N,Z,S);
        else
            line_error('LINE:unsupported:Structure', mfilename,'Queue replicas not available in exact MVA for mixed models.');
        end
    else
        % Reiser (1981) limited queue-dependent MVA: marginals only up to
        % c_i-1, two population levels in memory, p_i(0|n) from the
        % complement system rather than by subtraction. It returns the
        % (M x R) residence time of the PFQN_MVA contract and honours MI as
        % PFQN_MVA does (replicas). Its UN is the per-station busy probability
        % 1-p_i(0|N) (M x 1); this dispatcher returns the per-class
        % utilization U(i,r) = X(r)*L(i,r)/S(i) on every branch instead, the
        % (M x R) quantity PFQN_MVALDMS returns on the mixed branch.
        [XN,QN,~,CN,lG] = pfqn_mvams_closed(L,N,Z,mi,S);
        UN = repmat(XN(:)',M,1) .* L ./ repmat(S(:),1,R);
    end
end
return
end
