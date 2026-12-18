function [b, lG, lH] = getAvgBusyPeriod(self, stations, n)
% [B,LG,LH] = GETAVGBUSYPERIOD(STATIONS, N)
%
% Mean duration of the busy period of order N for the subnetwork made of
% STATIONS, that is the time from the instant a job entering the subnetwork
% finds N-1 jobs in it up to the next instant when fewer than N remain.
%
% Input:
%   stations - stations forming the subnetwork, as objects, names, or station
%              indexes; must be a non-empty proper subset of the stations
%   n        - busy period order(s), 1 <= n <= population for a closed model
%
% Output:
%   b  - mean busy period duration(s), same size as n
%   lG - log normalizing constants of the subnetwork, orders 0,1,...
%   lH - log normalizing constants of the complement (closed models only)
%
% H. Daduna, "Busy Periods for Subnetworks in Stochastic Networks: Mean Value
% Analysis", J. ACM 35(3), 1988. The result is exact on the single-chain
% product-form class and, by the insensitivity of Section 5 of that paper,
% depends on the service processes only through their mean rates. A multichain
% model takes the Section 5 extension (PFQN_BUSYP_MULTICLASS): the order counts
% the jobs of every chain, and lG/lH are then indexed by the population lattice.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if GlobalConstants.DummyMode
    b = NaN; lG = []; lH = [];
    return
end

sn = self.model.getStruct(false);

% station indexes of the subnetwork
subnet = zeros(1, numel(stations));
for t = 1:numel(stations)
    if isnumeric(stations)
        subnet(t) = stations(t);
    else
        if iscell(stations)
            st = stations{t};
        else
            st = stations(t);
        end
        if ischar(st) || isstring(st)
            subnet(t) = sn.nodeToStation(self.model.getNodeIndex(char(st)));
        else
            subnet(t) = sn.nodeToStation(st.index);
        end
    end
end

[~, STchain, Vchain, ~, Nchain] = sn_get_demands_chain(sn);
[rtst, Vst] = sn_rt_stations(sn);
if sn.nchains > 1
    % Section 5 of Daduna (1988): the level set counts the jobs of every chain
    % and pfqn_busyp_multiclass evaluates it over the per-chain lattice
    [b, lG, lH] = busyp_multichain(sn, subnet, n, STchain, Vchain, Nchain, rtst, Vst);
    return
end
M = sn.nstations;
K = sn.nclasses;

% station-to-station routing of the chain: the class-level probabilities
% weighted by the class visits, which is exact because it is a flow balance
Pst = zeros(M, M);
for i = 1:M
    for j = 1:M
        blk = rtst((i-1)*K + (1:K), (j-1)*K + (1:K));
        Pst(i,j) = Vst(i,:) * sum(blk, 2);
    end
end
Vtot = sum(Vst, 2)';
nz = Vtot > 0;
Pst(nz,:) = Pst(nz,:) ./ Vtot(nz)';

% mu(j,k): the load-dependent rate of station j holding k jobs. STchain is the
% chain mean service time, lldscaling (or min(k,c), k for an infinite server)
% is the dimensionless speedup.
lld = sn.lldscaling;
nservers = sn.nservers;
    function r = ratefun(j, kvec)
        % same precedence as solver_ncld: the infinite server first, then the
        % declared load-dependent scaling, then the multiserver staircase. A
        % scaling table shorter than kvec keeps its last entry.
        if isinf(nservers(j))
            scale = kvec;
        elseif ~isempty(lld)
            scale = lld(j, min(kvec, size(lld,2)));
        else
            scale = min(kvec, nservers(j));
        end
        r = scale / STchain(j);
    end

isOpen = ~isfinite(Nchain(1));
if isOpen
    % the Source is not a node of the Jackson network of the paper: its outflow
    % is the external stream gamma
    source = find(sn.nodetype(sn.stationToNode) == NodeType.Source, 1);
    if isempty(source)
        line_error('LINE:input:Model', mfilename, 'An open model must own a Source station.');
    end
    if any(subnet == source)
        line_error('LINE:input:Argument', mfilename, 'The Source cannot belong to the subnetwork.');
    end
    lambda = sum(sn.rates(source, ~isnan(sn.rates(source,:))));
    keep = setdiff(1:M, source);
    remap = zeros(1, M);
    remap(keep) = 1:numel(keep);
    alpha = lambda * Vchain(keep)' / Vchain(source);
    gamma = lambda * Pst(source, keep);
    P = Pst(keep, keep);
    murows = @(j, kvec) ratefun(keep(j), kvec);
    [b, lG, lH] = pfqn_busyp(alpha, murows, P, Inf, remap(subnet), n, gamma);
else
    alpha = Vchain(:)';
    murows = @(j, kvec) ratefun(j, kvec);
    [b, lG, lH] = pfqn_busyp(alpha, murows, Pst, Nchain(1), subnet, n);
end
end

function [b, lG, lH] = busyp_multichain(sn, subnet, n, STchain, Vchain, Nchain, rtst, Vst)
% Multichain arm. Each chain carries its own station routing (the class blocks
% of its classes weighted by their visits, a flow balance), visit ratios and
% rates; the load-dependent scaling is shared, in the solver_ncld precedence
% (infinite server, lldscaling, min(k,c)). An open chain enters through its
% Source, which is dropped from the node set as in the single-chain arm.
M = sn.nstations;
K = sn.nclasses;
C = sn.nchains;
Pc = cell(1, C);
for c = 1:C
    inchain = sn.inchain{c};
    Pr = zeros(M, M);
    for i = 1:M
        vtot = sum(Vst(i, inchain));
        if vtot <= 0
            continue
        end
        for j = 1:M
            blk = rtst((i-1)*K + inchain, (j-1)*K + (1:K));
            Pr(i,j) = Vst(i, inchain) * sum(blk, 2) / vtot;
        end
    end
    Pc{c} = Pr;
end
mu = zeros(M, C);
pos = STchain > 0 & isfinite(STchain);
mu(pos) = 1 ./ STchain(pos);

isOpenChain = ~isfinite(Nchain);
nservers = sn.nservers(:);
lld = sn.lldscaling;
% width of the scaling table: a narrower table repeats its last column, which
% is exact for a saturating server and, past this width, negligible for an
% infinite server holding open jobs (rho^k/k!)
finNs = nservers(isfinite(nservers));
W = max([1, sum(Nchain(~isOpenChain)), max([1; finNs]), size(lld, 2)]);
if any(isOpenChain) && any(isinf(nservers))
    W = W + 8192;
end
kk = 1:W;
phi = ones(M, W);
for j = 1:M
    if isinf(nservers(j))
        phi(j,:) = kk;
    elseif ~isempty(lld)
        phi(j,:) = lld(j, min(kk, size(lld, 2)));
    else
        phi(j,:) = min(kk, nservers(j));
    end
end

if ~any(isOpenChain)
    [b, lG, lH] = pfqn_busyp_multiclass(Vchain, mu, Pc, Nchain, subnet, n, [], phi);
    return
end
source = find(sn.nodetype(sn.stationToNode) == NodeType.Source, 1);
if isempty(source)
    line_error('LINE:input:Model', mfilename, 'An open model must own a Source station.');
end
if any(subnet == source)
    line_error('LINE:input:Argument', mfilename, 'The Source cannot belong to the subnetwork.');
end
keep = setdiff(1:M, source);
remap = zeros(1, M);
remap(keep) = 1:numel(keep);
alpha = zeros(numel(keep), C);
gamma = zeros(numel(keep), C);
for c = 1:C
    if isOpenChain(c)
        rates = sn.rates(source, sn.inchain{c});
        lambda = sum(rates(~isnan(rates)));
        alpha(:,c) = lambda * Vchain(keep, c) / Vchain(source, c);
        gamma(:,c) = lambda * Pc{c}(source, keep)';
    else
        alpha(:,c) = Vchain(keep, c);
    end
end
Pk = cell(1, C);
for c = 1:C
    Pk{c} = Pc{c}(keep, keep);
end
[b, lG, lH] = pfqn_busyp_multiclass(alpha, mu(keep,:), Pk, Nchain, remap(subnet), n, gamma, phi(keep,:));
end
