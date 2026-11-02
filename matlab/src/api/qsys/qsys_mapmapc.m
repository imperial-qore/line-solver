function result = qsys_mapmapc(D0, D1, S0, S1, c, varargin)
% QSYS_MAPMAPC Analyzes a MAP/MAP/c FCFS queue with a carried service phase.
%
% RESULT = QSYS_MAPMAPC(D0, D1, S0, S1, C) analyzes a c-server FCFS queue with:
%   D0, D1 - arrival MAP of order ma
%   S0, S1 - service MAP of order p, a CORRELATED (non-renewal) process
%   C      - number of identical servers
%
% RESULT = QSYS_MAPMAPC(..., 'maxNumComp', N) caps the number of queue length
% probabilities returned (default 500).
% RESULT = QSYS_MAPMAPC(..., 'numWMoms', K) returns K waiting-time moments
% (default 3).
%
% THE SERVICE LAW. The service MAP is ONE station-level process whose
% successive draws are chained in service-START order, idle periods included:
% each job starts in the phase the previous draw ENDED in. That is how JMT and
% both LDES engines sample a MAP service, and it is the law SolverCTMC follows
% through its pair form (solver_ctmc_mapc). A renewal reading of the marginal,
% which is what qsys_mapphc and the single-fast-server surrogate do, discards the
% autocorrelation of the service times.
%
% THE STATE SPACE. With c > 1 servers a draw can start while earlier ones are
% still running, so its landing phase must be fixed when it starts. With
% V = (-S0)\S1, a draw started in h lands in j with probability V(h,j); a busy
% server is a PAIR (i,j) of current phase i and landing j, run under S0
% conditioned on ending in j. Each level holds the MULTISET of busy pairs and
% the landing phase h of the draw started last, which is where the next draw
% starts. LDQBD_MPHC(..., CARRY=true) builds those blocks; this function lifts
% them to a MAP arrival stream and solves the level-independent QBD above level
% c matrix-geometrically, exactly as QSYS_MAPPHC does for a renewal service.
% At C = 1 the chain is the frozen-phase MAP/MAP/1 queue.
%
% Returns a struct with fields:
%   meanQueueLength    - E[N], number in system
%   meanWaitingTime    - E[Wq], time in queue
%   meanSojournTime    - E[W] = E[Wq] + E[service]
%   utilization        - rho = lambda E[service] / c, per server
%   queueLengthDist    - P(N = n), n = 0, 1, ...
%   waitingTimeMoments - E[Wq^k], k = 1..numWMoms
%   probWait           - P(Wq > 0), an arrival finds every server busy
%   phaseCount         - configurations of a repeating level (pairs x landing)
%   analyzer           - name of the analyzer used
%
% References:
%   S. Asmussen and J.R. Moller, "Calculation of the steady state waiting time
%   distribution in GI/PH/c and MAP/PH/c queues", Queueing Systems 37(1):9-29,
%   2001.
%   M. F. Neuts, "Matrix-geometric solutions in stochastic models", Johns
%   Hopkins University Press, 1981.
%
% See also qsys_mapphc, qsys_mmapmap1, ldqbd_mphc, solver_ctmc_mapc

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ip = inputParser;
addParameter(ip, 'maxNumComp', 500);
addParameter(ip, 'numWMoms', 3);
parse(ip, varargin{:});
maxNumComp = ip.Results.maxNumComp;
numWMoms = ip.Results.numWMoms;

D0 = full(D0); D1 = full(D1);
S0 = full(S0); S1 = full(S1);
c = round(c);
ma = size(D0, 1);
p = size(S0, 1);
if size(D0, 2) ~= ma || any(size(D1) ~= [ma ma])
    line_error(mfilename, 'D0 and D1 must be square and of equal order.');
end
if size(S0, 2) ~= p || any(size(S1) ~= [p p])
    line_error(mfilename, 'S0 and S1 must be square and of equal order.');
end
if c < 1
    line_error(mfilename, 'The number of servers c must be at least one.');
end

theta = qsys_mapmapc_stat(D0 + D1);
lambda = theta * D1 * ones(ma, 1);
meanService = map_mean({S0, S1});
rho = lambda * meanService / c;
if rho >= 1 - eps
    line_error(mfilename, 'The load %g of the system is not below one.', rho);
end

% Service blocks from the carried-phase construction, read at unit arrival rate:
% Q1{k+1} = LOC_k - I, Q0{k+1} = UP_k (k < c), Q2{k} = DN_k (k <= c) and
% Q2{c+1} the repeating completion that hands the server to the next job.
[Q0, Q1, Q2] = ldqbd_mphc(S0, S1, ones(1, p) / p, c, ones(1, c + 2), [], true);
LOC = cell(c + 1, 1);
UP = cell(c, 1);
DN = cell(c + 1, 1);
for k = 0:c
    LOC{k + 1} = Q1{k + 1} + eye(size(Q1{k + 1}));
    if k < c
        UP{k + 1} = Q0{k + 1};
    end
    if k > 0
        DN{k + 1} = Q2{k};
    end
end
CDEP = Q2{c + 1};
nc = size(CDEP, 1);

% Repeating QBD blocks, level = number in system >= c
Ima = eye(ma); Inc = eye(nc);
A_up = kron(D1, Inc);
A_loc = kron(D0, Inc) + kron(Ima, LOC{c + 1});
A_dn = kron(Ima, CDEP);
R = qbd_R_logred(A_dn, A_loc, A_up);

% Boundary levels 0..c, with the tail folded into level c through R
sz = zeros(c + 1, 1);
for k = 0:c
    sz(k + 1) = ma * size(LOC{k + 1}, 1);
end
off = [0; cumsum(sz)];
tot = off(end);
Q = zeros(tot, tot);
for k = 0:c
    rk = off(k + 1) + (1:sz(k + 1));
    Ick = eye(size(LOC{k + 1}, 1));
    if k < c
        Q(rk, rk) = kron(D0, Ick) + kron(Ima, LOC{k + 1});
        Q(rk, off(k + 2) + (1:sz(k + 2))) = kron(D1, UP{k + 1});
    else
        Q(rk, rk) = A_loc + R * A_dn;
    end
    if k > 0
        Q(rk, off(k) + (1:sz(k))) = kron(Ima, DN{k + 1});
    end
end
piVec = qsys_mapmapc_stat(Q);

nOp = nc * ma;
ImR = eye(nOp) - R;
piC = piVec(off(c + 1) + (1:sz(c + 1)));
massBoundary = sum(piVec(1:off(c + 1)));
massTail = piC * (ImR \ ones(nOp, 1));
piVec = piVec / (massBoundary + massTail);
piC = piVec(off(c + 1) + (1:sz(c + 1)));

% Queue length distribution
qlBnd = zeros(1, c);
for k = 0:c - 1
    qlBnd(k + 1) = sum(piVec(off(k + 1) + (1:sz(k + 1))));
end
tail = piC;
qlList = sum(tail);
acc = sum(qlBnd) + qlList;
while acc < 1 - 1e-12 && numel(qlList) < maxNumComp - c + 1
    tail = tail * R;
    qlList(end + 1) = sum(tail); %#ok<AGROW>
    acc = acc + qlList(end);
end
ql = [qlBnd, qlList];
% E[N] in closed form over the matrix-geometric tail, as in qsys_mapphc
u = ImR \ ones(nOp, 1);
meanQL = sum((0:c - 1) .* qlBnd) + piC * (c * u + R * (ImR \ u));

% Waiting time: an arrival finding j waiting waits for j+1 completions of the
% full-bank configuration process (LOC_c, CDEP), started at its arrival epoch.
Lj = kron(Ima, LOC{c + 1});
Cj = kron(Ima, CDEP);
G0 = (ImR \ kron(D1, Inc)) / lambda;
probWait = piC * G0 * ones(nOp, 1);
Iop = eye(nOp);
Kop = kron((-Lj).', Iop) - kron(Cj.', R);
wMoms = zeros(1, numWMoms);
gPrev = [];
for k = 1:numWMoms
    if k == 1
        rhs = G0;
    else
        rhs = -(k - 1) * gPrev;
    end
    g = reshape(Kop \ rhs(:), nOp, nOp);
    wMoms(k) = k * ((-1)^(k - 1)) * (piC * g * ones(nOp, 1));
    gPrev = g;
end
if numWMoms >= 1
    meanWT = wMoms(1);
else
    meanWT = meanQL / lambda - meanService;
end

result = struct();
result.meanQueueLength = meanQL;
result.meanWaitingTime = meanWT;
result.meanSojournTime = meanWT + meanService;
result.utilization = rho;
result.queueLengthDist = ql;
result.waitingTimeMoments = wMoms;
result.probWait = probWait;
result.phaseCount = nc;
result.analyzer = sprintf('LINE:MAP/MAP/%d', c);
end

function K = qsys_mapmapc_stat(G)
% Left null vector of G normalized to sum one (augmented system, as the
% R-corrected level-c block has nonzero row sums).
n = size(G, 1);
B = [G, ones(n, 1)];
y = [zeros(1, n), 1];
K = y / B;
end
