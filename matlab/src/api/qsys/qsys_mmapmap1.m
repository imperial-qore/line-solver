function result = qsys_mmapmap1(D, svc, varargin)
% QSYS_MMAPMAP1 Analyzes a MMAP[K]/MAP[K]/1 FCFS queue with carried service phases.
%
% RESULT = QSYS_MMAPMAP1(D, SVC) analyzes a single-server FCFS queue with:
%   D   - marked arrival process {D0, D1_1, ..., D1_K} (BUTools layout)
%   SVC - 1 x K cell, SVC{k} = {S0, S1} the service MAP of class k
%
% RESULT = QSYS_MMAPMAP1(..., 'carry', TF) gives per class whether its service
% phase is carried (default: every class whose MAP is not renewal).
%
% THE SERVICE LAW. Each class owns ONE service process whose successive draws
% are chained in the start order of THAT class: a class-k job starts in the
% phase the previous class-k draw ended in, however long ago and whatever was
% served in between. That is how JMT and both LDES engines sample a MAP service
% (one stateful sampler per station and class), and the law SolverCTMC follows
% through the per-class carried-phase local variable. A renewal class keeps its
% marginal phase-type law, which is exact for it.
%
% THE REDUCTION. Under FCFS at one server the service-start order IS the
% arrival order, so the next draw of class k can be decided at the ARRIVAL of
% the job it belongs to. With V_k = (-S0)\S1, a draw started in h ends in j with
% probability V_k(h,j), and conditioned on (h,j) its duration is phase type: S0
% restricted to the phases i with V_k(i,j) > 0, moved by the Doob transform
% S0(i,i')V_k(i',j)/V_k(i,j) and started in h. So the queue is a MMAP[K']/PH[K']/1
% FCFS queue whose arrival environment is (arrival phase, carried phase of every
% carried class) and whose marks are (k, h, j): a class-k arrival in carried
% phase h moves that class's coordinate to j with weight V_k(h,j) and brings a
% job whose service is the conditioned law above. MMAPPH1FCFS (He, 2012) solves
% that queue exactly, and the class measures are the sums over the class's
% marks. The reduction adds no approximation: it only relabels when the landing
% phase of each draw is sampled.
%
% Returns a struct with fields:
%   meanQueueLength  - 1 x K, E[N_k], number of class-k jobs in system
%   meanSojournTime  - 1 x K, E[W_k], by Little's law from the arrival rates
%   arrivalRate      - 1 x K class arrival rates
%   carry            - 1 x K, the classes whose service phase is carried
%   markCount        - number of marks of the lifted MMAP
%   analyzer         - name of the analyzer used
%
% References:
%   Q. He, "Analysis of a continuous time SM[K]/PH[K]/1/FCFS queue: Age
%   process, sojourn times, and queue lengths", Journal of Systems Science and
%   Complexity, 25(1):133-155, 2012.
%
% See also qsys_mapmapc, MMAPPH1FCFS, solver_ctmc_mapc

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

K = numel(D) - 1;
if numel(svc) ~= K
    line_error(mfilename, 'SVC must give one service MAP per arrival mark (%d).', K);
end
ip = inputParser;
addParameter(ip, 'carry', []);
parse(ip, varargin{:});
carry = ip.Results.carry;

D0 = full(D{1});
ma = size(D0, 1);
lamk = zeros(1, K);
piA = map_prob({D0, full(sum(cat(3, D{2:end}), 3))});
for k = 1:K
    lamk(k) = piA * full(D{k + 1}) * ones(ma, 1);
end
if isempty(carry)
    carry = false(1, K);
    for k = 1:K
        carry(k) = lamk(k) > 0 && ~qsys_mmapmap1_isrenewal(svc{k}{1}, svc{k}{2});
    end
end
% A class that never arrives draws no service, so it has nothing to carry
carry = logical(carry(:).') & (lamk > 0);

% Carried coordinates: one factor of the memory space per carried class
pk = ones(1, K);
for k = find(carry)
    pk(k) = size(svc{k}{1}, 1);
end
cidx = find(carry);
P = prod(pk(cidx));

DL = {kron(D0, eye(P))};
sigmaL = {};
SL = {};
markClass = [];
for k = 1:K
    S0 = full(svc{k}{1});
    S1 = full(svc{k}{2});
    if ~carry(k)
        DL{end + 1} = kron(full(D{k + 1}), eye(P)); %#ok<AGROW>
        sigmaL{end + 1} = map_pie({S0, S1}); %#ok<AGROW>
        SL{end + 1} = S0; %#ok<AGROW>
        markClass(end + 1) = k; %#ok<AGROW>
        continue;
    end
    p = pk(k);
    V = (-S0) \ S1;
    V(abs(V) < 1e-14) = 0;
    for h = 1:p
        for j = 1:p
            if V(h, j) <= 0
                continue;
            end
            % carried coordinate of class k moves h -> j, the others stay
            E = 1;
            for kk = cidx
                if kk == k
                    Ek = zeros(p);
                    Ek(h, j) = V(h, j);
                else
                    Ek = eye(pk(kk));
                end
                E = kron(E, Ek);
            end
            Jset = find(V(:, j) > 0).';
            nJ = numel(Jset);
            G = zeros(nJ);
            for a = 1:nJ
                i = Jset(a);
                G(a, a) = S0(i, i);
                for b = 1:nJ
                    if b == a, continue; end
                    i2 = Jset(b);
                    G(a, b) = S0(i, i2) * V(i2, j) / V(i, j);
                end
            end
            sig = zeros(1, nJ);
            sig(Jset == h) = 1;
            DL{end + 1} = kron(full(D{k + 1}), E); %#ok<AGROW>
            sigmaL{end + 1} = sig; %#ok<AGROW>
            SL{end + 1} = G; %#ok<AGROW>
            markClass(end + 1) = k; %#ok<AGROW>
        end
    end
end

Qm = cell(1, numel(markClass));
[Qm{:}] = MMAPPH1FCFS(DL, sigmaL, SL, 'ncMoms', 1);
Qm = cell2mat(Qm);
Qk = zeros(1, K);
for m = 1:numel(markClass)
    Qk(markClass(m)) = Qk(markClass(m)) + Qm(m);
end
Wk = zeros(1, K);
for k = 1:K
    if lamk(k) > 0
        Wk(k) = Qk(k) / lamk(k);
    end
end

result = struct();
result.meanQueueLength = Qk;
result.meanSojournTime = Wk;
result.arrivalRate = lamk;
result.carry = carry;
result.markCount = numel(markClass);
result.analyzer = sprintf('LINE:MMAP[%d]/MAP[%d]/1', K, K);
end

function tf = qsys_mmapmap1_isrenewal(S0, S1)
% D1 = (-D0 e) alpha to within tolerance, as mam_is_renewal_map.
ns = size(S0, 1);
if ns == 1
    tf = true;
    return;
end
tExit = S1 * ones(ns, 1);
alpha = map_pie({S0, S1});
tf = norm(S1 - tExit * alpha, 'fro') < 1e-9 * max(1, norm(S1, 'fro'));
end
