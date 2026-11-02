function [QN, UN, RN, TN, AN, WN] = solver_ln_nlp_analyzer(self)
% [QN,UN,RN,TN,AN,WN] = SOLVER_LN_NLP_ANALYZER(SELF)
%
% SolverLN method='nlp': the whole layered model as ONE nonlinear program.
%
% Every other SolverLN method decomposes the model into layers, hands each one
% to a queueing-network solver and drives the fixed point between them. This one
% does not decompose at all: the flow, composition and closure relations are
% linear constraints, the congestion and Little laws are residuals, and the lot
% is rooted by Newton (LQN_EXPORT_NLP). No submodel is built and no outer
% iteration runs. The laws are QD-AMVA (Casale, Perez and Wang, PERFORMANCE
% 2015), a multiserver being the rate r(n) = softmin(n, m); options.config.lld
% declares a further smooth multiplier per station.
%
% What this trades away against the layered fixed point: interlocking, phase 2,
% forwarding, replication, caches, open arrivals and anything else the algebraic
% form cannot state. Those are refused BY NAME (LINE:unsupported:NlpExport), not
% silently dropped. AND-fork/join is refused by default and carried by
% options.config.nlp_fork='exp' under the exponential-branch closure.
%
% Returns the six (nidx x 1) ensemble arrays in getEnsembleAvg's convention:
%   processor   Util only, the sum of the shares its activities hold
%   task        Tput, QLen, Util summed over its entries and activities, ResidT
%               the host residence its activities accumulate
%   entry       Tput X(e), RespT S(e), QLen X(e)*S(e), Util of its activities
%   activity    Tput X(a), RespT W(a) + sum_c y(c)*R(c), QLen X(a)*RespT,
%               ResidT v(a)*W(a)
% and NaN everywhere else, ArvR included, which is the layered path's NaN mask.
% Twin of python solver_ln_nlp_analyzer.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[P, ~, ~, x] = ln_nlp_program(self);
obj = P.objective(x);
% a root of the square system is this method's counterpart of the layered fixed
% point converging, and is reported through the same flag
self.hasconverged = P.solved(x);
if ~self.hasconverged
    line_warning(mfilename, ['method=''nlp'' did not reach a root of the QD-AMVA laws ' ...
        '(objective %.3e over %d residuals); the reported means satisfy the linear ' ...
        'relations but not every congestion law. solve() already escalated the warm ' ...
        'start to 100 sweeps, so raise options.config.nlp_warm past that to start it ' ...
        'further along.\n'], obj, P.NRES);
end
% kept for inspection, the way the layered path keeps its per-layer results
self.nlp_solution = x;
self.nlp_objective = obj;
[QN, UN, RN, TN, AN, WN] = mapToLqn(self, P, x);
end

function [QN, UN, RN, TN, AN, WN] = mapToLqn(self, P, x)
% Element i of a program block is absolute LQN index shift + i, the program
% numbering hosts, tasks, entries, activities and calls in struct order.
lqn = self.lqn;
n = lqn.nidx;
QN = nan(n, 1); UN = nan(n, 1); RN = nan(n, 1);
TN = nan(n, 1); AN = nan(n, 1); WN = nan(n, 1);
hshift = 0;
if isfield(lqn, 'hshift') && ~isempty(lqn.hshift)
    hshift = lqn.hshift;
end
blk = @(name) x(P.OFFSET.(name) + (1:P.BLOCKS{strcmp(P.BLOCKS(:, 1), name), 2}));
Xe = blk('Xe'); Xa = blk('Xa'); W = blk('W'); S = blk('S'); R = blk('R');

utila = zeros(P.NA, 1);
for a = 1:P.NA
    h = P.TASK_HOST(P.ACT_TASK(a));
    busy = P.ACT_DEMAND(a) * Xa(a);
    % a delay reports the mean number busy, a finite pool the fraction of its
    % REACHABLE servers (HOST_MAXMULT), as the layered methods divide by
    if P.HOST_DELAY(h)
        utila(a) = busy;
    else
        utila(a) = busy / P.HOST_MAXMULT(h);
    end
    resp = W(a);
    for c = P.CALLS_OF_ACT{a}
        resp = resp + P.CALL_MEAN(c) * R(c);
    end
    aidx = lqn.ashift + a;
    TN(aidx) = Xa(a);
    RN(aidx) = resp;
    QN(aidx) = Xa(a) * resp;
    UN(aidx) = utila(a);
    WN(aidx) = P.ACT_VISITS(a) * W(a);
end
for e = 1:P.NE
    eidx = lqn.eshift + e;
    TN(eidx) = Xe(e);
    RN(eidx) = S(e);
    QN(eidx) = Xe(e) * S(e);
    UN(eidx) = sum(utila(P.ACT_ENTRY == e));
end
for t = 1:P.NT
    tidx = lqn.tshift + t;
    ents = P.ENTRIES_OF_TASK{t};
    acts = find(P.ACT_TASK == t);
    TN(tidx) = sum(Xe(ents));
    QN(tidx) = sum(Xe(ents) .* S(ents));
    UN(tidx) = sum(utila(acts));
    WN(tidx) = sum(P.ACT_VISITS(acts)' .* W(acts));
end
for h = 1:P.NH
    UN(hshift + h) = sum(utila(P.ACTS_OF_HOST{h}));
end

% AN IGNORED ELEMENT IS IDLE, NOT UNDEFINED: zero every measure its kind has
% and keep NaN where its kind has none, as getEnsembleAvg does on the layered
% path (in its post-swap column names)
if ~isempty(self.ignore)
    for idx = find(self.ignore(:))'
        UN(idx) = 0;
        AN(idx) = NaN;
        switch lqn.type(idx)
            case LayeredNetworkElement.PROCESSOR
                QN(idx) = NaN; RN(idx) = NaN; WN(idx) = NaN; TN(idx) = NaN;
            case LayeredNetworkElement.TASK
                QN(idx) = 0; RN(idx) = NaN; WN(idx) = 0; TN(idx) = 0;
            case LayeredNetworkElement.ENTRY
                QN(idx) = 0; RN(idx) = 0; WN(idx) = NaN; TN(idx) = 0;
            case LayeredNetworkElement.ACTIVITY
                QN(idx) = 0; RN(idx) = 0; WN(idx) = 0; TN(idx) = 0;
        end
    end
end
end
