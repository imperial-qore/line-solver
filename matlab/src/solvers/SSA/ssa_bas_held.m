function [heldOut, heldIn] = ssa_bas_held(sn, tranSysState)
% [HELDOUT, HELDIN] = SSA_BAS_HELD(SN, TRANSYSSTATE)
% Time-averaged true-BAS held jobs, per (station, class), read off the sampled path.
%
% A true-BAS blocking station keeps a completed job that its full destination
% refused in the held-job block at the tail of its local state, one counter per
% target code (State.basCodes): class r held for station jst, where it will
% enter as class s. State.toMarginal counts such a job at the HOLDING station.
% SolverCTMC attributes it to its destination instead (solver_ctmc_analyzer,
% BUG-110), and this is the sample-path twin: HELDOUT(ist,r) is the mean number
% of class-r jobs station ist holds, to be taken off QLen there, and
% HELDIN(jst,s) the same jobs to be added to QLen at their destination.
% TRANSYSSTATE{1} is the cumulative time and TRANSYSSTATE{1+isf} the state of
% stateful node isf over each step. Both outputs are all-zero for a model
% without true BAS.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations;
K = sn.nclasses;
heldOut = zeros(M,K);
heldIn = zeros(M,K);
if ~isfield(sn,'isbasblocking') || isempty(sn.isbasblocking) || ~any(sn.isbasblocking(:) == 1) ...
        || ~iscell(tranSysState) || numel(tranSysState) < 2 || isempty(tranSysState{1})
    return
end
cumt = tranSysState{1}(:);
dt = [cumt(1); diff(cumt)];
T = sum(dt);
if T <= 0
    return
end
for ist = 1:M
    ind = sn.stationToNode(ist);
    if numel(sn.isbasblocking) < ind || sn.isbasblocking(ind) ~= 1
        continue
    end
    codes = State.basCodes(sn, ind);
    if isempty(codes)
        continue
    end
    isf = sn.nodeToStateful(ind);
    X = tranSysState{1+isf};
    % the buffer may have grown on the left only, so the block keeps its
    % position relative to the right edge of the row
    bcols = State.basBlockCols(sn, ind, size(X,2));
    bmean = (dt' * X(:,bcols)) / T;
    for kk = 1:numel(codes)
        [rHeld, jst, sDest] = State.basDecode(sn, codes(kk));
        heldOut(ist,rHeld) = heldOut(ist,rHeld) + bmean(kk);
        heldIn(jst,sDest) = heldIn(jst,sDest) + bmean(kk);
    end
end
end
