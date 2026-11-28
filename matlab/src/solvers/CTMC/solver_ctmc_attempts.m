function [sn, found] = solver_ctmc_attempts(sn)
% [SN, FOUND] = SOLVER_CTMC_ATTEMPTS(SN)
%
% Prepare SolverCTMC's own struct copy for the retrial stations with a finite
% number of attempts (Queue.setRetrial(jobclass, delay, maxAttempts),
% maxAttempts > 0). MATLAB twin of ctmc_retrial_attempts in the Python
% state/retrial_attempts.py.
%
% LDES semantics: an arriving job that finds every server busy joins the
% orbit with no attempts made; each retry that finds every server busy counts
% one more, and a job that has failed maxAttempts retries is lost. The orbit
% stays where the unlimited retrial keeps it (class tokens in the buffer); the
% station row ends with maxAttempts counters, n(a) = orbiting jobs that have
% failed a-1 retries, which sum to the orbit size, declared in the shared
% controller column 2R+1 of sn.nvars. The lattice generator enumerates every
% composition of each row's orbit size (State.fromMarginal); an initial orbit
% is placed at level 1. Under the LINEAR policy level a retries at rate
% n(a)*retrialMu (State.afterEventExt).
%
% solver_ctmc_state_supports admits it only for an OPEN class under the
% LINEAR policy, with persistent customers and no orbital search; another
% controller block on the station is refused here.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

found = false;
R = sn.nclasses;
if ~isfield(sn,'retrialProc') || isempty(sn.retrialProc) || ~isfield(sn,'retrialMaxAttempts') ...
        || isempty(sn.retrialMaxAttempts)
    return
end
for ist = 1:sn.nstations
    ind = sn.stationToNode(ist);
    for r = 1:R
        if isempty(sn.retrialProc{ist,r}) || sn.retrialMaxAttempts(ist,r) <= 0
            continue
        end
        if any(sn.nvars(ind, (2*R+1):end) ~= 0)
            line_error('LINE:unsupported:Retrial', mfilename, sprintf(['SolverCTMC does not combine a finite ' ...
                'maxAttempts with another station controller at %s. Use SolverLDES.'], sn.nodenames{ind}));
        end
        M = sn.retrialMaxAttempts(ist,r);
        info = struct('ist', ist, 'cls', r, 'M', M, 'mu', sn.retrialMu(ist,r));
        if ~isfield(sn,'ctmcstate') || numel(sn.ctmcstate) < sn.nnodes
            sn.ctmcstate = cell(sn.nnodes, 1);
        end
        ext = sn.ctmcstate{ind};
        if isempty(ext), ext = struct(); end
        ext.attempts = info;
        sn.ctmcstate{ind} = ext;
        isf = sn.nodeToStateful(ind);
        if ~isempty(sn.state) && numel(sn.state) >= isf && ~isempty(sn.state{isf})
            st = sn.state{isf};
            [~, nir, sir] = State.toMarginal(sn, ind, st(1,:));
            blk = zeros(size(st,1), M);
            blk(:,1) = round(nir(r) - sir(r));
            sn.state{isf} = [st, blk];
        end
        sn.nvars(ind, 2*R+1) = M;
        found = true;
        break
    end
end
end
