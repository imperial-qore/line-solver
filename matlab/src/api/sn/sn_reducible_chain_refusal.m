function msg = sn_reducible_chain_refusal(sn)
% MSG = SN_REDUCIBLE_CHAIN_REFUSAL(SN)
%
% The by-name refusal of a closed chain whose (station,class) routing has more
% than one closed communicating class reachable from the reference stations, or
% '' when every closed chain has at most one.
%
% A chain is a set of CLASSES (a connected component of class switching), but a
% job moves over (stateful node, class) PAIRS. Class switching can join two
% classes into one chain while splitting their pairs into disjoint closed sets,
% e.g. class 1 at the delay switches to class 2 at the queue and back, while
% class 2 at the delay switches to class 1 at the queue and back. Jobs then
% never cross between the sets, so the population of each set is fixed by the
% initial state, whereas the product-form solvers normalize the WHOLE chain
% population over every set at once and return a stationary mixture that no
% initial state produces (test_CQN_Reduc_1: X = 0.48327 in every cell against
% the exact 0.282609 and 0.695652). The exact answer is the product form with
% one chain per closed set, which the class-based chain cannot express, so
% SolverMVA and SolverNC refuse the model instead of returning that mixture.
%
% The pairs searched are those reachable from (refstat(r), r) over the classes
% r of the chain that hold jobs; a closed set counts only if it carries routing.
% A chain holding a single job is never refused: a transient class draining
% into several closed sets then gives the absorption-weighted mixture, exactly.
%
% See also: stronglyconncomp, sn_patience_refusal,
% jline.api.sn.SnReducibleChain.refusal, python api/sn/reducible_chain.py
% sn_reducible_chain_refusal, cpp sn_reducible_chain_refusal.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

msg = '';
if ~isfield(sn, 'rt') || isempty(sn.rt) || ~isfield(sn, 'chains') || isempty(sn.chains)
    return
end
K = sn.nclasses;
A = sn.rt ~= 0;
nnodes = size(A, 1);
for c = 1:sn.nchains
    inchain = find(sn.chains(c, :));
    if isempty(inchain) || any(~isfinite(sn.njobs(inchain)))
        continue % open or mixed chain: populations are not conserved
    end
    if sum(sn.njobs(inchain)) <= 1
        % One job has no population to split: its time average is the mixture
        % of the closed sets weighted by its absorption probabilities from the
        % reference pair, which is what the visit ratios already hold
        % (cs_transient_class: 0.375/0.625, exact).
        continue
    end
    seed = [];
    for r = inchain
        if sn.njobs(r) > 0
            isf = sn.stationToStateful(sn.refstat(r));
            seed(end+1) = (isf - 1) * K + r; %#ok<AGROW>
        end
    end
    if isempty(seed)
        continue
    end
    reach = false(1, nnodes);
    reach(seed) = true;
    frontier = seed;
    while ~isempty(frontier)
        nxt = find(any(A(frontier, :), 1));
        nxt = nxt(~reach(nxt));
        reach(nxt) = true;
        frontier = nxt;
    end
    idx = find(reach);
    [I, recurrent] = stronglyconncomp(A(idx, idx));
    routed = any(A(idx, :), 2)';
    nclosed = 0;
    for s = find(recurrent)
        if any(routed(I == s))
            nclosed = nclosed + 1;
        end
    end
    if nclosed > 1
        msg = sprintf(['Chain %d splits into %d closed sets of (station,class) pairs that jobs ' ...
            'cannot move between, so each set holds a population fixed by the initial state, ' ...
            'while a chain is a set of classes whose population is normalized over all of them. ' ...
            'A reducible class-switching chain is not supported by the solver; use SolverCTMC, ' ...
            'SolverSSA or SolverJMT.'], c, nclosed);
        return
    end
end
end
