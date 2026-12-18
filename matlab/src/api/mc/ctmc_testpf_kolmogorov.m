function pf = ctmc_testpf_kolmogorov(Q)
% PF = CTMC_TESTPF_KOLMOGOROV(Q)
%
% Kolmogorov's reversibility criterion used as a product-form test: an
% irreducible chain is reversible iff, for every simple cycle c0 -> c1 -> ...
% -> c0, the product of the rates around the cycle equals the product around
% the reverse cycle, both taken on the SAME generator (relative gap 1e-6).
% Negative off-diagonals are clipped and the diagonal is reset to close the
% rows before the test.
%
% The cost is exponential in the number of states (every simple cycle through
% every edge is enumerated); apply it to small chains only.
%
% Twins: JAR jline.api.mc.Ctmc_testpf_kolmogorov.ctmc_testpf_kolmogorov,
% C++ line/api/mc/ctmc_testpf_kolmogorov.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
n = size(Q,1);
Qn = full(Q);
off = Qn - diag(diag(Qn));
off(off<0) = 0;
Qn = off - diag(sum(off,2));
A = (off > 0);
pf = true;
for start = 1:n
    for target = 1:n
        if target ~= start && A(target,start)
            cycles = kolmogorov_paths(A, true(1,n), [], start, target);
            for c = 1:numel(cycles)
                cyc = [cycles{c}, start];
                q = 1;
                qr = 1;
                for i = 1:(numel(cyc)-1)
                    q = q * Qn(cyc(i), cyc(i+1));
                    qr = qr * Qn(cyc(i+1), cyc(i));
                end
                if q == 0
                    continue;
                end
                if abs(q - qr) / abs(q) > 1e-6
                    pf = false;
                    return;
                end
            end
        end
    end
end
end

function paths = kolmogorov_paths(adj, nodes, currentPath, start, target)
% All simple paths from START to TARGET in ADJ over the unused NODES.
paths = {};
nodes(start) = false;
newPath = [currentPath, start];
if start == target
    paths = {newPath};
    return;
end
children = find(adj(start,:) & nodes);
for k = 1:numel(children)
    sub = kolmogorov_paths(adj, nodes, newPath, children(k), target);
    paths = [paths, sub]; %#ok<AGROW>
end
end
