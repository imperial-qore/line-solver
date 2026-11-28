function n = lal_scc_count(G)
% N = LAL_SCC_COUNT(G) number of strongly connected components of the
% directed graph with an edge i -> j wherever G(i,j) ~= 0 and i ~= j.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
G = double(full(G) ~= 0);
G(1:size(G, 1)+1:end) = 0;
n = max(conncomp(digraph(G), 'Type', 'strong'));
end
