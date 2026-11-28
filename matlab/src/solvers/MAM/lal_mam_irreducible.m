function tf = lal_mam_irreducible(Q)
% TF = LAL_MAM_IRREDUCIBLE(Q) whether the off-diagonal positive pattern of
% the square matrix Q forms one strongly connected component.
G = double(Q > 0);
G(1:size(G, 1)+1:end) = 0;
tf = max([conncomp(digraph(G), 'Type', 'strong'), 0]) == 1;
end
