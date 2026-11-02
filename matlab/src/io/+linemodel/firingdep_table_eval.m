function v = firingdep_table_eval(M, slotIdx, map, cutoffs)
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
P = size(slotIdx, 1);
c = zeros(1, P);
for s = 1:P
    c(s) = round(M(slotIdx(s,1), slotIdx(s,2)));
end
c(c < 0) = 0;
if ~isempty(cutoffs)
    m = min(numel(c), numel(cutoffs));
    c(1:m) = min(c(1:m), cutoffs(1:m));
end
k = linemodel.cd_state_key(c);
if isKey(map, k)
    v = map{k};
else
    v = 1;   % a marking absent from the table is neutral (no dependence)
end
end
