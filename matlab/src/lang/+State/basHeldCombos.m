function H = basHeldCombos(sn, codes, sir, single)
% H = BASHELDCOMBOS(SN, CODES, SIR, SINGLE)
%
% Every held-job vector (one row per vector, one column per code, at least one
% column) a true-BAS station row with in-service counts SIR (1 x R) may carry:
% per class r the jobs held across r's targets cannot exceed the class-r jobs
% in service, and a single-server station (SINGLE) holds at most one job.
% Mirrors _bas_held_combos in the native Python.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
nc = max(1, numel(codes));
H = zeros(1, nc);
for r = 1:R
    ks = [];
    for k = 1:numel(codes)
        [rk, ~, ~] = State.basDecode(sn, codes(k));
        if rk == r
            ks(end+1) = k; %#ok<AGROW>
        end
    end
    cap = 0;
    if r <= numel(sir)
        cap = round(sir(r));
    end
    if isempty(ks) || cap <= 0
        continue
    end
    splits = sub_compositions_upto(numel(ks), cap);
    Hn = zeros(size(H,1)*size(splits,1), nc);
    row = 0;
    for i = 1:size(H,1)
        for j = 1:size(splits,1)
            row = row + 1;
            Hn(row,:) = H(i,:);
            Hn(row,ks) = splits(j,:);
        end
    end
    H = Hn;
end
if single
    H = H(sum(H,2) <= 1, :);
end
end

function C = sub_compositions_upto(n, cap)
% All n-tuples of nonnegative integers with sum <= cap, lexicographic.
if n == 0
    C = zeros(1,0);
    return
end
C = zeros(0, n);
for v = 0:cap
    rest = sub_compositions_upto(n-1, cap-v);
    C = [C; v*ones(size(rest,1),1), rest]; %#ok<AGROW>
end
end
