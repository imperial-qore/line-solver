function [nr, free] = basFree(sn, ind, codes, curvec, h, class_a)
% [NR, FREE] = BASFREE(SN, IND, CODES, CURVEC, H, CLASS_A)
%
% Class CLASS_A jobs in service NR at the true-BAS station IND in the local
% row CURVEC, and how many of them are still being served (FREE = NR minus
% the class-CLASS_A jobs held in the block H).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

[~, ~, sir] = State.toMarginal(sn, ind, curvec);
nr = sir(class_a);
held = 0;
for k = 1:numel(codes)
    [rk, ~, ~] = State.basDecode(sn, codes(k));
    if rk == class_a
        held = held + h(k);
    end
end
free = nr - held;
end
