function space_var = pollingSetFull(pinfo, space_var, c)
% SPACE_VAR = POLLINGSETFULL(PINFO, SPACE_VAR, C)
%
% Write the full polling controller vector C = [pos, swk, ctr, src, tht,
% trt_1..trt_R] into the local-variable columns of a state row, dropping the
% columns State.pollingInfo elides.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

space_var = State.pollingSet(pinfo, space_var, c(1), c(2), c(3));
if pinfo.isrc > 0
    space_var(:, pinfo.isrc) = c(4);
end
if pinfo.itht > 0
    space_var(:, pinfo.itht) = c(5);
end
R = numel(pinfo.polled);
for r=1:R
    if pinfo.itrt(r) > 0
        space_var(:, pinfo.itrt(r)) = c(5+r);
    end
end
end
