function c = pollingGetFull(pinfo, space_var, srvclass)
% C = POLLINGGETFULL(PINFO, SPACE_VAR, SRVCLASS)
%
% Read the full polling controller vector [pos, swk, ctr, src, tht,
% trt_1..trt_R] out of the local-variable columns of a single state row.
% SRVCLASS is the class in the service facility, 0 when it is empty. Columns
% that State.pollingInfo elides are reconstructed as in State.pollingGet: pos
% from the class in service or the canonical park, src as the one law shared by
% every timed load-dependent leg, and the rest as 0.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = numel(pinfo.polled);
c = zeros(1, 5 + R);
[c(1), c(2), c(3)] = State.pollingGet(pinfo, space_var, srvclass);
if pinfo.isrc > 0
    c(4) = space_var(1, pinfo.isrc);
elseif c(2) > 0
    c(4) = pinfo.srcDefault;
end
if pinfo.itht > 0
    c(5) = space_var(1, pinfo.itht);
end
for r=1:R
    if pinfo.itrt(r) > 0
        c(5+r) = space_var(1, pinfo.itrt(r));
    end
end
end
