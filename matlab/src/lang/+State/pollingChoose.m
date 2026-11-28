function j = pollingChoose(pinfo, i, nbuf)
% J = POLLINGCHOOSE(PINFO, I, NBUF)
%
% Next buffer of a load-dependent polling order (Haverkort section 16.2.4),
% decided when the server stops serving buffer I with buffers NBUF (service
% facility empty). Returns 0 when no polled buffer holds work.
%
%   SKIPEMPTY  the first non-empty buffer in cyclic order after I, I itself
%              being examined last.
%   LQF        the longest queue; ties go to the first in cyclic order after
%              I, I itself last.
%   THRESHOLD  the priority class when its buffer holds more than L jobs, and
%              otherwise SKIPEMPTY. With 1-limited service this is the
%              threshold priority policy of Lee and Sengupta (Table 16.3).

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = numel(pinfo.polled);
j = 0;
switch pinfo.order
    case PollingOrder.THRESHOLD
        if nbuf(pinfo.thrClass) > pinfo.thrL
            j = pinfo.thrClass;
            return
        end
        j = skipEmpty(pinfo, i, nbuf, R);
    case PollingOrder.SKIPEMPTY
        j = skipEmpty(pinfo, i, nbuf, R);
    case PollingOrder.LQF
        best = 0;
        p = i;
        for step = 1:R
            p = mod(p, R) + 1;
            if pinfo.polled(p) && nbuf(p) > best
                best = nbuf(p);
                j = p;
            end
        end
    otherwise
        line_error('LINE:internal:Invariant', mfilename, 'State.pollingChoose called for a cyclic polling order.');
end
end

function j = skipEmpty(pinfo, i, nbuf, R)
j = 0;
p = i;
for step = 1:R
    p = mod(p, R) + 1;
    if pinfo.polled(p) && nbuf(p) > 0
        j = p;
        return
    end
end
end
