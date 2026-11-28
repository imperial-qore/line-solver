function [rows, probs, starts] = pollingLandAll(pinfo, B, space_buf, space_srv, space_var, K, Ks, pieist)
% [ROWS, PROBS, STARTS] = POLLINGLANDALL(PINFO, B, SPACE_BUF, SPACE_SRV, SPACE_VAR, K, KS, PIEIST)
%
% Materialize the state rows of the outcomes B returned by
% State.pollingAdvance, as State.pollingLand does for State.pollingNext. A
% visit (mode 1) pulls a waiting class-B.q job into service, split across the
% entry phases of its service; a switchover or a park moves no job. STARTS
% holds the class that starts service on each row (0 for none), for the START
% arc tags. PROBS multiplies the outcome probability by the entry probability.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

rows = [];
probs = [];
starts = [];
for b = 1:numel(B.mode)
    var = State.pollingSetFull(pinfo, space_var, B.C(b,:));
    if B.mode(b) == 1
        q = B.q(b);
        buf = space_buf;
        buf(1,q) = buf(1,q) - 1;
        pentry = pieist{q};
        for kentry = 1:K(q)
            if pentry(kentry) <= 0
                continue
            end
            srv = space_srv;
            srv(1,Ks(q)+kentry) = srv(1,Ks(q)+kentry) + 1;
            rows(end+1,:) = [buf, srv, var]; %#ok<AGROW>
            probs(end+1,1) = B.prob(b)*pentry(kentry); %#ok<AGROW>
            starts(end+1,1) = q; %#ok<AGROW>
        end
    else
        rows(end+1,:) = [space_buf, space_srv, var]; %#ok<AGROW>
        probs(end+1,1) = B.prob(b); %#ok<AGROW>
        starts(end+1,1) = 0; %#ok<AGROW>
    end
end
end
