function B = pollingAdvance(pinfo, c, nbuf, arrived)
% B = POLLINGADVANCE(PINFO, C, NBUF, ARRIVED)
%
% Resolve every tangible controller state a polling server can reach once it
% stops serving, generalizing State.pollingNext to polling tables,
% load-dependent orders and visit timers. C is the full controller vector
% [pos, swk, ctr, src, tht, trt_1..trt_R] at the decision instant (see
% State.pollingInfo), pos being the position the server LEAVES (ARRIVED false)
% or has just reached (ARRIVED true: a switchover into pos has completed, or a
% parked server resumes). NBUF holds the buffer contents with the service
% facility empty.
%
% A decision may branch: a switchover starts in one of the entry phases of its
% law, a LOCAL timer in one of its entry phases, and in GLOBAL mode every token
% arrival restarts the rotation timer of that buffer from an entry phase. B
% therefore lists the outcomes with their probabilities:
%   B.C     one full controller vector per outcome
%   B.mode  1 visit (pull a class-B.q job into service), 2 switchover, 0 park
%   B.q     class whose job starts service (mode 1), 0 otherwise
%   B.prob  probability of the outcome; the column sums to one
%
% Visit rules at a token arrival at position p of class r:
%   no timer   visit when r has work;
%   LOCAL      visit when r has work, the holding timer starting afresh;
%   GLOBAL     visit when r has work and TRT_r has not expired, the visit
%              being bounded by what TRT_r still has to run (tht continues in
%              the phase TRT_r was in, which is exact for a phase-type
%              target rotation time); TRT_r restarts at every arrival,
%              whether the token is used, passed on empty or passed on late.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = numel(pinfo.polled);
B.C = zeros(0, 5+R);
B.mode = zeros(0,1);
B.q = zeros(0,1);
B.prob = zeros(0,1);
c(2) = 0; c(3) = 0; c(4) = 0; c(5) = 0; % a switchover or a park carries no visit budget

if pinfo.ld
    i = c(1);
    if arrived && nbuf(i) > 0
        B = addVisit(pinfo, B, c, i, i, nbuf, 1);
        return
    end
    j = State.pollingChoose(pinfo, i, nbuf);
    if j == 0
        B = addRow(B, c, 0, 0, 1); % wait at the buffer just left
    elseif j == i || ~pinfo.hasSw(i)
        B = addVisit(pinfo, B, c, j, j, nbuf, 1);
    else
        swpie = pinfo.swpie{i};
        for k = 1:pinfo.Ksw(i)
            if swpie(k) > 0
                ck = c; ck(1) = j; ck(2) = k; ck(4) = i;
                B = addRow(B, ck, 2, 0, swpie(k));
            end
        end
    end
    return
end

B = walk(pinfo, B, c, nbuf, c(1), arrived, pinfo.M, 1, c(1));
end

function B = walk(pinfo, B, c, nbuf, p, arrived, stepsLeft, prob, startpos)
% Cyclic or table walk from position p. stepsLeft counts the positions still
% to examine before the lap closes, so that the last one examined is the
% start position itself, as in State.pollingNext.
if arrived
    [B, passes] = arriveAt(pinfo, B, c, nbuf, p, prob);
    for b = 1:size(passes.C,1)
        B = walk(pinfo, B, passes.C(b,:), nbuf, p, false, stepsLeft, passes.prob(b), startpos);
    end
    return
end
if stepsLeft == 0
    c(1) = startpos;
    B = addRow(B, c, 0, 0, prob);
    return
end
p2 = mod(p, pinfo.M) + 1;
if ~pinfo.polled(pinfo.ring(p2))
    B = walk(pinfo, B, c, nbuf, p2, false, stepsLeft - 1, prob, startpos);
    return
end
if pinfo.hasSw(p2)
    swpie = pinfo.swpie{p2};
    for k = 1:pinfo.Ksw(p2)
        if swpie(k) > 0
            ck = c; ck(1) = p2; ck(2) = k;
            B = addRow(B, ck, 2, 0, prob*swpie(k));
        end
    end
    return
end
B = walk(pinfo, B, c, nbuf, p2, true, stepsLeft - 1, prob, startpos);
end

function [B, passes] = arriveAt(pinfo, B, c, nbuf, p, prob)
% Token arrival at position p: either a visit (appended to B) or a pass,
% returned as the controller vectors the walk continues from.
passes.C = zeros(0, numel(c));
passes.prob = zeros(0,1);
r = pinfo.ring(p);
if pinfo.tmode == PollingTimer.GLOBAL
    trt = c(5+r);
    tpie = pinfo.tpie{r};
    for k = 1:pinfo.tK(r)
        if tpie(k) <= 0
            continue
        end
        ck = c; ck(5+r) = k; % TRT_r restarts at every token arrival
        if trt > 0 && nbuf(r) > 0
            ck(1) = p; ck(3) = State.pollingBudget(pinfo, nbuf(r)); ck(5) = trt;
            B = addRow(B, ck, 1, r, prob*tpie(k));
        else
            passes.C(end+1,:) = ck;
            passes.prob(end+1,1) = prob*tpie(k);
        end
    end
    return
end
if nbuf(r) > 0
    B = addVisit(pinfo, B, c, p, r, nbuf, prob);
else
    passes.C = c;
    passes.prob = prob;
end
end

function B = addVisit(pinfo, B, c, p, r, nbuf, prob)
c(1) = p; c(2) = 0; c(4) = 0;
c(3) = State.pollingBudget(pinfo, nbuf(r));
if pinfo.tmode == PollingTimer.LOCAL
    tpie = pinfo.tpie{r};
    for k = 1:pinfo.tK(r)
        if tpie(k) > 0
            ck = c; ck(5) = k;
            B = addRow(B, ck, 1, r, prob*tpie(k));
        end
    end
else
    B = addRow(B, c, 1, r, prob);
end
end

function B = addRow(B, c, mode, q, prob)
B.C(end+1,:) = c;
B.mode(end+1,1) = mode;
B.q(end+1,1) = q;
B.prob(end+1,1) = prob;
end
