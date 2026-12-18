function n = mam_bgchain_phasecount(Nb, supp, phs, nph, nservers)
% N = MAM_BGCHAIN_PHASECOUNT(NB, SUPP, PHS, NPH, NSERVERS)
%
% Number of states of the phase-augmented background chain
% (MAM_BGCHAIN_CTMC_PHASED) without building it: the compositions of each
% background class's population over the stations it visits, each weighted by
% the in-service configurations of the phased stations PHS.
%
% A phased station i holding the class counts n carries min(sum n, c) jobs in
% service, s_b <= n_b of class b, each in one of the NPH(i,b) phases of its law;
% jobs are exchangeable, so class b contributes nchoosek(s_b+NPH(i,b)-1,
% NPH(i,b)-1) configurations. Only the phased stations are enumerated; the rest
% of a class's population is spread over its other stations in
% nchoosek(r+m-1, m-1) ways, as in MAM_BGCHAIN_STATES.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

B = numel(Nb);
Mc = size(supp, 1);
mfree = zeros(1, B);
for b = 1:B
    for i = 1:Mc
        if supp(i, b) && ~any(phs == i)
            mfree(b) = mfree(b) + 1;
        end
    end
end
n = phasecount_rec(1, round(Nb(:)'));

    function tot = phasecount_rec(idx, rem)
        if idx > numel(phs)
            tot = 1;
            for bb = 1:B
                tot = tot * phasecount_spread(rem(bb), mfree(bb));
                if tot == 0
                    return;
                end
            end
            return;
        end
        i0 = phs(idx);
        ub = zeros(1, B);
        for bb = 1:B
            if supp(i0, bb)
                ub(bb) = rem(bb);
            end
        end
        tot = 0;
        nv = zeros(1, B);
        while true
            fcount = phasecount_insvc(nv, nservers(i0), nph(i0, :));
            if fcount > 0
                tot = tot + fcount * phasecount_rec(idx + 1, rem - nv);
            end
            % next count vector in the box 0..ub, first index fastest
            bb = 1;
            while bb <= B && nv(bb) == ub(bb)
                nv(bb) = 0;
                bb = bb + 1;
            end
            if bb > B
                break;
            end
            nv(bb) = nv(bb) + 1;
        end
    end
end

function c = phasecount_spread(r, m)
if m == 0
    c = double(r == 0);
else
    c = phasecount_binomial(r + m - 1, m - 1);
end
end

function f = phasecount_insvc(nv, c, P)
% In-service configurations of a station holding the class counts NV.
B = numel(nv);
s = min(sum(nv), round(c));
f = insvc_rec(1, s);
    function tot = insvc_rec(b, left)
        if b > B
            tot = double(left == 0);
            return;
        end
        tot = 0;
        for sb = 0:min(nv(b), left)
            if P(b) > 0
                ways = phasecount_binomial(sb + P(b) - 1, P(b) - 1);
            else
                ways = double(sb == 0);
            end
            if ways > 0
                tot = tot + ways * insvc_rec(b + 1, left - sb);
            end
        end
    end
end

function c = phasecount_binomial(n, k)
% nchoosek in floating point, as MAM_BGCHAIN_STATES computes it
if k < 0 || k > n
    c = 0;
    return;
end
kk = min(k, n - k);
c = 1;
for i = 1:kk
    c = c * (n - kk + i) / i;
end
c = round(c);
end
