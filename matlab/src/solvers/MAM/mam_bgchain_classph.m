function ph = mam_bgchain_classph(sn, i, mem, alpha, S, Xclosed, Vchain)
% PH = MAM_BGCHAIN_CLASSPH(SN, I, MEM, ALPHA, S, XCLOSED, VCHAIN)
%
% Service law of one background class at station I, as a phase-type: a struct
% with fields alpha (1 x P initial vector), T (P x P subgenerator) and nonexp,
% or [] when the class is not served at I.
%
% A closed chain serves at station I the MIXTURE of its classes' laws weighted
% by their visit shares ALPHA(I,k), each scaled to its mean S(I,k). An aggregate
% class of several chains (MEM with more than one entry) mixes its member
% chains by their flow share XCLOSED.*VCHAIN(I,:), the weights SOLVER_MAM_BGCHAIN
% forms its mean service time STB with. The mean of the result is therefore
% STB(I,b) exactly. NONEXP is true when some component is of order above one,
% i.e. when the law is not a mixture of the class laws' exponentials, which is
% when the background chain has to carry the phase (MAM_BGCHAIN_PHASED).
%
% See also MAM_BGCHAIN_CTMC_PHASED, SOLVER_MAM_BGCHAIN.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ph = [];
if isempty(mem)
    return;
end
if numel(mem) > 1
    flows = Xclosed(mem) .* Vchain(i, mem);
else
    flows = 1;
end
if sum(flows) <= 0
    flows = ones(1, numel(mem));
end
flows = flows / sum(flows);

alphas = [];
Tblk = [];
nonexp = false;
for oi = 1:numel(mem)
    inchain = sn.inchain{mem(oi)}(:)';
    atot = sum(alpha(i, inchain(alpha(i, inchain) > 0)));
    if atot <= 0
        continue;
    end
    for k = inchain
        if alpha(i, k) <= 0 || S(i, k) <= 0
            continue;
        end
        PHk = sn.proc{i}{k};
        if isempty(PHk) || any(isnan(PHk{1}(:)))
            PHk = map_exponential(S(i, k));
        else
            PHk = map_scale(PHk, S(i, k));
        end
        if size(PHk{1}, 1) > 1
            nonexp = true;
        end
        pik = map_pie(PHk);
        alphas = [alphas, flows(oi) * (alpha(i, k) / atot) * pik(:)']; %#ok<AGROW>
        Tblk = blkdiag(Tblk, PHk{1});
    end
end
if isempty(alphas)
    return;
end
ph = struct('alpha', alphas / sum(alphas), 'T', Tblk, 'nonexp', nonexp);
end
