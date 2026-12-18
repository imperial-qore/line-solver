function bnd = spn_lpbnd(sn, options)
% BND = SPN_LPBND(SN)
% BND = SPN_LPBND(SN, OPTIONS)
% Linear-programming bounds on the mean marking and the throughputs of a
% stochastic timed Petri net.
%
% The stationary chain is relaxed to a MOMENT POLYTOPE: the uniformized
% evolution equation is written for E[X_p], E[X_p^2] and E[X_p1 X_p2], which
% gives linear equalities among the mean marking x, the enabling probabilities
% q and the products y(p,t) = E[X_p e_t]; behavioural and probabilistic
% inequalities are added on top; and every reported measure is then obtained by
% minimising and maximising its linear form over that polytope. Any stationary
% point of the true chain satisfies every row, so the two optima BRACKET the
% exact value whatever the polytope leaves out.
%
% This is the Petri-net sibling of the QRF bounds in SolverBA: same technique,
% a different index space, and a LINEAR objective, so there is no stationary
% point to escape from and the answer is a property of the model alone.
%
% VARIABLES, over place levels l = 1..L and modes e = 1..E:
%
%   x(l)     E[X_l], mean tokens                            >= 0
%   q(e)     P(mode e enabled)                              in [0,1]
%   th(e)    throughput of mode e                           >= 0
%   u(e)     state-equation firing counts                   >= 0
%   y(l,e)   E[X_l e_e]                                     >= 0   (Markovian only)
%
% u is EXISTENTIAL and is not reported: E[X] is a convex combination of
% reachable markings, each of which is m0 + C h for some nonnegative integer h,
% so the mean satisfies m0 + C u for some nonnegative real u. It is not a mean
% firing count and has no steady-state value.
%
% LEVELS ARE (place, class) PAIRS, PLACE-MAJOR, level (pp-1)*R + k, the same
% coordinates SPN_MDD, SPN_SINVARIANTS and SPN_CONV use. MODES are (transition,
% mode) pairs in node order. Both index spaces are returned in BND.
%
% THE TOKEN COUNTS CREATED BY A FIRING ARE DETERMINISTIC IN LINE, which removes
% a whole branch of the reference: it allows sigma_{t,p}(n) to be random and
% splits the covariance family into an independent case (its eq. 7) and a
% selective one (its eq. 8). SETFIRINGOUTCOME takes an integer weight, so
% E[sigma^2] = sigma^2 and E[sigma_p1 sigma_p2] = sigma_p1 sigma_p2 hold
% exactly and eq. (7) is the correct form. Eq. (8) has no LINE model behind it
% and is deliberately absent.
%
% -- Input
% SN      : a NetworkStruct holding Places and Transitions
% OPTIONS : struct, all fields optional
%    markovian  true (default) uses the second-moment, covariance and Little's
%               law families, which need exponential firing times, so a
%               phase-type mode is first expanded into the state machine of
%               its phases (the reference's Section 7, see I_EXPAND; refused
%               when another mode can disable it before it fires); false drops
%               them and the whole y block, leaving the operational bound,
%               which needs only a mean firing time and so admits any
%               phase-type law as it is. A law that is not phase-type at all is
%               refused by both: SN carries such a mode as its own parameter
%               list rather than a (D0,D1) pair, and no mean can be read off it
%               without a per-distribution table
%    assumelive false (default). true adds the two liveness rows, which are
%               valid only on a live net; see the note below
%    subnet     false (default). true adds the subnet-throughput caps of the
%               reference's Thms 1 and 2 (its Table 2 u.b.1 column): the
%               throughput of each mode is capped by its throughput in a
%               circuit of a strongly connected marked graph, or in a strongly
%               connected state machine, considered in isolation, both solved
%               exactly as product forms (see I_SUBNETTPUT). Markovian only:
%               the isolated solve needs exponential firing times
%    init       initial tokens per place level, place-major; omitted reads the
%               declared marking through State.initialOccupancy
%    tol        LP feasibility slack added to the inequality sides, default 0
%    verbose    print the polytope size
%
% -- Output
% BND : struct with fields
%    places      place node indices, in level order
%    levelname   1 x L cell, "Place.Class"
%    modes       1 x E struct array with fields trans, mode, enab, inhib,
%                fire, rate, servers, nph, D0, exit (row sums of D1), pie
%    tokens      2 x L, row 1 the minimum and row 2 the maximum of x(l)
%    placeTput   2 x L, bracket on sum_e pi_e(l) mu_e q(e), tokens removed
%                from level l per unit time
%    modeTput    2 x E, bracket on th(e)
%    modeUtil    2 x E, bracket on q(e)
%    bound       1 x L, the a priori per-level bound B_l read off the
%                P-invariants, Inf where none constrains the level
%    nplacelevels, nclasses, markovian, nvars, nrows
%
% LIVENESS IS OFF BY DEFAULT, AND THAT IS DELIBERATE. The reference's two
% liveness rows (sum_t q_t >= 1 and x_p <= sum_t y_{p,t}) hold only on a live
% net, and liveness is not something this function can cheaply certify -- an
% inhibitor arc alone is enough to deadlock a net that looks well formed. A
% bound that silently assumed it would be wrong rather than loose on exactly
% the models where a bound is most wanted, so the rows are available under
% OPTIONS.assumelive and absent otherwise.
%
% WHAT THE ROWS ARE WORTH, MEASURED. They are the whole of the lower side. On
% the reference's own Table 2 (its Fig. 2b production line, five rate vectors)
% ASSUMELIVE reproduces its published l.b. column to four decimals -- 1.1653
% against 1.165, 1.8288 against 1.829, 1.5814 against 1.581, 1.3592 against
% 1.359, 1.3497 against 1.350 -- while without them the Markovian lower bound
% collapses onto the OPERATIONAL one (0.9302, 1.4815, 1.1111, 1.1110 against
% that column's 0.930, 1.481, 1.111, 1.111) on four of the five. The upper side
% needs neither row and matches the published u.b.2 either way.
%
% -- Reference
% Z. Liu, "Performance Analysis of Stochastic Timed Petri Nets Using Linear
% Programming Approach", IEEE Trans. Software Engineering 24(11), 1998,
% 1014-1030. The constraint families are its Table 1, p. 1022; the bracket
% statement is its Theorem 3, p. 1021.
%
% See also SPN_SINVARIANTS, SPN_METRICS, SPN_MDD, SOLVER_BA_SPNLP_ANALYZER.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(options), options = struct(); end
markovian = i_opt(options, 'markovian', true);
assumelive = i_opt(options, 'assumelive', false);
subnet = i_opt(options, 'subnet', false);
tol = i_opt(options, 'tol', 0);
verbose = i_opt(options, 'verbose', false);

places = find(sn.nodetype == NodeType.Place);
if isempty(places) || ~any(sn.nodetype == NodeType.Transition)
    line_error(mfilename, 'the model holds no Place or no Transition node');
end
places = places(:)';
R = sn.nclasses;
P = numel(places);
L = P * R;

md = i_modes(sn, places, R, markovian);
E = numel(md);

% Arc tables as E x L matrices: PI consumes, SG creates, ETA inhibits (Inf
% where there is no inhibitor arc), NET = SG - PI is the incidence.
PI = zeros(E,L); SG = zeros(E,L); ETA = inf(E,L);
for e = 1:E
    PI(e,:) = md(e).enab; SG(e,:) = md(e).fire; ETA(e,:) = md(e).inhib;
end
NET = SG - PI;
mu = [md.rate];

% Per-level a priori bounds and the conserved sums, both off the same
% minimal-support P-invariant basis. The reference writes its "cycle
% population" family for UNWEIGHTED cycles; SPN_SINVARIANTS returns the
% weighted invariants S m = V, which are equally linear and strictly tighter,
% so those are what is emitted.
if isfield(options, 'init') && ~isempty(options.init)
    init = options.init(:)';
else
    init = i_initmarking(sn, places, R);
end
inv = spn_sinvariants(sn, init);
S = inv.S;
V = inv.V;
m0 = inv.m0;
B = i_levelbounds(S, V, L);

% ---- Section 7 of the reference: expand every multi-server mode into K
% single-server copies and every phase-type mode (Markovian side) into the
% state machine of its phases, so that the relaxation below sees an equivalent
% net with exponential single-server modes only. The reported measures are
% mapped back onto the declared levels and modes at the end.
L0 = L; E0 = E;
[PI, SG, ETA, mu, S, V, m0, B, parent, comp, reps] = ...
    i_expand(md, PI, SG, ETA, mu, S, V, m0, B, markovian);
L = size(PI, 2);
E = size(PI, 1);
NET = SG - PI;

% ---- variable layout
ix = 1:L;
iq = L + (1:E);
ith = L + E + (1:E);
iu = L + 2*E + (1:E);
nv = L + 3*E;
if markovian
    iy = reshape(nv + (1:(L*E)), L, E);   % iy(l,e)
    nv = nv + L*E;
else
    iy = [];
end

lb = zeros(nv,1);
ub = inf(nv,1);
ub(iq) = 1;
for l = 1:L
    if isfinite(B(l))
        ub(ix(l)) = B(l);
        if markovian, ub(iy(l,:)) = B(l); end
    end
end

% ---- subnet throughputs (Thms 1 and 2), opt-in: the reference's u.b.1
% column. A cap on th(e) is a column bound, so it enters as one.
if subnet && markovian
    caps = i_subnettput(PI, SG, ETA, mu, m0);
    for e = 1:E
        if isfinite(caps(e))
            ub(ith(e)) = min(ub(ith(e)), caps(e));
        end
    end
end

eqr = []; eqc = []; eqv = []; beq = []; neq = 0;
inr = []; inc = []; inw = []; bin = []; nin = 0;

% ---- (1) throughput: th_e = mu_e q_e
for e = 1:E
    addrow([ith(e), iq(e)], [1, -mu(e)], 0, 'eq');
end

% ---- (2) flow balance: tokens are created at a level at the rate they are
% consumed there. Holds for any stable net, Markovian or not.
for l = 1:L
    addrow(iq, mu .* NET(:,l)', 0, 'eq');
end

% ---- (3)+(4) second moment and population covariance, from the stationarity
% of E[X_l1 X_l2] under the uniformized chain. Table 1 writes the q side as
% four sums over set intersections; since the memberships are exactly "sigma >
% 0" and "pi > 0", those collapse to
%     -(sigma_1 - pi_1)(sigma_2 - pi_2) = -net_1 net_2
% per mode, which also makes the l1 == l2 case reduce to the second-moment
% family with no separate derivation, as the reference notes it must.
if markovian
    for l1 = 1:L
        for l2 = l1:L
            % duplicate columns at l1 == l2 are summed by SPARSE, which is
            % what supplies the factor of two the reference's (6) carries
            addrow([iy(l1,:), iy(l2,:), iq], ...
                [mu .* NET(:,l2)', mu .* NET(:,l1)', mu .* (NET(:,l1) .* NET(:,l2))'], ...
                0, 'eq');
        end
    end
end

% ---- (5) liveness, only when the caller vouches for it
if assumelive
    addrow(iq, ones(1,E), 1, 'ge');
    if markovian
        for l = 1:L
            addrow([ix(l), iy(l,:)], [1, -ones(1,E)], 0, 'le');
        end
    end
end

% ---- (6) conflicting transitions: a mode that consumes no more and is
% inhibited no sooner is enabled whenever the other is
for e1 = 1:E
    for e2 = 1:E
        if e1 == e2, continue; end
        if all(PI(e1,:) <= PI(e2,:)) && all(ETA(e1,:) >= ETA(e2,:))
            addrow([iq(e1), iq(e2)], [1, -1], 0, 'ge');
        end
    end
end

% ---- (7) boundedness, per level; and (8) cycle population, as the weighted
% invariant equalities and their y companions
if markovian
    for l = 1:L
        if ~isfinite(B(l)), continue; end
        for e = 1:E
            addrow([iy(l,e), iq(e)], [1, -B(l)], 0, 'le');
            addrow([ix(l), iy(l,e), iq(e)], [1, -1, B(l)], B(l), 'le');
            if B(l) > 0
                addrow([ix(l), iy(l,e), iq(e)], [1 - 1/B(l), -1, 1], 0, 'ge');
            end
        end
    end
end
for i = 1:size(S,1)
    addrow(ix, S(i,:), V(i), 'eq');
    if markovian
        for e = 1:E
            addrow([iy(:,e)', iq(e)], [S(i,:), -V(i)], 0, 'eq');
        end
    end
end

% ---- (9) reachable marking: the mean lies in the state-equation cone
for l = 1:L
    addrow([ix(l), iu], [1, -NET(:,l)'], m0(l), 'eq');
end

% ---- (10) sample-path comparisons
if markovian
    mutot = sum(mu);
    for l = 1:L
        for e = 1:E
            addrow([iy(l,e), ix(l)], [1, -1], 0, 'le');
            if PI(e,l) > 0
                addrow([iy(l,e), iq(e)], [1, -PI(e,l)], 0, 'ge');
            end
            if isfinite(ETA(e,l))
                addrow([iy(l,e), iq(e)], [1, -(ETA(e,l) - 1)], 0, 'le');
            end
        end
        addrow([ix(l), iy(l,:)], [mutot, -mu], 0, 'ge');
    end
    for e = 1:E
        ent = find(PI(e,:) > 0);
        if isscalar(ent) && ~any(isfinite(ETA(e,:)))
            addrow([ix(ent), iy(ent,e)], [1, -1], PI(e,ent) - 1, 'le');
        end
    end
end

% ---- (11) enabling bounds, from Chernoff's inequality on the marking
for e = 1:E
    ent = find(PI(e,:) > 0);
    inh = find(isfinite(ETA(e,:)));
    D = numel(ent) + numel(inh);
    if D == 0, continue; end
    if ~isempty(ent) && all(isfinite(B(ent)))
        idx = iq(e); val = 1; rhs = 1; ok = true;
        for l = ent
            den = B(l) - PI(e,l) + 1;
            if den <= 0, ok = false; break; end
            idx = [idx, ix(l)]; val = [val, -1/den]; rhs = rhs - B(l)/den; %#ok<AGROW>
        end
        if ok
            for l = inh
                idx = [idx, ix(l)]; val = [val, 1/ETA(e,l)]; %#ok<AGROW>
            end
            addrow(idx, val, rhs, 'ge');
        end
    end
    % Upper side. Every term of the sum over input levels carries a "min"
    % operator, and Table 1's convention is that either operand may be taken;
    % each choice is a valid row and the whole set is the tightest linear
    % relaxation, so all of them are emitted while the count stays small.
    ok = true;
    for l = inh
        if ~isfinite(B(l)) || B(l) - ETA(e,l) + 1 <= 0, ok = false; break; end
    end
    if ok
        base = 0; bidx = []; bval = [];
        for l = inh
            den = B(l) - ETA(e,l) + 1;
            base = base + B(l)/den;
            bidx = [bidx, ix(l)]; bval = [bval, 1/den]; %#ok<AGROW>
        end
        nc = numel(ent);
        if nc <= 4, combos = 0:(2^nc - 1); else, combos = [0, 2^nc - 1]; end
        for c = combos
            idx = [iq(e), bidx]; val = [D, bval]; rhs = base;
            for j = 1:nc
                l = ent(j);
                if bitget(c, j) == 0
                    idx = [idx, ix(l)]; val = [val, -1/PI(e,l)]; %#ok<AGROW>
                else
                    rhs = rhs + 1;
                end
            end
            addrow(idx, val, rhs, 'le');
        end
    end
end

% ---- (12) Little's law at each level: the mean sojourn time of a token is at
% least the mean minimum firing time of the modes that can remove it
if markovian
    for l = 1:L
        out = sum(mu(PI(:,l) > 0));
        if out <= 0, continue; end
        addrow([ix(l), iq], [out, -(mu .* SG(:,l)')], 0, 'ge');
    end
end

Aeq = sparse(eqr, eqc, eqv, neq, nv);
Ain = sparse(inr, inc, inw, nin, nv);
if tol > 0, bin = bin + tol; end

if verbose
    line_printf(['\nSPN -> LP: %d place levels, %d modes, %d variables, ' ...
        '%d equalities, %d inequalities\n'], L, E, nv, neq, nin);
end
lpopt = optimoptions('linprog', 'Display', 'off');

% Measures over the DECLARED levels and modes. A plain mode or a completion of
% mode e removes e's own enabling tokens once (comp = 1); an internal phase
% move removes none. The throughput of e sums its completing children, and
% P(e enabled) sums one child per phase.
tokens = nan(2, L0);
placeTput = nan(2, L0);
for l = 1:L0
    [tokens(1,l), tokens(2,l)] = bracket(ix(l), 1);
    w = zeros(1, E);
    for x = 1:E
        w(x) = mu(x) * md(parent(x)).enab(l) * comp(x);
    end
    if any(w > 0)
        [placeTput(1,l), placeTput(2,l)] = bracket(iq, w);
    else
        placeTput(:,l) = 0;
    end
end
modeTput = nan(2, E0);
modeUtil = nan(2, E0);
for e = 1:E0
    kids = find(parent == e & comp > 0);
    [modeTput(1,e), modeTput(2,e)] = bracket(ith(kids), ones(1, numel(kids)));
    [modeUtil(1,e), modeUtil(2,e)] = bracket(iq(reps{e}), ones(1, numel(reps{e})));
end

levelname = cell(1, L0);
for pp = 1:P
    for k = 1:R
        levelname{(pp-1)*R + k} = sprintf('%s.%s', sn.nodenames{places(pp)}, sn.classnames{k});
    end
end

bnd = struct('places', places, 'levelname', {levelname}, 'modes', md, ...
    'tokens', tokens, 'placeTput', placeTput, 'modeTput', modeTput, ...
    'modeUtil', modeUtil, 'bound', B(1:L0), 'nplacelevels', L0, 'nclasses', R, ...
    'markovian', markovian, 'nvars', nv, 'nrows', neq + nin);

% =========================================================================
    function addrow(idx, val, rhs, kind)
        % One row a'z (=,<=,>=) rhs. Duplicate column indices are left in
        % place: SPARSE sums them, which is how the l1 == l2 covariance row
        % picks up its factor of two.
        idx = idx(:)'; val = val(:)';
        keep = val ~= 0;
        idx = idx(keep); val = val(keep);
        if isempty(idx), return; end
        switch kind
            case 'eq'
                neq = neq + 1;
                eqr = [eqr, neq*ones(1,numel(idx))];
                eqc = [eqc, idx];
                eqv = [eqv, val];
                beq = [beq; rhs];
            case 'le'
                nin = nin + 1;
                inr = [inr, nin*ones(1,numel(idx))];
                inc = [inc, idx];
                inw = [inw, val];
                bin = [bin; rhs];
            case 'ge'
                nin = nin + 1;
                inr = [inr, nin*ones(1,numel(idx))];
                inc = [inc, idx];
                inw = [inw, -val];
                bin = [bin; -rhs];
        end
    end

% =========================================================================
    function [lo, hi] = bracket(idx, val)
        % Minimum and maximum of one linear form over the polytope.
        f = zeros(nv,1);
        f(idx) = val;
        lo = i_solve(f, Ain, bin, Aeq, beq, lb, ub, lpopt);
        hi = -i_solve(-f, Ain, bin, Aeq, beq, lb, ub, lpopt);
    end
end

% -------------------------------------------------------------------------
function v = i_opt(options, name, default)
if isfield(options, name) && ~isempty(options.(name))
    v = options.(name);
else
    v = default;
end
end

% -------------------------------------------------------------------------
function md = i_modes(sn, places, R, markovian)
% The (transition, mode) table over place-major levels. SPN_MDD builds the same
% table, but only as a step of reachable-set construction, which is the cost
% this bound exists to avoid; the arc conversion below is deliberately a copy
% of its I_ARCVEC rather than a call into it.
transitions = find(sn.nodetype == NodeType.Transition);
md = repmat(struct('trans',0,'mode',0,'enab',[],'inhib',[],'fire',[],'rate',0, ...
    'servers',1,'nph',1,'D0',[],'exit',[],'pie',1), 0, 1);
for ind = transitions(:)'
    param = sn.nodeparam{ind};
    for m = 1:param.nmodes
        if isfield(param,'timing') && numel(param.timing) >= m && ...
                param.timing(m) == TimingStrategy.IMMEDIATE
            line_error(mfilename, sprintf(['mode %d of node %d is IMMEDIATE; the moment ' ...
                'relaxation is written for a net whose transitions all have finite rates, ' ...
                'so vanishing states must be eliminated first'], m, ind));
        end
        if isfield(param,'firingdep') && numel(param.firingdep) >= m && ~isempty(param.firingdep{m})
            line_error(mfilename, sprintf(['mode %d of node %d has a marking-dependent firing ' ...
                'rate; the uniformization step needs one rate per mode'], m, ind));
        end
        servers = param.nmodeservers(m);
        % A PHASE-TYPE FIRING LAW IS WHERE THE TWO VARIANTS PART. The mean of a
        % (D0,D1) pair is pie*(-D0)^-1*1 and is all the operational bound needs;
        % the Markovian one needs the marking alone to be the state, which a
        % multi-phase mode breaks. A law that is not phase-type at all reaches
        % SN as its own parameter list (Pareto stores {shape, scale}), with no
        % mean recoverable without a per-distribution table, so BOTH variants
        % refuse it rather than guess.
        proc = param.firingproc{m};
        if ~iscell(proc) || numel(proc) < 2 || ~isnumeric(proc{1}) || ~ismatrix(proc{1}) || ...
                size(proc{1},1) ~= size(proc{1},2)
            line_error(mfilename, sprintf(['mode %d of node %d has a firing law that is not ' ...
                'phase-type; SN carries its own parameters rather than a (D0,D1) pair, so ' ...
                'neither the Markovian nor the operational bound can read a mean firing rate ' ...
                'from it. Use a phase-type law, or an exact solver'], m, ind));
        end
        D0 = full(proc{1}); D1 = full(proc{2});
        nph = size(D0,1);
        if servers ~= 1 && nph > 1
            line_error('LINE:unsupported:MultiServer', mfilename, sprintf(['mode %d of node %d ' ...
                'has %g servers and a phase-type firing time; the K-fold expansion of the ' ...
                'reference''s Section 7 is written for exponential servers, and its ' ...
                'state-machine expansion for a single server, so the combination has no ' ...
                'expansion'], m, ind, servers));
        end
        pv = 1;
        if nph == 1
            rate = D1(1);
        else
            pv = param.firingpie{m};
            if isempty(pv), pv = [1, zeros(1, nph-1)]; end
            pv = pv(:)' / sum(pv);
            rate = 1 / (pv * ((-D0) \ ones(nph,1)));
        end
        if ~(rate > 0) || ~isfinite(rate)
            line_error(mfilename, sprintf(['mode %d of node %d has mean firing rate %g; a ' ...
                'bound needs a finite positive one'], m, ind, rate));
        end
        e = numel(md) + 1;
        md(e,1).trans = ind;
        md(e,1).mode = m;
        md(e,1).enab  = i_arcvec(param.enabling{m},   places, R, sn.nnodes, 0);
        md(e,1).inhib = i_arcvec(param.inhibiting{m}, places, R, sn.nnodes, Inf);
        md(e,1).fire  = i_arcvec(param.firing{m},     places, R, sn.nnodes, 0);
        md(e,1).rate = rate;
        md(e,1).servers = servers;
        md(e,1).nph = nph;
        md(e,1).D0 = D0;
        % LINE restarts a phase-type firing from firingpie and reads only the
        % row sums of D1 at completion (State.afterGlobalEvent)
        md(e,1).exit = sum(D1, 2)';
        md(e,1).pie = pv;
    end
end
if isempty(md)
    line_error(mfilename, 'the net has no firing mode');
end
md = md(:)';
end

% -------------------------------------------------------------------------
function v = i_arcvec(mat, places, R, nnodes, fillval)
% (nnodes x nclasses) arc matrix -> 1 x (P*R) place-major level vector. The row
% index is a NODE index; FILLVAL is 0 for enabling and firing and Inf for
% inhibiting, where Inf means "no arc" and 0 would mean "inhibited always".
m = reshape(mat, nnodes, R);
P = numel(places);
v = fillval * ones(1, P * R);
for pp = 1:P
    for k = 1:R
        x = m(places(pp), k);
        if isfinite(fillval) && fillval == 0, x = max(0, x); end
        v((pp - 1) * R + k) = x;
    end
end
end

% -------------------------------------------------------------------------
function init = i_initmarking(sn, places, R)
% Declared tokens per (place, class), read through the canonical decoder.
P = numel(places);
init = zeros(1, P * R);
anyset = false;
for pp = 1:P
    for k = 1:R
        n = State.initialOccupancy(sn, places(pp), k);
        init((pp - 1) * R + k) = n;
        anyset = anyset || n > 0;
    end
end
if ~anyset
    init = [];   % let SPN_SINVARIANTS take the reference-station default
end
end

% -------------------------------------------------------------------------
function B = i_levelbounds(S, V, L)
% Tightest a priori bound per level: an invariant with weight w on level l and
% conserved value V caps that level at floor(V/w).
B = inf(1, L);
for i = 1:size(S,1)
    for l = 1:L
        if S(i,l) > 0
            B(l) = min(B(l), floor(V(i) / S(i,l)));
        end
    end
end
end

% -------------------------------------------------------------------------
function X = i_cyclicmva(D, N)
% Throughput of a closed single-class network of single-server stations with
% demands D at population N, by exact MVA; 0 at N = 0.
D = D(:)';
Q = zeros(size(D));
X = 0;
for n = 1:N
    Rk = D .* (1 + Q);
    X = n / sum(Rk);
    Q = X * Rk;
end
end

% -------------------------------------------------------------------------
function cap = i_subnettput(PI, SG, ETA, mu, m0)
% Per-mode caps theta_e <= theta'_e of Liu (1998) Thms 1 and 2, where theta'_e
% is the throughput of mode e in a subnet considered in isolation, for two
% subnet classes whose isolated throughput is a product form.
%
% THM 1, elementary circuits of a strongly connected marked graph. A level is a
% marked-graph level when exactly one mode consumes from it and exactly one
% mode creates on it, both with weight 1; such a level touches no mode outside
% any circuit through it, which is the theorem's isolation premise. A circuit
% over those levels whose modes are all distinct is a cyclic network of
% single-server stations, one per mode, holding the circuit's tokens.
%
% THM 2, strongly connected state machines. A state-machine mode consumes one
% token from exactly one level and creates one on exactly one level; a
% state-machine level is touched only by such modes. A strongly connected
% component of those levels that every touching mode keeps inside is a closed
% Gordon-Newell network with one station per level. Its modes have a single
% input level in the whole net, so every conflict in it is an equal conflict
% there, which is the theorem's premise.
%
% A mode with an inhibitor arc on a level of its own subnet keeps that arc in
% isolation and breaks the product form, so such a subnet is skipped. Every cap
% is valid whatever subnets are left out; the set is only a tightening.
maxcircuits = 1000;
[E, L] = size(PI);
cap = inf(1, E);
ins = cell(1, L); outs = cell(1, L);
for l = 1:L
    ins{l} = find(PI(:,l) > 0)';
    outs{l} = find(SG(:,l) > 0)';
end

% ---- Thm 1: circuits over marked-graph levels
mg = false(1, L);
nxtmode = zeros(1, L);
for l = 1:L
    if isscalar(ins{l}) && isscalar(outs{l}) && PI(ins{l}, l) == 1 && SG(outs{l}, l) == 1
        mg(l) = true;
        nxtmode(l) = ins{l};
    end
end
succ = cell(1, L);
for l = 1:L
    if mg(l)
        succ{l} = find(mg & SG(nxtmode(l), :) > 0);
    end
end
circuits = {};
for s0 = 1:L
    if ~mg(s0) || numel(circuits) >= maxcircuits, continue; end
    % iterative DFS over levels > s0; pos(k) is the next successor to try at
    % depth k, so each elementary circuit is found once, from its least level
    path = s0;
    pos = 1;
    while ~isempty(path) && numel(circuits) < maxcircuits
        node = path(end);
        k = pos(end);
        if k > numel(succ{node})
            path(end) = []; pos(end) = [];
            continue
        end
        pos(end) = k + 1;
        l2 = succ{node}(k);
        if l2 == s0
            circuits{end+1} = path; %#ok<AGROW>
        elseif l2 > s0 && ~any(path == l2)
            path(end+1) = l2; %#ok<AGROW>
            pos(end+1) = 1; %#ok<AGROW>
        end
    end
end
for c = 1:numel(circuits)
    circ = circuits{c};
    cm = nxtmode(circ);
    if numel(unique(cm)) ~= numel(cm), continue; end
    if any(any(isfinite(ETA(cm, circ)))), continue; end
    X = i_cyclicmva(1 ./ mu(cm), round(sum(m0(circ))));
    cap(cm) = min(cap(cm), X);
end

% ---- Thm 2: strongly connected state machines
smmode = false(1, E);
src = zeros(1, E); dst = zeros(1, E);
for e = 1:E
    a = find(PI(e,:) > 0); b = find(SG(e,:) > 0);
    if isscalar(a) && isscalar(b) && PI(e,a) == 1 && SG(e,b) == 1
        smmode(e) = true; src(e) = a; dst(e) = b;
    end
end
sm = false(1, L);
for l = 1:L
    touch = union(ins{l}, outs{l});
    sm(l) = ~isempty(touch) && all(smmode(touch));
end
reach = false(L, L);
for l = 1:L
    if ~sm(l), continue; end
    seen = false(1, L); seen(l) = true;
    todo = l;
    while ~isempty(todo)
        u = todo(end); todo(end) = [];
        for e = ins{u}
            v = dst(e);
            if sm(v) && ~seen(v)
                seen(v) = true; todo(end+1) = v; %#ok<AGROW>
            end
        end
    end
    reach(l, seen) = true;
end
done = false(1, L);
for l = 1:L
    if ~sm(l) || done(l), continue; end
    comp = find(reach(l,:) & reach(:,l)');
    done(comp) = true;
    cmodes = zeros(1, 0);
    for v = comp
        cmodes = union(cmodes, union(ins{v}, outs{v}));
        cmodes = cmodes(:)';
    end
    if ~all(ismember(src(cmodes), comp) & ismember(dst(cmodes), comp)), continue; end
    if any(any(isfinite(ETA(cmodes, comp)))), continue; end
    n = numel(comp);
    pos = zeros(1, L); pos(comp) = 1:n;
    rate = zeros(1, n);
    for e = cmodes
        rate(pos(src(e))) = rate(pos(src(e))) + mu(e);
    end
    Pm = zeros(n, n);
    for e = cmodes
        i = pos(src(e));
        Pm(i, pos(dst(e))) = Pm(i, pos(dst(e))) + mu(e) / rate(i);
    end
    % visit ratios v = v P with v(1) = 1
    A = (eye(n) - Pm)';
    A(1,:) = 0; A(1,1) = 1;
    rhs = zeros(n,1); rhs(1) = 1;
    vis = (A \ rhs)';
    X = i_cyclicmva(vis ./ rate, round(sum(m0(comp))));
    for e = cmodes
        i = pos(src(e));
        cap(e) = min(cap(e), X * vis(i) * mu(e) / rate(i));
    end
end
end

% -------------------------------------------------------------------------
function [PIx, SGx, ETAx, mux, Sx, Vx, m0x, Bx, parent, comp, reps] = ...
    i_expand(md, PI, SG, ETA, mu, S, V, m0, B, markovian)
% The equivalent exponential single-server net of the reference's Sec. 7.
%
% K-FOLD TRANSITIONS. A mode with c servers fires at rate min(d, c) mu, where d
% is its enabling degree (State.afterGlobalEvent). It becomes K = min(c, d_max)
% copies, copy k consuming k*pi and returning (k-1)*pi, so it is enabled
% exactly when d >= k and its firing has the declared effect; d_max is read off
% the invariant caps B, and an infinite-server mode with no finite cap is
% refused, since the reference's construction needs bounded markings. A
% single-server exponential mode is the case K = 1, carried over as it is.
%
% STATE MACHINES. On the Markovian side a phase-type mode (alpha, D0, s)
% becomes one level per phase (holding one token, a new invariant) and the
% modes: phase move i -> j at D0(i,j), with test arcs on its inputs, and
% completion from i with next phase j at s_i alpha_j, which consumes and
% creates as the declared mode does. The reference's construction is AGE
% memory; LINE restarts a disabled firing (State.afterGlobalEvent drops the
% phase), and the two coincide exactly when the mode, once enabled, stays
% enabled until it fires. That is required here: no other mode may remove
% tokens from one of its input levels or add tokens to one of its inhibitor
% levels.
%
% PARENT(x) is the declared mode of child x, COMP(x) is 1 when x completes it
% and 0 for an internal phase move, and REPS{e} holds one child of mode e per
% phase, whose enabling probabilities sum to that of e.
[E0, L0] = size(PI);
phbase = zeros(1, E0);   % first new level of a phase-type mode, 0 for none
Lx = L0;
for e = 1:E0
    if markovian && md(e).nph > 1
        phbase(e) = Lx + 1;
        Lx = Lx + md(e).nph;
    end
end
nnew = Lx - L0;
NET = SG - PI;
PIx = zeros(0, Lx); SGx = zeros(0, Lx); ETAx = zeros(0, Lx);
mux = zeros(1, 0); parent = zeros(1, 0); comp = zeros(1, 0);
reps = cell(1, E0);
for e = 1:E0
    pin = [PI(e,:), zeros(1, nnew)];
    sgn = [SG(e,:), zeros(1, nnew)];
    etn = [ETA(e,:), inf(1, nnew)];
    if phbase(e) == 0
        c = md(e).servers;
        if c == 1
            K = 1;
        else
            ent = find(PI(e,:) > 0);
            if isempty(ent)
                dmax = Inf;
            else
                dmax = min(floor(B(ent) ./ PI(e,ent)));
            end
            K = min(c, dmax);
            if ~isfinite(K)
                line_error('LINE:unsupported:MultiServer', mfilename, sprintf(['mode %d of ' ...
                    'node %d has %g servers and no finite bound on its enabling degree; the ' ...
                    'K-fold expansion of the reference''s Section 7 needs bounded markings'], ...
                    md(e).mode, md(e).trans, c));
            end
            K = max(1, K);
        end
        reps{e} = numel(mux) + 1;
        for k = 1:K
            PIx(end+1,:) = k * pin; SGx(end+1,:) = sgn + (k - 1) * pin; %#ok<AGROW>
            ETAx(end+1,:) = etn; %#ok<AGROW>
            mux(end+1) = mu(e); parent(end+1) = e; comp(end+1) = 1; %#ok<AGROW>
        end
        continue
    end
    others = [1:e-1, e+1:E0];
    for l = 1:L0
        if (PI(e,l) > 0 && any(NET(others,l) < 0)) || ...
                (isfinite(ETA(e,l)) && any(NET(others,l) > 0))
            line_error('LINE:unsupported:PhaseType', mfilename, sprintf(['mode %d of node %d ' ...
                'has a phase-type firing time and another mode can disable it before it ' ...
                'fires; LINE restarts a disabled firing, while the state-machine expansion ' ...
                'of the reference''s Section 7 keeps its phase, and the two agree only on a ' ...
                'mode that stays enabled until it fires. Use the operational bound, which ' ...
                'needs only the mean'], md(e).mode, md(e).trans));
        end
    end
    nph = md(e).nph;
    b = phbase(e) - 1;   % phase i is level b + i
    D0 = md(e).D0; ex = md(e).exit; alpha = md(e).pie;
    first = zeros(1, nph);
    for i = 1:nph
        for j = 1:nph
            if i ~= j && D0(i,j) > 0
                a = pin; a(b+i) = a(b+i) + 1;
                c = pin; c(b+j) = c(b+j) + 1;
                if first(i) == 0, first(i) = numel(mux) + 1; end
                PIx(end+1,:) = a; SGx(end+1,:) = c; ETAx(end+1,:) = etn; %#ok<AGROW>
                mux(end+1) = D0(i,j); parent(end+1) = e; comp(end+1) = 0; %#ok<AGROW>
            end
        end
    end
    for i = 1:nph
        for j = 1:nph
            if ex(i) * alpha(j) > 0
                a = pin; a(b+i) = a(b+i) + 1;
                c = sgn; c(b+j) = c(b+j) + 1;
                if first(i) == 0, first(i) = numel(mux) + 1; end
                PIx(end+1,:) = a; SGx(end+1,:) = c; ETAx(end+1,:) = etn; %#ok<AGROW>
                mux(end+1) = ex(i) * alpha(j); parent(end+1) = e; comp(end+1) = 1; %#ok<AGROW>
            end
        end
    end
    reps{e} = first(first > 0);
end
Sx = zeros(size(S,1), Lx);
if ~isempty(S), Sx(:, 1:L0) = S; end
Vx = V(:)';
m0x = [m0(:)', zeros(1, nnew)];
Bx = [B(:)', ones(1, nnew)];
for e = find(phbase > 0)
    row = zeros(1, Lx);
    row(phbase(e):phbase(e) + md(e).nph - 1) = 1;
    Sx(end+1,:) = row; %#ok<AGROW>
    Vx(end+1) = 1; %#ok<AGROW>
    j0 = find(md(e).pie > 0, 1);
    m0x(phbase(e) + j0 - 1) = 1;
end
end

% -------------------------------------------------------------------------
function val = i_solve(f, Ain, bin, Aeq, beq, lb, ub, lpopt)
% One LP. EXITFLAG is the wrong success predicate here (see
% _kb/11-conventions-and-gotchas.md); the finiteness of the answer is.
[x, fval] = linprog(f, Ain, bin, Aeq, beq, lb, ub, lpopt);
if isempty(x) || ~all(isfinite(x)) || ~isfinite(fval)
    val = NaN;
else
    val = fval;
end
end
