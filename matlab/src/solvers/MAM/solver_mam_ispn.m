function [QN,UN,RN,TN,CN,XN,totiter,info] = solver_mam_ispn(sn, options)
% [QN,UN,RN,TN,CN,XN,TOTITER,INFO] = SOLVER_MAM_ISPN(SN, OPTIONS)
% The 'ispn' method of SolverMAM: steady state of a stochastic Petri net with
% exactly one unbounded place, solved as a quasi-birth-death process by the
% matrix-geometric method (Haverkort 1998, ch. 17; SPN_ISPN).
%
% The net is flattened to (place, class) levels, place-major as in SPN_MDD, so
% level (p-1)*R+k is class k in place p. An open class arriving from a Source
% to a Place becomes a timed transition with no input place, firing at the
% arrival rate times the routing probability; tokens a mode sends to a Sink
% are dropped. The unbounded level is OPTIONS.config.ispn_place when set (a
% place name, or 'place.class' in a multiclass net), and otherwise the one
% level that no non-negative S-invariant covers: a covered level is bounded by
% its invariant, so the iSPN needs exactly one uncovered level.
%
% The measures are reported as SolverCTMC reports a Petri net: QN(ist,k) is the
% mean number of class-k tokens in the place, UN = QN (a Place is an INF
% station), TN(ist,k) is the token rate out of the place, the sum over the
% modes of their firing rate times the class-k input multiplicity, and RN =
% QN./TN by Little's law. The Source row carries the arrival rate.
%
% INFO carries the SPN_ISPN result (RES), the flattened net and the level
% names.
%
% See also: spn_ispn, solver_mam_analyzer, SolverMAM.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
places = find(sn.nodetype == NodeType.Place);
places = places(:)';
transitions = find(sn.nodetype == NodeType.Transition);
transitions = transitions(:)';
if isempty(places)
    line_error('LINE:input:Argument', mfilename, 'the ispn method needs a model holding Place nodes');
end
for ind = find(sn.nodetype(:)' ~= NodeType.Place & sn.nodetype(:)' ~= NodeType.Transition ...
        & sn.nodetype(:)' ~= NodeType.Source & sn.nodetype(:)' ~= NodeType.Sink)
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['node %s is neither a Place, a ' ...
        'Transition, a Source nor a Sink; the ispn method solves pure stochastic Petri nets'], ...
        sn.nodenames{ind}));
end
NP = numel(places);
PL = NP * R;
lvl = @(pp, k) (pp - 1) * R + k;

% ---- modes of the transitions
pre = zeros(PL, 0); post = zeros(PL, 0); inh = zeros(PL, 0);
rate = []; imm = false(1, 0); srv = []; tname = {}; tnode = []; tmode = [];
for ind = transitions
    param = sn.nodeparam{ind};
    for m = 1:param.nmodes
        if isfield(param, 'firingdep') && numel(param.firingdep) >= m && ~isempty(param.firingdep{m})
            line_error('LINE:unsupported:Structure', mfilename, sprintf(['mode %d of transition %s ' ...
                'has a marking-dependent firing rate, which the ispn method does not support'], ...
                m, sn.nodenames{ind}));
        end
        isimm = isfield(param, 'timing') && numel(param.timing) >= m ...
            && param.timing(m) == TimingStrategy.IMMEDIATE;
        if isimm
            wgt = 1;
            if isfield(param, 'fireweight') && numel(param.fireweight) >= m
                wgt = param.fireweight(m);
            end
            r = wgt;
        else
            proc = param.firingproc{m};
            if ~iscell(proc) || numel(proc) < 2 || size(proc{1}, 1) ~= 1
                line_error('LINE:unsupported:NonExponential', mfilename, sprintf(['mode %d of ' ...
                    'transition %s has a non-exponential firing time; the ispn method needs ' ...
                    'exponential or immediate transitions'], m, sn.nodenames{ind}));
            end
            r = full(proc{2}(1, 1));
        end
        en = reshape(param.enabling{m}, sn.nnodes, R);
        ih = reshape(param.inhibiting{m}, sn.nnodes, R);
        fi = reshape(param.firing{m}, sn.nnodes, R);
        c = size(pre, 2) + 1;
        pre(:, c) = 0; post(:, c) = 0; inh(:, c) = Inf;
        for pp = 1:NP
            for k = 1:R
                pre(lvl(pp, k), c) = max(0, en(places(pp), k));
                post(lvl(pp, k), c) = max(0, fi(places(pp), k));
                inh(lvl(pp, k), c) = ih(places(pp), k);
            end
        end
        inh(inh(:, c) <= 0, c) = Inf;   % a zero threshold is the "no arc" filler of older models
        ns = param.nmodeservers(m);
        if ns >= 1e9, ns = Inf; end   % GlobalConstants.MaxInt stands for infinite servers
        rate(c) = r; imm(c) = isimm; srv(c) = ns; %#ok<AGROW>
        tname{c} = sprintf('%s.%s', sn.nodenames{ind}, i_modename(param, m)); %#ok<AGROW>
        tnode(c) = ind; tmode(c) = m; %#ok<AGROW>
    end
end
nmodes = size(pre, 2);

% ---- arrivals from Sources, as transitions with no input place
lambda = zeros(1, R);
srcst = zeros(1, R);
for ind = find(sn.nodetype(:)' == NodeType.Source)
    ist = sn.nodeToStation(ind);
    for k = 1:R
        lk = sn.rates(ist, k);
        if isnan(lk) || lk <= 0, continue; end
        if sn.procid(ist, k) ~= ProcessType.EXP
            line_error('LINE:unsupported:NonExponential', mfilename, sprintf(['class %s arrives ' ...
                'at the Source with a non-exponential process; the ispn method needs Poisson ' ...
                'arrivals'], sn.classnames{k}));
        end
        lambda(k) = lambda(k) + lk;
        srcst(k) = ist;
        for jnd = 1:sn.nnodes
            for r = 1:R
                pr = sn.rtnodes((ind - 1) * R + k, (jnd - 1) * R + r);
                if pr <= 0, continue; end
                pp = find(places == jnd, 1);
                if isempty(pp)
                    line_error('LINE:unsupported:Structure', mfilename, sprintf(['the Source ' ...
                        'routes class %s to %s, which is not a Place'], sn.classnames{k}, sn.nodenames{jnd}));
                end
                c = size(pre, 2) + 1;
                pre(:, c) = 0; post(:, c) = 0; inh(:, c) = Inf;
                post(lvl(pp, r), c) = 1;
                rate(c) = lk * pr; imm(c) = false; srv(c) = 1; %#ok<AGROW>
                tname{c} = sprintf('%s.%s', sn.nodenames{ind}, sn.classnames{k}); %#ok<AGROW>
                tnode(c) = ind; tmode(c) = 0; %#ok<AGROW>
            end
        end
    end
end

% ---- initial marking
m0 = zeros(PL, 1);
anyset = false;
for pp = 1:NP
    isf = sn.nodeToStateful(places(pp));
    if isfield(sn, 'state') && numel(sn.state) >= isf && ~isempty(sn.state{isf})
        st = sn.state{isf}(1, :);
        if numel(st) >= R
            m0(lvl(pp, 1):lvl(pp, R)) = st(end - R + 1:end);
            anyset = anyset || any(st ~= 0);
        end
    end
end
if ~anyset
    for k = 1:R
        if isfinite(sn.njobs(k)) && sn.njobs(k) > 0
            pp = find(sn.stationToNode(sn.refstat(k)) == places, 1);
            if ~isempty(pp), m0(lvl(pp, k)) = sn.njobs(k); end
        end
    end
end

% ---- level names and the unbounded level
lname = cell(1, PL);
for pp = 1:NP
    for k = 1:R
        if R == 1
            lname{lvl(pp, k)} = sn.nodenames{places(pp)};
        else
            lname{lvl(pp, k)} = sprintf('%s.%s', sn.nodenames{places(pp)}, sn.classnames{k});
        end
    end
end
p0 = [];
if isfield(options, 'config') && isstruct(options.config) && isfield(options.config, 'ispn_place') ...
        && ~isempty(options.config.ispn_place)
    want = options.config.ispn_place;
    p0 = find(strcmp(lname, want), 1);
    if isempty(p0) && R > 1
        pp = find(strcmp(sn.nodenames(places), want));
        used = find(any(pre(lvl(pp, 1):lvl(pp, R), :) | post(lvl(pp, 1):lvl(pp, R), :), 2));
        if numel(used) == 1, p0 = lvl(pp, used); end
    end
    if isempty(p0)
        line_error('LINE:input:Argument', mfilename, sprintf(['options.config.ispn_place = ''%s'' ' ...
            'names no place level; the levels are %s'], want, strjoin(lname, ', ')));
    end
else
    covered = spn_ispn_covered(post - pre);
    used = any(pre ~= 0 | post ~= 0, 2)' | m0' > 0;
    cand = find(~covered & used);
    if isempty(cand)
        line_error('LINE:unsupported:Structure', mfilename, ['every place is covered by a ' ...
            'non-negative S-invariant, so the net is bounded and has a finite state space; ' ...
            'solve it with SolverCTMC']);
    elseif numel(cand) > 1
        line_error('LINE:unsupported:Structure', mfilename, sprintf(['the iSPN needs exactly one ' ...
            'unbounded place, but %d places are not covered by an S-invariant (%s); name the ' ...
            'unbounded one with options.config.ispn_place'], numel(cand), strjoin(lname(cand), ', ')));
    end
    p0 = cand;
end

% ---- solve
iopt = struct();
if isfield(options, 'config') && isstruct(options.config)
    if isfield(options.config, 'ispn_maxlevel') && ~isempty(options.config.ispn_maxlevel)
        iopt.maxlevel = options.config.ispn_maxlevel;
    end
end
res = spn_ispn(pre, post, inh, rate, imm, srv, m0, p0, iopt);

% ---- pack the analyzer contract
M = sn.nstations;
QN = zeros(M, R); UN = zeros(M, R); RN = zeros(M, R); TN = zeros(M, R);
for pp = 1:NP
    ist = sn.nodeToStation(places(pp));
    for k = 1:R
        l = lvl(pp, k);
        QN(ist, k) = res.meanmarking(l);
        UN(ist, k) = QN(ist, k);
        TN(ist, k) = res.tput(1:nmodes) * pre(l, 1:nmodes)';
        if TN(ist, k) > 0, RN(ist, k) = QN(ist, k) / TN(ist, k); end
    end
end
XN = zeros(1, R); CN = zeros(1, R);
for k = 1:R
    if srcst(k) > 0
        TN(srcst(k), k) = lambda(k);
        XN(k) = lambda(k);
    elseif sn.refstat(k) >= 1
        XN(k) = TN(sn.refstat(k), k);
    end
    if XN(k) > 0, CN(k) = sum(QN(:, k)) / XN(k); end
end
totiter = 1;
info = struct('res', res, 'pre', pre, 'post', post, 'inh', inh, 'rate', rate, ...
    'imm', imm, 'srv', srv, 'm0', m0, 'p0', p0, 'levelname', {lname}, ...
    'transitionname', {tname}, 'transitionnode', tnode, 'transitionmode', tmode);
end

% ------------------------------------------------------------------------
function s = i_modename(param, m)
s = sprintf('m%d', m);
if isfield(param, 'modenames') && numel(param.modenames) >= m && ~isempty(param.modenames{m})
    s = param.modenames{m};
end
end
