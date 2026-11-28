function net = spn_net(sn, caller)
% NET = SPN_NET(SN, CALLER)
% The untimed Petri net that the structural and behavioural property functions
% (SPN_TINVARIANTS, SPN_SIPHONS, SPN_TRAPS, SPN_STRUCTPROPS, SPN_REACHGRAPH,
% SPN_REACHPROPS, SPN_PROPERTIES) all work on, read from a NetworkStruct.
%
% Levels are the (place, class) pairs of SPN_SINVARIANTS, place-major, level =
% (pp-1)*R+k. Events are the (transition, mode) pairs in node order and, within
% a transition, in mode order. Per event the arcs are read as SPN_SINVARIANTS
% reads them: pre = max(0, enabling), post = max(0, firing), and the inhibitor
% threshold is inhibiting (Inf: no arc). Pre and post multiplicities must be
% integral and are refused otherwise.
%
% IGNORED lists the GSPN features present in the net that a purely structural
% (incidence-matrix) argument cannot see:
%   'inhibitor'  some event has a finite inhibitor threshold on a place level
%   'immediate'  the net mixes IMMEDIATE and TIMED events, so the immediate
%                ones take precedence over the timed ones
%   'priority'   the IMMEDIATE events carry more than one firing priority
% The reachability graph honours all three; the net is monotone (a larger
% marking enables at least the events of a smaller one) exactly when IGNORED
% is empty.
%
% A model with an open class is refused: its arrivals reach a place through a
% Source routing, not through a transition, so the incidence matrix would not
% describe the token game.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

places = find(sn.nodetype == NodeType.Place);
transitions = find(sn.nodetype == NodeType.Transition);
if isempty(places) || isempty(transitions)
    line_error('LINE:input:Model', caller, 'the model holds no Place or no Transition node');
end
R = sn.nclasses;
for k = 1:R
    if ~isfinite(sn.njobs(k))
        line_error('LINE:unsupported:OpenClass', caller, sprintf(['class %d is open: its ' ...
            'arrivals enter a place through a Source routing rather than a transition, so ' ...
            'the incidence matrix does not describe the token game'], k));
    end
end
places = places(:)';
P = numel(places);
n = P * R;

evtrans = []; evmode = [];
Pre = zeros(n, 0); Post = zeros(n, 0); Inh = zeros(n, 0);
immediate = false(1, 0); prio = zeros(1, 0); weight = zeros(1, 0);
for ind = transitions(:)'
    param = sn.nodeparam{ind};
    for m = 1:param.nmodes
        pre = zeros(sn.nnodes, R);
        post = zeros(sn.nnodes, R);
        inh = Inf(sn.nnodes, R);
        if numel(param.enabling) >= m && ~isempty(param.enabling{m})
            pre = reshape(param.enabling{m}, sn.nnodes, R);
        end
        if numel(param.firing) >= m && ~isempty(param.firing{m})
            post = reshape(param.firing{m}, sn.nnodes, R);
        end
        if isfield(param, 'inhibiting') && numel(param.inhibiting) >= m && ~isempty(param.inhibiting{m})
            inh = reshape(param.inhibiting{m}, sn.nnodes, R);
        end
        cpre = zeros(n, 1); cpost = zeros(n, 1); cinh = Inf(n, 1);
        for pp = 1:P
            for k = 1:R
                l = (pp - 1) * R + k;
                cpre(l) = i_asinteger(max(0, pre(places(pp), k)), 'an enabling arc', caller);
                cpost(l) = i_asinteger(max(0, post(places(pp), k)), 'a firing arc', caller);
                cinh(l) = inh(places(pp), k);
            end
        end
        isimm = isfield(param, 'timing') && numel(param.timing) >= m && ...
            param.timing(m) == TimingStrategy.IMMEDIATE;
        pr = 1;
        if isfield(param, 'firingprio') && numel(param.firingprio) >= m
            pr = param.firingprio(m);
        end
        w = 1;
        if isfield(param, 'fireweight') && numel(param.fireweight) >= m
            w = param.fireweight(m);
        end
        evtrans(end+1) = ind; %#ok<AGROW>
        evmode(end+1) = m; %#ok<AGROW>
        Pre(:, end+1) = cpre; %#ok<AGROW>
        Post(:, end+1) = cpost; %#ok<AGROW>
        Inh(:, end+1) = cinh; %#ok<AGROW>
        immediate(end+1) = isimm; %#ok<AGROW>
        prio(end+1) = pr; %#ok<AGROW>
        weight(end+1) = w; %#ok<AGROW>
    end
end
if isempty(evtrans)
    line_error('LINE:input:Model', caller, 'the net has no firing mode');
end

ignored = {};
if any(isfinite(Inh(:))), ignored{end+1} = 'inhibitor'; end
if any(immediate) && any(~immediate), ignored{end+1} = 'immediate'; end
if numel(unique(prio(immediate))) > 1, ignored{end+1} = 'priority'; end

net = struct('places', places, 'R', R, 'n', n, 'E', numel(evtrans), ...
    'transitions', evtrans, 'modes', evmode, 'Pre', Pre, 'Post', Post, ...
    'C', Post - Pre, 'Inh', Inh, 'immediate', immediate, 'prio', prio, ...
    'weight', weight);
net.ignored = ignored;
end

% -------------------------------------------------------------------------
function v = i_asinteger(x, what, caller)
r = floor(x + 0.5);
if abs(x - r) > 1e-9
    line_error('LINE:input:Model', caller, sprintf(['%s is not integral; a fractional arc ' ...
        'multiplicity has no Petri-net meaning'], what));
end
v = r;
end
