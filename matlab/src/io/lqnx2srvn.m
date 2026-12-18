function text = lqnx2srvn(xmlText, name)
% TEXT = LQNX2SRVN(XMLTEXT, NAME) translate an LQN XML document into SRVN text.
%
% @brief Writes an LQN XML document (a char/string, not a file name) as SRVN text, the LQNS .in grammar.
% @details The writer is the inverse of srvn2lqnx: LayeredNetwork.writeSRVN is writeXML followed by
% lqnx2srvn, so the mapping of a model onto the LQN schema stays in one place. The output is
% deterministic and byte-identical to the JAR, Python (line_solver.io.srvn_io.lqnx2srvn) and C++
% twins (golden: line-test.git/test/testsLQNS/srvn/expected_srvn). What SRVN cannot say is
% refused by name rather than dropped: an LQX program, SPEX parameters, a semaphore's initial
% state, the LINE dialect elements (cache, setup, call groups) and names that are not LQNS
% identifiers. Requests for output (result-*, service-time-distribution, mva-info,
% convergence-collection) are skipped, as the reader skips them. Entry phases carry no activity
% names in SRVN, so a phase activity reads back as <entry>_<phase>. Numbers are written by
% srvn_format_number, so 1.500000 becomes 1.5.
%
% @param xmlText The LQN XML document text.
% @param name The model name for the header comment; defaults to the <lqn-model name>.
% @return text The SRVN document, LF line endings, with a trailing newline.
%
% Errors: LINE:unsupported:Format for content SRVN cannot express, LINE:input:Format for malformed XML.
%
% See also srvn2lqnx, LayeredNetwork.writeSRVN

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

xmlText = char(xmlText);
[tags, an, av, kids, root] = srvnw_parse_xml(xmlText);
if nargin < 2
    name = [];
end
out = cell(1, 512);
nOut = 0;
writeDocument(name);
text = [strjoin(out(1:nOut), newline), newline];

    %% ----------------------------------------------------------- document
    function writeDocument(mname)
        if ~strcmp(tags{root}, 'lqn-model')
            srvnw_xerr(sprintf('the root element is <%s>, not <lqn-model>', tags{root}));
        end
        if isempty(mname)
            mname = getd(root, 'name', 'model');
        end
        mname = char(mname);
        for k = mkids(root)
            if ~any(strcmp(tags{k}, {'solver-params', 'processor'}))
                srvnw_unsup(sprintf('<%s> has no SRVN spelling', tags{k}));
            end
        end

        emit(['# SRVN model ', mname, ', written by LINE']);
        sp = find1(root, 'solver-params');
        comment = '';
        solver = {'1e-05', '50'};
        if sp > 0
            check(sp, {'comment', 'conv_val', 'it_limit', 'print_int', 'underrelax_coeff'}, {'pragma'});
            for pr = findall(sp, 'pragma')
                check(pr, {'param', 'value'}, {});
                emit(['#pragma ', getd(pr, 'param', ''), '=', getd(pr, 'value', '')]);
            end
            comment = getd(sp, 'comment', '');
            solver = {num(sp, 'conv_val', '1e-05'), num(sp, 'it_limit', '50')};
            pint = num(sp, 'print_int', []);
            ur = num(sp, 'underrelax_coeff', []);
            if ~isempty(pint) || ~isempty(ur)
                if isempty(pint)
                    solver{end + 1} = '0';
                else
                    solver{end + 1} = pint;
                end
            end
            if ~isempty(ur)
                solver{end + 1} = ur;
            end
        end
        if any(comment == '"')
            srvnw_unsup('the solver-params comment contains a double quote, which an SRVN string cannot hold');
        end
        emit(['G "', strjoin(srvnw_split(comment), ' '), '" ', strjoin(solver, ' '), ' -1']);

        procs = zeros(1, 0);
        groups = zeros(2, 0);      % [group; processor]
        tasks = zeros(3, 0);       % [task; processor; group or 0]
        for p = findall(root, 'processor')
            check(p, {'name', 'scheduling', 'quantum', 'multiplicity', 'replication', 'speed-factor'}, {'task', 'group'});
            procs(end + 1) = p; %#ok<AGROW>
            for k = mkids(p)
                if strcmp(tags{k}, 'group')
                    check(k, {'name', 'share', 'cap'}, {'task'});
                    groups(:, end + 1) = [k; p]; %#ok<AGROW>
                    for t = findall(k, 'task')
                        tasks(:, end + 1) = [t; p; k]; %#ok<AGROW>
                    end
                else
                    tasks(:, end + 1) = [k; p; 0]; %#ok<AGROW>
                end
            end
        end

        emit('');
        emit(sprintf('P %d', numel(procs)));
        for p = procs
            sched = lower(getd(p, 'scheduling', 'fcfs'));
            letter = procLetter(sched);
            if isempty(letter)
                srvnw_unsup(sprintf('processor "%s" uses scheduling "%s", which SRVN cannot express', getd(p, 'name', 'None'), sched));
            end
            s = ['  p ', nameOf(p, 'name'), ' ', letter];
            if letter == 'c' || letter == 's'
                s = [s, ' ', num(p, 'quantum', '0')]; %#ok<AGROW>
            elseif has(p, 'quantum') && str2double(num(p, 'quantum', [])) ~= 0
                srvnw_unsup(sprintf('processor "%s" has a quantum, which SRVN gives to "ps" and "cfs" only', getd(p, 'name', 'None')));
            end
            mult = num(p, 'multiplicity', []);
            if ~strcmp(sched, 'inf') && ~isempty(mult) && ~strcmp(mult, '1')
                s = [s, ' m ', mult]; %#ok<AGROW>
            end
            repl = num(p, 'replication', []);
            if ~isempty(repl) && ~strcmp(repl, '1')
                s = [s, ' r ', repl]; %#ok<AGROW>
            end
            speed = num(p, 'speed-factor', []);
            if ~isempty(speed) && ~strcmp(speed, '1')
                s = [s, ' R ', speed]; %#ok<AGROW>
            end
            emit(s);
        end
        emit('-1');

        if ~isempty(groups)
            emit('');
            emit(sprintf('U %d', size(groups, 2)));
            for q = 1:size(groups, 2)
                g = groups(1, q);
                p = groups(2, q);
                cap = lower(getd(g, 'cap', 'false'));
                gn = nameOf(g, 'name');
                share = num(g, 'share', '0');
                capf = '';
                if strcmp(cap, 'true')
                    capf = ' c';
                end
                emit(['  g ', gn, ' ', share, capf, ' ', getd(p, 'name', 'None')]);
            end
            emit('-1');
        end

        entries = zeros(2, 0);     % [entry; task]
        fans = {};
        emit('');
        emit(sprintf('T %d', size(tasks, 2)));
        for q = 1:size(tasks, 2)
            t = tasks(1, q);
            p = tasks(2, q);
            g = tasks(3, q);
            check(t, {'name', 'scheduling', 'multiplicity', 'replication', 'think-time', 'priority', 'queue-length'}, ...
                {'entry', 'task-activities', 'fan-in', 'fan-out'});
            sched = lower(getd(t, 'scheduling', 'fcfs'));
            letter = taskLetter(sched);
            if isempty(letter)
                srvnw_unsup(sprintf('task "%s" uses scheduling "%s", which SRVN cannot express', getd(t, 'name', 'None'), sched));
            end
            ents = findall(t, 'entry');
            if isempty(ents)
                srvnw_xerr(sprintf('task "%s" has no entries', getd(t, 'name', 'None')));
            end
            tn = nameOf(t, 'name');
            enames = cell(1, numel(ents));
            for w = 1:numel(ents)
                enames{w} = nameOf(ents(w), 'name');
            end
            s = ['  t ', tn, ' ', letter, ' ', strjoin(enames, ' '), ' -1 ', getd(p, 'name', 'None')];
            prio = num(t, 'priority', []);
            if ~isempty(prio)
                s = [s, ' ', prio]; %#ok<AGROW>
            end
            think = num(t, 'think-time', []);
            if ~isempty(think) && ~strcmp(think, '0')
                s = [s, ' z ', think]; %#ok<AGROW>
            end
            mult = num(t, 'multiplicity', []);
            if ~strcmp(sched, 'inf') && ~isempty(mult) && ~strcmp(mult, '1')
                s = [s, ' m ', mult]; %#ok<AGROW>
            end
            repl = num(t, 'replication', []);
            if ~isempty(repl) && ~strcmp(repl, '1')
                s = [s, ' r ', repl]; %#ok<AGROW>
            end
            if g > 0
                s = [s, ' g ', getd(g, 'name', 'None')]; %#ok<AGROW>
            end
            qlen = num(t, 'queue-length', []);
            if ~isempty(qlen)
                s = [s, ' q ', qlen]; %#ok<AGROW>
            end
            emit(s);
            for f = findall(t, 'fan-in')
                check(f, {'source', 'value'}, {});
                fans{end + 1} = ['  I ', nameOf(f, 'source'), ' ', getd(t, 'name', 'None'), ' ', num(f, 'value', '1')]; %#ok<AGROW>
            end
            for f = findall(t, 'fan-out')
                check(f, {'dest', 'value'}, {});
                fans{end + 1} = ['  O ', getd(t, 'name', 'None'), ' ', nameOf(f, 'dest'), ' ', num(f, 'value', '1')]; %#ok<AGROW>
            end
            entries = [entries, [ents; repmat(t, 1, numel(ents))]]; %#ok<AGROW>
        end
        for q = 1:numel(fans)
            emit(fans{q});
        end
        emit('-1');

        bound = containers.Map('KeyType', 'char', 'ValueType', 'char');
        for q = 1:size(tasks, 2)
            ta = find1(tasks(1, q), 'task-activities');
            if ta > 0
                for a = findall(ta, 'activity')
                    if has(a, 'bound-to-entry') && ~isKey(bound, getd(a, 'bound-to-entry', ''))
                        bound(getd(a, 'bound-to-entry', '')) = getd(a, 'name', 'None');
                    end
                end
            end
        end
        emit('');
        emit(sprintf('E %d', size(entries, 2)));
        for q = 1:size(entries, 2)
            e = entries(1, q);
            check(e, {'name', 'type', 'open-arrival-rate', 'priority', 'semaphore', 'rwlock'}, ...
                {'forwarding', 'entry-phase-activities'});
            en = getd(e, 'name', 'None');
            rate = num(e, 'open-arrival-rate', []);
            if ~isempty(rate) && ~strcmp(rate, '0')
                emit(['  a ', en, ' ', rate]);
            end
            prio = num(e, 'priority', []);
            if ~isempty(prio)
                emit(['  p ', en, ' ', prio]);
            end
            if has(e, 'semaphore')
                sv = getd(e, 'semaphore', '');
                switch sv
                    case 'signal', emit(['  P ', en]);
                    case 'wait', emit(['  V ', en]);
                    otherwise, srvnw_unsup(sprintf('entry "%s" has semaphore="%s"', en, sv));
                end
            end
            if has(e, 'rwlock')
                rv = getd(e, 'rwlock', '');
                letter = rwLetter(rv);
                if isempty(letter)
                    srvnw_unsup(sprintf('entry "%s" has rwlock="%s"', en, rv));
                end
                emit(['  ', letter, ' ', en]);
            end
            epa = find1(e, 'entry-phase-activities');
            acts = zeros(1, 0);    % acts(k) = activity element of phase k, 0 when absent
            if epa > 0
                check(epa, {}, {'activity'});
                for a = findall(epa, 'activity')
                    check(a, {'name', 'phase', 'host-demand-mean', 'host-demand-cvsq', 'call-order', 'think-time', ...
                        'max-service-time'}, {'synch-call', 'asynch-call'});
                    k = fix(str2double(num(a, 'phase', '1')));
                    if k < 1 || (k <= numel(acts) && acts(k) > 0)
                        srvnw_xerr(sprintf('entry "%s" has two activities for phase %d', en, k));
                    end
                    acts(k) = a; %#ok<AGROW>
                end
            end
            if isKey(bound, en)
                if any(acts > 0)
                    srvnw_unsup(sprintf('entry "%s" has both phases and a start activity, which SRVN cannot express', en));
                end
                emit(['  A ', en, ' ', bound(en)]);
            end
            if any(acts > 0)
                [plines, calls] = phaseLists(acts);
                for w = 1:size(plines, 1)
                    emit(['  ', plines{w, 1}, ' ', en, ' ', strjoin(plines{w, 2}, ' '), ' -1']);
                end
                for w = 1:size(calls, 1)
                    emit(['  ', calls{w, 1}, ' ', en, ' ', calls{w, 2}, ' ', strjoin(calls{w, 3}, ' '), ' -1']);
                end
            end
            for f = findall(e, 'forwarding')
                check(f, {'dest', 'prob'}, {});
                emit(['  F ', en, ' ', nameOf(f, 'dest'), ' ', num(f, 'prob', '0'), ' -1']);
            end
        end
        emit('-1');

        for q = 1:size(tasks, 2)
            t = tasks(1, q);
            ta = find1(t, 'task-activities');
            if ta == 0
                continue
            end
            activitySection(t, ta);
        end
    end

    %% ------------------------------------------------------------ helpers
    function emit(str)
        nOut = nOut + 1;
        if nOut > numel(out)
            out{2 * numel(out)} = [];
        end
        out{nOut} = str;
    end

    function tf = has(el, attr)
        tf = any(strcmp(an{el}, attr));
    end

    function v = getd(el, attr, dflt)
        k = find(strcmp(an{el}, attr), 1);
        if isempty(k)
            v = dflt;
        else
            v = av{el}{k};
        end
    end

    function ks = mkids(el)
        ks = kids{el};
        keep = true(1, numel(ks));
        for w = 1:numel(ks)
            tg = tags{ks(w)};
            keep(w) = ~strncmp(tg, 'result-', 7) && ~any(strcmp(tg, {'service-time-distribution', 'mva-info', ...
                'convergence-collection'}));
        end
        ks = ks(keep);
    end

    function ks = findall(el, tg)
        ks = kids{el};
        ks = ks(strcmp(tags(ks), tg));
    end

    function k = find1(el, tg)
        ks = findall(el, tg);
        if isempty(ks)
            k = 0;
        else
            k = ks(1);
        end
    end

    function check(el, allowed, allowedKids)
        nmattr = getd(el, 'name', '');
        if ~isempty(nmattr)
            where = [' name="', nmattr, '"'];
        else
            where = '';
        end
        names = an{el};
        for w = 1:numel(names)
            if ~any(strcmp(names{w}, allowed))
                srvnw_unsup(sprintf('attribute "%s" of <%s%s> has no SRVN spelling', names{w}, tags{el}, where));
            end
        end
        for k = mkids(el)
            if ~any(strcmp(tags{k}, allowedKids))
                srvnw_unsup(sprintf('<%s> inside <%s%s> has no SRVN spelling', tags{k}, tags{el}, where));
            end
        end
    end

    function v = num(el, attr, dflt)
        k = find(strcmp(an{el}, attr), 1);
        if isempty(k)
            v = dflt;
            return
        end
        txt = av{el}{k};
        [x, ok] = srvnw_float(txt);
        if ~ok
            srvnw_unsup(sprintf('%s="%s" of <%s> is not a number (SPEX and LQX expressions have no SRVN spelling here)', ...
                attr, txt, tags{el}));
        end
        if ~isfinite(x)
            srvnw_unsup(sprintf('%s="%s" of <%s> is not finite', attr, txt, tags{el}));
        end
        v = srvn_format_number(x);
    end

    function v = callsMean(c, actName)
        % lqn-core.xsd requires calls-mean and no default is sound for it, so
        % an absent or empty value is LINE:input:Format, as in the LQN readers
        k = find(strcmp(an{c}, 'calls-mean'), 1);
        if isempty(k) || isempty(strtrim(av{c}{k}))
            srvnw_xerr(sprintf(['activity "%s" has a <%s> to entry "%s" with no calls-mean attribute; ', ...
                'lqn-core.xsd requires it'], actName, tags{c}, getd(c, 'dest', 'None')));
        end
        v = num(c, 'calls-mean', []);
    end

    function nm = nameOf(el, attr)
        k = find(strcmp(an{el}, attr), 1);
        if isempty(k)
            srvnw_xerr(sprintf('<%s> has no %s', tags{el}, attr));
        end
        nm = av{el}{k};
        if isempty(regexp(nm, '^[A-Za-z_][A-Za-z0-9_]+$', 'once'))
            srvnw_unsup(sprintf(['the name "%s" is not an LQNS identifier (a letter or "_", then at least one letter, ', ...
                'digit or "_"); write the model with use_abstract_names=True'], nm));
        end
    end

    function [plines, calls] = phaseLists(acts)
        K = numel(acts);
        plines = cell(0, 2);
        fields = {'s', 'host-demand-mean', '0'; 'c', 'host-demand-cvsq', '1'; 'Z', 'think-time', '0'; ...
            'M', 'max-service-time', '0'};
        for fi = 1:size(fields, 1)
            vals = cell(1, K);
            anyv = false;
            for k = 1:K
                if acts(k) > 0
                    vals{k} = num(acts(k), fields{fi, 2}, []);
                end
                anyv = anyv || ~isempty(vals{k});
            end
            if strcmp(fields{fi, 1}, 's') || anyv
                for k = 1:K
                    if isempty(vals{k})
                        vals{k} = fields{fi, 3};
                    end
                end
                plines(end + 1, :) = {fields{fi, 1}, vals}; %#ok<AGROW>
            end
            if strcmp(fields{fi, 1}, 'c')
                det = false(1, K);
                for k = 1:K
                    det(k) = acts(k) > 0 && strcmp(upper(getd(acts(k), 'call-order', 'STOCHASTIC')), 'DETERMINISTIC');
                end
                if any(det)
                    fv = repmat({'0'}, 1, K);
                    fv(det) = {'1'};
                    plines(end + 1, :) = {'f', fv}; %#ok<AGROW>
                end
            end
        end
        calls = cell(0, 3);    % {letter, dest, {per-phase counts}}
        for k = 1:K
            if acts(k) == 0
                continue
            end
            seen = {};
            for c = mkids(acts(k))
                if ~any(strcmp(tags{c}, {'synch-call', 'asynch-call'}))
                    continue
                end
                if strcmp(tags{c}, 'synch-call')
                    letter = 'y';
                else
                    letter = 'z';
                end
                dst = nameOf(c, 'dest');
                key = [letter, ' ', dst];
                if any(strcmp(seen, key))
                    srvnw_unsup(sprintf('phase %d of entry "%s" calls "%s" twice; SRVN carries one count per phase', ...
                        k, getd(acts(k), 'name', 'None'), dst));
                end
                seen{end + 1} = key; %#ok<AGROW>
                row = 0;
                for w = 1:size(calls, 1)
                    if strcmp(calls{w, 1}, letter) && strcmp(calls{w, 2}, dst)
                        row = w;
                        break
                    end
                end
                if row == 0
                    calls(end + 1, :) = {letter, dst, repmat({'0'}, 1, K)}; %#ok<AGROW>
                    row = size(calls, 1);
                end
                calls{row, 3}{k} = callsMean(c, getd(acts(k), 'name', 'None'));
            end
        end
    end

    function activitySection(t, ta)
        check(ta, {}, {'activity', 'precedence', 'reply-entry'});
        tname = getd(t, 'name', 'None');
        emit('');
        emit(['A ', tname]);
        for a = findall(ta, 'activity')
            check(a, {'name', 'phase', 'host-demand-mean', 'host-demand-cvsq', 'call-order', 'think-time', ...
                'max-service-time', 'bound-to-entry'}, {'synch-call', 'asynch-call'});
            aname = nameOf(a, 'name');
            emit(['  s ', aname, ' ', num(a, 'host-demand-mean', '0')]);
            if has(a, 'host-demand-cvsq')
                emit(['  c ', aname, ' ', num(a, 'host-demand-cvsq', [])]);
            end
            if strcmp(upper(getd(a, 'call-order', 'STOCHASTIC')), 'DETERMINISTIC')
                emit(['  f ', aname, ' 1']);
            end
            zm = {'Z', 'think-time'; 'M', 'max-service-time'};
            for w = 1:2
                v = num(a, zm{w, 2}, []);
                if ~isempty(v) && ~strcmp(v, '0')
                    emit(['  ', zm{w, 1}, ' ', aname, ' ', v]);
                end
            end
            for c = mkids(a)
                check(c, {'dest', 'calls-mean'}, {});
                if strcmp(tags{c}, 'synch-call')
                    letter = 'y';
                else
                    letter = 'z';
                end
                emit(['  ', letter, ' ', aname, ' ', nameOf(c, 'dest'), ' ', callsMean(c, aname)]);
            end
        end
        % replies: activity -> entries, in first-appearance order
        repAct = {};
        repEnts = {};
        for re = findall(ta, 'reply-entry')
            check(re, {'name'}, {'reply-activity'});
            for ra = findall(re, 'reply-activity')
                check(ra, {'name'}, {});
                ran = getd(ra, 'name', 'None');
                r = find(strcmp(repAct, ran), 1);
                if isempty(r)
                    repAct{end + 1} = ran; %#ok<AGROW>
                    repEnts{end + 1} = {}; %#ok<AGROW>
                    r = numel(repAct);
                end
                ren = getd(re, 'name', 'None');
                if ~any(strcmp(repEnts{r}, ren))
                    repEnts{r}{end + 1} = ren;
                end
            end
        end
        pending = true(1, numel(repAct));
        conns = {};
        for pr = findall(ta, 'precedence')
            parts = mkids(pr);
            ptags = tags(parts);
            isPre = ismember(ptags, {'pre', 'pre-AND', 'pre-OR'});
            isPost = strncmp(ptags, 'post', 4);
            pre = parts(isPre);
            post = parts(isPost);
            if numel(pre) ~= 1 || numel(post) > 1 || numel(pre) + numel(post) ~= numel(parts)
                srvnw_unsup(sprintf('a <precedence> of task "%s" is not one pre list and at most one post list', tname));
            end
            if strcmp(tags{pre}, 'pre-AND')
                check(pre, {'quorum'}, {'activity'});
            else
                check(pre, {}, {'activity'});
            end
            pacts = findall(pre, 'activity');
            names = cell(1, numel(pacts));
            for w = 1:numel(pacts)
                names{w} = nameOf(pacts(w), 'name');
            end
            for w = 1:numel(pacts)
                check(pacts(w), {'name'}, {});
            end
            if isempty(names) || (strcmp(tags{pre}, 'pre') && numel(names) ~= 1)
                srvnw_xerr(sprintf('a <%s> of task "%s" lists %d activities', tags{pre}, tname, numel(names)));
            end
            if isempty(post) && ~anyPending(names)
                continue % a bare activity says nothing, and lqns refuses it; the reader writes one for a reply
            end
            refs = cell(1, numel(names));
            for w = 1:numel(names)
                refs{w} = ref(names{w});
            end
            if strcmp(tags{pre}, 'pre-AND')
                s = strjoin(refs, ' & ');
            else
                s = strjoin(refs, ' + ');
            end
            if has(pre, 'quorum')
                s = [s, ' (', num(pre, 'quorum', []), ')']; %#ok<AGROW>
            end
            if ~isempty(post)
                items = findall(post, 'activity');
                switch tags{post}
                    case 'post-OR'
                        check(post, {}, {'activity'});
                        for w = 1:numel(items)
                            check(items(w), {'name', 'prob'}, {});
                        end
                        parts2 = cell(1, numel(items));
                        for w = 1:numel(items)
                            pv = num(items(w), 'prob', '0');
                            parts2{w} = ['(', pv, ') ', nameOf(items(w), 'name')];
                        end
                        rhs = strjoin(parts2, ' + ');
                    case 'post-LOOP'
                        check(post, {'end'}, {'activity'});
                        if numel(items) ~= 1
                            srvnw_unsup(sprintf('the loop in task "%s" has %d bodies; SRVN gives a loop one body', ...
                                tname, numel(items)));
                        end
                        check(items(1), {'name', 'count'}, {});
                        cnt = num(items(1), 'count', '1');
                        rhs = [cnt, ' * ', nameOf(items(1), 'name')];
                        if has(post, 'end')
                            rhs = [rhs, ', ', nameOf(post, 'end')]; %#ok<AGROW>
                        end
                    case {'post', 'post-AND'}
                        check(post, {}, {'activity'});
                        for w = 1:numel(items)
                            check(items(w), {'name'}, {});
                        end
                        if strcmp(tags{post}, 'post') && numel(items) ~= 1
                            srvnw_xerr(sprintf('a <post> of task "%s" lists %d activities', tname, numel(items)));
                        end
                        parts2 = cell(1, numel(items));
                        for w = 1:numel(items)
                            parts2{w} = nameOf(items(w), 'name');
                        end
                        rhs = strjoin(parts2, ' & ');
                    otherwise
                        srvnw_unsup(sprintf('<%s> in task "%s" has no SRVN spelling', tags{post}, tname));
                end
                if isempty(items)
                    srvnw_xerr(sprintf('a <%s> of task "%s" lists no activities', tags{post}, tname));
                end
                s = [s, ' -> ', rhs]; %#ok<AGROW>
            end
            conns{end + 1} = s; %#ok<AGROW>
        end
        for w = 1:numel(repAct)
            if pending(w)
                conns{end + 1} = ref(repAct{w}); %#ok<AGROW>
            end
        end
        if ~isempty(conns)
            emit('  :');
            for w = 1:numel(conns)
                if w < numel(conns)
                    emit(['  ', conns{w}, ';']);
                else
                    emit(['  ', conns{w}]);
                end
            end
        end
        emit('-1');

        function tf = anyPending(nms)
            tf = false;
            for z = 1:numel(nms)
                r2 = find(strcmp(repAct, nms{z}), 1);
                if ~isempty(r2) && pending(r2)
                    tf = true;
                    return
                end
            end
        end

        % lqns takes a reply list on the pre side of a connection only, so a terminal activity replies standalone
        function str = ref(nm)
            r2 = find(strcmp(repAct, nm), 1);
            if isempty(r2) || ~pending(r2)
                str = nm;
            else
                pending(r2) = false;
                str = [nm, '[', strjoin(repEnts{r2}, ', '), ']'];
            end
        end
    end
end


%% ============================================================== subfunctions
function srvnw_unsup(msg)
line_error('LINE:unsupported:Format', 'lqnx2srvn', ['SRVN output: ', msg]);
end

function srvnw_xerr(msg)
line_error('LINE:input:Format', 'lqnx2srvn', ['SRVN output: ', msg]);
end

function c = srvnw_split(s)
% Python str.split(): runs of whitespace, no empty fields
c = regexp(s, '[^\s\x{1c}-\x{1f}\x{85}\x{a0}]+', 'match');
if isempty(c)
    c = {};
end
end

function [x, ok] = srvnw_float(t)
% Python float(t): surrounding whitespace, '_' between digits, inf/infinity/nan in any case
t = regexprep(t, '^[\s\x{1c}-\x{1f}\x{85}\x{a0}]+|[\s\x{1c}-\x{1f}\x{85}\x{a0}]+$', '');
x = NaN;
ok = false;
dg = '\d(_?\d)*';
if ~isempty(regexp(t, ['^[+-]?((', dg, ')(\.(', dg, ')?)?|\.', dg, ')([eE][+-]?', dg, ')?$'], 'once'))
    x = str2double(strrep(t, '_', ''));
    ok = true;
elseif ~isempty(regexpi(t, '^[+-]?(inf|infinity|nan)$', 'once'))
    ok = true;
    if any(lower(t) == 'n') && ~contains(lower(t), 'inf')
        x = NaN;
    elseif t(1) == '-'
        x = -Inf;
    else
        x = Inf;
    end
end
end

function s = procLetter(sched)
switch sched
    case 'fcfs', s = 'f';
    case 'hol', s = 'h';
    case {'pri', 'pp'}, s = 'p';
    case {'rand', 'siro'}, s = 'r';
    case 'inf', s = 'i';
    case {'cfs', 'gps'}, s = 'c';
    case 'ps', s = 's';
    otherwise, s = '';
end
end

function s = taskLetter(sched)
switch sched
    case 'ref', s = 'r';
    case 'fcfs', s = 'n';
    case 'hol', s = 'h';
    case {'pri', 'pp'}, s = 'p';
    case 'inf', s = 'i';
    case 'poll', s = 'P';
    case 'burst', s = 'b';
    case 'uniform', s = 'u';
    case 'semaphore', s = 'S';
    case 'rwlock', s = 'W';
    otherwise, s = '';
end
end

function s = rwLetter(v)
switch v
    case 'r-lock', s = 'R';
    case 'r-unlock', s = 'U';
    case 'w-lock', s = 'W';
    case 'w-unlock', s = 'X';
    otherwise, s = '';
end
end

function [tags, an, av, kids, root] = srvnw_parse_xml(src)
% A well-formedness-checking XML reader for the element tree only: elements, their attributes in
% document order (entity-decoded and whitespace-normalised as XML prescribes) and their children.
% Text, comments, processing instructions, CDATA and the DOCTYPE are skipped.
src = strrep(strrep(src, sprintf('\r\n'), newline), sprintf('\r'), newline);
n = numel(src);
d = double(src);
cap = 64;
tags = cell(1, cap);
an = cell(1, cap);
av = cell(1, cap);
kids = cell(1, cap);
ne = 0;
stack = zeros(1, 0);
root = 0;
isNL = (d == 10);
nlBefore = [0, cumsum(isNL(1:end - 1))];
nlList = find(isNL);
ltList = [find(d == 60), n + 1];
ltBefore = [0, cumsum(d(1:end - 1) == 60)];
nextLT = ltList(ltBefore + 1);
dqList = [find(d == 34), n + 1];
nextDQ = dqList([0, cumsum(d(1:end - 1) == 34)] + 1);
sqList = [find(d == 39), n + 1];
nextSQ = sqList([0, cumsum(d(1:end - 1) == 39)] + 1);
i = 1;
done = false;
while i <= n
    j = nextLT(i);
    if j > i && any(~isspace(src(i:j - 1))) && (isempty(stack))
        if done
            fail('junk after document element', i);
        else
            fail('syntax error', i);
        end
    end
    if j > n
        break
    end
    if j + 1 > n
        fail('unclosed token', j);
    end
    c = src(j + 1);
    if c == '?'
        k = strfind(src(j:end), '?>');
        if isempty(k), fail('unclosed token', j); end
        i = j + k(1) + 1;
    elseif c == '!'
        if j + 3 <= n && strcmp(src(j:j + 3), '<!--')
            k = strfind(src(j + 4:end), '-->');
            if isempty(k), fail('unclosed token', j); end
            i = j + 4 + k(1) + 2;
        elseif j + 8 <= n && strcmp(src(j:j + 8), '<![CDATA[')
            if isempty(stack), fail('syntax error', j); end
            k = strfind(src(j + 9:end), ']]>');
            if isempty(k), fail('unclosed CDATA section', j); end
            i = j + 9 + k(1) + 2;
        elseif j + 8 <= n && strcmp(src(j:j + 8), '<!DOCTYPE')
            depth = 0;
            k = j + 9;
            while k <= n && ~(src(k) == '>' && depth == 0)
                if src(k) == '['
                    depth = depth + 1;
                elseif src(k) == ']'
                    depth = depth - 1;
                end
                k = k + 1;
            end
            if k > n, fail('unclosed token', j); end
            i = k + 1;
        else
            fail('not well-formed (invalid token)', j);
        end
    elseif c == '/'
        k = j + 2;
        while k <= n && ~isspace(src(k)) && src(k) ~= '>'
            k = k + 1;
        end
        tg = src(j + 2:k - 1);
        while k <= n && isspace(src(k))
            k = k + 1;
        end
        if k > n, fail('unclosed token', j); end
        if src(k) ~= '>', fail('not well-formed (invalid token)', k); end
        if isempty(stack) || ~strcmp(tags{stack(end)}, tg)
            fail('mismatched tag', j);
        end
        stack(end) = [];
        if isempty(stack)
            done = true;
        end
        i = k + 1;
    else
        if done
            fail('junk after document element', j);
        end
        k = j + 1;
        while k <= n && ~isspace(src(k)) && src(k) ~= '>' && ~(src(k) == '/' && k < n && src(k + 1) == '>')
            k = k + 1;
        end
        tg = src(j + 1:k - 1);
        if isempty(tg) || isempty(regexp(tg, '^[A-Za-z_:][-A-Za-z0-9_.:]*$', 'once'))
            fail('not well-formed (invalid token)', j + 1);
        end
        names = {};
        vals = {};
        selfClose = false;
        while true
            ws = k;
            while k <= n && isspace(src(k))
                k = k + 1;
            end
            if k > n, fail('unclosed token', j); end
            if src(k) == '>'
                k = k + 1;
                break
            end
            if src(k) == '/'
                if k < n && src(k + 1) == '>'
                    selfClose = true;
                    k = k + 2;
                    break
                end
                fail('not well-formed (invalid token)', k);
            end
            if ws == k
                fail('not well-formed (invalid token)', k);
            end
            a0 = k;
            while k <= n && ~isspace(src(k)) && src(k) ~= '=' && src(k) ~= '>' && src(k) ~= '/'
                k = k + 1;
            end
            anm = src(a0:k - 1);
            if isempty(regexp(anm, '^[A-Za-z_:][-A-Za-z0-9_.:]*$', 'once'))
                fail('not well-formed (invalid token)', a0);
            end
            while k <= n && isspace(src(k))
                k = k + 1;
            end
            if k > n, fail('unclosed token', j); end
            if src(k) ~= '=', fail('not well-formed (invalid token)', k); end
            k = k + 1;
            while k <= n && isspace(src(k))
                k = k + 1;
            end
            if k > n, fail('unclosed token', j); end
            q = src(k);
            if q ~= '"' && q ~= ''''
                fail('not well-formed (invalid token)', k);
            end
            if k + 1 > n
                e = n + 1;
            elseif q == '"'
                e = nextDQ(k + 1);
            else
                e = nextSQ(k + 1);
            end
            if e > n, fail('unclosed token', j); end
            raw = src(k + 1:e - 1);
            if any(raw == '<'), fail('not well-formed (invalid token)', k + find(raw == '<', 1)); end
            if any(strcmp(names, anm)), fail('duplicate attribute', a0); end
            names{end + 1} = anm; %#ok<AGROW>
            vals{end + 1} = decode(raw, k + 1); %#ok<AGROW>
            k = e + 1;
        end
        ne = ne + 1;
        if ne > cap
            cap = 2 * cap;
            tags{cap} = [];
            an{cap} = [];
            av{cap} = [];
            kids{cap} = [];
        end
        tags{ne} = tg;
        an{ne} = names;
        av{ne} = vals;
        kids{ne} = zeros(1, 0);
        if isempty(stack)
            root = ne;
        else
            kids{stack(end)}(end + 1) = ne;
        end
        if selfClose
            if isempty(stack)
                done = true;
            end
        else
            stack(end + 1) = ne; %#ok<AGROW>
        end
        i = k;
    end
end
if root == 0 || ~isempty(stack)
    fail('no element found', n + 1);
end
tags = tags(1:ne);
an = an(1:ne);
av = av(1:ne);
kids = kids(1:ne);

    function v = decode(raw, at)
        v = regexprep(raw, '[\t\n]', ' ');
        if ~any(v == '&')
            return
        end
        parts = regexp(v, '&([^;&]*);', 'tokens');
        if numel(regexp(v, '&', 'start')) ~= numel(parts)
            fail('not well-formed (invalid token)', at);
        end
        for w = 1:numel(parts)
            ent = parts{w}{1};
            switch ent
                case 'lt', ch = '<';
                case 'gt', ch = '>';
                case 'amp', ch = '&';
                case 'quot', ch = '"';
                case 'apos', ch = '''';
                otherwise
                    if ~isempty(regexp(ent, '^#[0-9]+$', 'once'))
                        ch = char(str2double(ent(2:end)));
                    elseif ~isempty(regexp(ent, '^#x[0-9A-Fa-f]+$', 'once'))
                        ch = char(hex2dec(ent(3:end)));
                    else
                        fail('undefined entity', at);
                    end
            end
            parts{w} = ch;
        end
        lit = regexp(v, '&[^;&]*;', 'split');
        v = lit{1};
        for w = 1:numel(parts)
            v = [v, parts{w}, lit{w + 1}]; %#ok<AGROW>
        end
    end

    function fail(msg, at)
        % expat's "<message>: line L, column C" (C counted from 0)
        if n == 0
            srvnw_xerr(sprintf('the LQN XML is malformed: %s: line 1, column 0', msg));
        end
        ln = 1 + nlBefore(min(at, n));
        if at > n && n > 0 && d(n) == 10
            ln = ln + 1;
        end
        if ln > 1
            col = at - nlList(ln - 1) - 1;
        else
            col = at - 1;
        end
        srvnw_xerr(sprintf('the LQN XML is malformed: %s: line %d, column %d', msg, ln, col));
    end
end
