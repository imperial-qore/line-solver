function xml = srvn2lqnx(src, name)
% XML = SRVN2LQNX(SRC, NAME) translate SRVN text into an LQN XML document.
%
% @brief Translates an SRVN document (the LQNS .in / .lqn text grammar) into the LQN XML interchange.
% @details The translation is deterministic and reproduced byte for byte by the JAR
% (jline.io.SRVN2LQNX), Python (line_solver.io.srvn_io.srvn2lqnx) and C++
% (line::lqn::srvn2lqnx) twins, which is what their parity tests compare against the golden
% in line-test.git/test/testsLQNS/srvn/expected. LayeredNetwork.parseSRVN feeds the result to
% LayeredNetwork.parseXML, so loading model.in builds the model that loading the .lqnx written
% by "lqn2xml -Oxml model.in" builds.
%
% Grammar covered (LQNS 6): the G, P, U, T, E, A and R sections; processor, task, group, entry
% and activity declarations with every option LQNS accepts; fan-in/fan-out (I/O); semaphore
% and rwlock entries; activity precedence (sequence, AND/OR fork and join, quorum join, loop,
% reply lists); #pragma lines; and SPEX scalar parameters ($x = expr), which are substituted.
% A SPEX sweep ($x = [ ... ]) used by the model is refused (LINE:unsupported:Format), since one
% LayeredNetwork carries one value per parameter. SPEX observations (%u $U), histogram
% requests (H) and the R result list are requests for output and are skipped. Numbers are
% copied verbatim from the source token (a leading '+' dropped); only computed parameter
% values are spelled by srvn_format_number.
%
% @param src The SRVN document text (char or string).
% @param name The model name written to <lqn-model name=...>; defaults to 'model'.
% @return xml The LQN XML document, LF line endings, with a trailing newline.
%
% Errors: LINE:input:Format on a syntax or reference error, LINE:unsupported:Format when the
% model uses a SPEX sweep.
%
% See also LayeredNetwork.parseSRVN, srvn_is_file, srvn_format_number

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(name)
    name = 'model';
end
src = char(src);
name = char(name);
if size(src, 1) > 1
    src = src(:)';
end

[kinds, texts, lines, pragmas] = srvn_tokenize(src);
NT = numel(kinds);
pos = 1;

params = containers.Map('KeyType', 'char', 'ValueType', 'any');
sweeps = containers.Map('KeyType', 'char', 'ValueType', 'double');
usedSweeps = {};

% model
comment = '';
solver = cell(0, 2);
procs = {};
procBy = containers.Map('KeyType', 'char', 'ValueType', 'double');
groupsAll = {};
tasks = {};
taskBy = containers.Map('KeyType', 'char', 'ValueType', 'double');
entries = {};
entryBy = containers.Map('KeyType', 'char', 'ValueType', 'double');
actSecs = {};
actBy = containers.Map('KeyType', 'char', 'ValueType', 'double');

parseDocument();

% emission
out = cell(1, 1024);
nOut = 0;
xml = emitDocument();

    %% -------------------------------------------------------------- document
    function doc = emitDocument()
        emit('<?xml version="1.0"?>');
        emit(['<lqn-model name="', srvn_esc(name), '" description="srvn2lqnx">']);
        s = ['  <solver-params comment="', srvn_esc(comment), '"'];
        for q = 1:size(solver, 1)
            s = [s, srvn_attr(solver{q, 1}, solver{q, 2})]; %#ok<AGROW>
        end
        if ~isempty(pragmas)
            emit([s, '>']);
            for q = 1:size(pragmas, 1)
                emit(['    <pragma param="', srvn_esc(pragmas{q, 1}), '" value="', srvn_esc(pragmas{q, 2}), '"/>']);
            end
            emit('  </solver-params>');
        else
            emit([s, '/>']);
        end
        for ip = 1:numel(procs)
            proc = procs{ip};
            s = ['  <processor name="', srvn_esc(proc.name), '" scheduling="', proc.sched, '"'];
            if ~isempty(proc.quantum)
                s = [s, srvn_attr('quantum', proc.quantum)]; %#ok<AGROW>
            end
            if ~isempty(proc.mult) && ~strcmp(proc.sched, 'inf') && proc.mult.value ~= 1
                s = [s, srvn_attr('multiplicity', proc.mult)]; %#ok<AGROW>
            end
            if ~isempty(proc.repl) && proc.repl.value ~= 1
                s = [s, srvn_attr('replication', proc.repl)]; %#ok<AGROW>
            end
            if ~isempty(proc.speed) && proc.speed.value ~= 1
                s = [s, srvn_attr('speed-factor', proc.speed)]; %#ok<AGROW>
            end
            emit([s, '>']);
            for gi = proc.groups
                g = groupsAll{gi};
                cap = '';
                if g.cap
                    cap = ' cap="true"';
                end
                emit(['    <group name="', srvn_esc(g.name), '"', srvn_attr('share', g.share), cap, '>']);
                for ti = g.tasks
                    emitTask('      ', ti);
                end
                emit('    </group>');
            end
            for ti = proc.tasks
                emitTask('    ', ti);
            end
            emit('  </processor>');
        end
        emit('</lqn-model>');
        doc = [strjoin(out(1:nOut), newline), newline];
    end

    %% ---------------------------------------------------------------- output
    function emit(str)
        nOut = nOut + 1;
        if nOut > numel(out)
            out{2 * numel(out)} = [];
        end
        out{nOut} = str;
    end

    function emitActivity(ind, head, a)
        [attrs, calls] = activityAttrs(a);
        if isempty(calls)
            emit([ind, '<activity', head, attrs, '/>']);
            return
        end
        emit([ind, '<activity', head, attrs, '>']);
        for c = 1:size(calls, 1)
            emit([ind, '  <', calls{c, 1}, ' dest="', srvn_esc(calls{c, 2}), '" calls-mean="', ...
                srvn_esc(calls{c, 3}.text), '"/>']);
        end
        emit([ind, '</activity>']);
    end

    function emitTask(ind, ti)
        t = tasks{ti};
        str = [ind, '<task name="', srvn_esc(t.name), '" scheduling="', t.sched, '"'];
        if ~isempty(t.mult) && ~strcmp(t.sched, 'inf') && t.mult.value ~= 1
            str = [str, srvn_attr('multiplicity', t.mult)];
        end
        if ~isempty(t.repl) && t.repl.value ~= 1
            str = [str, srvn_attr('replication', t.repl)];
        end
        if srvn_nz(t.think)
            str = [str, srvn_attr('think-time', t.think)];
        end
        if ~isempty(t.prio)
            str = [str, srvn_attr('priority', t.prio)];
        end
        if ~isempty(t.qlen)
            str = [str, srvn_attr('queue-length', t.qlen)];
        end
        emit([str, '>']);
        i2 = [ind, '  '];
        for f = 1:size(t.fanin, 1)
            emit([i2, '<fan-in source="', srvn_esc(t.fanin{f, 1}), '" value="', srvn_esc(t.fanin{f, 2}.text), '"/>']);
        end
        for f = 1:size(t.fanout, 1)
            emit([i2, '<fan-out dest="', srvn_esc(t.fanout{f, 1}), '" value="', srvn_esc(t.fanout{f, 2}.text), '"/>']);
        end
        for q = 1:numel(t.entries)
            en = t.entries{q};
            e = entries{entryBy(en)};
            if ~isempty(e.start) && ~isempty(e.phases)
                srvn_fail(sprintf('entry "%s" declares both a start activity and phase parameters', en), []);
            end
            if ~isempty(e.start)
                etype = 'NONE';
            else
                etype = 'PH1PH2';
            end
            str = [i2, '<entry name="', srvn_esc(en), '" type="', etype, '"'];
            if srvn_nz(e.arrival)
                str = [str, srvn_attr('open-arrival-rate', e.arrival)]; %#ok<AGROW>
            end
            if ~isempty(e.prio)
                str = [str, srvn_attr('priority', e.prio)]; %#ok<AGROW>
            end
            if ~isempty(e.sem)
                str = [str, ' semaphore="', e.sem, '"']; %#ok<AGROW>
            end
            if ~isempty(e.rw)
                str = [str, ' rwlock="', e.rw, '"']; %#ok<AGROW>
            end
            nBody0 = nOut;
            hasBody = false;
            i3 = [i2, '  '];
            % the entry's opening tag is only known once its body is; reserve its slot
            emit('');
            for f = 1:size(e.fwd, 1)
                emit([i3, '<forwarding dest="', srvn_esc(e.fwd{f, 1}), '" prob="', srvn_esc(e.fwd{f, 2}.text), '"/>']);
                hasBody = true;
            end
            if isempty(e.start)
                keep = [];
                for k = 1:numel(e.phases)
                    ph = e.phases{k};
                    if isempty(ph)
                        continue
                    end
                    if srvn_nz(ph.s) || srvn_nz(ph.Z) || anyNonzeroCall(ph.calls)
                        keep(end + 1) = k; %#ok<AGROW>
                    end
                end
                if ~isempty(keep)
                    emit([i3, '<entry-phase-activities>']);
                    for k = keep
                        head = [' name="', srvn_esc(sprintf('%s_%d', en, k)), '" phase="', sprintf('%d', k), '"'];
                        emitActivity([i3, '  '], head, e.phases{k});
                    end
                    emit([i3, '</entry-phase-activities>']);
                    hasBody = true;
                end
            end
            if hasBody
                out{nBody0 + 1} = [str, '>'];
                emit([i2, '</entry>']);
            else
                out{nBody0 + 1} = [str, '/>'];
            end
        end
        if isKey(actBy, t.name)
            A = actSecs{actBy(t.name)};
            bound = containers.Map('KeyType', 'char', 'ValueType', 'char');
            for q = 1:numel(t.entries)
                e = entries{entryBy(t.entries{q})};
                if ~isempty(e.start) && ~isKey(bound, e.start)
                    bound(e.start) = t.entries{q};
                end
            end
            emit([i2, '<task-activities>']);
            i3 = [i2, '  '];
            for q = 1:numel(A.defs)
                a = A.defs{q};
                head = [' name="', srvn_esc(a.name), '"'];
                if isKey(bound, a.name)
                    head = [head, ' bound-to-entry="', srvn_esc(bound(a.name)), '"']; %#ok<AGROW>
                end
                emitActivity(i3, head, a);
            end
            i4 = [i3, '  '];
            i5 = [i3, '    '];
            for q = 1:numel(A.conns)
                rec = A.conns{q};
                emit([i3, '<precedence>']);
                qa = '';
                if ~isempty(rec.prequorum) && rec.prequorum.value ~= numel(rec.prenames)
                    qa = srvn_attr('quorum', rec.prequorum);
                end
                emit([i4, '<', rec.prekind, qa, '>']);
                for w = 1:numel(rec.prenames)
                    emit([i5, '<activity name="', srvn_esc(rec.prenames{w}), '"/>']);
                end
                emit([i4, '</', rec.prekind, '>']);
                if ~isempty(rec.postkind)
                    ea = '';
                    if ~isempty(rec.postend)
                        ea = [' end="', srvn_esc(rec.postend), '"'];
                    end
                    emit([i4, '<', rec.postkind, ea, '>']);
                    for w = 1:size(rec.postitems, 1)
                        nm = rec.postitems{w, 1};
                        switch rec.postkind
                            case 'post-OR'
                                emit([i5, '<activity name="', srvn_esc(nm), '"', srvn_attr('prob', rec.postitems{w, 2}), '/>']);
                            case 'post-LOOP'
                                emit([i5, '<activity name="', srvn_esc(nm), '"', srvn_attr('count', rec.postitems{w, 2}), '/>']);
                            otherwise
                                emit([i5, '<activity name="', srvn_esc(nm), '"/>']);
                        end
                    end
                    emit([i4, '</', rec.postkind, '>']);
                end
                emit([i3, '</precedence>']);
            end
            order = {};
            for q = 1:size(A.replies, 1)
                if ~any(strcmp(order, A.replies{q, 1}))
                    order{end + 1} = A.replies{q, 1}; %#ok<AGROW>
                end
            end
            for q = 1:numel(order)
                en = order{q};
                etask = entries{entryBy(en)}.task;
                if ~strcmp(etask, t.name)
                    srvn_fail(sprintf('activity of task "%s" replies to entry "%s" of task "%s"', t.name, en, etask), []);
                end
                emit([i3, '<reply-entry name="', srvn_esc(en), '">']);
                seen = {};
                for w = 1:size(A.replies, 1)
                    act = A.replies{w, 2};
                    if strcmp(A.replies{w, 1}, en) && ~any(strcmp(seen, act))
                        seen{end + 1} = act; %#ok<AGROW>
                        emit([i4, '<reply-activity name="', srvn_esc(act), '"/>']);
                    end
                end
                emit([i3, '</reply-entry>']);
            end
            emit([i2, '</task-activities>']);
        else
            for q = 1:numel(t.entries)
                e = entries{entryBy(t.entries{q})};
                if ~isempty(e.start)
                    srvn_fail(sprintf('entry "%s" starts at activity "%s", but task "%s" has no activity section', ...
                        t.entries{q}, e.start, t.name), []);
                end
            end
        end
        emit([ind, '</task>']);
    end

    function [attrs, calls] = activityAttrs(a)
        % lqn-core.xsd requires host-demand-mean, and parseXML reads an absent one as NaN, not 0, so it is always written
        if ~isempty(a.s)
            attrs = srvn_attr('host-demand-mean', a.s);
        else
            attrs = ' host-demand-mean="0"';
        end
        if ~isempty(a.c) && srvn_nz(a.s)
            attrs = [attrs, srvn_attr('host-demand-cvsq', a.c)];
        end
        if srvn_nz(a.Z)
            attrs = [attrs, srvn_attr('think-time', a.Z)];
        end
        if srvn_nz(a.M)
            attrs = [attrs, srvn_attr('max-service-time', a.M)];
        end
        keepc = false(size(a.calls, 1), 1);
        for c = 1:size(a.calls, 1)
            keepc(c) = a.calls{c, 3}.value ~= 0;
        end
        calls = a.calls(keepc, :);
        if srvn_nz(a.f) && ~isempty(calls)
            attrs = [attrs, ' call-order="DETERMINISTIC"'];
        end
    end

    function tf = anyNonzeroCall(calls)
        tf = false;
        for c = 1:size(calls, 1)
            if calls{c, 3}.value ~= 0
                tf = true;
                return
            end
        end
    end

    %% ---------------------------------------------------------- token stream
    function skipObs()
        while pos <= NT && kinds(pos) == 'o'
            pos = pos + 1;
            if pos <= NT && kinds(pos) == 'v'
                pos = pos + 1;
            end
        end
    end

    function p = peekIdx(k)
        skipObs();
        p = pos;
        while k > 0
            p = p + 1;
            while p <= NT && kinds(p) == 'o'
                p = p + 1;
                if p <= NT && kinds(p) == 'v'
                    p = p + 1;
                end
            end
            k = k - 1;
        end
        if p > NT
            p = 0;
        end
    end

    function p = nextTok()
        p = peekIdx(0);
        if p == 0
            srvn_fail('unexpected end of input', []);
        end
        pos = pos + 1;
    end

    function ln = curLine()
        p = peekIdx(0);
        if p > 0
            ln = lines(p);
        elseif NT > 0
            ln = lines(NT);
        else
            ln = 1;
        end
    end

    function tf = at(text)
        p = peekIdx(0);
        tf = p > 0 && strcmp(texts{p}, text);
    end

    function tf = atEndList()
        p = peekIdx(0);
        tf = p > 0 && kinds(p) == 'n' && strcmp(texts{p}, '-1');
    end

    function p = expect(text)
        p = nextTok();
        if ~strcmp(texts{p}, text)
            srvn_fail(sprintf('expected %s, found %s', srvn_repr(text), srvn_repr(texts{p})), lines(p));
        end
    end

    function expectEndList()
        p = nextTok();
        if ~(kinds(p) == 'n' && strcmp(texts{p}, '-1'))
            srvn_fail(sprintf('expected end of list "-1", found %s', srvn_repr(texts{p})), lines(p));
        end
    end

    function nm = ident(what)
        p = nextTok();
        if kinds(p) ~= 'i' && kinds(p) ~= 'n'
            srvn_fail(sprintf('expected %s name, found %s', what, srvn_repr(texts{p})), lines(p));
        end
        nm = texts{p};
    end

    %% ---------------------------------------------------------------- values
    function v = value(what)
        p = nextTok();
        if kinds(p) == 'n'
            v = srvn_val(srvn_lstrip_plus(texts{p}), str2double(texts{p}));
        elseif kinds(p) == 'v'
            v = lookup(p);
        else
            srvn_fail(sprintf('expected a number for %s, found %s', what, srvn_repr(texts{p})), lines(p));
        end
    end

    function tf = isValue(k)
        p = peekIdx(k);
        tf = p > 0 && (kinds(p) == 'n' || kinds(p) == 'v') && ~(kinds(p) == 'n' && strcmp(texts{p}, '-1'));
    end

    function v = lookup(p)
        nm = texts{p};
        if isKey(sweeps, nm)
            if ~any(strcmp(usedSweeps, nm))
                usedSweeps{end + 1} = nm;
            end
            v = srvn_val('0', 0);
            return
        end
        if ~isKey(params, nm)
            srvn_fail(sprintf('parameter %s is used but not defined', nm), lines(p));
        end
        v = params(nm);
    end

    function vals = valueList(what)
        vals = {};
        while ~atEndList()
            vals{end + 1} = value(what); %#ok<AGROW>
        end
        expectEndList();
    end

    %% -------------------------------------------------------- SPEX parameters
    function parameters()
        while true
            p0 = peekIdx(0);
            p1 = peekIdx(1);
            if ~(p0 > 0 && kinds(p0) == 'v' && p1 > 0 && strcmp(texts{p1}, '='))
                break
            end
            vt = nextTok();
            nextTok();
            if at('[')
                sweeps(texts{vt}) = lines(vt);
                depth = 0;
                while true
                    p = nextTok();
                    if strcmp(texts{p}, '[')
                        depth = depth + 1;
                    elseif strcmp(texts{p}, ']')
                        depth = depth - 1;
                        if depth == 0
                            break
                        end
                    end
                end
                continue
            end
            start = pos;
            v = expr();
            if ~isreal(v) || ~isfinite(v)
                srvn_fail(sprintf('parameter %s evaluates to a non-finite value', texts{vt}), lines(vt));
            end
            single = (pos - start == 1) && start <= NT && kinds(start) == 'n';
            if single
                params(texts{vt}) = srvn_val(srvn_lstrip_plus(texts{start}), v);
            else
                params(texts{vt}) = srvn_val(srvn_format_number(v), v);
            end
        end
    end

    function v = expr()
        v = term();
        while true
            p = peekIdx(0);
            if p > 0 && kinds(p) == 'p' && (strcmp(texts{p}, '+') || strcmp(texts{p}, '-'))
                op = texts{nextTok()};
                r = term();
                if op == '+'
                    v = v + r;
                else
                    v = v - r;
                end
            elseif p > 0 && kinds(p) == 'n' && (texts{p}(1) == '+' || texts{p}(1) == '-')
                % "$y -1" tokenizes the operator into the number; parameter definitions are followed by
                % another "$x =" or by "G", never by a number, so a signed number here is a subtraction
                nextTok();
                v = v + str2double(texts{p});
            else
                return
            end
        end
    end

    function v = term()
        v = factor();
        while at('*') || at('/')
            ot = nextTok();
            op = texts{ot};
            r = factor();
            if op == '/' && r == 0
                srvn_fail('division by zero in a parameter expression', lines(ot));
            end
            if op == '*'
                v = v * r;
            else
                v = v / r;
            end
        end
    end

    function v = factor()
        b = unary();
        if at('^')
            nextTok();
            v = b ^ factor();
            if ~isreal(v)
                v = NaN; % a domain error, e.g. (-1)^0.5
            end
            return
        end
        v = b;
    end

    function v = unary()
        if at('-')
            nextTok();
            v = -unary();
            return
        end
        if at('+')
            nextTok();
            v = unary();
            return
        end
        if at('(')
            nextTok();
            v = expr();
            expect(')');
            return
        end
        p = nextTok();
        if kinds(p) == 'n'
            v = str2double(texts{p});
            return
        end
        if kinds(p) == 'v'
            if isKey(sweeps, texts{p})
                line_error('LINE:unsupported:Format', mfilename, sprintf(['SRVN (line %d): a parameter expression uses ', ...
                    'the SPEX sweep %s; LINE reads one value per parameter, so give it a scalar value'], lines(p), texts{p}));
            end
            lv = lookup(p);
            v = lv.value;
            return
        end
        srvn_fail(sprintf('malformed parameter expression at %s', srvn_repr(texts{p})), lines(p));
    end

    %% -------------------------------------------------------------- document
    function parseDocument()
        parameters();
        expect('G');
        general();
        if ~at('P')
            srvn_fail('expected the processor section "P"', curLine());
        end
        nextTok();
        nextTok(); % declared count, informational
        processors();
        if at('U')
            nextTok();
            nextTok();
            groupsSection();
        end
        expect('T');
        nextTok();
        tasksSection();
        expect('E');
        nextTok();
        entriesSection();
        while at('A')
            nextTok();
            activities();
        end
        if at('R')
            nextTok();
            depth = 0;
            while true
                p = nextTok();
                tx = texts{p};
                if strcmp(tx, '[') || strcmp(tx, '(')
                    depth = depth + 1;
                elseif strcmp(tx, ']') || strcmp(tx, ')')
                    depth = depth - 1;
                elseif depth == 0 && kinds(p) == 'n' && strcmp(tx, '-1')
                    break
                end
            end
        end
        % observation pairs may trail the document
        peekIdx(0);
        if pos <= NT
            srvn_fail(sprintf('unexpected %s after the last section', srvn_repr(texts{pos})), lines(pos));
        end
        if ~isempty(usedSweeps)
            line_error('LINE:unsupported:Format', mfilename, sprintf(['SRVN: the model uses the SPEX sweep parameter(s) %s; ', ...
                'LINE reads one value per parameter, so give each a scalar value (e.g. "%s = 1")'], ...
                strjoin(usedSweeps, ', '), usedSweeps{1}));
        end
    end

    function general()
        p = peekIdx(0);
        if p > 0 && kinds(p) == 's'
            comment = texts{nextTok()};
        end
        gnames = {'conv_val', 'it_limit', 'print_int', 'underrelax_coeff'};
        k = 0;
        while ~atEndList()
            if k >= numel(gnames)
                srvn_fail('too many values in the general section', curLine());
            end
            solver(end + 1, :) = {gnames{k + 1}, value(gnames{k + 1})};
            k = k + 1;
        end
        expectEndList();
    end

    function processors()
        while ~atEndList()
            ln = curLine();
            expect('p');
            nm = ident('processor');
            if isKey(procBy, nm)
                srvn_fail(sprintf('processor "%s" is declared twice', nm), ln);
            end
            p = nextTok();
            fl = texts{p};
            sched = procSched(fl);
            if isempty(sched)
                srvn_fail(sprintf('unknown processor scheduling flag %s for "%s"', srvn_repr(fl), nm), lines(p));
            end
            pr = struct('name', nm, 'sched', sched, 'quantum', [], 'mult', [], 'repl', [], 'speed', [], ...
                'groups', zeros(1, 0), 'tasks', zeros(1, 0));
            if strcmp(fl, 'c') || strcmp(fl, 's')
                pr.quantum = value('quantum');
            end
            while true
                if at('m')
                    nextTok();
                    pr.mult = value('multiplicity');
                elseif at('i')
                    nextTok();
                    pr.sched = 'inf';
                elseif at('r')
                    nextTok();
                    pr.repl = value('replication');
                elseif at('R')
                    nextTok();
                    pr.speed = value('speed factor');
                else
                    break
                end
            end
            procs{end + 1} = pr;
            procBy(nm) = numel(procs);
        end
        expectEndList();
    end

    function groupsSection()
        while ~atEndList()
            ln = curLine();
            expect('g');
            nm = ident('group');
            share = value('share');
            cap = false;
            if at('c')
                nextTok();
                cap = true;
            end
            pn = ident('processor');
            if ~isKey(procBy, pn)
                srvn_fail(sprintf('group "%s" names the undeclared processor "%s"', nm, pn), ln);
            end
            groupsAll{end + 1} = struct('name', nm, 'share', share, 'cap', cap, 'tasks', zeros(1, 0));
            ip = procBy(pn);
            procs{ip}.groups(end + 1) = numel(groupsAll);
        end
        expectEndList();
    end

    function tasksSection()
        fans = cell(0, 5);
        while ~atEndList()
            ln = curLine();
            p = nextTok();
            if strcmp(texts{p}, 'I') || strcmp(texts{p}, 'O')
                fsrc = ident('task');
                fdst = ident('task');
                fans(end + 1, :) = {texts{p}, fsrc, fdst, value('fan value'), lines(p)}; %#ok<AGROW>
                continue
            end
            if ~strcmp(texts{p}, 't')
                srvn_fail(sprintf('expected a task declaration "t", found %s', srvn_repr(texts{p})), lines(p));
            end
            nm = ident('task');
            if isKey(taskBy, nm)
                srvn_fail(sprintf('task "%s" is declared twice', nm), ln);
            end
            st = nextTok();
            sched = taskSched(texts{st});
            if isempty(sched)
                srvn_fail(sprintf('unknown task scheduling flag %s for "%s"', srvn_repr(texts{st}), nm), lines(st));
            end
            t = struct('name', nm, 'sched', sched, 'entries', {{}}, 'proc', '', 'prio', [], 'think', [], ...
                'mult', [], 'repl', [], 'group', [], 'qlen', [], 'fanin', {cell(0, 2)}, 'fanout', {cell(0, 2)}, 'line', ln);
            while ~atEndList()
                t.entries{end + 1} = ident('entry');
            end
            expectEndList();
            t.proc = ident('processor');
            if ~isKey(procBy, t.proc)
                srvn_fail(sprintf('task "%s" runs on the undeclared processor "%s"', nm, t.proc), ln);
            end
            while true
                if isValue(0)
                    t.prio = value('priority');
                elseif at('z')
                    nextTok();
                    t.think = value('think time');
                elseif at('m')
                    nextTok();
                    t.mult = value('multiplicity');
                elseif at('i')
                    nextTok();
                    t.sched = 'inf';
                elseif at('r')
                    nextTok();
                    t.repl = value('replication');
                elseif at('g')
                    nextTok();
                    t.group = ident('group');
                elseif at('q')
                    nextTok();
                    t.qlen = value('queue length');
                else
                    break
                end
            end
            for q = 1:numel(t.entries)
                en = t.entries{q};
                if isKey(entryBy, en)
                    srvn_fail(sprintf('entry "%s" is declared twice', en), ln);
                end
                entries{end + 1} = struct('name', en, 'task', nm, 'phases', {{}}, 'start', [], 'arrival', [], ...
                    'prio', [], 'sem', [], 'rw', [], 'fwd', {cell(0, 2)}); %#ok<AGROW>
                entryBy(en) = numel(entries);
            end
            tasks{end + 1} = t; %#ok<AGROW>
            ti = numel(tasks);
            taskBy(nm) = ti;
            ip = procBy(t.proc);
            if ~isempty(t.group)
                found = 0;
                for gi = procs{ip}.groups
                    if strcmp(groupsAll{gi}.name, t.group)
                        found = gi;
                        break
                    end
                end
                if found == 0
                    srvn_fail(sprintf('task "%s" names group "%s", which processor "%s" does not declare', ...
                        nm, t.group, procs{ip}.name), ln);
                end
                groupsAll{found}.tasks(end + 1) = ti;
            else
                procs{ip}.tasks(end + 1) = ti;
            end
        end
        expectEndList();
        for f = 1:size(fans, 1)
            fk = fans{f, 1};
            for nmc = {fans{f, 2}, fans{f, 3}}
                if ~isKey(taskBy, nmc{1})
                    if strcmp(fk, 'I')
                        fdir = 'in';
                    else
                        fdir = 'out';
                    end
                    srvn_fail(sprintf('fan-%s names the undeclared task "%s"', fdir, nmc{1}), fans{f, 5});
                end
            end
            if strcmp(fk, 'O')
                is = taskBy(fans{f, 2});
                tasks{is}.fanout(end + 1, :) = {fans{f, 3}, fans{f, 4}};
            else
                id = taskBy(fans{f, 3});
                tasks{id}.fanin(end + 1, :) = {fans{f, 2}, fans{f, 4}};
            end
        end
    end

    function ie = entryRef(nm, ln)
        if ~isKey(entryBy, nm)
            srvn_fail(sprintf('entry "%s" is not declared by any task', nm), ln);
        end
        ie = entryBy(nm);
    end

    function ensurePhase(ie, k)
        if numel(entries{ie}.phases) < k || isempty(entries{ie}.phases{k})
            entries{ie}.phases{k} = srvn_newact('');
        end
    end

    function entriesSection()
        while ~atEndList()
            p = nextTok();
            ln = lines(p);
            k = texts{p};
            switch k
                case {'s', 'c', 'f', 'Z', 'M'}
                    ie = entryRef(ident('entry'), ln);
                    vals = valueList('phase value');
                    for ph = 1:numel(vals)
                        ensurePhase(ie, ph);
                        entries{ie}.phases{ph}.(k) = vals{ph};
                    end
                case {'y', 'z'}
                    ie = entryRef(ident('entry'), ln);
                    dst = ident('entry');
                    entryRef(dst, ln);
                    vals = valueList('call count');
                    if k == 'y'
                        ck = 'synch-call';
                    else
                        ck = 'asynch-call';
                    end
                    for ph = 1:numel(vals)
                        ensurePhase(ie, ph);
                        entries{ie}.phases{ph}.calls(end + 1, :) = {ck, dst, vals{ph}};
                    end
                case 'F'
                    ie = entryRef(ident('entry'), ln);
                    dst = ident('entry');
                    entryRef(dst, ln);
                    entries{ie}.fwd(end + 1, :) = {dst, value('forwarding probability')};
                    if atEndList()
                        nextTok();
                    end
                case 'a'
                    ie = entryRef(ident('entry'), ln);
                    entries{ie}.arrival = value('arrival rate');
                case 'A'
                    ie = entryRef(ident('entry'), ln);
                    entries{ie}.start = ident('activity');
                case 'p'
                    ie = entryRef(ident('entry'), ln);
                    entries{ie}.prio = value('priority');
                case {'P', 'V'}
                    ie = entryRef(ident('entry'), ln);
                    if k == 'P'
                        entries{ie}.sem = 'signal';
                    else
                        entries{ie}.sem = 'wait';
                    end
                case {'R', 'U', 'W', 'X'}
                    ie = entryRef(ident('entry'), ln);
                    entries{ie}.rw = rwLock(k);
                case 'H'
                    entryRef(ident('entry'), ln);
                    value('phase');
                    histogram();
                otherwise
                    srvn_fail(sprintf('unknown entry declaration %s', srvn_repr(k)), ln);
            end
        end
        expectEndList();
    end

    function histogram()
        % min : max nbins [type]; a request for output, so it is read and dropped
        value('histogram minimum');
        expect(':');
        value('histogram maximum');
        value('histogram bins');
        if at('log') || at('sqrt') || at('linear')
            nextTok();
        end
    end

    function activities()
        ln = curLine();
        tname = ident('task');
        if ~isKey(taskBy, tname)
            srvn_fail(sprintf('activity section for the undeclared task "%s"', tname), ln);
        end
        if isKey(actBy, tname)
            srvn_fail(sprintf('task "%s" has two activity sections', tname), ln);
        end
        A = struct('defs', {{}}, 'by', containers.Map('KeyType', 'char', 'ValueType', 'double'), ...
            'prec', {{}}, 'replies', {cell(0, 2)}, 'conns', {{}});
        actSecs{end + 1} = [];
        actBy(tname) = numel(actSecs);
        while ~(atEndList() || at(':'))
            p = nextTok();
            k = texts{p};
            if ~any(strcmp(k, {'s', 'c', 'f', 'Z', 'M', 'y', 'z', 'H'}))
                srvn_fail(sprintf('unknown activity declaration %s in task "%s"', srvn_repr(k), tname), lines(p));
            end
            ia = actDef(ident('activity'));
            if strcmp(k, 'y') || strcmp(k, 'z')
                dst = ident('entry');
                entryRef(dst, lines(p));
                if k == 'y'
                    ck = 'synch-call';
                else
                    ck = 'asynch-call';
                end
                A.defs{ia}.calls(end + 1, :) = {ck, dst, value('call count')};
            elseif strcmp(k, 'H')
                histogram();
            else
                A.defs{ia}.(k) = value('activity value');
            end
        end
        if at(':')
            nextTok();
            while true
                connection(tname);
                if at(';')
                    nextTok();
                    continue
                end
                break
            end
        end
        expectEndList();
        for q = 1:numel(A.prec)
            nms = A.prec{q};
            for w = 1:numel(nms)
                if ~isKey(A.by, nms{w})
                    srvn_fail(sprintf('activity "%s" of task "%s" is used in the precedence graph but not defined', ...
                        nms{w}, tname), ln);
                end
            end
        end
        actSecs{actBy(tname)} = A;

        function ia = actDef(nm)
            if ~isKey(A.by, nm)
                A.defs{end + 1} = srvn_newact(nm);
                A.by(nm) = numel(A.defs);
            end
            ia = A.by(nm);
        end

        function nm = actref()
            nm = ident('activity');
            if at('[')
                nextTok();
                while true
                    en = ident('entry');
                    entryRef(en, curLine());
                    A.replies(end + 1, :) = {en, nm};
                    if at(',')
                        nextTok();
                        continue
                    end
                    break
                end
                expect(']');
            end
        end

        function connection(tn)
            pre = {actref()};
            preKind = 'pre';
            quorum = [];
            if at('&')
                preKind = 'pre-AND';
                while at('&')
                    nextTok();
                    pre{end + 1} = actref(); %#ok<AGROW>
                end
                if at('(')
                    nextTok();
                    quorum = value('quorum');
                    expect(')');
                end
            elseif at('+')
                preKind = 'pre-OR';
                while at('+')
                    nextTok();
                    pre{end + 1} = actref(); %#ok<AGROW>
                end
            end
            rec = struct('prekind', preKind, 'prenames', {pre}, 'prequorum', quorum, ...
                'postkind', '', 'postitems', {cell(0, 2)}, 'postend', '');
            A.prec{end + 1} = pre;
            if at('->')
                nextTok();
                if at('(')
                    items = cell(0, 2);
                    while true
                        expect('(');
                        pv = value('branch probability');
                        expect(')');
                        items(end + 1, :) = {actref(), pv}; %#ok<AGROW>
                        if at('+')
                            nextTok();
                            continue
                        end
                        break
                    end
                    rec.postkind = 'post-OR';
                    rec.postitems = items;
                elseif isValue(0) && peekIdx(1) > 0 && strcmp(texts{peekIdx(1)}, '*')
                    count = value('loop count');
                    expect('*');
                    body = actref();
                    endAct = '';
                    if at(',')
                        nextTok();
                        endAct = actref();
                    end
                    rec.postkind = 'post-LOOP';
                    rec.postitems = {body, count};
                    rec.postend = endAct;
                else
                    post = {actref()};
                    kind = 'post';
                    if at('&')
                        kind = 'post-AND';
                        while at('&')
                            nextTok();
                            post{end + 1} = actref(); %#ok<AGROW>
                        end
                    elseif at('+')
                        srvn_fail(sprintf('an OR fork in task "%s" needs a probability on each branch, "(p) act"', tn), curLine());
                    end
                    rec.postkind = kind;
                    rec.postitems = [post(:), cell(numel(post), 1)];
                end
                nms = rec.postitems(:, 1)';
                if ~isempty(rec.postend)
                    nms{end + 1} = rec.postend;
                end
                A.prec{end + 1} = nms;
            end
            A.conns{end + 1} = rec;
        end
    end
end


%% ============================================================== subfunctions
function [kinds, texts, lines, pragmas] = srvn_tokenize(src)
% tokens: kinds 's' string, 'n' number, 'i' identifier, 'v' $variable, 'o' %observation, 'p' punctuation
n = numel(src);
kinds = repmat(' ', 1, n);
texts = cell(1, n);
lines = zeros(1, n);
nt = 0;
pragmas = cell(0, 2);
d = double(src);
isNL = (d == 10);
nlList = [find(isNL), n + 1];
nlBefore = [0, cumsum(isNL(1:end - 1))];
nextNL = nlList(nlBefore + 1);
qList = [find(d == 34), n + 1];
qBefore = [0, cumsum(d(1:end - 1) == 34)];
nextQ = qList(qBefore + 1); % first '"' at or after each position
idch = false(1, 256);
idch(double(['A':'Z', 'a':'z', '0':'9', '_.$@'])) = true;
alnum = false(1, 256);
alnum(double(['A':'Z', 'a':'z', '0':'9', '_'])) = true;
ws = false(1, 256);
ws([9:13, 28:32, 133, 160]) = true; % Python str.isspace over Latin-1
punct = false(1, 256);
punct(double('&;:()[],*=/^{}+-')) = true;
i = 1;
line = 1;
while i <= n
    c = d(i);
    if c == 10
        line = line + 1;
        i = i + 1;
    elseif c < 256 && ws(c)
        i = i + 1;
    elseif c == 35 % '#'
        j = nextNL(i);
        tk = regexp(strtrim(src(i:j - 1)), '^#\s*pragma\s+(.*)$', 'tokens', 'once');
        if ~isempty(tk)
            items = regexp(tk{1}, '\S+', 'match');
            for q = 1:numel(items)
                it = items{q};
                eq = find(it == '=', 1);
                if isempty(eq)
                    pragmas(end + 1, :) = {it, ''}; %#ok<AGROW>
                else
                    pragmas(end + 1, :) = {it(1:eq - 1), it(eq + 1:end)}; %#ok<AGROW>
                end
            end
        end
        i = j;
    elseif c == 34 % '"'
        if i < n
            j = nextQ(i + 1);
        else
            j = n + 1;
        end
        if j > n
            srvn_fail('unterminated string', line);
        end
        nt = nt + 1;
        kinds(nt) = 's';
        texts{nt} = src(i + 1:j - 1);
        lines(nt) = line;
        line = line + (nlBefore(j) - nlBefore(i));
        i = j + 1;
    elseif c == 45 && i < n && d(i + 1) == 62 % '->'
        nt = nt + 1;
        kinds(nt) = 'p';
        texts{nt} = '->';
        lines(nt) = line;
        i = i + 2;
    elseif c == 37 % '%'
        j = i + 1;
        while j <= n && d(j) < 256 && alnum(d(j))
            j = j + 1;
        end
        nt = nt + 1;
        kinds(nt) = 'o';
        texts{nt} = src(i:j - 1);
        lines(nt) = line;
        i = j;
    elseif isdig(c) || (c == 46 && i < n && isdig(d(i + 1))) || ...
            ((c == 45 || c == 43) && i < n && (isdig(d(i + 1)) || (d(i + 1) == 46 && i + 1 < n && isdig(d(i + 2)))))
        j = srvn_number_end(d, i, n);
        if j == 0
            srvn_fail(sprintf('unexpected character %s', srvn_repr(src(i))), line);
        end
        nt = nt + 1;
        lines(nt) = line;
        if j <= n && d(j) < 256 && idch(d(j)) && c ~= 45 && c ~= 43
            while j <= n && d(j) < 256 && idch(d(j))
                j = j + 1;
            end
            kinds(nt) = 'i';
        else
            kinds(nt) = 'n';
        end
        texts{nt} = src(i:j - 1);
        i = j;
    elseif c < 256 && punct(c)
        nt = nt + 1;
        kinds(nt) = 'p';
        texts{nt} = src(i);
        lines(nt) = line;
        i = i + 1;
    elseif c < 256 && idch(c)
        j = i;
        while j <= n && d(j) < 256 && idch(d(j))
            j = j + 1;
        end
        nt = nt + 1;
        texts{nt} = src(i:j - 1);
        lines(nt) = line;
        if c == 36
            kinds(nt) = 'v';
        else
            kinds(nt) = 'i';
        end
        i = j;
    else
        srvn_fail(sprintf('unexpected character %s', srvn_repr(src(i))), line);
    end
end
kinds = kinds(1:nt);
texts = texts(1:nt);
lines = lines(1:nt);
end

function tf = isdig(c)
tf = c >= 48 && c <= 57;
end

function j = srvn_number_end(d, i, n)
% end (exclusive) of [-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)? matched at i, or 0 when nothing matches
j = i;
if d(j) == 43 || d(j) == 45
    j = j + 1;
end
if j <= n && isdig(d(j))
    while j <= n && isdig(d(j))
        j = j + 1;
    end
    if j <= n && d(j) == 46
        j = j + 1;
        while j <= n && isdig(d(j))
            j = j + 1;
        end
    end
elseif j < n && d(j) == 46 && isdig(d(j + 1))
    j = j + 1;
    while j <= n && isdig(d(j))
        j = j + 1;
    end
else
    j = 0;
    return
end
if j <= n && (d(j) == 101 || d(j) == 69)
    k = j + 1;
    if k <= n && (d(k) == 43 || d(k) == 45)
        k = k + 1;
    end
    if k <= n && isdig(d(k))
        while k <= n && isdig(d(k))
            k = k + 1;
        end
        j = k;
    end
end
end

function srvn_fail(msg, line)
if isempty(line)
    line_error('LINE:input:Format', 'srvn2lqnx', ['SRVN: ', msg]);
else
    line_error('LINE:input:Format', 'srvn2lqnx', sprintf('SRVN (line %d): %s', line, msg));
end
end

function v = srvn_val(text, value)
v = struct('text', text, 'value', value);
end

function a = srvn_newact(nm)
a = struct('name', nm, 's', [], 'c', [], 'f', [], 'Z', [], 'M', [], 'calls', {cell(0, 3)});
end

function s = srvn_lstrip_plus(s)
k = 1;
while k <= numel(s) && s(k) == '+'
    k = k + 1;
end
s = s(k:end);
end

function tf = srvn_nz(v)
tf = ~isempty(v) && v.value ~= 0;
end

function s = srvn_esc(s)
s = strrep(s, '&', '&amp;');
s = strrep(s, '<', '&lt;');
s = strrep(s, '>', '&gt;');
s = strrep(s, '"', '&quot;');
end

function s = srvn_attr(nm, v)
s = [' ', nm, '="', srvn_esc(v.text), '"'];
end

function s = srvn_repr(t)
% Python repr() of a string, for messages that match the reference word for word
if any(t == '''') && ~any(t == '"')
    q = '"';
else
    q = '''';
end
t = strrep(t, '\', '\\');
t = strrep(t, sprintf('\n'), '\n');
t = strrep(t, sprintf('\r'), '\r');
t = strrep(t, sprintf('\t'), '\t');
if q == ''''
    t = strrep(t, '''', '\''');
end
s = [q, t, q];
end

function s = procSched(f)
switch f
    case 'f', s = 'fcfs';
    case 'h', s = 'hol';
    case 'p', s = 'pri';
    case 'r', s = 'rand';
    case 'i', s = 'inf';
    case 'c', s = 'cfs';
    case 's', s = 'ps';
    otherwise, s = '';
end
end

function s = taskSched(f)
switch f
    case 'r', s = 'ref';
    case {'n', 'f'}, s = 'fcfs';
    case 'h', s = 'hol';
    case 'p', s = 'pri';
    case 'i', s = 'inf';
    case 'P', s = 'poll';
    case 'b', s = 'burst';
    case 'u', s = 'uniform';
    case 'S', s = 'semaphore';
    case 'W', s = 'rwlock';
    otherwise, s = '';
end
end

function s = rwLock(k)
switch k
    case 'R', s = 'r-lock';
    case 'U', s = 'r-unlock';
    case 'W', s = 'w-lock';
    otherwise, s = 'w-unlock';
end
end
