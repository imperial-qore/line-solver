"""
SRVN input format (the LQNS ``.in`` / ``.lqn`` text grammar) for LayeredNetwork.

The reader translates an SRVN document into the LQN XML interchange and hands
that to ``LayeredNetwork.parse_xml``, so loading ``model.in`` builds exactly the
model that loading the ``.lqnx`` written by ``lqn2xml -Oxml model.in`` builds.
The translation is deterministic and is reproduced byte for byte by the MATLAB
(``srvn2lqnx.m``), JAR (``jline.io.SRVN2LQNX``) and C++ (``line::lqn::srvn2lqnx``)
twins, which is what their parity tests compare.

Grammar covered (LQNS 6): the ``G``, ``P``, ``U``, ``T``, ``E``, ``A`` and ``R``
sections; processor, task, group, entry and activity declarations with every
option LQNS accepts; fan-in/fan-out (``I``/``O``); semaphore and rwlock entries;
activity precedence (sequence, AND/OR fork and join, quorum join, loop, reply
lists); ``#pragma`` lines; and SPEX scalar parameters (``$x = expr``), which are
substituted. A SPEX sweep (``$x = [ ... ]``) used by the model is refused, since
one LayeredNetwork carries one value per parameter. SPEX observations
(``%u $U``), histogram requests (``H``) and the ``R`` result list are requests
for output, not model content, and are skipped.
"""

import math
import os
import re
import tempfile

from ..api.io.errors import LineInputError, LineUnsupportedError

_PUNCT = ('->', ':', ';', '&', '+', '(', ')', '[', ']', ',', '*', '=', '/', '^', '{', '}')
_NUM_RE = re.compile(r'[-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?$')
_IDENT_CH = re.compile(r'[A-Za-z0-9_.$@]')
_NUM_AT = re.compile(r'[-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?')

_PROC_SCHED = {'f': 'fcfs', 'h': 'hol', 'p': 'pri', 'r': 'rand', 'i': 'inf', 'c': 'cfs', 's': 'ps'}
_TASK_SCHED = {'r': 'ref', 'n': 'fcfs', 'f': 'fcfs', 'h': 'hol', 'p': 'pri', 'i': 'inf',
               'P': 'poll', 'b': 'burst', 'u': 'uniform', 'S': 'semaphore', 'W': 'rwlock'}
_RWLOCK = {'R': 'r-lock', 'U': 'r-unlock', 'W': 'w-lock', 'X': 'w-unlock'}


def _err(msg, line=None):
    where = '' if line is None else ' (line %d)' % line
    return LineInputError('SRVN%s: %s' % (where, msg), error_id='LINE:input:Format')


def format_number(x):
    """Shortest C ``%g`` spelling that round-trips ``x``; the four codebases share this rule."""
    if x == int(x) and abs(x) < 1e15:
        return '%d' % int(x)
    for p in range(1, 18):
        s = '%.*g' % (p, x)
        if float(s) == x:
            return s
    return '%.17g' % x


class _Tok(object):
    __slots__ = ('kind', 'text', 'line')

    def __init__(self, kind, text, line):
        self.kind, self.text, self.line = kind, text, line

    def __repr__(self):
        return '%s(%r)@%d' % (self.kind, self.text, self.line)


def _tokenize(src):
    """Tokens ('str', 'num', 'id', 'var', 'obs', 'p'), plus the ``#pragma`` lines seen."""
    toks, pragmas = [], []
    i, n, line = 0, len(src), 1
    while i < n:
        c = src[i]
        if c == '\n':
            line += 1
            i += 1
        elif c.isspace():
            i += 1
        elif c == '#':
            j = src.find('\n', i)
            j = n if j < 0 else j
            m = re.match(r'#\s*pragma\s+(.*)$', src[i:j].strip())
            if m:
                body = m.group(1).strip()
                for item in body.split():
                    k, _, v = item.partition('=')
                    pragmas.append((k, v))
            i = j
        elif c == '"':
            j = src.find('"', i + 1)
            if j < 0:
                raise _err('unterminated string', line)
            toks.append(_Tok('str', src[i + 1:j], line))
            line += src.count('\n', i, j)
            i = j + 1
        elif src.startswith('->', i):
            toks.append(_Tok('p', '->', line))
            i += 2
        elif c == '%':
            j = i + 1
            while j < n and (src[j].isalnum() or src[j] == '_'):
                j += 1
            toks.append(_Tok('obs', src[i:j], line))
            i = j
        elif c.isdigit() or (c == '.' and i + 1 < n and src[i + 1].isdigit()) or \
                (c in '-+' and i + 1 < n and (src[i + 1].isdigit() or
                                              (src[i + 1] == '.' and i + 2 < n and src[i + 2].isdigit()))):
            mt = _NUM_AT.match(src, i)
            j = mt.end()
            if j < n and _IDENT_CH.match(src[j]) and c not in '-+':
                while j < n and _IDENT_CH.match(src[j]):
                    j += 1
                toks.append(_Tok('id', src[i:j], line))
            else:
                toks.append(_Tok('num', src[i:j], line))
            i = j
        elif c in '&;:()[],*=/^{}+-':
            toks.append(_Tok('p', c, line))
            i += 1
        elif _IDENT_CH.match(c):
            j = i
            while j < n and _IDENT_CH.match(src[j]):
                j += 1
            text = src[i:j]
            toks.append(_Tok('var' if text.startswith('$') else 'id', text, line))
            i = j
        else:
            raise _err('unexpected character %r' % c, line)
    return toks, pragmas


class _Value(object):
    """A number as written: its source spelling and its value."""
    __slots__ = ('text', 'value')

    def __init__(self, text, value):
        self.text, self.value = text, value


class _Parser(object):

    def __init__(self, src):
        self.toks, self.pragmas = _tokenize(src)
        self.pos = 0
        self.params = {}      # name -> _Value
        self.sweeps = {}      # name -> source line
        self.used_sweeps = []

    # -- token stream -----------------------------------------------------
    def _skip_obs(self):
        while self.pos < len(self.toks) and self.toks[self.pos].kind == 'obs':
            self.pos += 1
            if self.pos < len(self.toks) and self.toks[self.pos].kind == 'var':
                self.pos += 1

    def peek(self, k=0):
        self._skip_obs()
        p = self.pos
        while k > 0:
            p += 1
            while p < len(self.toks) and self.toks[p].kind == 'obs':
                p += 1
                if p < len(self.toks) and self.toks[p].kind == 'var':
                    p += 1
            k -= 1
        return self.toks[p] if p < len(self.toks) else None

    def next(self):
        t = self.peek()
        if t is None:
            raise _err('unexpected end of input')
        self.pos += 1
        return t

    def line(self):
        t = self.peek()
        return t.line if t is not None else (self.toks[-1].line if self.toks else 1)

    def at(self, text, kind=None):
        t = self.peek()
        return t is not None and t.text == text and (kind is None or t.kind == kind)

    def at_end_list(self):
        t = self.peek()
        return t is not None and t.kind == 'num' and t.text == '-1'

    def expect(self, text):
        t = self.next()
        if t.text != text:
            raise _err('expected %r, found %r' % (text, t.text), t.line)
        return t

    def expect_end_list(self):
        t = self.next()
        if not (t.kind == 'num' and t.text == '-1'):
            raise _err('expected end of list "-1", found %r' % t.text, t.line)

    def ident(self, what):
        t = self.next()
        if t.kind not in ('id', 'num'):
            raise _err('expected %s name, found %r' % (what, t.text), t.line)
        return t.text

    # -- values -----------------------------------------------------------
    def value(self, what='value'):
        t = self.next()
        if t.kind == 'num':
            return _Value(t.text.lstrip('+'), float(t.text))
        if t.kind == 'var':
            return self._lookup(t)
        raise _err('expected a number for %s, found %r' % (what, t.text), t.line)

    def is_value(self, k=0):
        t = self.peek(k)
        return t is not None and t.kind in ('num', 'var') and not (t.kind == 'num' and t.text == '-1')

    def _lookup(self, t):
        name = t.text
        if name in self.sweeps:
            if name not in self.used_sweeps:
                self.used_sweeps.append(name)
            return _Value('0', 0.0)
        if name not in self.params:
            raise _err('parameter %s is used but not defined' % name, t.line)
        return self.params[name]

    def value_list(self, what):
        vals = []
        while not self.at_end_list():
            vals.append(self.value(what))
        self.expect_end_list()
        return vals

    # -- SPEX parameters ---------------------------------------------------
    def parameters(self):
        while self.peek() is not None and self.peek().kind == 'var' and self.peek(1) is not None \
                and self.peek(1).text == '=':
            vt = self.next()
            self.next()
            if self.at('['):
                self.sweeps[vt.text] = vt.line
                depth = 0
                while True:
                    t = self.next()
                    if t.text == '[':
                        depth += 1
                    elif t.text == ']':
                        depth -= 1
                        if depth == 0:
                            break
                continue
            start = self.pos
            try:
                v = self._expr()
            except OverflowError:
                v = math.inf
            if not math.isfinite(v):
                raise _err('parameter %s evaluates to a non-finite value' % vt.text, vt.line)
            single = self.pos - start == 1 and self.toks[start].kind == 'num'
            self.params[vt.text] = _Value(self.toks[start].text.lstrip('+') if single else format_number(v), v)

    def _expr(self):
        v = self._term()
        while True:
            t = self.peek()
            if t is not None and t.kind == 'p' and t.text in '+-':
                op = self.next().text
                r = self._term()
                v = v + r if op == '+' else v - r
            elif t is not None and t.kind == 'num' and t.text[0] in '+-':
                # "$y -1" tokenizes the operator into the number; parameter definitions are followed by
                # another "$x =" or by "G", never by a number, so a signed number here is a subtraction
                self.next()
                v = v + float(t.text)
            else:
                return v

    def _term(self):
        v = self._factor()
        while self.at('*') or self.at('/'):
            ot = self.next()
            op = ot.text
            r = self._factor()
            if op == '/' and r == 0:
                raise _err('division by zero in a parameter expression', ot.line)
            v = v * r if op == '*' else v / r
        return v

    def _factor(self):
        b = self._unary()
        if self.at('^'):
            self.next()
            try:
                return math.pow(b, self._factor())
            except ValueError:
                return math.nan
        return b

    def _unary(self):
        if self.at('-'):
            self.next()
            return -self._unary()
        if self.at('+'):
            self.next()
            return self._unary()
        if self.at('('):
            self.next()
            v = self._expr()
            self.expect(')')
            return v
        t = self.next()
        if t.kind == 'num':
            return float(t.text)
        if t.kind == 'var':
            if t.text in self.sweeps:
                raise LineUnsupportedError(
                    'SRVN (line %d): a parameter expression uses the SPEX sweep %s; LINE reads one value '
                    'per parameter, so give it a scalar value' % (t.line, t.text),
                    error_id='LINE:unsupported:Format')
            return self._lookup(t).value
        raise _err('malformed parameter expression at %r' % t.text, t.line)

    # -- document ---------------------------------------------------------
    def parse(self):
        m = {'comment': '', 'solver': [], 'procs': [], 'proc_by': {}, 'groups': [], 'tasks': [],
             'task_by': {}, 'entries': {}, 'entry_order': [], 'acts': {}}
        self.parameters()
        self.expect('G')
        self.general(m)
        if not self.at('P'):
            raise _err('expected the processor section "P"', self.line())
        self.next()
        self.next()  # declared count, informational
        self.processors(m)
        if self.at('U'):
            self.next()
            self.next()
            self.groups(m)
        self.expect('T')
        self.next()
        self.tasks(m)
        self.expect('E')
        self.next()
        self.entries(m)
        while self.at('A'):
            self.next()
            self.activities(m)
        if self.at('R'):
            self.next()
            depth = 0
            while True:
                t = self.next()
                if t.text in ('[', '('):
                    depth += 1
                elif t.text in (']', ')'):
                    depth -= 1
                elif depth == 0 and t.kind == 'num' and t.text == '-1':
                    break
        # observation pairs may trail the document
        self.peek()
        if self.pos < len(self.toks):
            t = self.toks[self.pos]
            raise _err('unexpected %r after the last section' % t.text, t.line)
        if self.used_sweeps:
            raise LineUnsupportedError(
                'SRVN: the model uses the SPEX sweep parameter(s) %s; LINE reads one value per parameter, '
                'so give each a scalar value (e.g. "%s = 1")' % (', '.join(self.used_sweeps), self.used_sweeps[0]),
                error_id='LINE:unsupported:Format')
        return m

    def general(self, m):
        if self.peek() is not None and self.peek().kind == 'str':
            m['comment'] = self.next().text
        names = ['conv_val', 'it_limit', 'print_int', 'underrelax_coeff']
        k = 0
        while not self.at_end_list():
            if k >= len(names):
                raise _err('too many values in the general section', self.line())
            m['solver'].append((names[k], self.value(names[k])))
            k += 1
        self.expect_end_list()

    def processors(self, m):
        while not self.at_end_list():
            ln = self.line()
            self.expect('p')
            name = self.ident('processor')
            if name in m['proc_by']:
                raise _err('processor "%s" is declared twice' % name, ln)
            t = self.next()
            if t.text not in _PROC_SCHED:
                raise _err('unknown processor scheduling flag %r for "%s"' % (t.text, name), t.line)
            p = {'name': name, 'sched': _PROC_SCHED[t.text], 'quantum': None, 'mult': None, 'repl': None,
                 'speed': None, 'groups': [], 'tasks': []}
            if t.text in ('c', 's'):
                p['quantum'] = self.value('quantum')
            while True:
                if self.at('m'):
                    self.next()
                    p['mult'] = self.value('multiplicity')
                elif self.at('i'):
                    self.next()
                    p['sched'] = 'inf'
                elif self.at('r'):
                    self.next()
                    p['repl'] = self.value('replication')
                elif self.at('R'):
                    self.next()
                    p['speed'] = self.value('speed factor')
                else:
                    break
            m['procs'].append(p)
            m['proc_by'][name] = p
        self.expect_end_list()

    def groups(self, m):
        while not self.at_end_list():
            ln = self.line()
            self.expect('g')
            name = self.ident('group')
            share = self.value('share')
            cap = False
            if self.at('c'):
                self.next()
                cap = True
            proc = self.ident('processor')
            if proc not in m['proc_by']:
                raise _err('group "%s" names the undeclared processor "%s"' % (name, proc), ln)
            g = {'name': name, 'share': share, 'cap': cap, 'tasks': []}
            m['groups'].append(g)
            m['proc_by'][proc]['groups'].append(g)
        self.expect_end_list()

    def tasks(self, m):
        fans = []
        while not self.at_end_list():
            ln = self.line()
            t = self.next()
            if t.text in ('I', 'O'):
                src = self.ident('task')
                dst = self.ident('task')
                fans.append((t.text, src, dst, self.value('fan value'), t.line))
                continue
            if t.text != 't':
                raise _err('expected a task declaration "t", found %r' % t.text, t.line)
            name = self.ident('task')
            if name in m['task_by']:
                raise _err('task "%s" is declared twice' % name, ln)
            st = self.next()
            if st.text not in _TASK_SCHED:
                raise _err('unknown task scheduling flag %r for "%s"' % (st.text, name), st.line)
            task = {'name': name, 'sched': _TASK_SCHED[st.text], 'entries': [], 'proc': None, 'prio': None,
                    'think': None, 'mult': None, 'repl': None, 'group': None, 'qlen': None,
                    'fanin': [], 'fanout': [], 'line': ln}
            while not self.at_end_list():
                task['entries'].append(self.ident('entry'))
            self.expect_end_list()
            task['proc'] = self.ident('processor')
            if task['proc'] not in m['proc_by']:
                raise _err('task "%s" runs on the undeclared processor "%s"' % (name, task['proc']), ln)
            while True:
                if self.is_value():
                    task['prio'] = self.value('priority')
                elif self.at('z'):
                    self.next()
                    task['think'] = self.value('think time')
                elif self.at('m'):
                    self.next()
                    task['mult'] = self.value('multiplicity')
                elif self.at('i'):
                    self.next()
                    task['sched'] = 'inf'
                elif self.at('r'):
                    self.next()
                    task['repl'] = self.value('replication')
                elif self.at('g'):
                    self.next()
                    task['group'] = self.ident('group')
                elif self.at('q'):
                    self.next()
                    task['qlen'] = self.value('queue length')
                else:
                    break
            for e in task['entries']:
                if e in m['entries']:
                    raise _err('entry "%s" is declared twice' % e, ln)
                m['entries'][e] = {'name': e, 'task': name, 'phases': {}, 'start': None, 'arrival': None,
                                   'prio': None, 'sem': None, 'rw': None, 'fwd': []}
                m['entry_order'].append(e)
            m['tasks'].append(task)
            m['task_by'][name] = task
            proc = m['proc_by'][task['proc']]
            if task['group'] is not None:
                g = [x for x in proc['groups'] if x['name'] == task['group']]
                if not g:
                    raise _err('task "%s" names group "%s", which processor "%s" does not declare'
                               % (name, task['group'], proc['name']), ln)
                g[0]['tasks'].append(task)
            else:
                proc['tasks'].append(task)
        self.expect_end_list()
        for kind, src, dst, val, ln in fans:
            for nm in (src, dst):
                if nm not in m['task_by']:
                    raise _err('fan-%s names the undeclared task "%s"' % ('in' if kind == 'I' else 'out', nm), ln)
            if kind == 'O':
                m['task_by'][src]['fanout'].append((dst, val))
            else:
                m['task_by'][dst]['fanin'].append((src, val))

    def _entry(self, m, name, ln):
        if name not in m['entries']:
            raise _err('entry "%s" is not declared by any task' % name, ln)
        return m['entries'][name]

    @staticmethod
    def _phase(e, k):
        return e['phases'].setdefault(k, {'s': None, 'c': None, 'f': None, 'Z': None, 'M': None, 'calls': []})

    def entries(self, m):
        while not self.at_end_list():
            t = self.next()
            ln, k = t.line, t.text
            if k in ('s', 'c', 'f', 'Z', 'M'):
                e = self._entry(m, self.ident('entry'), ln)
                for ph, v in enumerate(self.value_list('phase value'), 1):
                    self._phase(e, ph)[k] = v
            elif k in ('y', 'z'):
                e = self._entry(m, self.ident('entry'), ln)
                dst = self.ident('entry')
                self._entry(m, dst, ln)
                for ph, v in enumerate(self.value_list('call count'), 1):
                    self._phase(e, ph)['calls'].append(('synch-call' if k == 'y' else 'asynch-call', dst, v))
            elif k == 'F':
                e = self._entry(m, self.ident('entry'), ln)
                dst = self.ident('entry')
                self._entry(m, dst, ln)
                e['fwd'].append((dst, self.value('forwarding probability')))
                if self.at_end_list():
                    self.next()
            elif k == 'a':
                e = self._entry(m, self.ident('entry'), ln)
                e['arrival'] = self.value('arrival rate')
            elif k == 'A':
                e = self._entry(m, self.ident('entry'), ln)
                e['start'] = self.ident('activity')
            elif k == 'p':
                e = self._entry(m, self.ident('entry'), ln)
                e['prio'] = self.value('priority')
            elif k in ('P', 'V'):
                e = self._entry(m, self.ident('entry'), ln)
                e['sem'] = 'signal' if k == 'P' else 'wait'
            elif k in _RWLOCK:
                e = self._entry(m, self.ident('entry'), ln)
                e['rw'] = _RWLOCK[k]
            elif k == 'H':
                self._entry(m, self.ident('entry'), ln)
                self.value('phase')
                self._histogram()
            else:
                raise _err('unknown entry declaration %r' % k, ln)
        self.expect_end_list()

    def _histogram(self):
        """``min : max nbins [type]``; a request for output, so it is read and dropped."""
        self.value('histogram minimum')
        self.expect(':')
        self.value('histogram maximum')
        self.value('histogram bins')
        if self.at('log') or self.at('sqrt') or self.at('linear'):
            self.next()

    def activities(self, m):
        ln = self.line()
        tname = self.ident('task')
        if tname not in m['task_by']:
            raise _err('activity section for the undeclared task "%s"' % tname, ln)
        if tname in m['acts']:
            raise _err('task "%s" has two activity sections' % tname, ln)
        A = {'defs': [], 'by': {}, 'prec': [], 'replies': []}
        m['acts'][tname] = A
        while not (self.at_end_list() or self.at(':')):
            t = self.next()
            k = t.text
            if k not in ('s', 'c', 'f', 'Z', 'M', 'y', 'z', 'H'):
                raise _err('unknown activity declaration %r in task "%s"' % (k, tname), t.line)
            a = self._act(A, self.ident('activity'))
            if k in ('y', 'z'):
                dst = self.ident('entry')
                self._entry(m, dst, t.line)
                a['calls'].append(('synch-call' if k == 'y' else 'asynch-call', dst, self.value('call count')))
            elif k == 'H':
                self._histogram()
            else:
                a[k] = self.value('activity value')
        if self.at(':'):
            self.next()
            while True:
                self._connection(A, m, tname)
                if self.at(';'):
                    self.next()
                    continue
                break
        self.expect_end_list()
        for kind, names, _ in A['prec']:
            for nm in names:
                if nm not in A['by']:
                    raise _err('activity "%s" of task "%s" is used in the precedence graph but not defined'
                               % (nm, tname), ln)

    @staticmethod
    def _act(A, name):
        if name not in A['by']:
            a = {'name': name, 's': None, 'c': None, 'f': None, 'Z': None, 'M': None, 'calls': []}
            A['by'][name] = a
            A['defs'].append(a)
        return A['by'][name]

    def _actref(self, A, m):
        name = self.ident('activity')
        if self.at('['):
            self.next()
            while True:
                e = self.ident('entry')
                self._entry(m, e, self.line())
                A['replies'].append((e, name))
                if self.at(','):
                    self.next()
                    continue
                break
            self.expect(']')
        return name

    def _connection(self, A, m, tname):
        pre = [self._actref(A, m)]
        pre_kind, quorum = 'pre', None
        if self.at('&'):
            pre_kind = 'pre-AND'
            while self.at('&'):
                self.next()
                pre.append(self._actref(A, m))
            if self.at('('):
                self.next()
                quorum = self.value('quorum')
                self.expect(')')
        elif self.at('+'):
            pre_kind = 'pre-OR'
            while self.at('+'):
                self.next()
                pre.append(self._actref(A, m))
        rec = {'pre': (pre_kind, pre, quorum), 'post': None}
        A['prec'].append(('pre', pre, None))
        if self.at('->'):
            self.next()
            if self.at('('):
                items = []
                while True:
                    self.expect('(')
                    p = self.value('branch probability')
                    self.expect(')')
                    items.append((self._actref(A, m), p))
                    if self.at('+'):
                        self.next()
                        continue
                    break
                rec['post'] = ('post-OR', items, None)
            elif self.is_value() and self.peek(1) is not None and self.peek(1).text == '*':
                count = self.value('loop count')
                self.expect('*')
                body = self._actref(A, m)
                end = None
                if self.at(','):
                    self.next()
                    end = self._actref(A, m)
                rec['post'] = ('post-LOOP', [(body, count)], end)
            else:
                post = [self._actref(A, m)]
                kind = 'post'
                if self.at('&'):
                    kind = 'post-AND'
                    while self.at('&'):
                        self.next()
                        post.append(self._actref(A, m))
                elif self.at('+'):
                    raise _err('an OR fork in task "%s" needs a probability on each branch, "(p) act"'
                               % tname, self.line())
                rec['post'] = (kind, [(x, None) for x in post], None)
            names = [x for x, _ in rec['post'][1]] + ([rec['post'][2]] if rec['post'][2] else [])
            A['prec'].append(('post', names, None))
        A.setdefault('conns', []).append(rec)


def _esc(s):
    return (s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;').replace('"', '&quot;'))


def _attr(name, v):
    return ' %s="%s"' % (name, _esc(v.text if isinstance(v, _Value) else str(v)))


def _nz(v):
    return v is not None and v.value != 0


def _emit_activity_attrs(a):
    # lqn-core.xsd requires host-demand-mean, and parseXML reads an absent one as NaN, not 0, so it is always written
    s = _attr('host-demand-mean', a['s'] if a['s'] is not None else '0')
    if a['c'] is not None and _nz(a['s']):
        s += _attr('host-demand-cvsq', a['c'])
    if _nz(a['Z']):
        s += _attr('think-time', a['Z'])
    if _nz(a['M']):
        s += _attr('max-service-time', a['M'])
    calls = [c for c in a['calls'] if c[2].value != 0]
    if _nz(a['f']) and calls:
        s += ' call-order="DETERMINISTIC"'
    return s, calls


def _emit_activity(out, ind, head, a):
    attrs, calls = _emit_activity_attrs(a)
    if not calls:
        out.append('%s<activity%s%s/>' % (ind, head, attrs))
        return
    out.append('%s<activity%s%s>' % (ind, head, attrs))
    for kind, dst, v in calls:
        out.append('%s  <%s dest="%s" calls-mean="%s"/>' % (ind, kind, _esc(dst), _esc(v.text)))
    out.append('%s</activity>' % ind)


def _emit_task(out, ind, t, m):
    s = '%s<task name="%s" scheduling="%s"' % (ind, _esc(t['name']), t['sched'])
    if t['mult'] is not None and t['sched'] != 'inf' and t['mult'].value != 1:
        s += _attr('multiplicity', t['mult'])
    if t['repl'] is not None and t['repl'].value != 1:
        s += _attr('replication', t['repl'])
    if _nz(t['think']):
        s += _attr('think-time', t['think'])
    if t['prio'] is not None:
        s += _attr('priority', t['prio'])
    if t['qlen'] is not None:
        s += _attr('queue-length', t['qlen'])
    out.append(s + '>')
    i2 = ind + '  '
    for src, v in t['fanin']:
        out.append('%s<fan-in source="%s" value="%s"/>' % (i2, _esc(src), _esc(v.text)))
    for dst, v in t['fanout']:
        out.append('%s<fan-out dest="%s" value="%s"/>' % (i2, _esc(dst), _esc(v.text)))
    for en in t['entries']:
        e = m['entries'][en]
        if e['start'] is not None and e['phases']:
            raise _err('entry "%s" declares both a start activity and phase parameters' % en)
        s = '%s<entry name="%s" type="%s"' % (i2, _esc(en), 'NONE' if e['start'] is not None else 'PH1PH2')
        if _nz(e['arrival']):
            s += _attr('open-arrival-rate', e['arrival'])
        if e['prio'] is not None:
            s += _attr('priority', e['prio'])
        if e['sem'] is not None:
            s += ' semaphore="%s"' % e['sem']
        if e['rw'] is not None:
            s += ' rwlock="%s"' % e['rw']
        body = []
        i3 = i2 + '  '
        for dst, p in e['fwd']:
            body.append('%s<forwarding dest="%s" prob="%s"/>' % (i3, _esc(dst), _esc(p.text)))
        if e['start'] is None:
            phases = []
            for k in sorted(e['phases']):
                ph = e['phases'][k]
                if _nz(ph['s']) or _nz(ph['Z']) or any(c[2].value != 0 for c in ph['calls']):
                    phases.append((k, ph))
            if phases:
                body.append('%s<entry-phase-activities>' % i3)
                for k, ph in phases:
                    head = ' name="%s" phase="%d"' % (_esc('%s_%d' % (en, k)), k)
                    _emit_activity(body, i3 + '  ', head, ph)
                body.append('%s</entry-phase-activities>' % i3)
        if body:
            out.append(s + '>')
            out.extend(body)
            out.append('%s</entry>' % i2)
        else:
            out.append(s + '/>')
    A = m['acts'].get(t['name'])
    if A is not None:
        bound = {}
        for en in t['entries']:
            if m['entries'][en]['start'] is not None:
                bound.setdefault(m['entries'][en]['start'], en)
        out.append('%s<task-activities>' % i2)
        i3 = i2 + '  '
        for a in A['defs']:
            head = ' name="%s"' % _esc(a['name'])
            if a['name'] in bound:
                head += ' bound-to-entry="%s"' % _esc(bound[a['name']])
            _emit_activity(out, i3, head, a)
        i4, i5 = i3 + '  ', i3 + '    '
        for rec in A.get('conns', []):
            out.append('%s<precedence>' % i3)
            kind, names, quorum = rec['pre']
            q = ''
            if quorum is not None and quorum.value != len(names):
                q = _attr('quorum', quorum)
            out.append('%s<%s%s>' % (i4, kind, q))
            for nm in names:
                out.append('%s<activity name="%s"/>' % (i5, _esc(nm)))
            out.append('%s</%s>' % (i4, kind))
            if rec['post'] is not None:
                kind, items, end = rec['post']
                e = '' if end is None else ' end="%s"' % _esc(end)
                out.append('%s<%s%s>' % (i4, kind, e))
                for nm, v in items:
                    if kind == 'post-OR':
                        out.append('%s<activity name="%s"%s/>' % (i5, _esc(nm), _attr('prob', v)))
                    elif kind == 'post-LOOP':
                        out.append('%s<activity name="%s"%s/>' % (i5, _esc(nm), _attr('count', v)))
                    else:
                        out.append('%s<activity name="%s"/>' % (i5, _esc(nm)))
                out.append('%s</%s>' % (i4, kind))
            out.append('%s</precedence>' % i3)
        order = []
        for en, _ in A['replies']:
            if en not in order:
                order.append(en)
        for en in order:
            if m['entries'][en]['task'] != t['name']:
                raise _err('activity of task "%s" replies to entry "%s" of task "%s"'
                           % (t['name'], en, m['entries'][en]['task']))
            out.append('%s<reply-entry name="%s">' % (i3, _esc(en)))
            seen = []
            for e2, act in A['replies']:
                if e2 == en and act not in seen:
                    seen.append(act)
                    out.append('%s<reply-activity name="%s"/>' % (i4, _esc(act)))
            out.append('%s</reply-entry>' % i3)
        out.append('%s</task-activities>' % i2)
    else:
        for en in t['entries']:
            if m['entries'][en]['start'] is not None:
                raise _err('entry "%s" starts at activity "%s", but task "%s" has no activity section'
                           % (en, m['entries'][en]['start'], t['name']))
    out.append('%s</task>' % ind)


def srvn2lqnx(src, name='model'):
    """Translate SRVN text ``src`` into an LQN XML document (a string).

    Args:
        src: the SRVN document text.
        name: the model name written to ``<lqn-model name=...>``.

    Raises:
        LineInputError (``LINE:input:Format``) on a syntax or reference error.
        LineUnsupportedError (``LINE:unsupported:Format``) when the model uses a SPEX sweep.
    """
    p = _Parser(src)
    m = p.parse()
    out = ['<?xml version="1.0"?>',
           '<lqn-model name="%s" description="srvn2lqnx">' % _esc(name)]
    s = '  <solver-params comment="%s"' % _esc(m['comment'])
    for k, v in m['solver']:
        s += _attr(k, v)
    if p.pragmas:
        out.append(s + '>')
        for k, v in p.pragmas:
            out.append('    <pragma param="%s" value="%s"/>' % (_esc(k), _esc(v)))
        out.append('  </solver-params>')
    else:
        out.append(s + '/>')
    for proc in m['procs']:
        s = '  <processor name="%s" scheduling="%s"' % (_esc(proc['name']), proc['sched'])
        if proc['quantum'] is not None:
            s += _attr('quantum', proc['quantum'])
        if proc['mult'] is not None and proc['sched'] != 'inf' and proc['mult'].value != 1:
            s += _attr('multiplicity', proc['mult'])
        if proc['repl'] is not None and proc['repl'].value != 1:
            s += _attr('replication', proc['repl'])
        if proc['speed'] is not None and proc['speed'].value != 1:
            s += _attr('speed-factor', proc['speed'])
        out.append(s + '>')
        for g in proc['groups']:
            out.append('    <group name="%s"%s%s>' % (_esc(g['name']), _attr('share', g['share']),
                                                     ' cap="true"' if g['cap'] else ''))
            for t in g['tasks']:
                _emit_task(out, '      ', t, m)
            out.append('    </group>')
        for t in proc['tasks']:
            _emit_task(out, '    ', t, m)
        out.append('  </processor>')
    out.append('</lqn-model>')
    return '\n'.join(out) + '\n'


def is_srvn_file(filename):
    """True when ``filename`` holds SRVN text rather than XML (its first non-blank character is not '<')."""
    with open(filename, 'r', errors='replace') as f:
        head = f.read(4096)
    return head.lstrip()[:1] != '<'


def srvn_load(filename, verbose=False):
    """Read an SRVN file (``.in``, or a ``.lqn`` that is not XML) into a LayeredNetwork."""
    from ..layered import LayeredNetwork
    if not os.path.exists(filename):
        raise LineInputError('File cannot be found: %s' % filename, error_id='LINE:input:File')
    with open(filename, 'r', errors='replace') as f:
        src = f.read()
    name = os.path.splitext(os.path.basename(filename))[0]
    try:
        xml = srvn2lqnx(src, name)
    except (LineInputError, LineUnsupportedError) as e:
        msg = str(e).replace('SRVN', 'SRVN %s' % filename, 1)
        raise type(e)(msg, error_id=e.identifier)
    fd, tmp = tempfile.mkstemp(suffix='.lqnx', prefix='srvn_')
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(xml)
        return LayeredNetwork.parse_xml(tmp, verbose)
    finally:
        os.unlink(tmp)


# -- SRVN output ----------------------------------------------------------
#
# The writer is the reader's inverse: an LQN XML document goes to SRVN text, so
# LayeredNetwork.writeSRVN is writeXML followed by lqnx2srvn, and the mapping of
# a model onto the LQN schema stays in one place. The output is deterministic
# and byte-identical across the four codebases (``srvn/expected_srvn`` golden).
# What SRVN cannot say is refused by name (LINE:unsupported:Format) rather than
# dropped: an LQX program, SPEX parameters, a semaphore's initial state, the LINE
# dialect elements (cache, setup, call groups), and names that are not LQNS
# identifiers. Requests for output (results, histograms, mva-info) are skipped,
# as the reader skips them. Entry phases carry no activity names in SRVN, so a
# phase activity reads back as <entry>_<phase>.

_PROC_LETTER = {'fcfs': 'f', 'hol': 'h', 'pri': 'p', 'pp': 'p', 'rand': 'r', 'siro': 'r', 'inf': 'i',
                'cfs': 'c', 'gps': 'c', 'ps': 's'}
_TASK_LETTER = {'ref': 'r', 'fcfs': 'n', 'hol': 'h', 'pri': 'p', 'pp': 'p', 'inf': 'i', 'poll': 'P',
                'burst': 'b', 'uniform': 'u', 'semaphore': 'S', 'rwlock': 'W'}
_RWLOCK_LETTER = dict((v, k) for k, v in _RWLOCK.items())
_SEM_LETTER = {'signal': 'P', 'wait': 'V'}
_SRVN_NAME = re.compile(r'[A-Za-z_][A-Za-z0-9_]+$')
# output requests: read and dropped, as the reader drops H, R and observations
_OUTPUT_TAGS = ('service-time-distribution', 'mva-info', 'convergence-collection')
_ACT_ATTRS = ('name', 'phase', 'host-demand-mean', 'host-demand-cvsq', 'call-order', 'think-time',
              'max-service-time', 'bound-to-entry')


def _unsup(msg):
    return LineUnsupportedError('SRVN output: %s' % msg, error_id='LINE:unsupported:Format')


def _xerr(msg):
    return LineInputError('SRVN output: %s' % msg, error_id='LINE:input:Format')


def _kids(el):
    """Model children of ``el``: results and output requests are skipped."""
    return [k for k in el if not k.tag.startswith('result-') and k.tag not in _OUTPUT_TAGS]


def _check(el, allowed, kids=()):
    for a in el.attrib:
        if a not in allowed:
            raise _unsup('attribute "%s" of <%s%s> has no SRVN spelling'
                         % (a, el.tag, ' name="%s"' % el.get('name') if el.get('name') else ''))
    for k in _kids(el):
        if k.tag not in kids:
            raise _unsup('<%s> inside <%s%s> has no SRVN spelling'
                         % (k.tag, el.tag, ' name="%s"' % el.get('name') if el.get('name') else ''))


def _num(el, attr, default=None):
    text = el.get(attr)
    if text is None:
        return default
    try:
        x = float(text)
    except ValueError:
        raise _unsup('%s="%s" of <%s> is not a number (SPEX and LQX expressions have no SRVN spelling here)'
                     % (attr, text, el.tag))
    if math.isnan(x) or math.isinf(x):
        raise _unsup('%s="%s" of <%s> is not finite' % (attr, text, el.tag))
    return format_number(x)


def _name(el, attr='name'):
    nm = el.get(attr)
    if nm is None:
        raise _xerr('<%s> has no %s' % (el.tag, attr))
    if not _SRVN_NAME.match(nm):
        raise _unsup('the name "%s" is not an LQNS identifier (a letter or "_", then at least one letter, digit '
                     'or "_"); write the model with use_abstract_names=True' % nm)
    return nm


def _phase_lists(acts):
    """``acts`` maps phase -> <activity>; returns the E-section lines of one entry's phases."""
    K = max(acts)
    lines, fields = [], (('s', 'host-demand-mean', '0'), ('c', 'host-demand-cvsq', '1'),
                         ('Z', 'think-time', '0'), ('M', 'max-service-time', '0'))
    for key, attr, dflt in fields:
        vals = [_num(acts[k], attr) if k in acts else None for k in range(1, K + 1)]
        if key == 's' or any(v is not None for v in vals):
            lines.append((key, [dflt if v is None else v for v in vals]))
        if key == 'c':
            det = [k in acts and acts[k].get('call-order', 'STOCHASTIC').upper() == 'DETERMINISTIC'
                   for k in range(1, K + 1)]
            if any(det):
                lines.append(('f', ['1' if d else '0' for d in det]))
    calls = []
    for k in range(1, K + 1):
        if k not in acts:
            continue
        seen = set()
        for c in _kids(acts[k]):
            if c.tag not in ('synch-call', 'asynch-call'):
                continue
            key = ('y' if c.tag == 'synch-call' else 'z', _name(c, 'dest'))
            if key in seen:
                raise _unsup('phase %d of entry "%s" calls "%s" twice; SRVN carries one count per phase'
                             % (k, acts[k].get('name'), key[1]))
            seen.add(key)
            row = [x for x in calls if x[0] == key]
            if not row:
                row = [(key, ['0'] * K)]
                calls.append(row[0])
            row[0][1][k - 1] = _num(c, 'calls-mean', '0')
    return lines, calls


def lqnx2srvn(xml_text, name=None):
    """Translate an LQN XML document (a string) into SRVN text.

    Args:
        xml_text: the LQN XML document.
        name: the model name for the header comment; defaults to ``<lqn-model name>``.

    Raises:
        LineInputError (``LINE:input:Format``) when the XML is malformed.
        LineUnsupportedError (``LINE:unsupported:Format``) for content SRVN cannot express.
    """
    import xml.etree.ElementTree as ET
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as e:
        raise _xerr('the LQN XML is malformed: %s' % e)
    if root.tag != 'lqn-model':
        raise _xerr('the root element is <%s>, not <lqn-model>' % root.tag)
    if name is None:
        name = root.get('name', 'model')
    for k in _kids(root):
        if k.tag not in ('solver-params', 'processor'):
            raise _unsup('<%s> has no SRVN spelling' % k.tag)
    out = ['# SRVN model %s, written by LINE' % name]
    sp = root.find('solver-params')
    comment, solver = '', ['1e-05', '50']
    if sp is not None:
        _check(sp, ('comment', 'conv_val', 'it_limit', 'print_int', 'underrelax_coeff'), ('pragma',))
        for pr in sp.findall('pragma'):
            _check(pr, ('param', 'value'))
            out.append('#pragma %s=%s' % (pr.get('param', ''), pr.get('value', '')))
        comment = sp.get('comment', '')
        solver = [_num(sp, 'conv_val', '1e-05'), _num(sp, 'it_limit', '50')]
        pi, ur = _num(sp, 'print_int'), _num(sp, 'underrelax_coeff')
        if pi is not None or ur is not None:
            solver.append('0' if pi is None else pi)
        if ur is not None:
            solver.append(ur)
    if '"' in comment:
        raise _unsup('the solver-params comment contains a double quote, which an SRVN string cannot hold')
    out.append('G "%s" %s -1' % (' '.join(comment.split()), ' '.join(solver)))

    procs, groups, tasks = [], [], []   # tasks: (task element, processor name, group name)
    for p in root.findall('processor'):
        _check(p, ('name', 'scheduling', 'quantum', 'multiplicity', 'replication', 'speed-factor'), ('task', 'group'))
        procs.append(p)
        for k in _kids(p):
            if k.tag == 'group':
                _check(k, ('name', 'share', 'cap'), ('task',))
                groups.append((k, p))
                for t in k.findall('task'):
                    tasks.append((t, p, k))
            else:
                tasks.append((k, p, None))

    out += ['', 'P %d' % len(procs)]
    for p in procs:
        sched = p.get('scheduling', 'fcfs').lower()
        if sched not in _PROC_LETTER:
            raise _unsup('processor "%s" uses scheduling "%s", which SRVN cannot express' % (p.get('name'), sched))
        s = '  p %s %s' % (_name(p), _PROC_LETTER[sched])
        if _PROC_LETTER[sched] in ('c', 's'):
            s += ' ' + _num(p, 'quantum', '0')
        elif p.get('quantum') is not None and float(_num(p, 'quantum')) != 0:
            raise _unsup('processor "%s" has a quantum, which SRVN gives to "ps" and "cfs" only' % p.get('name'))
        mult = _num(p, 'multiplicity')
        if sched != 'inf' and mult is not None and mult != '1':
            s += ' m ' + mult
        repl = _num(p, 'replication')
        if repl is not None and repl != '1':
            s += ' r ' + repl
        speed = _num(p, 'speed-factor')
        if speed is not None and speed != '1':
            s += ' R ' + speed
        out.append(s)
    out.append('-1')

    if groups:
        out += ['', 'U %d' % len(groups)]
        for g, p in groups:
            cap = g.get('cap', 'false').lower()
            out.append('  g %s %s%s %s' % (_name(g), _num(g, 'share', '0'), ' c' if cap == 'true' else '',
                                           p.get('name')))
        out.append('-1')

    entries, fans = [], []
    out += ['', 'T %d' % len(tasks)]
    for t, p, g in tasks:
        _check(t, ('name', 'scheduling', 'multiplicity', 'replication', 'think-time', 'priority', 'queue-length'),
               ('entry', 'task-activities', 'fan-in', 'fan-out'))
        sched = t.get('scheduling', 'fcfs').lower()
        if sched not in _TASK_LETTER:
            raise _unsup('task "%s" uses scheduling "%s", which SRVN cannot express' % (t.get('name'), sched))
        ents = t.findall('entry')
        if not ents:
            raise _xerr('task "%s" has no entries' % t.get('name'))
        s = '  t %s %s %s -1 %s' % (_name(t), _TASK_LETTER[sched], ' '.join(_name(e) for e in ents), p.get('name'))
        prio = _num(t, 'priority')
        if prio is not None:
            s += ' ' + prio
        think = _num(t, 'think-time')
        if think is not None and think != '0':
            s += ' z ' + think
        mult = _num(t, 'multiplicity')
        if sched != 'inf' and mult is not None and mult != '1':
            s += ' m ' + mult
        repl = _num(t, 'replication')
        if repl is not None and repl != '1':
            s += ' r ' + repl
        if g is not None:
            s += ' g ' + g.get('name')
        qlen = _num(t, 'queue-length')
        if qlen is not None:
            s += ' q ' + qlen
        out.append(s)
        for f in t.findall('fan-in'):
            _check(f, ('source', 'value'))
            fans.append('  I %s %s %s' % (_name(f, 'source'), t.get('name'), _num(f, 'value', '1')))
        for f in t.findall('fan-out'):
            _check(f, ('dest', 'value'))
            fans.append('  O %s %s %s' % (t.get('name'), _name(f, 'dest'), _num(f, 'value', '1')))
        entries += [(e, t) for e in ents]
    out += fans
    out.append('-1')

    bound = {}
    for t, _, _ in tasks:
        ta = t.find('task-activities')
        if ta is not None:
            for a in ta.findall('activity'):
                if a.get('bound-to-entry') is not None:
                    bound.setdefault(a.get('bound-to-entry'), a.get('name'))
    out += ['', 'E %d' % len(entries)]
    for e, t in entries:
        _check(e, ('name', 'type', 'open-arrival-rate', 'priority', 'semaphore', 'rwlock'),
               ('forwarding', 'entry-phase-activities'))
        en = e.get('name')
        rate = _num(e, 'open-arrival-rate')
        if rate is not None and rate != '0':
            out.append('  a %s %s' % (en, rate))
        prio = _num(e, 'priority')
        if prio is not None:
            out.append('  p %s %s' % (en, prio))
        if e.get('semaphore') is not None:
            if e.get('semaphore') not in _SEM_LETTER:
                raise _unsup('entry "%s" has semaphore="%s"' % (en, e.get('semaphore')))
            out.append('  %s %s' % (_SEM_LETTER[e.get('semaphore')], en))
        if e.get('rwlock') is not None:
            if e.get('rwlock') not in _RWLOCK_LETTER:
                raise _unsup('entry "%s" has rwlock="%s"' % (en, e.get('rwlock')))
            out.append('  %s %s' % (_RWLOCK_LETTER[e.get('rwlock')], en))
        epa = e.find('entry-phase-activities')
        acts = {}
        if epa is not None:
            _check(epa, (), ('activity',))
            for a in epa.findall('activity'):
                _check(a, _ACT_ATTRS[:-1], ('synch-call', 'asynch-call'))
                k = int(float(_num(a, 'phase', '1')))
                if k < 1 or k in acts:
                    raise _xerr('entry "%s" has two activities for phase %d' % (en, k))
                acts[k] = a
        if en in bound:
            if acts:
                raise _unsup('entry "%s" has both phases and a start activity, which SRVN cannot express' % en)
            out.append('  A %s %s' % (en, bound[en]))
        if acts:
            lines, calls = _phase_lists(acts)
            for key, vals in lines:
                out.append('  %s %s %s -1' % (key, en, ' '.join(vals)))
            for (kind, dst), vals in calls:
                out.append('  %s %s %s %s -1' % (kind, en, dst, ' '.join(vals)))
        for f in e.findall('forwarding'):
            _check(f, ('dest', 'prob'))
            out.append('  F %s %s %s -1' % (en, _name(f, 'dest'), _num(f, 'prob', '0')))
    out.append('-1')

    for t, _, _ in tasks:
        ta = t.find('task-activities')
        if ta is None:
            continue
        _check(ta, (), ('activity', 'precedence', 'reply-entry'))
        out += ['', 'A %s' % t.get('name')]
        for a in ta.findall('activity'):
            _check(a, _ACT_ATTRS, ('synch-call', 'asynch-call'))
            an = _name(a)
            out.append('  s %s %s' % (an, _num(a, 'host-demand-mean', '0')))
            if a.get('host-demand-cvsq') is not None:
                out.append('  c %s %s' % (an, _num(a, 'host-demand-cvsq')))
            if a.get('call-order', 'STOCHASTIC').upper() == 'DETERMINISTIC':
                out.append('  f %s 1' % an)
            for key, attr in (('Z', 'think-time'), ('M', 'max-service-time')):
                v = _num(a, attr)
                if v is not None and v != '0':
                    out.append('  %s %s %s' % (key, an, v))
            for c in _kids(a):
                _check(c, ('dest', 'calls-mean'))
                out.append('  %s %s %s %s' % ('y' if c.tag == 'synch-call' else 'z', an, _name(c, 'dest'),
                                              _num(c, 'calls-mean', '0')))
        replies = []   # (activity, [entries]) in first-appearance order
        for re_ in ta.findall('reply-entry'):
            _check(re_, ('name',), ('reply-activity',))
            for ra in re_.findall('reply-activity'):
                _check(ra, ('name',))
                row = [r for r in replies if r[0] == ra.get('name')]
                if not row:
                    replies.append((ra.get('name'), []))
                    row = [replies[-1]]
                if re_.get('name') not in row[0][1]:
                    row[0][1].append(re_.get('name'))
        pending = dict(replies)

        # lqns takes a reply list on the pre side of a connection only, so a terminal activity replies standalone
        def ref(nm):
            ents = pending.pop(nm, None)
            return nm if ents is None else '%s[%s]' % (nm, ', '.join(ents))

        conns = []
        for pr in ta.findall('precedence'):
            parts = _kids(pr)
            pre = [k for k in parts if k.tag in ('pre', 'pre-AND', 'pre-OR')]
            post = [k for k in parts if k.tag.startswith('post')]
            if len(pre) != 1 or len(post) > 1 or len(pre) + len(post) != len(parts):
                raise _unsup('a <precedence> of task "%s" is not one pre list and at most one post list'
                             % t.get('name'))
            pre = pre[0]
            _check(pre, ('quorum',) if pre.tag == 'pre-AND' else (), ('activity',))
            names = [_name(x) for x in pre.findall('activity')]
            for x in pre.findall('activity'):
                _check(x, ('name',))
            if not names or (pre.tag == 'pre' and len(names) != 1):
                raise _xerr('a <%s> of task "%s" lists %d activities' % (pre.tag, t.get('name'), len(names)))
            if not post and not any(x in pending for x in names):
                continue   # a bare activity says nothing, and lqns refuses it; the reader writes one for a reply
            s = (' & ' if pre.tag == 'pre-AND' else ' + ').join(ref(x) for x in names)
            if pre.get('quorum') is not None:
                s += ' (%s)' % _num(pre, 'quorum')
            if post:
                post = post[0]
                items = post.findall('activity')
                if post.tag == 'post-OR':
                    _check(post, (), ('activity',))
                    for x in items:
                        _check(x, ('name', 'prob'))
                    rhs = ' + '.join('(%s) %s' % (_num(x, 'prob', '0'), _name(x)) for x in items)
                elif post.tag == 'post-LOOP':
                    _check(post, ('end',), ('activity',))
                    if len(items) != 1:
                        raise _unsup('the loop in task "%s" has %d bodies; SRVN gives a loop one body'
                                     % (t.get('name'), len(items)))
                    _check(items[0], ('name', 'count'))
                    rhs = '%s * %s' % (_num(items[0], 'count', '1'), _name(items[0]))
                    if post.get('end') is not None:
                        rhs += ', ' + _name(post, 'end')
                elif post.tag in ('post', 'post-AND'):
                    _check(post, (), ('activity',))
                    for x in items:
                        _check(x, ('name',))
                    if post.tag == 'post' and len(items) != 1:
                        raise _xerr('a <post> of task "%s" lists %d activities' % (t.get('name'), len(items)))
                    rhs = ' & '.join(_name(x) for x in items)
                else:
                    raise _unsup('<%s> in task "%s" has no SRVN spelling' % (post.tag, t.get('name')))
                if not items:
                    raise _xerr('a <%s> of task "%s" lists no activities' % (post.tag, t.get('name')))
                s += ' -> ' + rhs
            conns.append(s)
        for nm, _ in replies:
            if nm in pending:
                conns.append(ref(nm))
        if conns:
            out.append('  :')
            out += ['  %s%s' % (c, ';' if i < len(conns) - 1 else '') for i, c in enumerate(conns)]
        out.append('-1')
    return '\n'.join(out) + '\n'


def srvn_save(model, filename, use_abstract_names=False):
    """Write a LayeredNetwork as SRVN text: writeXML, then lqnx2srvn."""
    fd, tmp = tempfile.mkstemp(suffix='.lqnx', prefix='srvn_')
    os.close(fd)
    try:
        model.writeXML(tmp, use_abstract_names)
        with open(tmp, 'r', encoding='utf-8') as f:
            text = lqnx2srvn(f.read(), model.getName())
    finally:
        os.unlink(tmp)
    with open(filename, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)
