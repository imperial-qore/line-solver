function [f, why] = lqn_nlp_lld(src)
% [F, WHY] = LQN_NLP_LLD(SRC)
%
% Compile and check a queue-dependent rate multiplier for LQN_EXPORT_NLP.
%
% SRC is an expression in the free variable n, the number of jobs present,
% written in the small grammar the three codebases share:
%
%   expr  := term (('+'|'-') term)*
%   term  := unary (('*'|'/') unary)*
%   unary := ('+'|'-') unary | power
%   power := atom ('**' unary)?
%   atom  := NUMBER | 'n' | FUNC '(' expr ')' | '(' expr ')'
%   FUNC  := exp | log | sqrt | sin | cos | tanh, optionally prefixed 'np.' or 'math.'
%
% It is the python form of the exporter (a python expression in n) cut down to
% what a rate multiplier needs, and it is EVALUATED OVER THE COMPLEX NUMBERS,
% because the program differentiates every rate by complex step. Three names
% are kept on purpose so that the check below can refuse them as python does:
% 'abs' evaluates to the REAL modulus (so its complex step is zero and the check
% reports it as not analytic), and 'min' / 'max' raise on a complex argument (so
% the check reports that it rejects one). Any other identifier fails to evaluate
% with a NameError, and text the grammar does not parse is not a python
% expression.
%
% SRC may also be a function_handle of one argument, which is checked the same
% way and must accept a complex argument.
%
% F is a function handle evaluating the expression at a (possibly complex)
% scalar n; WHY is '' when the expression is usable and otherwise the reason it
% is not, in the wording of the python exporter's _check_lld: the values at
% n = 1, 2.5 and 10 must be real, finite and positive, and the complex-step
% derivative at 2.5 must agree with a central difference.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isa(src, 'function_handle')
    f = src;
else
    src = char(src);
    try
        toks = tokenize(src);
        [f, pos] = parseExpr(toks, 1);
        if pos <= numel(toks)
            synerr('invalid syntax');
        end
    catch ME
        if strcmp(ME.identifier, 'LqnNlpLld:SyntaxError')
            f = [];
            why = sprintf('not a Python expression (%s)', ME.message);
            return
        end
        rethrow(ME);
    end
end
why = checkLld(f);
end

% ------------------------------------------------------------------------
% the check, as python's _check_lld
% ------------------------------------------------------------------------

function why = checkLld(f)
why = '';
for n = [1.0, 2.5, 10.0]
    try
        v = f(n);
    catch ME
        why = sprintf('fails at n=%g (%s: %s)', n, errType(ME), ME.message);
        return
    end
    if ~isscalar(v) || ~isnumeric(v) || imag(v) ~= 0 || ~isfinite(real(v)) || real(v) <= 0
        why = sprintf('must be real and positive, is %s at n=%g', reprValue(v), n);
        return
    end
end
n0 = 2.5;
step = 1e-6;
try
    dcs = imag(f(complex(n0, 1e-20))) / 1e-20;
catch ME
    why = sprintf(['rejects a complex argument, so it cannot be differentiated by ' ...
        'complex step (%s: %s)'], errType(ME), ME.message);
    return
end
dfd = (real(f(n0 + step)) - real(f(n0 - step))) / (2 * step);
if abs(dcs - dfd) > 1e-4 * (1.0 + abs(dfd))
    why = sprintf(['is not analytic at n=%g: its complex step gives %g where a finite ' ...
        'difference gives %g. abs, min, max, a comparison or an interpolation ' ...
        'will do this.'], n0, dcs, dfd);
end
end

function s = errType(ME)
parts = strsplit(ME.identifier, ':');
s = parts{end};
if isempty(s)
    s = 'Error';
end
end

function s = reprValue(v)
if ~isnumeric(v) || isempty(v)
    s = class(v);
elseif ~isscalar(v)
    s = mat2str(v);
elseif imag(v) ~= 0
    s = sprintf('(%.17g%+.17gj)', real(v), imag(v));
else
    s = sprintf('%.17g', real(v));
end
end

% ------------------------------------------------------------------------
% tokenizer
% ------------------------------------------------------------------------

function toks = tokenize(src)
toks = struct('kind', {}, 'text', {}, 'value', {});
i = 1;
L = numel(src);
while i <= L
    ch = src(i);
    if isspace(ch)
        i = i + 1;
        continue
    end
    rest = src(i:end);
    num = regexp(rest, '^(\d+\.?\d*([eE][+-]?\d+)?|\.\d+([eE][+-]?\d+)?)', 'match', 'once');
    if ~isempty(num)
        toks(end+1) = struct('kind', 'num', 'text', num, 'value', str2double(num)); %#ok<AGROW>
        i = i + numel(num);
        continue
    end
    id = regexp(rest, '^[A-Za-z_]\w*(\.[A-Za-z_]\w*)*', 'match', 'once');
    if ~isempty(id)
        toks(end+1) = struct('kind', 'id', 'text', id, 'value', []); %#ok<AGROW>
        i = i + numel(id);
        continue
    end
    if strncmp(rest, '**', 2)
        toks(end+1) = struct('kind', 'op', 'text', '**', 'value', []); %#ok<AGROW>
        i = i + 2;
        continue
    end
    if any(ch == '+-*/(),')
        toks(end+1) = struct('kind', 'op', 'text', ch, 'value', []); %#ok<AGROW>
        i = i + 1;
        continue
    end
    synerr(sprintf('invalid character ''%s''', ch));
end
end

function synerr(msg)
error('LqnNlpLld:SyntaxError', '%s', msg);
end

function tf = isOp(toks, pos, txt)
tf = pos <= numel(toks) && strcmp(toks(pos).kind, 'op') && strcmp(toks(pos).text, txt);
end

% ------------------------------------------------------------------------
% recursive descent, compiling to nested handles
% ------------------------------------------------------------------------

function [f, pos] = parseExpr(toks, pos)
[f, pos] = parseTerm(toks, pos);
while isOp(toks, pos, '+') || isOp(toks, pos, '-')
    op = toks(pos).text;
    [g, pos] = parseTerm(toks, pos + 1);
    if op == '+'
        f = binop(f, g, @plus);
    else
        f = binop(f, g, @minus);
    end
end
end

function [f, pos] = parseTerm(toks, pos)
[f, pos] = parseUnary(toks, pos);
while isOp(toks, pos, '*') || isOp(toks, pos, '/')
    op = toks(pos).text;
    [g, pos] = parseUnary(toks, pos + 1);
    if op == '*'
        f = binop(f, g, @times);
    else
        f = binop(f, g, @rdivide);
    end
end
end

function [f, pos] = parseUnary(toks, pos)
if isOp(toks, pos, '+')
    [f, pos] = parseUnary(toks, pos + 1);
elseif isOp(toks, pos, '-')
    [g, pos] = parseUnary(toks, pos + 1);
    f = @(n) -g(n);
else
    [f, pos] = parsePower(toks, pos);
end
end

function [f, pos] = parsePower(toks, pos)
[f, pos] = parseAtom(toks, pos);
if isOp(toks, pos, '**')
    [g, pos] = parseUnary(toks, pos + 1);
    f = binop(f, g, @power);
end
end

function [f, pos] = parseAtom(toks, pos)
if pos > numel(toks)
    synerr('unexpected end of expression');
end
tk = toks(pos);
switch tk.kind
    case 'num'
        c = tk.value;
        f = @(n) c + 0 * n;
        pos = pos + 1;
    case 'id'
        name = tk.text;
        pos = pos + 1;
        if isOp(toks, pos, '(')
            [args, pos] = parseArgs(toks, pos + 1);
            f = callOf(name, args);
        else
            f = nameOf(name);
        end
    otherwise
        if isOp(toks, pos, '(')
            [f, pos] = parseExpr(toks, pos + 1);
            if ~isOp(toks, pos, ')')
                synerr('''('' was never closed');
            end
            pos = pos + 1;
        else
            synerr('invalid syntax');
        end
end
end

function [args, pos] = parseArgs(toks, pos)
args = {};
if isOp(toks, pos, ')')
    pos = pos + 1;
    return
end
while true
    [a, pos] = parseExpr(toks, pos);
    args{end+1} = a; %#ok<AGROW>
    if isOp(toks, pos, ',')
        pos = pos + 1;
    elseif isOp(toks, pos, ')')
        pos = pos + 1;
        return
    else
        synerr('''('' was never closed');
    end
end
end

function f = binop(a, b, op)
f = @(n) op(a(n), b(n));
end

function base = stripPrefix(name)
base = name;
for pre = {'np.', 'numpy.', 'math.'}
    if strncmp(name, pre{1}, numel(pre{1}))
        base = name(numel(pre{1})+1:end);
        return
    end
end
end

function f = nameOf(name)
switch name
    case 'n'
        f = @(n) n;
    case {'np.pi', 'math.pi'}
        f = @(n) pi + 0 * n;
    case {'np.e', 'math.e'}
        f = @(n) exp(1) + 0 * n;
    otherwise
        f = @(n) nameError(name);
end
end

function v = nameError(name)
v = [];
error('LqnNlpLld:NameError', 'name ''%s'' is not defined', name);
end

function f = callOf(name, args)
base = stripPrefix(name);
switch base
    case {'exp', 'log', 'sqrt', 'sin', 'cos', 'tanh', 'abs'}
        if numel(args) ~= 1
            f = @(n) typeError(sprintf('%s() takes exactly one argument (%d given)', base, numel(args)));
            return
        end
        a = args{1};
        switch base
            case 'exp',  f = @(n) exp(a(n));
            case 'log',  f = @(n) log(a(n));
            case 'sqrt', f = @(n) sqrt(a(n));
            case 'sin',  f = @(n) sin(a(n));
            case 'cos',  f = @(n) cos(a(n));
            case 'tanh', f = @(n) tanh(a(n));
            case 'abs',  f = @(n) abs(a(n));   % the REAL modulus: not analytic
        end
    case {'min', 'max'}
        f = @(n) minmax(base, args, n);
    otherwise
        f = @(n) nameError(name);
end
end

function v = minmax(base, args, n)
vals = zeros(1, numel(args));
for k = 1:numel(args)
    a = args{k}(n);
    if imag(a) ~= 0
        error('LqnNlpLld:TypeError', ['''%s'' not supported between instances of ' ...
            '''complex'' and ''float'''], ternary(strcmp(base, 'max'), '>', '<'));
    end
    vals(k) = real(a);
end
if isempty(vals)
    typeError(sprintf('%s expected at least 1 argument, got 0', base));
end
if strcmp(base, 'max')
    v = max(vals);
else
    v = min(vals);
end
end

function v = typeError(msg)
v = [];
error('LqnNlpLld:TypeError', '%s', msg);
end

function y = ternary(c, a, b)
if c
    y = a;
else
    y = b;
end
end
