function line_error(caller, msg, varargin)
%LINE_ERROR Display a plain-text error message with file and line info.
%
%   LINE_ERROR(CALLER, MSG, ...) throws an error with CALLER's name and
%   message, including the source file and line number, in plain text (no
%   hyperlink). Extra arguments are passed to sprintf to format MSG. The
%   identifier is the legacy, unclassified 'LINE:Error'.
%
%   LINE_ERROR(ID, CALLER, MSG, ...) throws the same message under ID, an
%   identifier of the cross-codebase error vocabulary 'LINE:<category>:<kind>'
%   with category one of unsupported, numerical, input, external, internal
%   (see _kb/17-error-vocabulary.md), e.g.
%       line_error('LINE:unsupported:Cache', mfilename, 'msg')
%   A malformed ID is itself thrown as 'LINE:internal:BadErrorId'. Java, Python
%   and C++ carry the same identifiers, so callers match on ME.identifier (or
%   line_error_is) rather than on the message text.
%
%   The exception carries NO MATLAB stack, so the console shows the message
%   alone rather than the chain of internal frames that led to it. Every
%   line_error is a diagnostic LINE wrote on purpose and its message already
%   names the throwing function and line, so the frames in between
%   (runAnalyzerChecks -> runAnalyzer -> getAvg -> getAvgTable -> aT ...) are
%   noise to a user who only asked a solver for a result. Genuine MATLAB
%   faults (index out of range, undefined function) are untouched and still
%   report in full.
%
%   Set the verbosity to VerboseLevel.DEBUG to get the stack back, e.g.
%   SolverNC(model,'verbose',VerboseLevel.DEBUG) or
%   GlobalConstants.setVerbose(VerboseLevel.DEBUG). `dbstop if error` stops at
%   the throw site either way, since this is still error().

%   Copyright (c) 2012-2026, Imperial College London
%   All rights reserved.

errId = 'LINE:Error';
if strncmp(caller, 'LINE:', 5)
    errId = validateId(char(caller));
    source = msg;
    if isempty(varargin)
        message = '';
    elseif numel(varargin) == 1
        message = varargin{1};
    else
        message = sprintf(varargin{1}, varargin{2:end});
    end
else
    source = caller;
    if isempty(varargin)
        message = msg;
    else
        message = sprintf(msg, varargin{:});
    end
end

if coder.target('MATLAB')
    message = strrep(message, '\n', '');  % Strip out literal '\n' if present
    stack = dbstack;
    if numel(stack) >= 2
        lineNum = stack(2).line;
    else
        lineNum = 1;
    end
    errStr = sprintf('[%s.m @ line %d] %s', source, lineNum, message);

    % Defensive: line_error must be able to fire before lineStart has put
    % GlobalConstants on the path or initialized the globals it reads.
    showStack = false;
    try
        verbose = GlobalConstants.getVerbose();
        showStack = ~isempty(verbose) && isscalar(verbose) && verbose >= VerboseLevel.DEBUG;
    catch
    end

    % '%s' rather than errStr as the template: the message is already
    % formatted, and a Windows path in it ("C:\Users\...") would otherwise
    % be read as escape sequences and mangled or rejected.
    if showStack
        error(errId, '%s', errStr);
    else
        % error() takes the struct's stack verbatim instead of capturing the
        % current one. It must be m-by-1, so a 0-by-0 empty is rejected.
        err.message = errStr;
        err.identifier = errId;
        err.stack = reshape(struct('file',{},'name',{},'line',{}), 0, 1);
        error(err);
    end
else
    error(errId, '%s: %s', source, message);
end
end

function id = validateId(value)
% Use the same identifier grammar in MATLAB and generated MEX code.
if strcmp(value, 'LINE:Error')
    id = 'LINE:Error';
    return
end
prefixes = {'LINE:unsupported:', 'LINE:numerical:', 'LINE:input:', 'LINE:external:', 'LINE:internal:'};
id = 'LINE:internal:BadErrorId';
for k = 1:numel(prefixes)
    n = numel(prefixes{k});
    if strncmp(value, prefixes{k}, n) && numel(value) > n
        kind = char(value);
        kind = kind(n+1:end);
        letters = (kind >= 'A' & kind <= 'Z') | (kind >= 'a' & kind <= 'z');
        if letters(1) && all(letters | (kind >= '0' & kind <= '9') | kind == '_')
            id = char(value);
        end
        return
    end
end
end
