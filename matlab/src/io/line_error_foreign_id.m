function id = line_error_foreign_id(ME)
%LINE_ERROR_FOREIGN_ID Error-vocabulary id carried by a foreign LINE failure, or ''.
%
%   ID = LINE_ERROR_FOREIGN_ID(ME) reads the id a Java, Python or C++ LINE
%   failure carried across a bridge (_kb/17-error-vocabulary.md, "Crossing a
%   codebase boundary"):
%     - Java: ME.ExceptionObject, or a Throwable on its cause chain, is a
%       jline.io.LineException, whose getIdentifier() is the id;
%     - Python: the raised exception (ME.ExceptionObject, the value of the
%       (type, value, traceback) tuple) has an 'identifier' attribute;
%     - C++ and any text channel: the message holds '[<id>]', the form line-cli
%       prints after its prefix.
%   ID is '' when ME carries none, when ME already carries a LINE id of its own
%   (nothing to translate), or when the foreign id is the unclassified
%   'LINE:Error'.
%
%   See also LINE_ERROR_RETHROW_FOREIGN, LINE_ERROR_IS.

%   Copyright (c) 2012-2026, Imperial College London
%   All rights reserved.

id = '';
if strncmp(ME.identifier, 'LINE:', 5)
    return
end
if isa(ME, 'matlab.exception.JavaException')
    t = ME.ExceptionObject;
    while ~isempty(t)
        if isa(t, 'jline.io.LineException') && ismethod(t, 'getIdentifier')
            id = char(t.getIdentifier());
            break
        end
        t = t.getCause();
    end
elseif isa(ME, 'matlab.exception.PyException')
    eo = ME.ExceptionObject;
    if isa(eo, 'py.tuple') && double(py.len(eo)) >= 2
        eo = eo{2};
    end
    if startsWith(class(eo), 'py.')
        if py.hasattr(eo, 'identifier')
            id = char(py.str(eo.identifier));
        end
    end
end
if isempty(id)
    tok = regexp(ME.message, '\[(LINE:[a-z]+:[A-Za-z][A-Za-z0-9_]*|LINE:Error)\]', 'tokens', 'once');
    if ~isempty(tok)
        id = tok{1};
    end
end
if strcmp(id, 'LINE:Error') ...
        || isempty(regexp(id, '^LINE:(unsupported|numerical|input|external|internal):[A-Za-z][A-Za-z0-9_]*$', 'once'))
    id = '';
end
end
