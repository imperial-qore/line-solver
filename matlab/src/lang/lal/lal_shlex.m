function words = lal_shlex(line)
% WORDS = LAL_SHLEX(LINE) split one declaration line into words
%
% MATLAB port of Python shlex.split(line, comments=True) in POSIX mode, as
% used by the network, layered and environment declarations: whitespace
% separates words, '#' outside a word starts a comment, single quotes are
% literal, double quotes allow backslash escapes of '"' and '\', and a
% backslash outside quotes escapes the next character. An unclosed
% quotation raises LINE:input:Model.
words = {};
cur = '';
inWord = false;
k = 1;
n = numel(line);
while k <= n
    c = line(k);
    if isspace(c)
        if inWord, words{end+1} = cur; cur = ''; inWord = false; end %#ok<AGROW>
        k = k + 1;
    elseif c == '#' && ~inWord
        break
    elseif c == ''''
        close = find(line(k+1:end) == '''', 1);
        if isempty(close), error('LINE:input:Model', 'No closing quotation'); end
        cur = [cur line(k+1:k+close-1)]; inWord = true; %#ok<AGROW>
        k = k + close + 1;
    elseif c == '"'
        k = k + 1; inWord = true;
        closed = false;
        while k <= n
            d = line(k);
            if d == '"', closed = true; k = k + 1; break; end
            if d == '\' && k < n && any(line(k+1) == '"\$`')
                cur(end+1) = line(k+1); k = k + 2; %#ok<AGROW>
            else
                cur(end+1) = d; k = k + 1; %#ok<AGROW>
            end
        end
        if ~closed, error('LINE:input:Model', 'No closing quotation'); end
    elseif c == '\'
        if k == n, error('LINE:input:Model', 'No escaped character'); end
        cur(end+1) = line(k+1); inWord = true; k = k + 2; %#ok<AGROW>
    else
        cur(end+1) = c; inWord = true; k = k + 1; %#ok<AGROW>
    end
end
if inWord, words{end+1} = cur; end
end
