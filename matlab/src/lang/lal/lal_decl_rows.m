function rows = lal_decl_rows(text)
% ROWS = LAL_DECL_ROWS(TEXT) non-empty declaration lines of TEXT
%
% ROWS is a struct array with fields line (1-based line number) and words
% (cellstr from lal_shlex). Shared by lal_parse_network, lal_build_layered
% and lal_build_environment.
if isstring(text), text = char(text); end
lines = regexp(text, '\r?\n', 'split');
rows = struct('line', {}, 'words', {});
for number = 1:numel(lines)
    try
        w = lal_shlex(lines{number});
    catch err
        error('LINE:input:Model', 'line %d: %s', number, err.message);
    end
    if ~isempty(w)
        rows(end+1) = struct('line', number, 'words', {w}); %#ok<AGROW>
    end
end
end
