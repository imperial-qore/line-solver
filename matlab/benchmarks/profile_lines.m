function profile_lines(matFile, outFile, topN, linesPer)
% Dump the hottest lines of the hottest functions from a saved profile.
if nargin < 3, topN = 40; end
if nargin < 4, linesPer = 25; end
S = load(matFile, 'stats');
ft = S.stats.FunctionTable;
self = zeros(numel(ft),1);
for i = 1:numel(ft)
    ch = ft(i).Children;
    if isempty(ch), ct = 0; else, ct = sum([ch.TotalTime]); end
    self(i) = ft(i).TotalTime - ct;
end
[~, ord] = sort(self, 'descend');
fid = fopen(outFile, 'w');
for k = 1:min(topN, numel(ord))
    f = ft(ord(k));
    fprintf(fid, '\n### %s  self=%.1f total=%.1f calls=%d  %s\n', f.FunctionName, self(ord(k)), f.TotalTime, f.NumCalls, f.FileName);
    par = f.Parents;
    if ~isempty(par)
        [~, po] = sort([par.NumCalls], 'descend');
        for p = po(1:min(4,numel(po)))
            fprintf(fid, '  parent %s calls=%d\n', ft(par(p).Index).FunctionName, par(p).NumCalls);
        end
    end
    ch = f.Children;
    if ~isempty(ch)
        [~, co] = sort([ch.TotalTime], 'descend');
        for c = co(1:min(8,numel(co)))
            fprintf(fid, '  child %s total=%.1f calls=%d\n', ft(ch(c).Index).FunctionName, ch(c).TotalTime, ch(c).NumCalls);
        end
    end
    el = f.ExecutedLines;
    if isempty(el), continue; end
    [~, lo] = sort(el(:,3), 'descend');
    src = {};
    if exist(f.FileName, 'file')
        src = regexp(fileread(f.FileName), '\n', 'split');
    end
    for l = lo(1:min(linesPer, numel(lo)))'
        txt = '';
        if el(l,1) <= numel(src), txt = strtrim(src{el(l,1)}); end
        fprintf(fid, '  L%-5d %9.2fs %11d  %s\n', el(l,1), el(l,3), el(l,2), txt(1:min(end,110)));
    end
end
fclose(fid);
end
