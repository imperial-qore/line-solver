function writeSRVN(self, filename, useAbstractNames)
% WRITESRVN(SELF, FILENAME, USEABSTRACTNAMES) write the model as SRVN text (the LQNS .in grammar).
%
% @brief Writes the LayeredNetwork as an SRVN document.
% @details The model goes through writeXML to a temporary .lqnx, which lqnx2srvn translates, so the
% mapping onto the LQN schema stays in writeXML. Content SRVN cannot express (LQX, SPEX parameters,
% the LINE dialect elements, names that are not LQNS identifiers) is refused with
% LINE:unsupported:Format; USEABSTRACTNAMES (default false) replaces the names with E1, T1, ...
% as in writeXML, which makes every name an LQNS identifier.
% @param filename Path of the SRVN file to write (LF line endings, UTF-8).
% @param useAbstractNames When true, abstract node names are written.
%
% See also lqnx2srvn, srvn2lqnx, LayeredNetwork.parseSRVN, LayeredNetwork.writeXML

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3
    useAbstractNames = false;
end
tmp = [tempname, '.lqnx'];
cleanup = onCleanup(@() deleteIfExists(tmp)); %#ok<NASGU>
self.writeXML(tmp, useAbstractNames);
text = lqnx2srvn(fileread(tmp, 'Encoding', 'UTF-8'), self.getName());
fid = fopen(char(filename), 'w', 'n', 'UTF-8');
if fid < 0
    line_error('LINE:external:FileSystem', mfilename, sprintf('Cannot open %s for writing.', char(filename)));
end
fwrite(fid, text, 'char');
fclose(fid);
end

function deleteIfExists(f)
if exist(f, 'file') == 2
    delete(f);
end
end
