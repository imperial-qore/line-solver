function myLN = parseSRVN(filename, verbose)
% MYLN = PARSESRVN(FILENAME, VERBOSE) read an SRVN text file into a LayeredNetwork.
%
% @brief Parses an SRVN document (the LQNS .in / .lqn text grammar) into a LayeredNetwork.
% @details The document is translated to the LQN XML interchange by srvn2lqnx and read by
% parseXML, so the model equals the one parseXML builds from lqn2xml's conversion of the same
% file. The model is named after the file's base name, without its extension.
% @param filename Path of the SRVN file (.in, or a .lqn / .xml that does not open with '<').
% @param verbose Passed to parseXML (default false).
% @return myLN The LayeredNetwork.
%
% See also srvn2lqnx, srvn_is_file, LayeredNetwork.parseXML

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2
    verbose = false;
end
filename = char(filename);
if exist(filename, 'file') ~= 2
    line_error('LINE:input:File', mfilename, sprintf('File cannot be found: %s', filename));
end
src = fileread(filename, 'Encoding', 'UTF-8');
[~, name] = fileparts(filename);
try
    xml = srvn2lqnx(src, name);
catch ME
    if strcmp(ME.identifier, 'LINE:input:Format') || strcmp(ME.identifier, 'LINE:unsupported:Format')
        msg = ME.message;
        k = strfind(msg, 'SRVN');
        if ~isempty(k)
            msg = [msg(1:k(1) + 3), ' ', filename, msg(k(1) + 4:end)];
        end
        err.message = msg;
        err.identifier = ME.identifier;
        err.stack = reshape(struct('file', {}, 'name', {}, 'line', {}), 0, 1);
        error(err);
    end
    rethrow(ME);
end
tmp = [tempname, '.lqnx'];
fid = fopen(tmp, 'w', 'n', 'UTF-8');
if fid < 0
    line_error('LINE:external:FileSystem', mfilename, 'Cannot open a temporary file for the translated model.');
end
fwrite(fid, xml, 'char');
fclose(fid);
cleanup = onCleanup(@() delete(tmp)); %#ok<NASGU>
myLN = LayeredNetwork.parseXML(tmp, verbose);
end
