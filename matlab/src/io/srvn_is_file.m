function tf = srvn_is_file(filename)
% TF = SRVN_IS_FILE(FILENAME) true when FILENAME holds SRVN text rather than LQN XML.
%
% @brief Sniffs an LQN file: SRVN text (the LQNS .in / .lqn grammar) or LQN XML.
% @details The file is SRVN when its first non-blank character is not '<', the rule the
% Python (line_solver.io.srvn_io.is_srvn_file), JAR and C++ loaders apply, so a .lqn or .xml
% file in either interchange loads the same way everywhere.
% @param filename Path of an existing file.
% @return tf True for SRVN text, false for XML.
%
% See also srvn2lqnx, LayeredNetwork.parseSRVN

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

fid = fopen(char(filename), 'r', 'n', 'UTF-8');
if fid < 0
    line_error('LINE:input:File', mfilename, sprintf('File cannot be found: %s', char(filename)));
end
head = fread(fid, [1, 4096], '*char');
fclose(fid);
k = find(~isspace(head), 1);
tf = isempty(k) || head(k) ~= '<';
end
