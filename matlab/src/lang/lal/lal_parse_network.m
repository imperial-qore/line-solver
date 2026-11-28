function spec = lal_parse_network(text)
% SPEC = LAL_PARSE_NETWORK(TEXT) parse the declarative queueing-network subset of LAL
%
% MATLAB port of line_solver.lal.network.parse_network. Each line is one
% declaration; names are identifiers and strings can be quoted (see
% lal_shlex). The first declaration must be 'network NAME'. SPEC has fields
% name and declarations (struct array with fields line and words), and is
% turned into a Network by lal_build_network. No code is evaluated.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
rows = lal_decl_rows(text);
if isempty(rows) || numel(rows(1).words) ~= 2 || ~strcmp(rows(1).words{1}, 'network')
    error('LINE:input:Model', 'Expected network NAME as first declaration');
end
spec = struct('name', rows(1).words{2}, 'declarations', rows(2:end));
end
