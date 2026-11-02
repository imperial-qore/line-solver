function tf = line_error_is(ME, category, kind)
%LINE_ERROR_IS True when ME carries an id of the given error-vocabulary category.
%
%   TF = LINE_ERROR_IS(ME, CATEGORY) is true when ME.identifier is
%   'LINE:<CATEGORY>:<kind>' for any kind. CATEGORY is one of 'unsupported',
%   'numerical', 'input', 'external', 'internal'.
%
%   TF = LINE_ERROR_IS(ME, CATEGORY, KIND) also requires the kind, e.g.
%   line_error_is(ME, 'unsupported', 'Cache').
%
%   The legacy id 'LINE:Error' belongs to no category. See
%   _kb/17-error-vocabulary.md; Java twin LineException.getErrorId().is(),
%   Python twin is_error_category().

%   Copyright (c) 2012-2026, Imperial College London
%   All rights reserved.

if nargin < 3
    tf = strncmp(ME.identifier, ['LINE:' category ':'], numel(category) + 6);
else
    tf = strcmp(ME.identifier, ['LINE:' category ':' kind]);
end
end
