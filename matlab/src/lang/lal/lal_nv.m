function opts = lal_nv(args, allowed, required)
% OPTS = LAL_NV(ARGS, ALLOWED, REQUIRED) parse LAL name-value arguments
%
% Keys are matched case-insensitively with underscores removed, so
% 'serviceRate', 'service_rate' and 'servicerate' are the same key. ALLOWED
% and REQUIRED list canonical keys (lower case, no underscores). A single
% struct argument is accepted in place of name-value pairs.
if isscalar(args) && isstruct(args{1})
    s = args{1}; f = fieldnames(s);
    args = reshape([f.'; struct2cell(s).'], 1, []);
end
if mod(numel(args), 2) ~= 0
    error('LINE:input:Argument', 'Arguments must be name-value pairs');
end
opts = struct();
for k = 1:2:numel(args)
    key = args{k};
    if isstring(key), key = char(key); end
    if ~ischar(key)
        error('LINE:input:Argument', 'Argument names must be text');
    end
    canon = lower(strrep(key, '_', ''));
    if ~any(strcmp(allowed, canon))
        error('LINE:input:Argument', 'Unknown argument ''%s''', key);
    end
    if isfield(opts, canon)
        error('LINE:input:Argument', 'Duplicate argument ''%s''', key);
    end
    opts.(canon) = args{k+1};
end
for k = 1:numel(required)
    if ~isfield(opts, required{k})
        error('LINE:input:Argument', 'Missing required argument ''%s''', required{k});
    end
end
end
