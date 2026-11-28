function name = lal_mam_level_name(options)
% NAME = LAL_MAM_LEVEL_NAME(OPTIONS) options.lal_level_agent as a char
% vector, or [] when no level agent is selected.
if isempty(options.lal_level_agent)
    name = [];
else
    name = char(options.lal_level_agent);
end
end
