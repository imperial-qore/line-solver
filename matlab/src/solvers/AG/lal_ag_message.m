function msg = lal_ag_message(err)
% MSG = LAL_AG_MESSAGE(ERR) the text of an error without the
% '[file.m @ line N] ' location prefix that line_error adds
msg = regexprep(err.message, '^\[[^\]]*\.m @ line \d+\] ', '');
end
