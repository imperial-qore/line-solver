function keep = lal_selected(imm, pri)
% KEEP = LAL_SELECTED(IMM, PRI) maximal progress and immediate priorities
%
% MATLAB port of line_solver.lal.core.selected. IMM and PRI flag the
% immediate events among the enabled ones and give their priorities; KEEP
% is the logical mask of the events that may fire: every event when none is
% immediate, otherwise the immediate events of the highest priority.
imm = logical(imm(:));
if ~any(imm)
    keep = true(size(imm));
    return
end
top = max(pri(imm));
keep = imm & (pri(:) == top);
end
