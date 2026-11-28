function values = getActAvg(self, actions)
% VALUES = GETACTAVG(SELF, ACTIONS) throughputs of several LAL actions
%
% ACTIONS is a cell array; each element names one action as in getAvgAct,
% a cell {node, event[, class]} standing for several arguments. VALUES is a
% column vector in the order of ACTIONS.
if ~iscell(actions)
    actions = {actions};
end
values = zeros(numel(actions), 1);
for k = 1:numel(actions)
    a = actions{k};
    if iscell(a)
        values(k) = self.getAvgAct(a{:});
    else
        values(k) = self.getAvgAct(a);
    end
end
end
