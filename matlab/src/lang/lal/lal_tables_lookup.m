function value = lal_tables_lookup(composition, table, varargin)
% VALUE = LAL_TABLES_LOOKUP(COMPOSITION, TABLE, ACTION...) throughput of one LAL action
%
% MATLAB port of line_solver.lal.tables.act_value, behind getAvgAct on
% SolverCTMC, SolverSSA, SolverAG and SolverMAM. TABLE is the solver's
% action table (Action, Throughput). The action is named as in
% lal_resolve_labels: a label (a trailing '[*]' sums the family), an agent
% action, a node action, or NODE, EVENT[, CLASS], optionally followed by
% 'mode', M for a Petri-net mode. An open class or '[*]' sums every row
% LABEL[...]. An unknown action raises LINE:input:Argument.
args = varargin;
mode = [];
if numel(args) >= 4 && (ischar(args{end-1}) || isstring(args{end-1})) && strcmpi(char(args{end-1}), 'mode')
    mode = args{end};
    args = args(1:end-2);
end
[label, family] = lal_resolve_labels(composition, args, mode);
rows = cellstr(string(table.Action));
if family
    mask = strcmp(rows, label) | strncmp(rows, [label '['], numel(label) + 1);
else
    mask = strcmp(rows, label);
end
if ~any(mask)
    error('LINE:input:Argument', 'no action ''%s'' in this composition; see getActTable().', label);
end
value = sum(table.Throughput(mask));
end
