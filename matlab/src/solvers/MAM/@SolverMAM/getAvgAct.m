function value = getAvgAct(self, varargin)
% VALUE = GETAVGACT(SELF, ACTION...) throughput of one LAL action of a composition
%
% Name the action by its label (as in getActTable; a trailing '[*]' sums an
% index family), by an agent action agent.action('x'), by a node action
% comp.action(node, EventType.X, jobclass), or by NODE, EVENT[, CLASS] for a
% node of an embedded LINE model, optionally followed by 'mode', M for a
% Petri-net mode. An open class sums the family over the classes.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getAvgAct requires a LAL composition.');
end
value = lal_tables_lookup(lal_mam_composition(self), self.getActTable(), varargin{:});
end
