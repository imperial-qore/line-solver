function rec = lal_agent_record(name, states, initial, transitions, initialDistribution, ...
    unbounded, unboundedInitial, queueInfo, embedded, discrete, vars)
% REC = LAL_AGENT_RECORD(NAME, STATES, INITIAL, TRANSITIONS, INITIALDISTRIBUTION,
%                        UNBOUNDED, UNBOUNDEDINITIAL, QUEUEINFO, EMBEDDED, DISCRETE, VARS)
%
% The immutable agent record read by the LAL compiler and solvers (MATLAB
% twin of line_solver.lal.core.Agent). Every record is built here so that
% struct arrays of records always share the same field order. Fields:
%   name, states (1xn cellstr), initial (char), transitions (see
%   lal_empty_transitions), initial_distribution ([] or 1xn),
%   unbounded_queue, unbounded_initial, queue_info ([] or struct),
%   embedded ([] or an EmbeddedNetwork / EmbeddedEnvironment handle, whose
%   states are global state indices), discrete (a discrete-time agent, an
%   embedded MarkovChain) and vars ([] for named states, or a struct with
%   fields names (1xv cellstr) and values (n x v cell, one row per state)
%   for a typed-variable agent).
if nargin < 5, initialDistribution = []; end
if nargin < 6 || isempty(unbounded), unbounded = false; end
if nargin < 7, unboundedInitial = []; end
if nargin < 8, queueInfo = []; end
if nargin < 9, embedded = []; end
if nargin < 10 || isempty(discrete), discrete = false; end
if nargin < 11, vars = []; end
rec = struct('name', name, 'states', {states}, 'initial', initial, 'transitions', transitions, ...
    'initial_distribution', initialDistribution, 'unbounded_queue', logical(unbounded), ...
    'unbounded_initial', unboundedInitial, 'queue_info', queueInfo, 'embedded', embedded, ...
    'discrete', logical(discrete), 'vars', vars);
end
