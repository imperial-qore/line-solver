function [mode, slotLength] = line_slotted_request(options)
% [MODE, SLOTLENGTH] = LINE_SLOTTED_REQUEST(OPTIONS)
%
% Resolve the caller's time-scale request from OPTIONS.CONFIG. This is the one
% reading of the discrete-time switch shared by SolverNC, SolverMAM and
% SolverLDES, so the same options mean the same thing to all three.
%
%   MODE is 'discrete' when config.slotted is true or config.timescale is
%   'discrete', 'continuous' when config.timescale is 'continuous', and 'auto'
%   otherwise. Asking for slotted=true together with timescale='continuous' is
%   an error. What 'auto' means is the solver's business: MAM infers the time
%   scale from the laws (SN_IS_DISCRETE_TIME), NC and LDES read it as
%   continuous.
%
%   SLOTLENGTH is config.slotlength (default 1), the lattice unit d in model
%   time units. Every interarrival and service sample must be a positive
%   multiple of d; a law keeps its meaning whatever d is.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

timescale = 'auto';
slotted = false;
slotLength = 1;
if isstruct(options) && isfield(options, 'config') && isstruct(options.config)
    cfg = options.config;
    if isfield(cfg, 'timescale') && ~isempty(cfg.timescale)
        timescale = lower(char(cfg.timescale));
    end
    if isfield(cfg, 'slotted') && ~isempty(cfg.slotted)
        slotted = logical(cfg.slotted);
    end
    if isfield(cfg, 'slotlength') && ~isempty(cfg.slotlength)
        slotLength = cfg.slotlength;
    end
end

if ~any(strcmp(timescale, {'auto','discrete','continuous'}))
    line_error('LINE:input:Option', mfilename, 'options.config.timescale must be ''auto'', ''discrete'' or ''continuous''.');
end
if ~isnumeric(slotLength) || ~isscalar(slotLength) || ~isreal(slotLength) || ~isfinite(slotLength) || slotLength <= 0
    line_error('LINE:input:Option', mfilename, 'options.config.slotlength must be a positive finite scalar.');
end

if slotted && strcmp(timescale, 'continuous')
    line_error('LINE:input:Option', mfilename, ['options.config.slotted=true asks for a discrete time scale but ' ...
        'options.config.timescale=''continuous'' asks for a continuous one.']);
end
if slotted
    mode = 'discrete';
else
    mode = timescale;
end
end
