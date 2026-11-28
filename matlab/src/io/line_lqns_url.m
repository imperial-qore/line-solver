function url = line_lqns_url(configured)
% URL = LINE_LQNS_URL(CONFIGURED)
%
% URL the SolverLQNS remote path posts to, given options.config.remote_url.
% A URL other than the default (LINE_PORTS().lqns_url) is used exactly as
% given. The default is used when it answers /api/v1/health; otherwise an
% lqns-rest still published on the legacy host port 8080 is used, with a
% warning telling the user to republish it, but only after /api/v1/info there
% lists a tool named lqns: a line-sage-rest started by hand on 8080 answers
% /health just as well. When neither answers, the default is returned so the
% request fails naming the URL the service is expected at.
%
% Mirrors line_solver.api.io.ports.resolve_lqns_url (Python),
% jline.io.LinePorts.resolveLqnsUrl (JAR) and line::ports::resolve_lqns_url
% (C++).
%
% See also LINE_PORTS.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

P = line_ports();
url = regexprep(char(configured), '/+$', '');
if ~strcmp(url, P.lqns_url)
    url = char(configured);
    return
end
if isHealthy(url)
    return
end
legacy = sprintf('http://localhost:%d', P.legacy);
if isLqnsService(legacy)
    line_warning(mfilename, ['Found lqns-rest on the legacy port %d and using it. ' ...
        'The default is now %s; republish the service with ' ...
        '"docker run -d -p %d:%d <image>" or set options.config.remote_url. ' ...
        'The %d fallback will be removed.\n'], ...
        P.legacy, P.lqns_url, P.lqns, P.container, P.legacy);
    url = legacy;
end
end

function tf = isHealthy(base)
tf = false;
try
    webread([base, '/api/v1/health'], weboptions('Timeout', 2, 'ContentType', 'json'));
    tf = true;
catch
end
end

function tf = isLqnsService(base)
tf = false;
try
    info = webread([base, '/api/v1/info'], weboptions('Timeout', 2, 'ContentType', 'json'));
catch
    return
end
if ~isstruct(info) || ~isfield(info, 'tools')
    return
end
tools = info.tools;
if iscell(tools)
    names = cellfun(@(t) getName(t), tools, 'UniformOutput', false);
elseif isstruct(tools)
    names = arrayfun(@(t) getName(t), tools, 'UniformOutput', false);
else
    return
end
tf = any(strcmp(names, 'lqns'));
end

function n = getName(t)
n = '';
if isstruct(t) && isfield(t, 'name')
    n = char(t.name);
end
end
