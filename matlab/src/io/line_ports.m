function P = line_ports()
% P = LINE_PORTS()
%
% Host ports of the LINE service containers. Every imperialqore/*-rest image
% listens on 8080 INSIDE its container; that is the image contract and does
% not change. What is allocated here is the HOST port each service is
% published on by default, so that two LINE services can run side by side.
% Mirrors line_solver.api.io.ports (Python), jline.io.LinePorts (JAR) and
% line/io/line_ports.h (C++); the four tables must agree.
%
% The block 29200-29229 is unassigned in the IANA registry, needs no root to
% bind, and sits BELOW 32768, the floor of the Linux ephemeral range: RFC 6335
% points unregistered services at 49152-65535, but that is where operating
% systems draw outbound source ports from, so a fixed listener there can lose
% its bind to an outgoing connection, intermittently and only under load.
%
% Offsets are permanent: one is retired, never reused for another tool.
% Offset 0 is kept free for an aggregating gateway; offsets 5-15 are reserved
% for the wrapper packages that ship outside this tree.
%
% Fields:
%   block      [first last] host port of the reserved block
%   container  port every image listens on inside its container (8080)
%   legacy     host port every service used before the allocation (8080),
%              consulted only as a fallback verified through /api/v1/info
%   jmt, lqns, ldes, sage   allocated host ports (offsets 1-4)
%   lqns_url   default options.config.remote_url of SolverLQNS
%
% See also LINE_LQNS_URL, SAGE.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

P = struct();
P.block = [29200, 29229];
P.container = 8080;
P.legacy = 8080;
P.jmt = P.block(1) + 1;
P.lqns = P.block(1) + 2;
P.ldes = P.block(1) + 3;
P.sage = P.block(1) + 4;
P.lqns_url = sprintf('http://localhost:%d', P.lqns);
end
