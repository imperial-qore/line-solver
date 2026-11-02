classdef WFNResource < handle
    % WFNResource - A shared resource in a Workflow Net.
    %
    % WFNResource represents a shared resource that can be assigned to
    % transitions. When a transition requires a resource, it can only fire
    % if the resource has available servers.
    %
    % Properties:
    %   name         - Resource name
    %   servers      - Number of servers
    %   scheduling   - Scheduling strategy
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        name;
        servers = 1;
        scheduling = SchedStrategy.FCFS;
    end

    methods
        function self = WFNResource(name, servers, scheduling)
            % WFNResource Create a new WFNResource
            %
            % SELF = WFNResource(NAME, SERVERS, SCHEDULING)

            if nargin < 1
                line_error('LINE:input:Argument', mfilename, ...
                    'Name is required.');
            end

            self.name = name;

            if nargin >= 2
                if servers < 1
                    line_error('LINE:input:Argument', mfilename, ...
                        'Number of servers must be at least 1.');
                end
                self.servers = servers;
            end

            if nargin >= 3
                self.scheduling = scheduling;
            end
        end

        function setName(self, name)
            % SETNAME Set the resource name
            %
            % SETNAME(SELF, NAME)

            self.name = name;
        end

        function setServers(self, servers)
            % SETSERVERS Set the number of servers
            %
            % SETSERVERS(SELF, SERVERS)

            if servers < 1
                line_error('LINE:input:Argument', mfilename, ...
                    'Number of servers must be at least 1.');
            end
            self.servers = servers;
        end

        function setScheduling(self, scheduling)
            % SETSCHEDULING Set the scheduling strategy
            %
            % SETSCHEDULING(SELF, SCHEDULING)

            self.scheduling = scheduling;
        end
    end
end
