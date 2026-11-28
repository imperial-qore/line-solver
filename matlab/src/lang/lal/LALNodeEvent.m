classdef LALNodeEvent
    % LALNODEEVENT Key of a node action of an embedded LINE model
    %
    % MATLAB twin of line_solver.lal.embed.NodeEvent: the triple a LINE
    % synchronization record carries, (node, EventType, class | mode), plus
    % the embedding prefix MODEL ('' when none was given). INDEX is a class
    % name, a Petri-net mode name, or '' for an event with no class (an open
    % class index matches every class, see MATCHES). Keys are rendered for
    % the action tables as 'Node.EVENT[index]', prefixed by 'model.' when the
    % model was embedded with a prefix.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (SetAccess = private)
        model = ''   % embedding prefix
        node = ''    % node name
        event        % EventType id (numeric)
        index = ''   % class or mode name, '' for none
    end

    methods
        function self = LALNodeEvent(model, node, event, index)
            % SELF = LALNODEEVENT(MODEL, NODE, EVENT, INDEX)
            if nargin < 4 || isempty(index), index = ''; end
            if isempty(model), model = ''; end
            self.model = char(model);
            self.node = char(node);
            self.event = double(event);
            self.index = char(index);
        end

        function s = label(self)
            % S = LABEL() table label 'model.Node.EVENT[index]'
            prefix = '';
            if ~isempty(self.model)
                prefix = [self.model '.'];
            end
            suffix = '';
            if ~isempty(self.index)
                suffix = ['[' self.index ']'];
            end
            s = [prefix self.node '.' EventType.toText(self.event) suffix];
        end

        function tf = matches(self, pattern)
            % TF = MATCHES(PATTERN) true when this key is PATTERN, or PATTERN
            % leaves the class/mode index open
            tf = strcmp(self.model, pattern.model) && strcmp(self.node, pattern.node) && ...
                self.event == pattern.event && (isempty(pattern.index) || strcmp(self.index, pattern.index));
        end

        function s = char(self)
            s = self.label();
        end
    end
end
