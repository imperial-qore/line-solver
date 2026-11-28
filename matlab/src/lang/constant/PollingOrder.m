classdef (Sealed) PollingOrder
    % Enumeration of polling visit-ordering rules
    %
    % CYCLIC     the server visits the buffers in a fixed order: the cyclic
    %            order 1..R, or the polling table set by Queue.setPollingTable.
    % SKIPEMPTY  load dependent: at the end of a visit the server goes to the
    %            next non-empty buffer in cyclic order, the buffer just left
    %            being examined last (Haverkort section 16.2.4).
    % LQF        load dependent: longest queue first, ties broken in cyclic
    %            order after the buffer just left.
    % THRESHOLD  load dependent: the threshold priority policy of Lee and
    %            Sengupta (Haverkort section 16.2.4). The priority class is
    %            served whenever its buffer holds more than L jobs; otherwise
    %            the server proceeds as under SKIPEMPTY.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        CYCLIC = 0;
        SKIPEMPTY = 1;
        LQF = 2;
        THRESHOLD = 3;
    end

    methods (Static)
        function text = toText(type)
            % TEXT = TOTEXT(TYPE)
            switch type
                case PollingOrder.CYCLIC
                    text = 'Cyclic';
                case PollingOrder.SKIPEMPTY
                    text = 'SkipEmpty';
                case PollingOrder.LQF
                    text = 'LongestQueueFirst';
                case PollingOrder.THRESHOLD
                    text = 'Threshold';
            end
        end

        function id = toId(type)
            % ID = TOID(TYPE)
            id = type;
        end

        function name = toName(type)
            % NAME = TONAME(TYPE) - Canonical name used on the JSON wire.
            switch PollingOrder.toId(type)
                case PollingOrder.CYCLIC
                    name = 'CYCLIC';
                case PollingOrder.SKIPEMPTY
                    name = 'SKIPEMPTY';
                case PollingOrder.LQF
                    name = 'LQF';
                case PollingOrder.THRESHOLD
                    name = 'THRESHOLD';
                otherwise
                    line_error(mfilename, sprintf('Unable to return a PollingOrder name for value: %d.\n', PollingOrder.toId(type)));
            end
        end

        function id = fromName(name)
            % ID = FROMNAME(NAME) - Inverse of toName.
            switch upper(name)
                case 'CYCLIC'
                    id = PollingOrder.CYCLIC;
                case 'SKIPEMPTY'
                    id = PollingOrder.SKIPEMPTY;
                case 'LQF'
                    id = PollingOrder.LQF;
                case 'THRESHOLD'
                    id = PollingOrder.THRESHOLD;
                otherwise
                    line_error(mfilename, sprintf('Unable to return a PollingOrder for name: %s.\n', name));
            end
        end
    end
end
