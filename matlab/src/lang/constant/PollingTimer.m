classdef (Sealed) PollingTimer
    % Enumeration of polling visit-time limits
    %
    % NONE    visits are bounded only by the polling discipline.
    % LOCAL   a holding timer per buffer (Haverkort sections 9.6 and 16.2.2):
    %         at each polling instant of buffer i a fresh timer T_i starts, and
    %         the visit ends when the discipline ends it or the timer expires,
    %         whichever comes first.
    % GLOBAL  timed token (Tangemann's global time limit, Haverkort section
    %         9.6; FDDI-like, section 9.5.2): every buffer i keeps a token
    %         rotation timer TRT_i, restarted from a fresh target rotation time
    %         T_i at each polling instant of i. At that instant the visit may
    %         last only the time TRT_i still has to run, so the budget of a
    %         visit is T_i minus the length of the preceding cycle, and a late
    %         token (TRT_i expired) is passed on at once.
    %
    % On expiry during a service the job in service is either allowed to
    % complete (non-preemptive, the token-ring THT case) or returned to the head
    % of its buffer (preemptive), see Queue.setPollingTimer.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        NONE = 0;
        LOCAL = 1;
        GLOBAL = 2;
    end

    methods (Static)
        function text = toText(type)
            % TEXT = TOTEXT(TYPE)
            switch type
                case PollingTimer.NONE
                    text = 'None';
                case PollingTimer.LOCAL
                    text = 'Local';
                case PollingTimer.GLOBAL
                    text = 'Global';
            end
        end

        function id = toId(type)
            % ID = TOID(TYPE)
            id = type;
        end

        function name = toName(type)
            % NAME = TONAME(TYPE) - Canonical name used on the JSON wire.
            switch PollingTimer.toId(type)
                case PollingTimer.NONE
                    name = 'NONE';
                case PollingTimer.LOCAL
                    name = 'LOCAL';
                case PollingTimer.GLOBAL
                    name = 'GLOBAL';
                otherwise
                    line_error(mfilename, sprintf('Unable to return a PollingTimer name for value: %d.\n', PollingTimer.toId(type)));
            end
        end

        function id = fromName(name)
            % ID = FROMNAME(NAME) - Inverse of toName.
            switch upper(name)
                case 'NONE'
                    id = PollingTimer.NONE;
                case 'LOCAL'
                    id = PollingTimer.LOCAL;
                case 'GLOBAL'
                    id = PollingTimer.GLOBAL;
                otherwise
                    line_error(mfilename, sprintf('Unable to return a PollingTimer for name: %s.\n', name));
            end
        end
    end
end
