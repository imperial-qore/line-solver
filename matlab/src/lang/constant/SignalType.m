classdef (Sealed) SignalType
    % Enumeration of signal types for signal classes.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        NEGATIVE = 1;     % Negative customer signal (removes jobs)
        REPLY = 0;        % Reply signal (triggers unblocking)
        CATASTROPHE = 2;  % Catastrophe signal (removes ALL jobs)
        TRIGGER = 3;      % Triggered customer movement (moves one job to another station, Gelenbe 1993)
    end

    methods (Static)
        function text = toText(type)
            % TEXT = TOTEXT(TYPE)
            switch type
                case SignalType.NEGATIVE
                    text = 'negative';
                case SignalType.REPLY
                    text = 'reply';
                case SignalType.CATASTROPHE
                    text = 'catastrophe';
                case SignalType.TRIGGER
                    text = 'trigger';
                otherwise
                    line_error(mfilename, 'Unrecognized signal type.');
            end
        end

        function type = fromText(text)
            % TYPE = FROMTEXT(TEXT)
            if iscell(text)
                text = text{:};
            end
            switch lower(text)
                case 'negative'
                    type = SignalType.NEGATIVE;
                case 'reply'
                    type = SignalType.REPLY;
                case 'catastrophe'
                    type = SignalType.CATASTROPHE;
                case 'trigger'
                    type = SignalType.TRIGGER;
                otherwise
                    line_error(mfilename, 'Unrecognized signal type text.');
            end
        end
    end
end
