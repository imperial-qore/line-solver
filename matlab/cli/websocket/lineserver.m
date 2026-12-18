classdef lineserver < WebSocketServer
    
    properties
    end
    
    methods
        function obj = lineserver(varargin)
            %Constructor
            obj@WebSocketServer(varargin{:});
        end
    end
    
    methods (Access = protected)
        
        function onOpen(obj,conn,message)
            fprintf('%s\n',message)
        end
        
        function onTextMessage(~, conn, message)
            guard = onCleanup(@() conn.close()); %#ok<NASGU>
            conn.send(lineWebSocketReply(message));
        end

        function onBinaryMessage(~, conn, bytearray)
            guard = onCleanup(@() conn.close()); %#ok<NASGU>
            conn.send(lineWebSocketReply(bytearray));
        end

        function onError(obj,conn,message)
            fprintf('%s\n',message)
        end
        
        function onClose(obj,conn,message)
            fprintf('%s\n',message)
            fprintf('Enter Q to stop the server at any time.\n')   
        end
    end
end

