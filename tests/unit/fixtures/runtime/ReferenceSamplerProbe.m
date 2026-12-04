classdef ReferenceSamplerProbe < handle
    % Count actual execution captures without sharing a test cleanup scope.
    properties (SetAccess=private)
        Calls = 0
        ClockCalls = 0
    end
    methods
        function value=clock(obj)
            obj.ClockCalls=obj.ClockCalls+1;value=.2;
        end
        function value=sample(obj,request)
            obj.Calls=obj.Calls+1;
            if isfield(request.Samples,'Coordinates'),x=request.Samples.Coordinates(1,:);
            else,x=request.Samples.Axes{1};end
            value=1+x+request.Time;
        end
    end
end
