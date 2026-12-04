classdef AlgebraNewtonProbe < mdemat.common.optimize.NewtonSolver
    properties
        FailNotification=false
        InvalidDirection=false
    end
    properties (SetAccess=private)
        Trials=0
        Notifications=0
    end
    methods
        function obj=AlgebraNewtonProbe(varargin),obj@mdemat.common.optimize.NewtonSolver(varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj),candidate=AlgebraNewtonProbe(obj.Options);end
        function [step,report]=computeDirection(obj,varargin)
            [step,report]=computeDirection@mdemat.common.optimize.NewtonSolver(obj,varargin{:});
            if obj.InvalidDirection,step=[step;step];end
        end
        function [x,F,accepted,reason,count]=searchTrial(obj,evaluate,old,F,step,options,logR,slope)
            obj.Trials=obj.Trials+1;options.damping=.5;
            [x,F,accepted,reason,count]=searchTrial@mdemat.common.optimize.NewtonSolver(obj,evaluate,old,F,step,options,logR,slope);
        end
        function afterAccepted(obj,x,~,~)
            obj.Notifications=obj.Notifications+1;
            assert(isequal(obj.Solution,x),'mdemat:test:PrematureNotification','Accepted notification preceded numerical commit.');
            if obj.FailNotification,error('mdemat:test:AfterAccepted','Deliberate accepted notification failure.');end
        end
    end
end
