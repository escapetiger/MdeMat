classdef ScaledMassFormProbe < mdemat.common.fem.MassForm
    properties (SetAccess=private)
        Scale
        LocalCalls = 0
    end
    properties
        Fail = false
    end
    methods
        function obj=ScaledMassFormProbe(space,scale,varargin)
            obj@mdemat.common.fem.MassForm(space,space,varargin{:});obj.Scale=scale;
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            obj.LocalCalls=obj.LocalCalls+1;
            if obj.Fail&&cellId==obj.Test.NMeshElements,error('mdemat:test:LocalFormFailure','Deliberate last-cell stage failure.');end
            A=obj.Scale*localMatrix@mdemat.common.fem.MassForm(obj,geometry,xi,w,cellId);
        end
        function parameters=formParameters(obj),parameters=struct('Scale',obj.Scale);end
    end
end
