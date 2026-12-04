classdef RepresentationApDghsScheme < mdemat.application.plasma.ApDghsScheme
    methods
        function obj=RepresentationApDghsScheme(varargin),obj@mdemat.application.plasma.ApDghsScheme(varargin{:});obj.completeConstruction('RepresentationApDghsScheme');end
    end
    methods (Access=protected)
        function filter=createFilter(obj)
            filter=RepresentationTcFilter(beta=obj.Config.dealiasingBeta,gamma=obj.Config.dealiasingGamma, ...
                cutoff=obj.Config.dealiasingCutoff,timeScale=obj.Config.epsilon);
        end
    end
end
