classdef RepresentationDghsScheme < mdemat.application.plasma.DghsScheme
    methods
        function obj=RepresentationDghsScheme(varargin),obj@mdemat.application.plasma.DghsScheme(varargin{:});obj.completeConstruction('RepresentationDghsScheme');end
    end
    methods (Access=protected)
        function filter=createFilter(obj)
            filter=RepresentationTcFilter(beta=obj.Config.dealiasingBeta,gamma=obj.Config.dealiasingGamma, ...
                cutoff=obj.Config.dealiasingCutoff,timeScale=1);
        end
    end
end
