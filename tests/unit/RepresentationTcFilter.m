classdef RepresentationTcFilter < mdemat.common.spm.TimeConsistentFilter
    properties (SetAccess=private)
        Calls=0
    end
    methods
        function obj=RepresentationTcFilter(varargin),obj@mdemat.common.spm.TimeConsistentFilter(varargin{:});end
    end
    methods (Access=protected)
        function value=logExponentScale(obj,logPower,dt)
            obj.Calls=obj.Calls+1;
            value=log(2)+logExponentScale@mdemat.common.spm.TimeConsistentFilter(obj,logPower,dt);
        end
    end
end
