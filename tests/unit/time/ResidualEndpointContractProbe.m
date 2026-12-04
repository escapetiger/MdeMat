classdef ResidualEndpointContractProbe < mdemat.common.dae.BeIntegrator
    properties (SetAccess=private)
        Mode
    end
    methods
        function obj=ResidualEndpointContractProbe(mode)
            obj@mdemat.common.dae.BeIntegrator();obj.Mode=mode;
        end
    end
    methods (Access=protected)
        function [candidate,work,info]=step(obj,varargin)
            [candidate,work,info]=step@mdemat.common.dae.DirkIntegrator(obj,varargin{:});
            switch obj.Mode
                case "shape",candidate=candidate(:).';
                case "report",info=rmfield(info,'InnerReport');
                case "inner",info.InnerReport=[];
                case "numericAccepted",info.Accepted=1;
                case "nonfinite",candidate(1)=NaN;
                case "reject",info.Accepted=false;
                case "history",work.Times(1)=work.Times(1)-1;
                case "precision",candidate=single(candidate);
            end
        end
        function value=algorithmParameters(obj),value=struct('Mode',obj.Mode);end
    end
end
