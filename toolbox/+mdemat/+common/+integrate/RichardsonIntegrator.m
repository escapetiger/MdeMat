classdef RichardsonIntegrator < mdemat.common.integrate.MultiLevelIntegrator
    %RICHARDSONINTEGRATOR Combine I(h)=I+sum_j c_j*h^p_j on halved boxes.
    % ErrorPowers are an explicit assumed asymptotic model, not an error
    % certificate. Stochastic MC or arbitrary data do not acquire this model
    % from this class. The default assumption is p_j=2*j.
    properties (SetAccess=private)
        ErrorPowers
    end
    methods
        function obj=RichardsonIntegrator(rule,options)
            arguments
                rule (1,1) mdemat.common.integrate.IntegrationRule
                options.nLevels (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}=2
                options.errorPowers (1,:) double {mustBeReal,mustBeFinite,mustBePositive}=[]
            end
            obj@mdemat.common.integrate.MultiLevelIntegrator(rule,nLevels=options.nLevels);
            powers=options.errorPowers;
            if isempty(powers),powers=2*(1:options.nLevels-1);end
            if numel(powers)~=options.nLevels-1||any(diff(powers)<=0)||any(powers>=log2(realmax))
                error('mdemat:quadrature:ErrorModel','Specify increasing finite powers, one per elimination level.');
            end
            obj.ErrorPowers=powers;
        end
    end
    methods (Access=protected)
        function parameters=configurationParameters(obj),parameters=struct('ErrorPowers',obj.ErrorPowers);end
        function yes=requiresAllLevels(~),yes=true;end
        function value=combineEstimates(obj,estimates)
            count=numel(estimates);
            if numel(obj.ErrorPowers)~=count-1
                error('mdemat:quadrature:ErrorModel','Level count differs from the configured asymptotic model.');
            end
            table=cell(count,count);table(:,1)=estimates(:);
            for column=2:count
                denominator=expm1(obj.ErrorPowers(column-1)*log(2));
                for row=column:count
                    current=table{row,column-1};previous=table{row-1,column-1};
                    table{row,column}=current+(current-previous)/denominator;
                end
            end
            value=table{count,count};
        end
        function value=createCopy(obj)
            value=mdemat.common.integrate.RichardsonIntegrator(obj.Integrators(1).Rule, ...
                nLevels=obj.NLevels,errorPowers=obj.ErrorPowers);
        end
    end
end
