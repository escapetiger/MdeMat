classdef (Abstract) NumericalFlux < handle
    %NUMERICALFLUX Conservative numerical normal flux for real systems.
    %   States have m-by-nq axes, physical fluxes m-by-d-by-nq, and normal
    %   has d entries. The result is m-by-nq. The caller supplies one flux
    %   per canonical facet and scatters it with opposite signs to its cells.
    %   WaveSpeed is a nonnegative bound on normal characteristic speeds.
    methods (Sealed)
        function identity=methodIdentity(obj)
            parameters=obj.algorithmParameters();
            if ~isstruct(parameters)||~isscalar(parameters)||~mdemat.utils.base.isPlainValue(parameters)
                error('mdemat:dg:NumericalFluxIdentity','Declare mathematical parameters as a scalar ordinary-value record.');
            end
            identity=struct('Class',class(obj),'Version',1,'Parameters',parameters);
        end
        function value=evaluate(obj,left,right,leftFlux,rightFlux,normal,waveSpeed)
            arguments
                obj
                left (:,:) double {mustBeReal,mustBeFinite}
                right (:,:) double {mustBeReal,mustBeFinite}
                leftFlux double {mustBeReal,mustBeFinite}
                rightFlux double {mustBeReal,mustBeFinite}
                normal (:,1) double {mustBeReal,mustBeFinite,mustBeNonempty}
                waveSpeed double {mustBeReal,mustBeFinite,mustBeNonnegative}
            end
            m=size(left,1);nq=size(left,2);d=numel(normal);
            if m<1||~isequal(size(right),size(left))|| ...
                    ~fluxShape(leftFlux,m,d,nq)||~fluxShape(rightFlux,m,d,nq)
                error('mdemat:dg:NumericalFluxShape','States and physical fluxes have incompatible component, direction or point axes.');
            end
            if ~(isscalar(waveSpeed)||isequal(size(waveSpeed),[1,nq]))
                error('mdemat:dg:WaveSpeedShape','Supply one nonnegative normal speed bound per point.');
            end
            identity=obj.methodIdentity();
            leftNormal=obj.normalFlux(leftFlux,normal,m,nq);
            rightNormal=obj.normalFlux(rightFlux,normal,m,nq);
            value=obj.computeFlux(left,right,leftNormal,rightNormal,waveSpeed);
            if ~isnumeric(value)||~isreal(value)||~isequal(size(value),[m,nq])||any(~isfinite(value),'all')
                error('mdemat:dg:NumericalFluxResult','A numerical flux must return finite real component-by-point samples.');
            end
            if ~isequaln(identity,obj.methodIdentity())
                error('mdemat:dg:NumericalFluxConfigurationChanged','Numerical flux mathematics changed during evaluation.');
            end
            value=double(value);
        end
    end
    methods (Access=protected)
        function parameters=algorithmParameters(~),parameters=struct();end
        function value=normalFlux(~,physical,normal,m,nq)
            value=reshape(sum(physical.*reshape(normal,1,[],1),2),m,nq);
        end
    end
    methods (Abstract,Access=protected)
        value=computeFlux(obj,left,right,leftNormal,rightNormal,waveSpeed)
    end
end

function valid=fluxShape(value,m,d,nq)
valid=ndims(value)<=3&&size(value,1)==m&&size(value,2)==d&& ...
    size(value,3)==nq&&numel(value)==m*d*nq;
end
