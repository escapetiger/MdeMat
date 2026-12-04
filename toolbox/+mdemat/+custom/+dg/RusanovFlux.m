classdef RusanovFlux < mdemat.custom.dg.NumericalFlux
    %RUSANOVFLUX Local Lax--Friedrichs normal flux.
    %   H=(F_L.n+F_R.n)/2-alpha*(u_R-u_L)/2. The speed bound alpha
    %   belongs to the equation, rather than being inferred from |F|.
    methods (Access=protected)
        function value=computeFlux(obj,left,right,leftNormal,rightNormal,waveSpeed)
            value=obj.centralFlux(leftNormal,rightNormal)-obj.dissipation(left,right,waveSpeed);
        end
        function value=centralFlux(~,leftNormal,rightNormal)
            value=(leftNormal+rightNormal)/2;
        end
        function value=dissipation(~,left,right,waveSpeed)
            value=(right-left).*(waveSpeed/2);
        end
    end
end
