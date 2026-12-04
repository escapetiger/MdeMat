classdef LoggedBeIntegrator < mdemat.common.dae.structured.BeIntegrator
    %LOGGEDBEINTEGRATOR Observe an actual backward Euler numerical formula.
    %   The equation and coefficients remain those of BeIntegrator. A dedicated
    %   algorithm can modify this protected formula or its inherited stage;
    %   the public owner still validates and rolls back the numerical step.
    properties (SetAccess=private)
        Label
    end
    properties (Access=private)
        Print
    end
    methods
        function obj=LoggedBeIntegrator(final,label,printLine)
            arguments
                final (1,:) double {mustBeReal,mustBeFinite}
                label (1,1) string
                printLine (1,1) function_handle
            end
            obj@mdemat.common.dae.structured.BeIntegrator(final);
            obj.Label=label;obj.Print=printLine;
        end
    end
    methods (Access=protected)
        function value=computeStep(obj,options)
            arguments
                obj
                options.L = []
                options.F = []
                options.S = []
                options.M = []
                options.P = []
                options.A = []
                options.B = []
                options.C = []
                options.dt = []
                options.fn = []
            end
            start=obj.evaluationTime();step=obj.effectiveStep(options.dt);
            obj.Print('   → %s: actual backward Euler formula (dt=%.3f)\n',obj.Label,step);
            obj.Print('   → Physical interval: [%g, %g]\n',start,start+step);
            args=namedargs2cell(options);
            value=computeStep@mdemat.common.dae.structured.BeIntegrator(obj,args{:});
            obj.Print('   → Custom step completed: U = %.6f\n',value);
        end
    end
end
