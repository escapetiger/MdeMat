classdef Bdf2Integrator < mdemat.common.dae.structured.BdfIntegrator
    % BDF2INTEGRATOR Second-order BDF integrator.
    %
    %   Bdf2Integrator implements two-step Backward Differentiation
    %   Formula (BDF) methods for solving ordinary differential equations
    %   of the form:
    %
    %   \f[
    %     \frac{\mathrm{d}(Mu)}{\mathrm{d}t} = Lu + S,
    %   \f]
    %
    %   where \f$M\f$ is a mass operator, \f$L\f$ is a linear operator, and
    %   \f$S\f$ is a source term.
    %
    %   Bdf2Integrator uses the Backward Euler method for the first step.
    %   It achieves second-order accuracy and A-stability.
    %
    % See also:
    %   mdemat.common.dae.structured.BdfIntegrator, mdemat.common.dae.structured.Bdf3Integrator
    
    properties (Constant)
        Order = 2 % Accuracy order
    end

    methods
        function obj = Bdf2Integrator(final)
            % BDF2INTEGRATOR Create a BDF2 integrator.
            %
            %   obj = Bdf2Integrator(final) creates a BDF2 integrator with
            %   the specified final time.

            arguments
                final {mustBeNumeric}
            end
            
            obj@mdemat.common.dae.structured.BdfIntegrator(2, final);
            obj.alpha = [-4/3, 1/3];
            obj.beta = 2/3;
        end

    end

    methods (Access=protected)
        function obj = setCoefficients(obj, step)
            % SETCOEFFICIENTS Set BDF2 coefficients for variable step
            % sizes.
            %
            %   obj = setCoefficients(obj) computes the alpha and beta
            %   coefficients based on the current and previous step sizes.

            arguments
                obj mdemat.common.dae.structured.Bdf2Integrator
                step (1, 1) double {mustBeReal, mustBePositive, mustBeFinite} = obj.StepSize
            end

            order = min(obj.Time.Count, 2);
            [obj.alpha, obj.beta] = bdfCoefficients(step, obj.AcceptedStepSizes, order);
        end
    end
end
