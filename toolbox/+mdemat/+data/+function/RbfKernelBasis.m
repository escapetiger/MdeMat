classdef RbfKernelBasis < mdemat.data.function.Function
    %RBFKERNELBASIS Radial kernels centered at fixed columns of Nodes.
    %   Each output is phi_i(|x-c_i|), with positive Epsilon_i. Supported
    %   kernels are exp(-(epsilon*r)^2), sqrt(1+(epsilon*r)^2), and its
    %   reciprocal. These are kernels, not cardinal interpolating modes.
    %   Only first partial derivatives are supplied. Nodes/parameters are
    %   fixed to keep downstream design/mass matrices consistent.
    properties (SetAccess = private)
        Nodes
        Kernel
        Epsilon
    end
    methods
        function obj = RbfKernelBasis(nodes, options)
            arguments
                nodes {mustBeNumeric, mustBeFloat, mustBeReal, mustBeFinite, mustBeNonempty}
                options.kernel {mustBeMember(options.kernel, ...
                    {'gaussian', 'multiquadric', 'inverse_multiquadric'})} = 'gaussian'
                options.epsilon (:, 1) {mustBeNumeric, mustBeFloat, mustBeReal, mustBeFinite, mustBePositive} = 1
            end
            assert(ismatrix(nodes) && size(nodes, 1) > 0, ...
                'MdeMat:Rbf:InvalidNodes', 'Nodes must be a nonempty d-by-n matrix.');
            assert(isscalar(options.epsilon) || numel(options.epsilon) == size(nodes, 2), ...
                'MdeMat:Rbf:InvalidShapeParameter', ...
                'Specify one positive shape parameter or one per kernel.');
            obj@mdemat.data.function.Function(nDims=size(nodes, 1), nCodims=size(nodes, 2));
            obj.Nodes = nodes;
            obj.Kernel = char(options.kernel);
            obj.Epsilon = options.epsilon;
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            [radius, ~] = obj.distances(points, 0);
            scaled = obj.Epsilon.*radius;
            switch obj.Kernel
                case 'gaussian'
                    values = exp(-scaled.^2);
                otherwise
                    logLength = obj.logKernelLength(radius);
                    if strcmp(obj.Kernel, 'multiquadric')
                        values = exp(logLength);
                    else
                        values = exp(-logLength);
                    end
            end
        end
        function values = diffImpl(obj, points, order)
            assert(sum(order) == 1, 'MdeMat:Rbf:UnsupportedDerivative', ...
                'Only first partial derivatives are supported.');
            [radius, component] = obj.distances(points, find(order, 1));
            logCoefficient = 2*log(obj.Epsilon)+log(abs(component));
            switch obj.Kernel
                case 'gaussian'
                    logMagnitude = log(2)+logCoefficient-(obj.Epsilon.*radius).^2;
                    values = -sign(component).*exp(logMagnitude);
                case 'multiquadric'
                    values = sign(component).*exp(logCoefficient-obj.logKernelLength(radius));
                otherwise
                    values = -sign(component).*exp(logCoefficient-3*obj.logKernelLength(radius));
            end
        end
    end
    methods (Access = private)
        function [radius, component] = distances(obj, points, derivativeAxis)
            assert(isreal(points) && all(isfinite(points(:))), ...
                'MdeMat:Rbf:InvalidPoints', 'Kernel points must be finite and real.');
            radius = zeros(obj.NCodims, size(points, 2));
            component = [];
            for axis = 1:obj.NDims
                delta = points(axis, :)-obj.Nodes(axis, :).';
                radius = hypot(radius, delta);
                if axis == derivativeAxis, component = delta; end
            end
            assert(all(isfinite(radius(:))), 'MdeMat:Rbf:UnresolvedDistance', ...
                'Node-point distances exceed the supported finite range.');
        end
        function value = logKernelLength(obj, radius)
            % log(sqrt(1+s^2)) without forming a possibly overflowing s^2.
            logarithm = log(obj.Epsilon)+log(radius);
            value = max(0, logarithm)+0.5*log1p(exp(-2*abs(logarithm)));
        end
    end
end
