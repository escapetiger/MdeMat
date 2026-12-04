classdef Composition < mdemat.data.function.Function
    %COMPOSITION f(g(x)), with first derivatives J_f(g(x))*partial_j g(x).
    %   The output dimension of g equals the input dimension of f. Zero
    %   and first derivatives are supported; higher orders are explicit
    %   errors rather than an incomplete Faà di Bruno implementation.
    properties (SetAccess = private)
        Lhs
        Rhs
    end
    methods
        function obj = Composition(lhs, rhs)
            arguments
                lhs (1, 1) mdemat.data.function.Function
                rhs (1, 1) mdemat.data.function.Function
            end
            assert(rhs.NCodims == lhs.NDims, ...
                'mdemat:data:function:Composition:DimensionMismatch', ...
                'The inner output dimension must equal the outer input dimension.');
            obj@mdemat.data.function.Function(nDims=rhs.NDims, nCodims=lhs.NCodims);
            obj.Lhs = lhs;
            obj.Rhs = rhs;
        end

        function jacobian = jacobian(obj, points)
            %JACOBIAN Apply the matrix chain rule once per point batch.
            obj.checkInput(points);
            shape = size(points);
            batch = reshape(points, obj.NDims, []);
            inner = obj.Rhs.eval(batch);
            jacobian = pagemtimes(obj.Lhs.jacobian(inner), obj.Rhs.jacobian(batch));
            jacobian = reshape(jacobian, [obj.NCodims, obj.NDims, shape(2:end)]);
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            values = obj.Lhs.eval(obj.Rhs.eval(points));
        end
        function values = diffImpl(obj, points, order)
            assert(sum(order) == 1, ...
                'mdemat:data:function:Composition:NotImplemented', ...
                'Composition supports derivatives of total order at most one.');
            inner = obj.Rhs.eval(points);
            outerJacobian = obj.Lhs.jacobian(inner);
            innerDerivative = reshape(obj.Rhs.diff(points, order), obj.Rhs.NCodims, 1, []);
            values = reshape(pagemtimes(outerJacobian, innerDerivative), obj.NCodims, size(points, 2));
        end
    end
end
