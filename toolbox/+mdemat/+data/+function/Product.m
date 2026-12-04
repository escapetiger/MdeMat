classdef Product < mdemat.data.function.Function
    % PRODUCT Function representing Hadamard product of two functions.
    %
    %   Product represents the element-wise (Hadamard) product of
    %   two functions with broadcasting support:
    %
    %   \[
    %       (f * g)(x) = f(x) .* g(x)
    %   \]
    %
    %   The class supports broadcasting following MATLAB's element-wise
    %   operation rules. Input dimensions must be identical, while output
    %   dimensions follow broadcasting compatibility rules. The class
    %   implements the product rule for derivatives: 
    % 
    %   \[
    %       (f * g)' = f' * g + f * g'
    %   \]
    %
    % See Also:
    %   mdemat.data.function.Function

    properties (SetAccess = private)
        Lhs % LHS function
        Rhs % RHSfunction
    end

    methods
        function obj = Product(lhs, rhs)
            % PRODUCT Constructor for the Product class.
            %
            %   obj = Product(f, g) creates a Product representing the
            %   Hadamard product @a f .* @a g of two functions. Input
            %   dimensions must be identical, while output dimensions must
            %   be broadcasting-compatible.

            arguments
                lhs (1, 1) mdemat.data.function.Function
                rhs (1, 1) mdemat.data.function.Function
            end

            assert(all(lhs.NDims == rhs.NDims, 'all'), ...
                'mdemat:data:function:Product:InputDimensionMismatch', ...
                'Input dimensions must be identical. Got f: %d, g: %d.', ...
                lhs.NDims, rhs.NDims);

            compatible = (lhs.NCodims == rhs.NCodims) || (lhs.NCodims == 1) || (rhs.NCodims == 1);

            assert(all(compatible, 'all'), 'mdemat:data:function:Product:BroadcastIncompatible', ...
                'Output dimensions not broadcasting-compatible: %d and %d', ...
                lhs.NCodims, rhs.NCodims);

            nDims = lhs.NDims;
            if lhs.NCodims == 1
                nCodims = rhs.NCodims;
            else
                nCodims = lhs.NCodims;
            end

            obj@mdemat.data.function.Function(nDims=nDims, nCodims=nCodims);
            obj.Lhs = lhs;
            obj.Rhs = rhs;
        end
    end

    methods (Access = protected)
        function Y = evalImpl(obj, X)
            % EVALIMPL Implementation of product function evaluation.
            %
            %   Y = evalImpl(obj, X) evaluates the Hadamard product
            %   f(X) .* g(X) with broadcasting support for compatible
            %   output dimensions.

            Y1 = obj.Lhs.eval(X);
            Y2 = obj.Rhs.eval(X);
            Y = Y1 .* Y2;
        end

        function dY = diffImpl(obj, X, order)
            % DIFFIMPL Implementation of product function
            % derivative.
            %
            %   dY = diffImpl(obj, X, order) computes the
            %   derivative of the product function using the product rule:
            %   (f * g)' = f' * g + f * g'
            %
            %   For higher-order derivatives, this uses the generalized
            %   Leibniz rule (binomial expansion).

            if sum(order) == 1
                F = obj.Lhs.eval(X);
                G = obj.Rhs.eval(X);
                dF = obj.Lhs.diff(X, order);
                dG = obj.Rhs.diff(X, order);
                dY = dF .* G + F .* dG;
            else
                nd = length(order);
                np = size(X, 2);
                dY = zeros(obj.NCodims, np);

                % The Leibniz sum has prod(order+1) terms. Bound work
                % before creating tensor grids, including exact integers.
                count = 1;
                for axis = 1:nd
                    assert(order(axis) < 1e5 && count <= floor(1e5/(order(axis)+1)), ...
                        'mdemat:data:function:Product:ExpansionTooLarge', ...
                        'The explicit Leibniz expansion supports at most 100000 terms.');
                    count = count*(order(axis)+1);
                end
                R1 = mdemat.data.index.boxIndices(nd, order+1, maxBytes=64*1024^2)-1;
                m = size(R1, 1);

                R2 = repmat(order, m, 1) - R1;

                for i = 1:m
                    r1 = R1(i, :);
                    r2 = R2(i, :);

                    coeff = 1;
                    for j = 1:length(order)
                        if order(j) > 0
                            coeff = coeff * nchoosek(order(j), r1(j));
                        end
                    end

                    assert(isfinite(coeff), ...
                        'mdemat:data:function:Product:ExpansionTooLarge', ...
                        'A Leibniz coefficient exceeds the supported numeric range.');
                    if all(r1 == 0)
                        dF = obj.Lhs.eval(X);
                    else
                        dF = obj.Lhs.diff(X, r1);
                    end

                    if all(r2 == 0)
                        dG = obj.Rhs.eval(X);
                    else
                        dG = obj.Rhs.diff(X, r2);
                    end

                    dY = dY + coeff * (dF .* dG);
                end
            end
        end
    end
end