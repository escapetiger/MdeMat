classdef (Abstract) OrthogonalPolynomialBasis < mdemat.data.function.Function
    % ORTHOGONALPOLYNOMIALBASIS Abstract base class for orthogonal
    % polynomial basis functions.
    %
    %   OrthogonalPolynomialBasis provides a unified framework for
    %   generating orthogonal polynomial basis functions using three-term
    %   recurrence relations. Concrete subclasses implement specific
    %   polynomial families such as Legendre, Chebyshev, and Hermite
    %   polynomials.
    %
    %   The three-term recurrence relation has the general form:
    %
    %   \f[
    %       P_{n+1}(x) = (A_n \cdot x + B_n) \cdot P_n(x) + C_n \cdot
    %       P_{n-1}(x)
    %   \f]
    %
    % See also:
    %   mdemat.data.function.LegendreBasis, mdemat.data.function.ChebyshevBasis,
    %   mdemat.data.function.HermiteBasis
    
    properties (SetAccess = private)
        MaxDegree % Maximum polynomial degree
        IsNormalized % Flag for orthonormal basis functions
    end
    
    properties (Dependent)
        ModeLabels % Mathematical mode labels, one row per stored component
        ModeDegrees % Nonnegative degree/frequency for each stored component
    end

    methods
        function obj = OrthogonalPolynomialBasis(maxDegree, options)
            % ORTHOGONALPOLYNOMIALBASIS Construct orthogonal polynomial
            % basis functions.
            %
            %   obj = OrthogonalPolynomialBasis(maxDegree) creates
            %   orthogonal polynomial basis functions using the specified
            %   @a variables up to @a maxDegree.
            
            arguments
                maxDegree(1, 1) {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options.isNormalized(1, 1) logical = false
            end
            
            obj = obj@mdemat.data.function.Function(nDims = 1, nCodims = maxDegree+1);
            obj.MaxDegree = maxDegree;
            obj.IsNormalized = options.isNormalized;
        end
    end
    
    methods
        function labels = get.ModeLabels(obj)
            labels = (0:obj.MaxDegree).';
        end
        function degrees = get.ModeDegrees(obj)
            degrees = obj.ModeLabels;
        end
        function info = modeInfo(obj)
            %MODEINFO Ordered labels and mathematics declared by this owner.
            %   A subclass that changes a real recurrence stage declares its
            %   own mathematicalContext; its parent's name is not a proof of
            %   orthogonality, domain, weight or normalization.
            family = erase(class(obj), 'mdemat.data.function.');
            context = obj.mathematicalContext();
            info = struct('Family', family, 'Labels', obj.ModeLabels, ...
                'Degrees', obj.ModeDegrees, 'IsNormalized', context.IsNormalized, ...
                'Coordinates', 'x', 'Domain', context.Domain, 'Weight', context.Weight, ...
                'DerivativeSupport', context.DerivativeSupport, ...
                'MathematicsDeclared', context.MathematicsDeclared);
        end
    end

    methods (Access = protected)
        function context = mathematicalContext(obj)
            %MATHEMATICALCONTEXT A small value declaration, never a certificate.
            % Unknown derived definitions keep their labels but do not acquire
            % the built-in family's mathematical facts automatically.
            context = struct('Domain', [], 'Weight', 'unspecified', ...
                'IsNormalized', [], 'DerivativeSupport', 'implementation-defined', ...
                'MathematicsDeclared', false);
            switch class(obj)
                case 'mdemat.data.function.HermiteBasis'
                    context.Domain = [-Inf, Inf]; context.Weight = 'standard-normal';
                case 'mdemat.data.function.ChebyshevBasis'
                    context.Domain = [-1, 1]; context.Weight = '1/sqrt(1-x^2)';
                case 'mdemat.data.function.LegendreBasis'
                    context.Domain = [-1, 1]; context.Weight = 'Lebesgue';
                otherwise
                    return;
            end
            context.IsNormalized = logical(obj.IsNormalized);
            context.DerivativeSupport = 'analytic recurrence; all nonnegative orders';
            context.MathematicsDeclared = true;
        end

        function Y = evalImpl(obj, X)
            % EVALIMPL Implementation of function evaluation.
            %
            %   Y = evalImpl(obj, X) evaluates the basis values via
            %   three-term recurrence formula.
            
            np = size(X, 2);
            Y = zeros(obj.NCodims, np);

            %< First term
            Y(1, :) = obj.first(X);

            if obj.NCodims == 1, return; end
            
            %< Second term
            [a, b, ~] = obj.computeCoefficients(0);
            Y(2, :) = (a * X + b) .* Y(1, :);

            if obj.NCodims == 2, return; end

            %< Recurrence formula
            for k = 2:obj.MaxDegree
                [a, b, c] = obj.computeCoefficients(k-1);
                Y(k+1, :) = (a * X + b) .* Y(k, :) + c * Y(k-1, :);
            end
        end
        function values = diffImpl(obj, points, order)
            % Stream differentiated recurrence degree by degree. Only the
            % active pair needs all lower derivative orders; retaining that
            % axis for every finished mode wastes O(nModes*nPoints*r) memory.
            derivative = order(1);
            values = zeros(obj.NCodims, size(points,2));
            if derivative > obj.MaxDegree, return; end
            previous = zeros(size(points,2), derivative+1);
            current = previous;
            current(:,1) = obj.first(points).';
            values(1,:) = current(:,end).';
            for degree = 0:obj.MaxDegree-1
                [a,b,c] = obj.computeCoefficients(degree);
                next = (a*points(:)+b).*current;
                if degree>0, next=next+c*previous; end
                if derivative>0
                    % Leibniz: d^r[(a*x+b)P]=(a*x+b)P^(r)+r*a*P^(r-1).
                    next(:,2:end)=next(:,2:end)+a*current(:,1:end-1).*(1:derivative);
                end
                values(degree+2,:) = next(:,end).';
                previous=current; current=next;
            end
        end

    end
    
    methods (Abstract, Access = protected)
        % FIRST Compute first term.
        Y = first(obj, X)

        % COMPUTECOEFFICIENTS Compute coefficients for three-term
        % recurrence relation.
        %
        %   [a, b, c] = computeCoefficients(n) returns the coefficients
        %   @a a, @a b, and @a c for the three-term recurrence relation
        %   at degree @a n. The recurrence relation is: \f$ P_{n+1}(x) =
        %   (a*x + b)*P_n(x) + c*P_{n-1}(x) \f$
        [a, b, c] = computeCoefficients(obj, n)
    end
end
