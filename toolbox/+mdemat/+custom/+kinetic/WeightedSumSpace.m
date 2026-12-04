classdef WeightedSumSpace < matlab.mixin.Copyable
    % SUMSPACE Sum of two spectral function spaces.
    %
    %   WeightedSumSpace represents the sum of exactly two spectral spaces:
    %
    %   \f[
    %       f(x) = \sum_{j=1}^{n_{lhs}} w_{lhs,j} c_{lhs,j} \phi_{lhs,j}(x)
    %            + \sum_{j=1}^{n_{rhs}} w_{rhs,j} c_{rhs,j} \phi_{rhs,j}(x)
    %   \f]
    %
    %   where \f$\phi_{lhs,j}(x)\f$ and \f$\phi_{rhs,j}(x)\f$ are basis
    %   functions from the left-hand side and right-hand side spaces,
    %   \f$c_{lhs,j}\f$ and \f$c_{rhs,j}\f$ are coefficients, and
    %   \f$w_{lhs,j}\f$ and \f$w_{rhs,j}\f$ are per-DOF weights.
    %
    % See also:
    %   mdemat.common.spm.SpectralSpace

    properties (SetAccess = private)
        Lhs % Left-hand side space
        Rhs % Right-hand side space
        LhsWeight % Weight vector for left-hand side space
        RhsWeight % Weight vector for right-hand side space
    end

    properties (Dependent)
        NDofs % Total number of degrees of freedom (integer)
        NDims % Number of spatial dimensions (integer)
        NLhsDofs % Number of DOFs in left-hand side space
        NRhsDofs % Number of DOFs in right-hand side space
        Weights % Combined weight vector for both spaces
    end

    methods
        function obj = WeightedSumSpace(lhs, rhs, options)
            % SUMSPACE Constructor for WeightedSumSpace.
            %
            %   obj = WeightedSumSpace(lhs, rhs) creates a sum of two spectral
            %   spaces. Both spaces must have the same spatial dimension.
            %
            %   obj = WeightedSumSpace(lhs, rhs, options) creates a sum with
            %   specified per-DOF weights. @a options is a struct with
            %   fields lhsWeight and rhsWeight.

            arguments
                lhs {mustBeA(lhs, {'numeric', 'mdemat.common.spm.SpectralSpace','mdemat.custom.kinetic.AngularSampleSpace'})}
                rhs {mustBeA(rhs, {'numeric', 'mdemat.common.spm.SpectralSpace','mdemat.custom.kinetic.AngularSampleSpace'})}
                options.lhsWeight {mustBeNumeric} = []
                options.rhsWeight {mustBeNumeric} = []
            end
            
            assert((isempty(lhs) && isnumeric(lhs)) || (isscalar(lhs) && (isa(lhs,'mdemat.common.spm.SpectralSpace') || isa(lhs,'mdemat.custom.kinetic.AngularSampleSpace'))), ...
                'mdemat:fem:InvalidSummand', 'The left summand must be a spectral space or numeric empty.');
            assert((isempty(rhs) && isnumeric(rhs)) || (isscalar(rhs) && (isa(rhs,'mdemat.common.spm.SpectralSpace') || isa(rhs,'mdemat.custom.kinetic.AngularSampleSpace'))), ...
                'mdemat:fem:InvalidSummand', 'The right summand must be a spectral space or numeric empty.');
            assert(isempty(lhs) || isempty(rhs) || lhs.NDims==rhs.NDims, ...
                'mdemat:fem:SummandDimension', 'Nonempty summands must share their input dimension.');
            obj.Lhs = lhs;
            obj.Rhs = rhs;
            obj.setLhsWeight(options.lhsWeight);
            obj.setRhsWeight(options.rhsWeight);
        end

        function obj = setLhsWeight(obj, w)
            % SETLHSWEIGHT Set weight vector for left-hand side space.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                w {mustBeNumeric,mustBeFinite}
            end

            assert(all(isempty(w) || (isvector(w) && numel(w) == obj.NLhsDofs), 'all'), ...
                'mdemat:common:fem:WeightedSumSpace:InvalidInput', ...
                '%s', 'Weight vector length must be empty or match left-hand side DOFs.');

            obj.LhsWeight = w(:);
        end

        function obj = setRhsWeight(obj, w)
            % SETRHSWEIGHT Set weight vector for right-hand side space.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                w {mustBeNumeric,mustBeFinite}
            end

            assert(all(isempty(w) || (isvector(w) && numel(w) == obj.NRhsDofs), 'all'), ...
                'mdemat:common:fem:WeightedSumSpace:InvalidInput', ...
                '%s', 'Weight vector length must be empty or match right-hand side DOFs.');

            obj.RhsWeight = w(:);
        end

        function n = get.NDofs(obj)
            % GET.NDOFS Get the total number of degrees of freedom.

            n = obj.NLhsDofs + obj.NRhsDofs;
        end

        function n = get.NDims(obj)
            % GET.NDIMS Get the number of spatial dimensions.

            if ~isempty(obj.Lhs)
                n = obj.Lhs.NDims;
                return;
            end

            if ~isempty(obj.Rhs)
                n = obj.Rhs.NDims;
                return;
            end

            n = 0;
        end

        function n = get.NLhsDofs(obj)
            % GET.NLHSDOFS Get the number of DOFs in left-hand side space.

            if isempty(obj.Lhs)
                n = 0;
            else
                n = obj.Lhs.NDofs;
            end
        end

        function n = get.NRhsDofs(obj)
            % GET.NRHSDOFS Get the number of DOFs in right-hand side space.

            if isempty(obj.Rhs)
                n = 0;
            else
                n = obj.Rhs.NDofs;
            end
        end

        function w = get.Weights(obj)
            %GET.WEIGHTS Effective per-DoF weights; omitted raw weights mean 1.
            left=obj.LhsWeight; right=obj.RhsWeight;
            if isempty(left), left=ones(obj.NLhsDofs,1); end
            if isempty(right), right=ones(obj.NRhsDofs,1); end
            w=[left;right];
        end

        function Y = eval(obj, X, CLhs, CRhs)
            % EVAL Evaluate functions in the sum space.
            %
            %   Y = eval(obj, X, CLhs, CRhs) evaluates the sum of functions
            %   with coefficient matrix @a CLhs for the left-hand side space
            %   and coefficient matrix @a CRhs for the right-hand side space
            %   at evaluation points @a X.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                X{mustBeNumeric}
                CLhs{mustBeNumeric}
                CRhs{mustBeNumeric}
            end

            if isempty(obj.Lhs)
                if isempty(obj.Rhs)
                    Y=zeros(max(size(CLhs,2),size(CRhs,2)),size(X,2));
                else
                    Y=obj.evalRhs(X,CRhs);
                end
            elseif isempty(obj.Rhs)
                Y=obj.evalLhs(X,CLhs);
            else
                Y=obj.evalLhs(X,CLhs)+obj.evalRhs(X,CRhs);
            end
        end

        function YLhs = evalLhs(obj, X, CLhs)
            % EVALLHS Evaluate functions in the left-hand side space only.
            %
            %   YLhs = evalLhs(obj, X, CLhs) evaluates functions with
            %   coefficient matrix @a CLhs for the left-hand side space
            %   at evaluation points @a X.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                X{mustBeNumeric}
                CLhs{mustBeNumeric}
            end

            assert(all(~isempty(obj.Lhs), 'all'), ...
                'mdemat:common:fem:WeightedSumSpace:InvalidOperation', ...
                '%s', 'Left-hand side space is not defined.');

            DLhs = reshape(CLhs, size(CLhs, 1), []);
            if ~isempty(obj.LhsWeight)
                DLhs = obj.LhsWeight .* DLhs;
            end
            YLhs = obj.Lhs.eval(X, DLhs);
        end

        function YRhs = evalRhs(obj, X, CRhs)
            % EVALRHS Evaluate functions in the right-hand side space only.
            %
            %   YRhs = evalRhs(obj, X, CRhs) evaluates functions with
            %   coefficient matrix @a CRhs for the right-hand side space
            %   at evaluation points @a X.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                X{mustBeNumeric}
                CRhs{mustBeNumeric}
            end

            assert(all(~isempty(obj.Rhs), 'all'), ...
                'mdemat:common:fem:WeightedSumSpace:InvalidOperation', ...
                '%s', 'Right-hand side space is not defined.');

            DRhs = reshape(CRhs, size(CRhs, 1), []);
            if ~isempty(obj.RhsWeight)
                DRhs = obj.RhsWeight .* DRhs;
            end
            YRhs = obj.Rhs.eval(X, DRhs);
        end

        function R = invLhs(obj, Y, X, CRhs)
            % INVLHS Extract left-hand side component by removing right-hand side.
            %
            %   R = invLhs(obj, Y, X, CRhs) extracts the left-hand side
            %   component by removing the right-hand side contribution from @a Y
            %   using coefficient matrix @a CRhs for the right-hand side space.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                Y{mustBeNumeric}
                X{mustBeNumeric}
                CRhs{mustBeNumeric}
            end

            assert(all(~isempty(obj.Rhs), 'all'), ...
                'mdemat:common:fem:WeightedSumSpace:InvalidOperation', ...
                '%s', 'Right-hand side space is not defined.');

            % This removes a KNOWN physical summand, not a coefficient
            % inverse of a possibly overlapping pair of function spaces.
            R = Y - obj.evalRhs(X, CRhs);
        end

        function R = invRhs(obj, Y, X, CLhs)
            % INVRHS Extract right-hand side component by removing left-hand side.
            %
            %   R = invRhs(obj, Y, X, CLhs) extracts the right-hand side
            %   component by removing the left-hand side contribution from @a Y
            %   using coefficient matrix @a CLhs for the left-hand side space.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                Y{mustBeNumeric}
                X{mustBeNumeric}
                CLhs{mustBeNumeric}
            end

            assert(all(~isempty(obj.Lhs), 'all'), ...
                'mdemat:common:fem:WeightedSumSpace:InvalidOperation', ...
                '%s', 'Left-hand side space is not defined.');

            R = Y - obj.evalLhs(X, CLhs);
        end

        function [CLhs, CRhs] = split(obj, C)
            % SPLIT Split coefficients into left and right components.
            %
            %   [CLhs, CRhs] = split(obj, C) splits the coefficient matrix
            %   @a C into left-hand side coefficients @a CLhs and
            %   right-hand side coefficients @a CRhs based on the DOFs
            %   of each space.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace
                C{mustBeNumeric}
            end

            assert(size(C,1)==obj.NDofs,'mdemat:kinetic:CoefficientShape', ...
                'Packed coefficients require one row per stored component.');
            shape=size(C);
            C=reshape(C,obj.NDofs,prod(shape(2:end)));
            nLhs = obj.NLhsDofs;

            CLhs = C(1:nLhs, :);
            CRhs = C(nLhs+1:end, :);
        end

        function C = combine(obj, CLhs, CRhs)
            % COMBINE Combine left and right coefficients.
            %
            %   C = combine(obj, CLhs, CRhs) combines the coefficient
            %   matrices @a CLhs and @a CRhs into a single coefficient
            %   matrix @a C.

            arguments
                obj mdemat.custom.kinetic.WeightedSumSpace % Receiver retained for the existing object packing interface.
                CLhs{mustBeNumeric}
                CRhs{mustBeNumeric}
            end

            assert(size(CLhs,1)==obj.NLhsDofs && size(CRhs,1)==obj.NRhsDofs, ...
                'mdemat:kinetic:CoefficientShape','Each coefficient block must match its own representation.');
            leftShape=size(CLhs); rightShape=size(CRhs);
            CLhs=reshape(CLhs,obj.NLhsDofs,prod(leftShape(2:end)));
            CRhs=reshape(CRhs,obj.NRhsDofs,prod(rightShape(2:end)));
            assert(size(CLhs,2)==size(CRhs,2),'mdemat:kinetic:CoefficientShape', ...
                'The two blocks must have the same field count.');

            C = [CLhs; CRhs];
        end
    end
end
