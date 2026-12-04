classdef FourierBasis < mdemat.data.function.Function
    % FOURIERBASIS Fourier orthogonal basis functions.
    %
    %   FourierBasis generates trigonometric Fourier basis functions up to
    %   a specified maximum degree. The basis functions include constant,
    %   sine, and cosine terms, orthogonal on the interval \f$[0, 2\pi]\f$.
    %
    % See also:
    %   mdemat.data.function.Function,
    %   mdemat.data.function.SphericalHarmonicBasis
    
    properties (SetAccess = private)
        MaxDegree % Maximum degree
        IsNormalized % Flag for orthonormal basis functions
        Lower % Lower bound
        Upper % Upper bound
    end
    
    properties (Dependent)
        ModeLabels % Mathematical mode labels, one row per stored component
        ModeDegrees % Nonnegative degree/frequency for each stored component
    end

    methods
        function obj = FourierBasis(maxDegree, options)
            % FOURIERBASIS Construct Fourier basis functions.
            %
            %   obj = FourierBasis(maxDegree) creates Fourier basis
            %   functions  up to @a maxDegree.
            %
            %   obj = FourierBasis(maxDegree, isNormalized=true) creates
            %   orthonormal Fourier basis functions.
            
            arguments
                maxDegree(1, 1) {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options.isNormalized(1, 1) logical = false
                options.lower(1, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = 0
                options.upper(1, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = 2 * pi
            end
            
            obj = obj@mdemat.data.function.Function(nDims = 1, nCodims = 2*maxDegree+1);
            obj.MaxDegree = maxDegree;
            obj.IsNormalized = options.isNormalized;
            obj.Lower = double(options.lower);
            obj.Upper = double(options.upper);
            assert(obj.Upper > obj.Lower, 'MdeMat:Fourier:Interval', ...
                'Fourier interval bounds must be strictly ordered.');
        end
    end
    
    methods
        function labels = get.ModeLabels(obj)
            labels = zeros(obj.NCodims, 1);
            labels(2:2:end) = (1:obj.MaxDegree).';
            labels(3:2:end) = -(1:obj.MaxDegree).';
        end
        function degrees = get.ModeDegrees(obj)
            degrees = abs(obj.ModeLabels);
        end
        function info = modeInfo(obj)
            %MODEINFO Labels +k/-k mean real cosine/sine, not complex exponentials.
            context = obj.mathematicalContext();
            info = struct('Family', 'real-Fourier', 'Labels', obj.ModeLabels, ...
                'Degrees', obj.ModeDegrees, 'IsNormalized', context.IsNormalized, ...
                'Coordinates', 'x', 'Domain', context.Domain, ...
                'Weight', context.Weight, 'DerivativeSupport', context.DerivativeSupport, ...
                'MathematicsDeclared', context.MathematicsDeclared);
        end
    end

    methods (Access = protected)
        function context = mathematicalContext(obj)
            % A specialized phase/coordinate stage declares its own measure.
            context = struct('Domain', [], 'Weight', 'unspecified', ...
                'IsNormalized', [], 'DerivativeSupport', 'implementation-defined', ...
                'MathematicsDeclared', false);
            if strcmp(class(obj), 'mdemat.data.function.FourierBasis')
                context.Domain = [obj.Lower, obj.Upper]; context.Weight = 'Lebesgue';
                context.IsNormalized = logical(obj.IsNormalized);
                context.DerivativeSupport = 'all physical x derivatives';
                context.MathematicsDeclared = true;
            end
        end

        function Y = evalImpl(obj, X)
            % EVALIMPL Implementation of function evaluation.
            
            [halfTurns, logLength] = obj.coordinateHalfTurns(X);
            Y = zeros(obj.NCodims, size(X, 2));
            if obj.IsNormalized
                Y(1, :) = exp(-0.5*logLength);
            else
                Y(1, :) = 1;
            end
            for k = 1:obj.MaxDegree
                if obj.IsNormalized
                    normalizer = exp(0.5*(log(2)-logLength));
                else
                    normalizer = 1;
                end
                % Keep the phase in units of pi: sinpi/cospi preserve exact
                % zeros at integer and half-integer normalized positions.
                Y(2*k, :) = normalizer * cospi(k*halfTurns);
                Y(2*k+1, :) = normalizer * sinpi(k*halfTurns);
            end
            obj.checkFiniteResult(X,Y);
        end
        function values = diffImpl(obj, points, order)
            r = order(1);
            [halfTurns, logLength] = obj.coordinateHalfTurns(points);
            values = zeros(obj.NCodims, size(points, 2));
            logNormalizer = 0;
            if obj.IsNormalized, logNormalizer = 0.5*(log(2)-logLength); end
            for frequency = 1:obj.MaxDegree
                % Form the final amplitude directly: neither the interval
                % length nor a normalization/frequency intermediate has to fit.
                logarithm = logNormalizer+r*(log(2*pi)+log(frequency)-logLength);
                if logarithm > log(realmax)
                    error('mdemat:spm:DerivativeRange', ...
                        'The requested physical Fourier derivative is not representable.');
                end
                scale = exp(logarithm);
                cosine = cospi(frequency*halfTurns);
                sine = sinpi(frequency*halfTurns);
                % Rotate by r*pi/2 without adding a small phase to a large
                % argument. The same analytic identities hold for complex x.
                switch mod(r, 4)
                    case 0
                        values(2*frequency, :) = scale*cosine;
                        values(2*frequency+1, :) = scale*sine;
                    case 1
                        values(2*frequency, :) = -scale*sine;
                        values(2*frequency+1, :) = scale*cosine;
                    case 2
                        values(2*frequency, :) = -scale*cosine;
                        values(2*frequency+1, :) = -scale*sine;
                    case 3
                        values(2*frequency, :) = scale*sine;
                        values(2*frequency+1, :) = -scale*cosine;
                end
            end
            obj.checkFiniteResult(points,values);
        end

    end

    methods (Access = protected)
        function [halfTurns, logLength] = coordinateHalfTurns(obj, points)
            %COORDINATEHALFTURNS Physical affine phase, in units of pi.
            %   Real phase may be reduced modulo two; the imaginary axis is
            %   not periodic. Overrides retain d(phase)/dx=2/L and log(L),
            %   as used by diffImpl; nonlinear warps need their own chain rule.
            span = obj.Upper-obj.Lower;
            if isfinite(span)
                logLength = log(span);
                ratio = (points-obj.Lower)/span;
            else
                % For example [-realmax,realmax] has a finite midpoint
                % coordinate although its full length cannot be stored.
                halfSpan = obj.Upper/2-obj.Lower/2;
                logLength = log(halfSpan)+log(2);
                ratio = (points/2-obj.Lower/2)/halfSpan;
            end
            halfTurns = 2*ratio;
            unresolved = ~isfinite(halfTurns) & isfinite(points);
            outside = isfinite(points) & (real(points)<obj.Lower | real(points)>obj.Upper);
            reduce = unresolved | outside;
            if isfinite(span) && any(reduce,'all')
                % Reduce the real periodic coordinate before forming an
                % overflowing frequency*phase. The in-interval subtraction
                % retains accurate near-endpoint displacements. Imaginary
                % coordinates are not periodic and retain their scale.
                reduced = rem(real(points(reduce)),span)/span-rem(obj.Lower,span)/span;
                if isreal(points),ratio=reduced;
                else,ratio=reduced+1i*(imag(points(reduce))/span);end
                halfTurns(reduce) = 2*ratio;
            end
        end
    end
    methods (Access = private)
        function checkFiniteResult(~, points, values)
            finiteInput = all(isfinite(points),1);
            if any(~isfinite(values(:,finiteInput)),'all')
                error('mdemat:spm:FourierRange', ...
                    'The requested Fourier values exceed the finite numeric range.');
            end
        end
    end
end
