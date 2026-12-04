classdef CompiledOrthogonalBasis < mdemat.data.function.CompiledFunction
    % COMPILEDORTHOGONALBASIS Compiled orthogonal polynomial basis
    % functions.
    %
    %   CompiledOrthogonalBasis represents a set of orthogonal polynomial
    %   basis functions (such as Legendre or Chebyshev polynomials) with
    %   automatic metadata loading from the mdemat.common.symbolic compilation
    %   system.
    %
    %   The class automatically discovers appropriate metadata files based
    %   on the specified basis type, providing efficient evaluation of both
    %   function values and derivatives through precompiled function
    %   handles.
    %
    % See Also:
    %   mdemat.data.function.CompiledFunction
    
    properties (SetAccess = private)
        basisName % Basis name
    end
    
    properties (Dependent)
        ModeLabels % Mathematical mode labels, one row per stored component
        ModeDegrees % Nonnegative degree/frequency for each stored component
    end

    methods
        function obj = CompiledOrthogonalBasis(nCodims, basisName)
            % COMPILEDORTHOGONALBASIS Constructor for
            % CompiledOrthogonalBasis.
            %
            %   obj = CompiledOrthogonalBasis(nCodims, basisName) creates a
            %   new CompiledOrthogonalBasis object with the specified
            %   configuration. Validates all input parameters and
            %   initializes the parent CompiledFunction.
            
            arguments
                nCodims (1,1) {mustBeFinite, mustBeNonnegative, mustBeInteger}
                basisName {mustBeMember(basisName, { ...
                    'monic_unit_legendre', ...
                    'normal_legendre', ...
                    'normal_hermite', ...
                    'normal_fourier', ...
                    'normal_spherical_harmonic'})}
            end
            
            switch basisName
                case {'monic_unit_legendre', 'normal_legendre', 'normal_fourier', 'normal_hermite'}
                    nDims = 1;
                case 'normal_spherical_harmonic'
                    nDims = 2;
            end
            
            obj@mdemat.data.function.CompiledFunction(nDims, nCodims, basisName);
            obj.basisName = basisName;
        end
    end

    methods
        function labels = get.ModeLabels(obj)
            position = (0:obj.NCodims-1).';
            switch char(obj.basisName)
                case 'normal_fourier'
                    labels = ceil(position/2);
                    labels(mod(position, 2) == 0) = -labels(mod(position, 2) == 0);
                case 'normal_spherical_harmonic'
                    degree = floor(sqrt(position));
                    offset = position-degree.^2;
                    azimuth = ceil(offset/2);
                    azimuth(mod(offset, 2) == 0) = -azimuth(mod(offset, 2) == 0);
                    labels = [degree, azimuth];
                otherwise
                    labels = position;
            end
        end
        function degrees = get.ModeDegrees(obj)
            labels = obj.ModeLabels;
            if strcmp(obj.basisName, 'normal_spherical_harmonic')
                degrees = labels(:, 1);
            else
                degrees = abs(labels);
            end
        end
        function info = modeInfo(obj)
            %MODEINFO Ordered labels describe the allowlisted compiled family.
            context = obj.mathematicalContext();
            info = struct('Family', char(obj.basisName), 'Labels', obj.ModeLabels, ...
                'Degrees', obj.ModeDegrees, 'IsNormalized', context.IsNormalized, ...
                'Resource', obj.Metadata.basisName, 'DerivativeOrders', obj.Metadata.derivativeOrders, ...
                'Coordinates', context.Coordinates, 'Domain', context.Domain, ...
                'Weight', context.Weight, 'MathematicsDeclared', context.MathematicsDeclared);
        end
    end

    methods (Access = protected)
        function context = mathematicalContext(obj)
            context = struct('Coordinates', 'unspecified', 'Domain', [], ...
                'Weight', 'unspecified', 'IsNormalized', [], 'MathematicsDeclared', false);
            if ~strcmp(class(obj), 'mdemat.data.function.CompiledOrthogonalBasis')
                return;
            end
            context.IsNormalized = startsWith(obj.basisName, 'normal_');
            context.MathematicsDeclared = true;
            switch char(obj.basisName)
                case 'normal_hermite'
                    context.Coordinates = 'x'; context.Domain = [-Inf, Inf]; context.Weight = 'standard-normal';
                case 'normal_fourier'
                    context.Coordinates = 'x'; context.Domain = [0, 2*pi]; context.Weight = 'Lebesgue';
                case 'normal_spherical_harmonic'
                    context.Coordinates = 'mu=cos(theta),phi'; context.Domain = [-1, 1; 0, 2*pi]; context.Weight = 'surface dmu dphi';
                case 'monic_unit_legendre'
                    context.Coordinates = 'x'; context.Domain = [-0.5, 0.5]; context.Weight = 'Lebesgue';
                otherwise
                    context.Coordinates = 'x'; context.Domain = [-1, 1]; context.Weight = 'Lebesgue';
            end
        end
    end

end
