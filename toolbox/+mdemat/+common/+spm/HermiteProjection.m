classdef HermiteProjection
    %HERMITEQUADRATURE Fused quadrature for the physical M_T^{-1} inner product.
    %   Nodes are physical velocities. LogWeights describes w_q/M_T(v_q)^2,
    %   where w_q is normal probability mass. These individual weights can
    %   exceed realmax although their products with physical modes are finite.
    %   WeightedBasis=sqrt(w_q)*h_alpha is the authoritative fused view.
    %   projectRatio accepts g=F/M_T; it never substitutes h_alpha for F.
    properties (SetAccess = private)
        Rule
        Nodes
        Values = []
        Partials = {}
        WeightedBasis
        ProbabilityWeights
        LogProbabilityWeights
        LogWeights
        Order
        Temperature
        ModeIndices
    end
    properties (Dependent)
        Weights
        NDims
        NPoints
        NCodims
        NPartials
        DerivOrder
    end
    properties (Access = private)
        NormalizedModes = true
    end
    methods
        function obj = HermiteProjection(nDims, order, temperature)
            arguments
                nDims (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
                order (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
                temperature (1,1) double {mustBeFinite,mustBeReal,mustBePositive} = 1
            end
            pointCount = (order+1)^nDims;
            modeCount = order^nDims;
            assert(isfinite(pointCount) && modeCount*pointCount <= 2e7, ...
                'mdemat:fem:HermiteBudget', 'Fused Hermite samples exceed the explicit element budget.');
            data = mdemat.common.integrate.GaussHermiteRule.standardData(order+1);
            nodeIndices = mdemat.data.index.boxIndices(nDims,order+1);
            modes = mdemat.data.index.boxIndices(nDims,order);
            standard = zeros(nDims,pointCount);
            logProbability = zeros(1,pointCount);
            weighted = ones(modeCount,pointCount);
            for axis = 1:nDims
                standard(axis,:) = reshape(data.Nodes(nodeIndices(:,axis)),1,[]);
                logProbability = logProbability+reshape(data.LogProbabilityWeights(nodeIndices(:,axis)),1,[]);
                weighted = weighted.*data.WeightedBasis(modes(:,axis),nodeIndices(:,axis));
            end
            logDensity = -0.5*nDims*(log(2*pi)+log(temperature))-0.5*sum(standard.^2,1);
            obj.Rule = mdemat.common.integrate.GaussHermiteRule(nDims);
            obj.Nodes = sqrt(temperature)*standard;
            obj.Order = order; obj.Temperature = temperature;
            obj.ModeIndices = modes;
            obj.LogProbabilityWeights = logProbability;
            obj.ProbabilityWeights = exp(logProbability);
            obj.LogWeights = logProbability-2*logDensity;
            obj.WeightedBasis = weighted;
        end
        function value = get.Weights(obj)
            assert(all(obj.LogWeights <= log(realmax) & ...
                obj.LogWeights >= log(realmin*eps)), 'mdemat:fem:UnrepresentableHermiteWeights', ...
                'Individual physical weights are not representable; use fused gram/projectRatio/physicalMoments.');
            value = exp(obj.LogWeights);
        end
        function value = get.NDims(obj), value = size(obj.Nodes,1); end
        function value = get.NPoints(obj), value = size(obj.Nodes,2); end
        function value = get.NCodims(obj), value = size(obj.Values,1); end
        function value = get.NPartials(obj)
            value = cellfun(@(item) size(item,3),obj.Partials);
        end
        function value = get.DerivOrder(obj), value = numel(obj.Partials); end
        function value = copy(obj), value = obj; end
        function obj = setValues(obj, basis)
            obj.Values = basis.eval(obj.Nodes);
            obj.NormalizedModes = isa(basis,'mdemat.data.function.MaxwellHermiteBasis') && ...
                basis.Order == obj.Order && basis.Temperature == obj.Temperature && basis.NDims == obj.NDims;
            if ~obj.NormalizedModes
                % Retain low-order custom-element construction with the same
                % physical measure, but never invent an unrepresentable view.
                obj.WeightedBasis = obj.Values.*sqrt(obj.Weights);
            end
        end
        function matrix = gram(obj)
            matrix = conj(obj.WeightedBasis)*obj.WeightedBasis.';
        end
        function moments = projectRatio(obj, ratio)
            %PROJECTRATIO Moments of F=M_T*g; rows of numeric g are nodes.
            obj.requireNormalizedModes();
            if isa(ratio,'function_handle'), ratio = ratio(obj.Nodes).'; end
            assert(isnumeric(ratio) && ismatrix(ratio) && size(ratio,1) == obj.NPoints && ...
                all(isfinite(ratio),'all'), 'mdemat:fem:HermiteSampleShape', ...
                'Supply finite ratio samples with one row per quadrature node.');
            ratio = double(ratio);
            scaled = exp(0.5*obj.LogProbabilityWeights(:)).*ratio;
            moments = obj.WeightedBasis*scaled;
        end
        function value = innerProduct(obj, left, right)
            %INNERPRODUCT Physical integral of conjugate(f_left)*f_right/M_T.
            obj.requireCoefficients(left); obj.requireCoefficients(right);
            left = double(left); right = double(right);
            if obj.NormalizedModes, value = left'*right;
            else, value = left'*obj.gram()*right; end
        end
        function value = physicalMoments(obj, coefficients, powers)
            %PHYSICALMOMENTS Return integral(v^alpha*F dv), one alpha per row.
            obj.requireNormalizedModes(); obj.requireCoefficients(coefficients);
            assert(isnumeric(powers) && isreal(powers) && ismatrix(powers) && ...
                size(powers,2) == obj.NDims && all(isfinite(powers),'all') && ...
                all(powers >= 0 & powers == fix(powers),'all'), ...
                'mdemat:fem:HermiteMomentOrder', 'Moment powers require one nonnegative integer per axis.');
            % Gaussian integration by parts gives, for k-n=2*r>=0,
            % E[Z^k h_n(Z)]=k!/(2^r*r!*sqrt(n!)); otherwise it is zero.
            % This is exact for every supported moment order, independently
            % of the element's finite quadrature exactness degree.
            degrees = obj.ModeIndices-1;
            coefficients = double(coefficients);
            value = zeros(size(powers,1),size(coefficients,2));
            for moment = 1:size(powers,1)
                residual = powers(moment,:)-degrees;
                valid = all(residual>=0 & mod(residual,2)==0,2);
                half = residual(valid,:)/2;
                logarithms = sum(0.5*powers(moment,:)*log(obj.Temperature) ...
                    +gammaln(powers(moment,:)+1)-half*log(2) ...
                    -gammaln(half+1)-0.5*gammaln(degrees(valid,:)+1),2);
                for field = 1:size(coefficients,2)
                    terms = coefficients(valid,field);
                    nonzero = terms~=0;
                    if ~any(nonzero), continue; end
                    terms = terms(nonzero);
                    scale = max(abs(real(terms)),abs(imag(terms)));
                    normalized = terms./scale;
                    radius = abs(normalized);
                    logs = logarithms(nonzero)+log(scale)+log(radius);
                    pivot = max(logs);
                    total = sum((normalized./radius).*exp(logs-pivot));
                    % Scale real/imaginary parts separately: a finite complex
                    % value can have an unrepresentable Euclidean magnitude.
                    realPart = sign(real(total))*exp(pivot+log(abs(real(total))));
                    imaginaryPart = sign(imag(total))*exp(pivot+log(abs(imag(total))));
                    if imaginaryPart==0, value(moment,field)=realPart;
                    else, value(moment,field)=complex(realPart,imaginaryPart); end
                end
            end
            assert(all(isfinite(value),'all'), 'mdemat:fem:HermiteMomentRange', ...
                'The requested physical moment exceeds the finite output range.');
        end
    end
    methods (Access = private)
        function requireNormalizedModes(obj)
            assert(obj.NormalizedModes,'mdemat:fem:UnsupportedHermiteBasis', ...
                'This fused operation requires the configured normalized physical Hermite modes.');
        end
        function requireCoefficients(obj, value)
            assert(isnumeric(value) && ismatrix(value) && size(value,1) == size(obj.WeightedBasis,1) && ...
                all(isfinite(value),'all'), 'mdemat:fem:HermiteCoefficientShape', ...
                'Coefficients require one row per Hermite mode.');
        end
    end
end
