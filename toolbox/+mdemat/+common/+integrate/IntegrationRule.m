classdef IntegrationRule < handle
    % INTEGRATIONRULE Base class for all integration rules.
    %
    %   IntegrationRule provides a common interface for all numerical
    %   integration methods. This abstract class defines the basic
    %   structure and required methods that must be implemented by concrete
    %   integration rule subclasses.
    %
    %   The class defines two fundamental operations: interior domain
    %   integration and boundary integration. Concrete subclasses must
    %   implement the generate method for domain integration, while
    %   generateOnBoundary is optional depending on the specific rule.
    %
    % See also:
    %   mdemat.common.integrate.OrthotopeRule, mdemat.common.integrate.SphereRule

    properties (SetAccess = private)
        NDims % Number of dimensions supported by this rule
    end

    methods
        function obj = IntegrationRule(nDims)
            % INTEGRATIONRULE Construct an instance of IntegrationRule.
            %
            %   obj = IntegrationRule(nDims) creates an integration rule
            %   instance that supports up to @a nDims dimensions.

            arguments
                nDims (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger}
            end

            obj.NDims = nDims;
        end

        function [X, w] = generate(obj, geometry, np, options)
            % GENERATE Generate integration points and weights.
            %
            %   [X, w] = generate(obj, geometry, np) generates integration
            %   points @a X and weights @a w within the geometric domain @a
            %   geometry using @a np points.

            arguments
                obj mdemat.common.integrate.IntegrationRule
                geometry (1, 1) mdemat.data.geometry.Geometry
                np {mustBeNumeric, mustBeReal, mustBeFinite, mustBeVector, mustBePositive, mustBeInteger}
                options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
            end

            assert(all(obj.NDims == geometry.NDims, 'all'), ...
                'mdemat:common:quadrature:IntegrationRule:InvalidInput', ['Integration rule supports %d', ...
                ' dimensions, but geometry has %d dimensions.'], ...
                obj.NDims, geometry.NDims);

            counts=obj.pointCounts(np);
            if ~isnumeric(counts)||~isrow(counts)||isempty(counts)||~isreal(counts)|| ...
                    any(~isfinite(counts)|counts<1|counts~=fix(counts))
                error('mdemat:quadrature:PointCountStage','The rule declares a nonempty row of finite positive integer counts.');
            end
            count = 1;
            for factor = counts
                if factor > flintmax || count > flintmax/factor
                    error('mdemat:quadrature:PointBudget', 'Point count exceeds exact integer capacity.');
                end
                count = count*factor;
            end
            % Tensor grids and output coordinate/weight buffers coexist.
            if count > options.maxBytes/(8*(2*obj.NDims+4))
                error('mdemat:quadrature:PointBudget', 'Quadrature tensor exceeds maxBytes.');
            end
            workspace=obj.workspaceBytes(counts);
            if ~isnumeric(workspace)||~isscalar(workspace)||~isreal(workspace)||isnan(workspace)||workspace<0
                error('mdemat:quadrature:WorkspaceBudget','The rule must declare a nonnegative workspace estimate.');
            end
            if workspace>options.maxBytes
                error('mdemat:quadrature:WorkspaceBudget','Canonical quadrature workspace exceeds maxBytes.');
            end
            [X, w] = obj.generateImpl(geometry, counts);
            data = mdemat.data.sample.quadratureData(X, w);
            X = data.Nodes; w = data.Weights;
        end
    end

    methods
        function identity=algorithmIdentity(obj)
            version=obj.algorithmVersion();
            validateattributes(version,{'double'},{'real','finite','scalar','integer','positive'});
            identity=struct('Class',class(obj),'AlgorithmVersion',version, ...
                'Configuration',obj.configurationIdentity());
        end
        function value=copy(obj)
            value=obj.createCopy();
            if ~strcmp(class(value),class(obj))||value==obj||~isequaln(value.algorithmIdentity(),obj.algorithmIdentity())
                error('mdemat:quadrature:InvalidCopy','Rule copies preserve concrete type and mathematical configuration.');
            end
        end
        function identity=configurationIdentity(obj)
            %CONFIGURATIONIDENTITY Immutable mathematics, excluding caches.
            % A subclass with additional mathematical parameters extends
            % configurationParameters; private properties are never guessed.
            parameters=obj.configurationParameters();
            if ~plainConfiguration(parameters)
                error('mdemat:quadrature:RuleConfiguration','Rule identity must contain only ordinary value data.');
            end
            identity=struct('Type',class(obj),'Dimensions',obj.NDims, ...
                'Measure',obj.measureInfo(),'Parameters',parameters);
        end
        function info = measureInfo(~)
            %MEASUREINFO The mathematical measure, not an error certificate.
            info = struct('Kind', 'Lebesgue', 'Coordinates', 'cartesian', ...
                'CompositeSubdivision', true, 'Normalized', false);
        end
    end

    methods (Access=protected)
        function version=algorithmVersion(~),version=1;end
        function value=createCopy(obj)
            builtins={'mdemat.common.integrate.GaussLegendreRule','mdemat.common.integrate.GaussLobattoRule', ...
                'mdemat.common.integrate.GaussHermiteRule','mdemat.common.integrate.ClosedNewtonCotesRule', ...
                'mdemat.common.integrate.PeriodicTrapezoidalRule','mdemat.common.integrate.GaussTrapezoidalRule', ...
                'mdemat.common.integrate.LebedevRule','mdemat.common.integrate.MonteCarloOrthotopeRule', ...
                'mdemat.common.integrate.MonteCarloSphereRule'};
            if ~ismember(class(obj),builtins)
                error('mdemat:quadrature:CopyOverrideRequired','A derived rule implements createCopy for its trusted constructor.');
            end
            value=mdemat.common.integrate.restoreRepresentation(mdemat.common.integrate.describeRepresentation(obj));
        end
        function counts=pointCounts(~,np)
            % Family-local count interpretation used by budget validation.
            counts=double(np(:).');
        end
        function bytes=workspaceBytes(~,~)
            % Extra canonical arrays, apart from tensor/output buffers.
            bytes=0;
        end
        function parameters=configurationParameters(~)
            parameters=struct();
        end
    end

    methods (Static, Access = protected)
        function [nodes, weights] = mapInterval(nodes, weights, lower, upper)
            % Map unit-interval values without overflowing upper-lower first.
            if ~isfinite(lower) || ~isfinite(upper) || lower > upper
                error('mdemat:quadrature:Interval', 'This rule requires finite ordered bounds.');
            end
            nodes = (1-nodes)*lower+nodes*upper;
            weights = (2*weights)*(upper/2-lower/2);
            if any(~isfinite(nodes), 'all') || any(~isfinite(weights), 'all')
                error('mdemat:quadrature:Range', 'Mapped quadrature values exceed the numeric range.');
            end
        end
    end

    methods (Abstract, Access = protected)
        % GENERATEIMPL Implementation of integration point generation.
        [X, w] = generateImpl(obj, geometry, np)
    end
end
function yes=plainConfiguration(value)
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    yes=true;
elseif iscell(value)
    yes=all(cellfun(@plainConfiguration,value),'all');
elseif isstruct(value)
    yes=all(cellfun(@plainConfiguration,struct2cell(value)),'all');
else
    yes=false;
end
end
