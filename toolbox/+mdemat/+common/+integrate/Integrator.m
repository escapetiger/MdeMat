classdef Integrator < handle
    % INTEGRATOR Unified numerical integrator with data storage.
    %
    %   Integrator combines integration point generation, function
    %   evaluation storage, and integration computation in a single
    %   cohesive interface. It manages nodes, weights, function values,
    %   and partial derivatives for efficient numerical integration.
    %
    % See also:
    %   mdemat.data.geometry.Geometry

    properties (SetAccess = private)
        Rule % Immutable rule configuration, shared safely by copies
    end
    properties (Dependent)
        Nodes % Integration nodes (NDims x NPoints)
        Weights % Integration weights (1 x NPoints)
        Values % Function values (NCodims x NPoints)
        Partials % Partial derivatives (cell of NCodims x NPoints x NPartialsPerOrder)
    end

    properties (Access=private)
        StoredNodes = []
        StoredWeights = []
        StoredValues = []
        StoredPartials = []
    end

    properties (Dependent)
        NDims % Number of spatial dimensions
        NPoints % Number of integration points
        NPartials % Number of partial derivatives
        DerivOrder % Maximum derivative order
        NCodims % Number of function components
    end

    methods
        function obj = Integrator(rule)
            % INTEGRATOR Construct an integrator.
            %
            %   obj = Integrator(rule) creates an integrator with
            %   pre-computed integration points.

            arguments
                rule (1,1) mdemat.common.integrate.IntegrationRule
            end

            obj.Rule = rule;
            obj.Nodes = [];
            obj.Weights = [];
            obj.Values = [];
            obj.Partials = [];
        end

        function value=get.Nodes(obj),value=obj.StoredNodes;end
        function value=get.Weights(obj),value=obj.StoredWeights;end
        function value=get.Values(obj),value=obj.StoredValues;end
        function value=get.Partials(obj),value=obj.StoredPartials;end

        function set.Nodes(obj, nodes)
            if ~isnumeric(nodes) || ~isfloat(nodes) || ~ismatrix(nodes) || ~isreal(nodes) || ...
                    (size(nodes,2)>0 && size(nodes,1)==0) || any(~isfinite(nodes), 'all')
                error('mdemat:quadrature:NodeShape', 'Nodes must be finite real floating-point coordinate-by-point values.');
            end
            obj.StoredNodes = nodes;
            if numel(obj.Weights) ~= size(nodes,2)
                % A new point count cannot retain the old functional.
                % Direct Nodes-then-Weights initialization remains valid.
                obj.Weights = [];
            end
            % Samples depend on Nodes; empty setters do not read other state.
            obj.Values = [];
            obj.Partials = [];
        end
        function set.Weights(obj, weights)
            if ~isnumeric(weights) || ~isfloat(weights) || ~isreal(weights) || ...
                    (~isempty(weights) && ~isvector(weights)) || any(~isfinite(weights), 'all')
                error('mdemat:quadrature:WeightShape', 'Weights must be a finite real floating-point vector.');
            end
            if ~isempty(weights) && numel(weights) ~= size(obj.Nodes,2)
                error('mdemat:quadrature:WeightShape', 'Provide one weight per stored node.');
            end
            obj.StoredWeights = reshape(weights, 1, []);
            if isempty(weights)
                obj.Values = [];
                obj.Partials = [];
            end
        end
        function set.Values(obj, values)
            if ~isempty(values) || ~isequal(size(values),[0,0])
                values = obj.validateValues(values);
            end
            if ~isempty(values) && ~isempty(obj.Partials) && ...
                    size(values,1) ~= size(obj.Partials{1},1)
                error('mdemat:quadrature:PartialShape', ...
                    'Values and derivative tables must have the same component axis.');
            end
            obj.StoredValues = values;
        end
        function set.Partials(obj, values)
            if ~isempty(values)
                if ~iscell(values) || ~isvector(values)
                    error('mdemat:quadrature:PartialShape', 'Derivative data must be a cell vector.');
                end
                components = [];
                if ~isempty(obj.Values), components = size(obj.Values,1); end
                for index = 1:numel(values)
                    value = values{index};
                    % NPoints reads Weights only; this does not call another setter.
                    if ~isnumeric(value) || ndims(value)>3 || size(value, 2) ~= obj.NPoints || ...
                            size(value,3)<1 || any(~isfinite(value), 'all')
                        error('mdemat:quadrature:PartialShape', 'Each derivative has components-by-points-by-partials layout.');
                    end
                    if isempty(components), components = size(value,1); end
                    if size(value,1) ~= components
                        error('mdemat:quadrature:PartialShape', ...
                            'Every derivative order must share the sampled component axis.');
                    end
                end
            end
            obj.StoredPartials = values;
        end
        function obj = setData(obj, nodes, weights)
            %SETDATA Commit an entire validated quadrature and discard samples.
            data = mdemat.data.sample.quadratureData(nodes, weights);
            obj.Nodes = data.Nodes;
            obj.Weights = data.Weights;
        end

        function identity=algorithmIdentity(obj)
            version=obj.algorithmVersion();
            validateattributes(version,{'double'},{'real','finite','scalar','integer','positive'});
            identity=struct('Class',class(obj),'AlgorithmVersion',version, ...
                'Configuration',struct('Rule',obj.Rule.algorithmIdentity(),'Parameters',obj.configurationParameters()));
        end

        function newObj = copy(obj)
            % COPY Independent mutable sample workspace; share immutable Rule.
            %
            %   newObj = copy(obj) creates a new Integrator object with
            %   the same nodes, weights, values, and partial derivatives
            %   as the original object.

            arguments
                obj mdemat.common.integrate.Integrator
            end

            newObj=obj.createCopy();
            if ~strcmp(class(newObj),class(obj))||newObj==obj||~isequaln(newObj.algorithmIdentity(),obj.algorithmIdentity())
                error('mdemat:quadrature:InvalidCopy','createCopy must return an independent instance of the same concrete class.');
            end
            % The source backing arrays already satisfy the public setter
            % invariants. Native value assignment preserves copy-on-write
            % without rescanning the entire basis table for every view.
            newObj.StoredNodes=obj.StoredNodes;newObj.StoredWeights=obj.StoredWeights;
            newObj.StoredValues=obj.StoredValues;newObj.StoredPartials=obj.StoredPartials;
        end

        function obj = setPoints(obj, geometry, np)
            % SETPOINTS Generate integration points using geometry.
            %
            %   obj = setPoints(obj, geometry, np) sets @a np integration
            %   nodes and weights on the specified geometry @geometry.

            arguments
                obj mdemat.common.integrate.Integrator
                geometry mdemat.data.geometry.Geometry
                np{mustBePositive, mustBeInteger}
            end

            [nodes, weights] = obj.Rule.generate(geometry, np);
            obj.setData(nodes, weights);
        end

        function obj = setBoundaryPoints(obj, geometry, np)
            % SETBOUNDARYPOINTS Set physical face quadrature, including traces.
            %   A collapsed orthotope describes a face with its intrinsic
            %   surface measure; setPoints instead uses ambient volume.
            arguments
                obj mdemat.common.integrate.Integrator
                geometry mdemat.data.geometry.Orthotope
                np {mustBeVector, mustBePositive, mustBeInteger}
            end
            assert(isa(obj.Rule, 'mdemat.common.integrate.OrthotopeRule'), ...
                'MdeMat:Quadrature:UnsupportedBoundaryRule', ...
                'Axis-aligned face quadrature requires an orthotope rule.');
            [nodes, weights] = obj.Rule.generateOnBoundary(geometry, np);
            obj.setData(nodes, weights);
        end

        function obj = setValues(obj, func, options)
            % SETVALUES Evaluate function at integration points.
            %
            %   obj = setValues(obj, func) evaluates function at the stored
            %   integration nodes and stores the results in the Values
            %   property.
            %
            %   obj = setValues(obj, func, nodes=nodes) evaluates function
            %   at the specified nodes instead of the stored nodes.

            arguments
                obj mdemat.common.integrate.Integrator
                func{mustBeFunction}
                options.nodes{mustBeNumeric} = obj.Nodes
            end

            assert(all(~isempty(options.nodes), 'all'), 'mdemat:common:quadrature:Integrator:InvalidState', ...
                '%s', 'Integration nodes must be set before evaluating function.');

            if isa(func, 'mdemat.data.function.Function')
                values = func.eval(options.nodes);
            else
                values = func(options.nodes);
            end
            if isempty(values) && size(values,2) ~= obj.NPoints
                error('mdemat:common:quadrature:Integrator:InvalidValueShape', ...
                    'Function values must have one column per node.');
            end
            obj.Values = values;
        end

        function obj = setPartials(obj, func, order, options)
            % SETPARTIALS Compute partial derivatives at integration
            % points.
            %
            %   obj = setPartials(obj, func, order) computes partial
            %   derivatives up to the specified order at the stored
            %   integration nodes.
            %
            %   obj = setPartials(obj, func, order, nodes=nodes) computes
            %   partial derivatives at the specified nodes instead of the
            %   stored nodes.

            arguments
                obj mdemat.common.integrate.Integrator
                func{mustBeFunction}
                order(1, 1) {mustBePositive, mustBeInteger}
                options.nodes{mustBeNumeric} = obj.Nodes
            end

            assert(all(~isempty(options.nodes), 'all'), 'mdemat:common:quadrature:Integrator:InvalidState', ...
                '%s', 'Integration nodes must be set before evaluating function.');

            assert(isa(func, 'mdemat.data.function.Function'), ...
                'mdemat:common:quadrature:Integrator:InvalidFunction', ...
                'Partial derivatives require a Function with a derivative implementation.');
            % Differentiate the stored coordinate chart, not an ambient
            % dimension inferred from a sphere rule. Commit only on success.
            nd = size(options.nodes, 1);
            partials = cell(1, order);
            for k = 1:order
                M = mdemat.data.index.sumBoundedIndices(nd, nd+k, minSum=nd+k)-1;
                dY = cell(1, size(M, 1));
                for j = 1:size(M, 1)
                    dY{j} = func.diff(options.nodes, M(j, :));
                end
                partials{k} = cat(3, dY{:});
            end
            obj.Partials = partials;
        end

        function obj = addWeightFunction(obj, weightFunc)
            % ADDWEIGHTFUNCTION Apply weight function to integration
            % weights.
            %
            %   obj = addWeightFunction(obj, weightFunc) multiplies the
            %   integration weights by the specified weight function
            %   evaluated at the integration nodes. Supply finite real
            %   scalar/vector values; signed and zero weights are valid.
            %   Validate the complete candidate before committing. Cached
            %   function values and derivatives still refer to the same nodes.

            arguments
                obj mdemat.common.integrate.Integrator
                weightFunc{mustBeFunction}
            end

            assert(all(~isempty(obj.Nodes), 'all'), 'mdemat:common:quadrature:Integrator:InvalidState', ...
                '%s', 'Integration nodes must be set before applying weight function.');

            if isa(weightFunc, 'mdemat.data.function.Function')
                omega = weightFunc.eval(obj.Nodes);
            else
                omega = weightFunc(obj.Nodes);
            end
            if isscalar(omega)
                omega = repmat(omega, 1, obj.NPoints);
            end
            assert(all(isnumeric(omega) && isvector(omega) && ...
                numel(omega) == obj.NPoints, 'all'), ...
                'mdemat:common:quadrature:Integrator:InvalidWeightShape', '%s', 'Weight values must be scalar or one per node.');
            omega = reshape(omega, 1, obj.NPoints);
            factors = mdemat.data.sample.quadratureData(obj.Nodes, omega);
            candidate = mdemat.data.sample.quadratureData( ...
                obj.Nodes, obj.Weights .* factors.Weights);
            obj.Weights = candidate.Weights;
        end

        function I = integrate(obj, func)
            % INTEGRATE Evaluate integral using stored data or function.
            %
            %   I = integrate(obj) integrates using the stored function
            %   values. The Values property must be set first.
            %
            %   I = integrate(obj, func) evaluates the specified function
            %   at the integration nodes and computes the integral.

            arguments
                obj mdemat.common.integrate.Integrator
                func = []
            end

            assert(all(~isempty(obj.Nodes), 'all'), 'mdemat:common:quadrature:Integrator:InvalidState', ...
                '%s', 'Integration nodes must be set before integration.');

            assert(all(~isempty(obj.Weights), 'all'), 'mdemat:common:quadrature:Integrator:InvalidState', ...
                '%s', 'Integration weights must be set before integration.');

            if ~isempty(func)
                mustBeFunction(func);
            end
            if isempty(func)
                values = obj.Values;
            else
                if isa(func, 'mdemat.data.function.Function')
                    values = func.eval(obj.Nodes);
                else
                    values = func(obj.Nodes);
                end
            end

            assert(all(~isempty(values), 'all'), 'mdemat:common:quadrature:Integrator:InvalidState', ...
                '%s', 'No function values have been supplied.');
            values = obj.validateValues(values);
            mdemat.data.sample.quadratureData(obj.Nodes, obj.Weights);
            I = values * obj.Weights(:);
        end
    end

    methods (Access=protected)
        function version=algorithmVersion(~),version=1;end
        function parameters=configurationParameters(~),parameters=struct();end
        function value=createCopy(obj)
            if ~strcmp(class(obj),'mdemat.common.integrate.Integrator') %#ok<STISA> A derived workspace supplies its trusted constructor.
                error('mdemat:quadrature:CopyOverrideRequired','A derived workspace implements createCopy for its constructor/configuration.');
            end
            value=mdemat.common.integrate.Integrator(obj.Rule);
        end
    end

    methods (Access = private)
        function values = validateValues(obj, values)
            if isscalar(values), values = repmat(values, 1, obj.NPoints); end
            if ~isnumeric(values) || ~ismatrix(values) || size(values, 2) ~= obj.NPoints || ...
                    size(obj.Nodes,2) ~= obj.NPoints || ...
                    any(~isfinite(values), 'all')
                error('mdemat:common:quadrature:Integrator:InvalidValueShape', ...
                    'Use finite components-by-points values aligned with the stored quadrature.');
            end
        end
    end

    methods
        function n = get.NDims(obj)
            % GET.NDIMS Returns the number of spatial dimensions.

            n = obj.Rule.NDims;
        end

        function n = get.NPoints(obj)
            % GET.NPOINTS Returns the number of integration points.

            n=numel(obj.StoredWeights);
        end

        function n = get.NPartials(obj)
            % GET.NPARTIALS Returns the total number of partial derivatives.

            if isempty(obj.Partials)
                n = 0;
            else
                n = sum(cellfun(@(y) size(y, 3), obj.Partials));
            end
        end

        function order = get.DerivOrder(obj)
            % GET.DERIVORDER Returns the maximum derivative order.

            if obj.NPartials == 0 || obj.NDims == 0
                order = 0;
            else
                order = length(obj.Partials);
            end
        end

        function n = get.NCodims(obj)
            % GET.NCODIMS Returns the number of function components.

            if isempty(obj.Values)
                n = 0;
            else
                n = size(obj.Values, 1);
            end
        end
    end
end
