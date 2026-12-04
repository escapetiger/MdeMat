classdef MultiLevelIntegrator < handle
    % MULTILEVELINTEGRATOR Multi-level integrator with Richardson
    % extrapolation.
    %
    %   MultiLevelIntegrator implements multi-level numerical integration
    %   using an array of Integrator objects at different refinement
    %   levels. It supports Richardson extrapolation to achieve higher
    %   accuracy by combining results from multiple levels with known
    %   convergence rates.
    %
    %   The class manages a collection of Integrator objects, each
    %   operating at different resolutions, and provides methods for
    %   setting up multi-level integration points, evaluating functions at
    %   all levels, and computing extrapolated results.
    %
    % See also:
    %   mdemat.common.integrate.Integrator, mdemat.data.geometry.Orthotope
    
    properties
        Integrators % Array of Integrator objects, one per level
    end
    
    properties (Dependent)
        NLevels % Number of refinement levels
        Nodes % Integration nodes
        Weights % Integration weights
    end
    
    methods
        function set.Integrators(obj, values)
            % Each level owns an independent mutable sample workspace.
            % Rule configurations agree; arbitrary mixed rules do not have
            % the common-measure/refinement contract used by this class.
            if ~isa(values,'mdemat.common.integrate.Integrator') || ...
                    isempty(values) || ~isvector(values)
                error('mdemat:quadrature:InvalidLevels', ...
                    'Provide a nonempty vector of Integrator workspaces.');
            end
            values = reshape(values,1,[]);
            first = values(1).Rule;
            identity=first.configurationIdentity();
            for level = 1:numel(values)
                rule=values(level).Rule;
                if ~isscalar(rule)||~isequaln(identity,rule.configurationIdentity())
                    error('mdemat:quadrature:IncompatibleLevels', ...
                        'Every integration level must use the same mathematical rule configuration.');
                end
                for previous = 1:level-1
                    if values(level) == values(previous)
                        error('mdemat:quadrature:AliasedLevels', ...
                            'Each level must own a distinct sample workspace.');
                    end
                end
            end
            obj.Integrators = values;
        end

        function n = get.NLevels(obj)
            % GET.NLEVELS Returns the number of refinement levels.
            
            n = numel(obj.Integrators);
        end

        function X = get.Nodes(obj)
            n = obj.NLevels;
            X = cell(1, n);
            for i = 1:n
                X{i} = obj.Integrators(i).Nodes;
            end
        end

        function X = get.Weights(obj)
            n = obj.NLevels;
            X = cell(1, n);
            for i = 1:n
                X{i} = obj.Integrators(i).Weights;
            end
        end
    end
    
    methods
        function obj = MultiLevelIntegrator(rule, options)
            % MULTILEVELINTEGRATOR Construct a MultiLevelIntegrator.
            %
            %   obj = MultiLevelIntegrator(rule) creates an multi-level
            %   integrator.
            %
            %   obj = MultiLevelIntegrator(rule, nLevels=nLevels) creates a
            %   multi-level integrator with the specified number of levels.
            
            arguments
                rule mdemat.common.integrate.IntegrationRule
                options.nLevels(1, 1) {mustBeFinite, mustBePositive, mustBeInteger} = 2
            end
            
            obj.Integrators = arrayfun(@(i) mdemat.common.integrate.Integrator(rule), 1:options.nLevels);
        end
        
        function identity=algorithmIdentity(obj)
            version=obj.algorithmVersion();
            validateattributes(version,{'double'},{'real','finite','scalar','integer','positive'});
            identity=struct('Class',class(obj),'AlgorithmVersion',version, ...
                'Configuration',struct('Levels',obj.NLevels, ...
                'Rule',obj.Integrators(1).Rule.algorithmIdentity(),'Parameters',obj.configurationParameters()));
        end

        function newObj = copy(obj)
            % COPY Create a deep copy of the multi-level integrator.
            %
            %   newObj = copy(obj) creates a new MultiLevelIntegrator
            %   object with the same geometry, number of levels, and
            %   integrator configurations as the original object. All
            %   integrator data including nodes, weights, and values are
            %   copied.
            
            arguments
                obj mdemat.common.integrate.MultiLevelIntegrator
            end
            
            newObj=obj.createCopy();
            if ~strcmp(class(newObj),class(obj))||newObj==obj||~isequaln(newObj.algorithmIdentity(),obj.algorithmIdentity())
                error('mdemat:quadrature:InvalidCopy','createCopy must return an independent instance of the same concrete class.');
            end
            newObj.Integrators = arrayfun(@(child) child.copy(),obj.Integrators);
        end
        
        function obj = setPoints(obj, geometry, np)
            % SETPOINTS Set up multi-level integration points.
            %
            %   obj = setPoints(obj, geometry, np) generates
            %   multi-level integration points using the specified number
            %   of points @a np. Currently
            %   supports Orthotope geometries.
            
            arguments
                obj mdemat.common.integrate.MultiLevelIntegrator
                geometry mdemat.data.geometry.Geometry
                np {mustBeNumeric, mustBeReal, mustBeFinite, mustBeVector, mustBePositive, mustBeInteger}
            end
            
            assert(all(isa(geometry, 'mdemat.data.geometry.Orthotope'), 'all'), ...
                'mdemat:common:quadrature:MultiLevelIntegrator:InvalidGeometry', '%s', 'Multilevel refinement requires an orthotope.');
            info = obj.Integrators(1).Rule.measureInfo();
            if obj.NLevels > 1 && ~info.CompositeSubdivision
                error('mdemat:quadrature:IncompatibleCompositeMeasure', ...
                    'This rule integrates one global %s measure and cannot be split into box measures.', info.Kind);
            end
            counts = double(np(:).');
            if isscalar(counts), counts = repmat(counts, 1, geometry.NDims); end
            total = prod(counts)*2^(geometry.NDims*(obj.NLevels-1));
            if ~isfinite(total) || total > (256*1024^2)/(16*(geometry.NDims+2)*obj.NLevels)
                error('mdemat:quadrature:PointBudget', 'Composite quadrature exceeds the 256 MiB workspace budget.');
            end
            obj.setPointsOnOrthotope(geometry, np);
        end
        
        function obj = setValues(obj, func)
            % SETVALUES Evaluate function at all integration levels.
            %
            %   obj = setValues(obj, func) evaluates the specified function
            %   at the integration nodes for all levels and stores the
            %   results in each integrator's Values property.
            
            arguments
                obj mdemat.common.integrate.MultiLevelIntegrator
                func {mustBeFunction}
            end
            
            replacement = arrayfun(@(child) child.copy(),obj.Integrators);
            for i = 1:obj.NLevels, replacement(i).setValues(func); end
            obj.Integrators = replacement;
        end
        
        function obj = addWeightFunction(obj, weightFunc)
            % ADDWEIGHTFUNCTION Apply weight function to all levels.
            %
            %   obj = addWeightFunction(obj, weightFunc) multiplies the
            %   integration weights by the specified weight function
            %   evaluated at the integration nodes for all levels.
            
            arguments
                obj mdemat.common.integrate.MultiLevelIntegrator
                weightFunc {mustBeFunction}
            end
            
            replacement = arrayfun(@(child) child.copy(),obj.Integrators);
            for i = 1:obj.NLevels, replacement(i).addWeightFunction(weightFunc); end
            obj.Integrators = replacement;
        end
        
        function I = integrate(obj, func, options)
            % INTEGRATE Compute integral using multi-level extrapolation.
            %
            %   I = integrate(obj) integrates using stored function values
            %   from all levels and applies Richardson extrapolation.
            %
            %   I = integrate(obj, func) evaluates the specified function
            %   at all integration levels and computes the extrapolated
            %   integral.
            %
            %   I = integrate(obj, func, levelIndex=levelIndex) computes
            %   the integral using only the specified level.
            %   useExtrapolation=true assumes an even-power error expansion
            %   I(h)=I+c_2*h^2+c_4*h^4+... and successive mesh halving.
            
            arguments
                obj mdemat.common.integrate.MultiLevelIntegrator
                func = []
                options.levelIndex {mustBePositive, mustBeInteger} = []
                options.useExtrapolation(1, 1) {mustBeNumericOrLogical} = false
            end
            
            if ~isempty(func)
                mustBeFunction(func);
            end
            if ~isempty(options.levelIndex)
                assert(all(isscalar(options.levelIndex) && ...
                    options.levelIndex <= obj.NLevels, 'all'), ...
                    'mdemat:common:quadrature:MultiLevelIntegrator:InvalidLevel', '%s', 'Requested integration level is unavailable.');
                I = obj.Integrators(options.levelIndex).integrate(func);
                return;
            end

            if options.useExtrapolation&&~obj.requiresAllLevels()
                % The convenience entry delegates to the same concrete method.
                method=mdemat.common.integrate.RichardsonIntegrator( ...
                    obj.Integrators(1).Rule,nLevels=obj.NLevels);
                method.Integrators=obj.Integrators;
                I=method.integrate(func);return;
            end
            if obj.NLevels==1||~obj.requiresAllLevels()
                I=obj.Integrators(end).integrate(func);return;
            end
            estimates=cell(obj.NLevels,1);
            for level=1:obj.NLevels,estimates{level}=obj.Integrators(level).integrate(func);end
            I=obj.combineEstimates(estimates);
        end
    end

    methods (Access = protected)
        function version=algorithmVersion(~),version=1;end
        function parameters=configurationParameters(~),parameters=struct();end
        function value=createCopy(obj)
            if ~strcmp(class(obj),'mdemat.common.integrate.MultiLevelIntegrator') %#ok<STISA> A derived method supplies its trusted constructor.
                error('mdemat:quadrature:CopyOverrideRequired','A derived multilevel method implements createCopy.');
            end
            value=mdemat.common.integrate.MultiLevelIntegrator(obj.Integrators(1).Rule,nLevels=obj.NLevels);
        end
        function yes=requiresAllLevels(~),yes=false;end
        function value=combineEstimates(~,estimates),value=estimates{end};end
        function obj = setPointsOnOrthotope(obj, orthotope, np)
            % SETPOINTSONORTHOTOPE Set points for Orthotope geometry.

            replacement = arrayfun(@(child) child.copy(),obj.Integrators);
            for level = 1:obj.NLevels
                [nodes, weights] = obj.setPointsOnOrthotopeImpl(level, orthotope, np);
                replacement(level).setData(nodes, weights);
            end
            obj.Integrators = replacement;
        end
        
        function [X, w] = setPointsOnOrthotopeImpl(obj, level, orthotope, np)
            % SETPOINTSONORTHOTOPEIMPL Implementation of refined
            % integration points for Orthotope geometry.
            
            nd = orthotope.NDims;
            if level == 1
                rule = obj.Integrators(level).Rule;
                [X, w] = rule.generate(orthotope, np);
            else
                a = orthotope.Lower;
                b = orthotope.Upper;
                m = 2^nd;
                c = a/2+b/2;
                X0 = cell(1, m);
                w0 = cell(1, m);
                for j = 1:m
                    t = dec2bin(j - 1, nd) - '0';
                    p = a .* (1 - t) + c .* t;
                    q = c .* (1 - t) + b .* t;
                    bbox = [p(:).'; q(:).'];
                    g = mdemat.data.geometry.Orthotope(bbox(:));
                    [X0{j}, w0{j}] = obj.setPointsOnOrthotopeImpl(level - 1, g, np);
                end
                X = [X0{:}];
                w = [w0{:}];
            end
        end
    end
end
