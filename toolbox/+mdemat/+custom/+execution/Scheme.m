classdef Scheme < handle
    %SCHEME Compose validated configuration with explicitly owned observers.
    %   config accepts a scalar struct patch or an explicit Config value.
    %   Struct patches use owner-declared keys; Config values may additionally
    %   declare extension pairs. Owner predicates always govern known keys.
    %   File values are overlaid by explicit values before validation.
    %
    %   Numerical bindings freeze when construction finishes. Config is a
    %   read-only plain snapshot; deferred defaults are checked by the
    %   operation that needs them. Supply missing inputs to a new instance.
    %   Observers and Observation remain independent of numerical bindings.
    %   Every concrete descendant constructor calls
    %   completeConstruction('qualified.ClassName') after setting its fields.
    %   setup/configure then see the complete leaf object, not a partial base.

    properties (Dependent, SetAccess = private)
        Configuration
        Config
        Derived
    end
    properties (SetAccess = private)
        Observers (1, 1) struct = struct('timer', [], 'visualizer', [])
        Observation (1, 1) struct
        LastRunReport (1, 1) struct = struct()
        LastStudyReport (1, 1) struct = struct()
    end
    properties (SetAccess = protected)
        DefaultExactField (1,1) string = "" % Model-owned scalar reference mapping
    end
    properties (Access = private)
        Stored = mdemat.utils.environment.Config()
        Working = mdemat.utils.environment.Config()
        DerivedValues (1, 1) struct = struct()
        WorkingDerived (1, 1) struct = struct()
        RuntimeValues (1, 1) struct = struct()
        IsLoading (1, 1) logical = false
        IsFrozen (1, 1) logical = false
        IsCompleting (1, 1) logical = false
        ConstructionOptions (1, 1) struct = struct()
        IsRunning (1, 1) logical = false
        IsStudying (1, 1) logical = false
        StudySolveAllowed (1, 1) logical = false
        GeneratedLayoutSession = []
        GeneratedLayouts = struct([])
        GeneratedLayoutRequest = struct([])
        PlotSamplingCache = struct()
    end

    methods
        function obj = Scheme(options)
            arguments
                options.file {mustBeTextScalar} = ''
                options.config = struct()
                options.observers (1, 1) struct = struct()
                options.observation (1, 1) struct = struct()
            end
            % Do not invoke overridable stages before the leaf constructor
            % has established its private parameters and resources.
            obj.Observation = observationDefaults();
            obj.ConstructionOptions = options;
            obj.completeConstruction('mdemat.custom.execution.Scheme');
        end

        function keys = modelConfigurationKeys(obj)
            %MODELCONFIGURATIONKEYS Mathematical inputs selected by this owner.
            keys = setdiff(fieldnames(obj.Configuration.toStruct()), ...
                obj.nonModelConfigurationKeys(), 'stable');
        end

        function identity=modelIdentity(obj)
            %MODELIDENTITY Owner-selected mathematical values and callback slots.
            config=obj.Configuration.toStruct();
            identity=mdemat.internal.checkpoint.checkpointConfiguration(config, ...
                modelKeys=obj.modelConfigurationKeys());
        end

        function value = get.Configuration(obj)
            obj.requireConstruction();
            if obj.IsLoading, value = obj.Working; else, value = obj.Stored; end
        end

        function value = get.Config(obj)
            obj.requireConstruction();
            if obj.IsLoading
                value = combine(obj.Working.toStruct(), obj.WorkingDerived);
            else
                value = obj.RuntimeValues;
            end
        end

        function value = get.Derived(obj)
            obj.requireConstruction();
            if obj.IsLoading, value = obj.WorkingDerived; else, value = obj.DerivedValues; end
        end

        function obj = addConfig(obj, name, options)
            %ADDCONFIG Register an owner default, including inherited override.
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                name {mustBeTextScalar}
                options.default = []
                options.validator = []
            end
            obj.requireUnfrozen();
            name = char(name);
            if isReserved(name)
                error('mdemat:execution:Scheme:ReservedKey', ...
                    'Key "%s" belongs to derived state or observer resources.', name);
            end
            obj.Stored = obj.Stored.define(name, options.default, options.validator, ...
                override=obj.Stored.has(name));
        end

        function obj = setConfig(obj, name, value)
            %SETCONFIG Update a declared key only while constructing a candidate.
            obj.requireUnfrozen();
            if obj.IsLoading
                obj.Working = obj.Working.set(name, value);
            else
                obj.Stored = obj.Stored.set(name, value);
                obj.refreshSnapshot();
            end
        end

        function value = getConfig(obj, name)
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                name {mustBeTextScalar}
            end
            values = obj.Config;
            name = char(name);
            if ~isfield(values, name)
                value = obj.Configuration.get(name);
                return;
            end
            value = values.(name);
        end

        function tf = hasConfig(obj, name)
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                name {mustBeTextScalar}
            end
            tf = obj.Configuration.has(name) || isfield(obj.Derived, char(name));
        end

        function validateConfig(obj, names)
            %VALIDATECONFIG Check only keys needed by the requested operation.
            if nargin < 2, obj.Configuration.validate(); else, obj.Configuration.validate(names); end
        end

        function setDerived(obj, name, value)
            obj.assertIdle('change derived bindings');
            obj.setModelDerived(name, value);
        end

        function obj = loadFromFile(obj, file)
            obj.load(file=file);
        end

        function obj = loadFromStruct(obj, config)
            obj.load(config=config);
        end

        function obj = load(obj, options)
            %LOAD Build and validate a candidate before committing its bindings.
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                options.file {mustBeTextScalar} = ''
                options.config = struct()
            end
            obj.requireConstruction();
            obj.assertIdle('load configuration or observer bindings');
            input = options.config;
            if ~isscalar(input) || ~(isstruct(input) || isa(input, 'mdemat.utils.environment.Config'))
                error('mdemat:execution:Scheme:InvalidConfiguration', ...
                    'config must be a scalar struct patch or Config value.');
            end
            candidate = obj.Stored;
            if isa(input, 'mdemat.utils.environment.Config')
                names = input.keys();
                for index = 1:numel(names)
                    name = names{index};
                    if ~candidate.has(name) && ~ismember(name, {'timer', 'visualizer'})
                        if isReserved(name)
                            error('mdemat:execution:Scheme:ReservedKey', ...
                                'Extension key "%s" is reserved.', name);
                        end
                        [value, predicate] = input.get(name);
                        candidate = candidate.define(name, value, predicate);
                    end
                end
                input = input.toStruct();
            end
            values = struct();
            if strlength(options.file) > 0
                values = mdemat.utils.environment.readConfig(options.file);
            end
            values = combine(values, input);
            observerValues = struct();
            for name = {'timer', 'visualizer'}
                if isfield(values, name{1})
                    observerValues.(name{1}) = values.(name{1});
                    values = rmfield(values, name{1});
                end
            end
            nextObservers = observerPatch(obj.Observers, observerValues);
            if obj.IsFrozen
                if ~isempty(fieldnames(values))
                    obj.requireUnfrozen();
                end
                obj.Observers = nextObservers;
                return;
            end
            if obj.IsLoading
                error('mdemat:execution:Scheme:NestedLoad', ...
                    'Configuration loads cannot recursively update their candidate.');
            end
            candidate = candidate.update(values);
            previousObservation = obj.Observation;
            previousObservers = obj.Observers;
            obj.Working = candidate;
            obj.WorkingDerived = obj.DerivedValues;
            obj.IsLoading = true;
            guard = onCleanup(@() obj.discardCandidate(previousObservation, previousObservers));
            obj.Observers = nextObservers;
            obj.configure();
            configureObservation(obj);
            obj.Stored = obj.Working;
            obj.DerivedValues = obj.WorkingDerived;
            obj.IsLoading = false;
            obj.refreshSnapshot();
            clear guard
        end

        function setObserver(obj, name, value)
            %SETOBSERVER Replace one explicit observer without changing numerics.
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                name {mustBeTextScalar}
                value
            end
            obj.assertIdle('replace an observer');
            if ~ismember(char(name), {'timer', 'visualizer'})
                error('mdemat:execution:Scheme:UnknownObserver', 'Unknown observer "%s".', name);
            end
            patch = struct();
            patch.(char(name)) = value;
            obj.Observers = observerPatch(obj.Observers, patch);
        end

        function value = getObserver(obj, name)
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                name {mustBeTextScalar}
            end
            name = char(name);
            if ~isfield(obj.Observers, name)
                error('mdemat:execution:Scheme:UnknownObserver', 'Unknown observer "%s".', name);
            end
            value = obj.Observers.(name);
        end

        function [plan,mesh]=plotSampling(obj,space,counts,showMesh)
            %PLOTSAMPLING Reuse owned immutable display geometry, never values.
            % The returned record remains copy-on-write isolated. Public FEM
            % sampling still validates its complete rule/space identity.
            arguments
                obj
                space (1,1) mdemat.common.fem.Space
                counts {mustBeNumeric,mustBeReal,mustBeVector,mustBePositive,mustBeInteger,mustBeFinite}
                showMesh (1,1) logical=true
            end
            key=struct('Space',space.Identity,'Element',space.Element.algorithmIdentity(), ...
                'Mass',space.Element.Mass,'Design',space.Element.Design, ...
                'Counts',reshape(counts,1,[]),'ClosedCells',true);
            if isa(space.Mesh,'mdemat.data.mesh.Triangulation')
                % Geometry is immutable, but periodic constraints may be
                % legally rebound without constructing a new Space. Keep
                % exactly that numeric state in the key, not a mesh copy.
                key.Periodicity=space.Mesh.Periodicity;
                key.FaceToFaceTable=space.Mesh.FaceToFaceTable;
                key.VertexToVertexTables=space.Mesh.VertexToVertexTables;
            end
            cache=obj.PlotSamplingCache;
            if isempty(fieldnames(cache))||~isequaln(cache.Key,key)
                cache=struct('Key',key,'Plan',mdemat.common.fem.interiorSamplingPlan(space,counts,closedCells=key.ClosedCells), ...
                    'Mesh',[],'MeshReady',false);
            end
            if showMesh&&~cache.MeshReady
                if space.NDims<=3
                    graph=space.Mesh.graphify();
                    if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
                    cache.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
                end
                cache.MeshReady=true;
            end
            obj.PlotSamplingCache=cache;
            plan=cache.Plan;mesh=[];
            if showMesh,mesh=cache.Mesh;end
        end

        function source=displayReferenceSource(obj)
            %DISPLAYREFERENCESOURCE A run-scoped source, never persisted code.
            style=mdemat.utils.visual.plotStyle();viewer=obj.getObserver('visualizer');
            if ~isempty(viewer)&&isvalid(viewer),style=viewer.Style;end
            source=struct('Fields',obj.displayReferenceFields(),'Label',"Analytic reference",'Kind',"analytic", ...
                'NumericStyle',mdemat.utils.visual.curveStyle(style,2,2,kind="scatter"), ...
                'Sample',@(request)obj.sampleDisplayReference(request));
        end

        function fields=displayReferenceFields(obj)
            %DISPLAYREFERENCEFIELDS Declare only explicitly configured sources.
            fields=strings(1,0);plot=obj.Observation.Plot;
            if any(strcmp(struct2cell(plot.DatasetTypes),'exact'))
                fields=reshape(string(fieldnames(plot.Exacts)),1,[]);
            end
            for name=reshape(string(fieldnames(plot.FixedData)),1,[])
                fixed=plot.FixedData.(name);
                if isstruct(fixed)&&isscalar(fixed)&&all(isfield(fixed,{'Time','Data'}))
                    fields=union(fields,reshape(string(fieldnames(fixed.Data)),1,[]),'stable');
                end
            end
        end

        function answer=sampleDisplayReference(obj,request)
            %SAMPLEDISPLAYREFERENCE Sample this model's declared live reference.
            % The requester supplies real physical points and accepted time.
            % Imported results never call this mathematical producer method.
            answer=[];plot=obj.Observation.Plot;types=struct2cell(plot.DatasetTypes);
            for name=reshape(string(fieldnames(plot.FixedData)),1,[])
                fixed=plot.FixedData.(name);
                if ~isstruct(fixed)||~isscalar(fixed)||~all(isfield(fixed,{'Time','Data'}))|| ...
                        ~isfield(fixed.Data,request.Field),continue;end
                if isempty(request.Time)||~matchingReferenceTime(fixed.Time,request.Time),continue;end
                sample=fixed.Data.(request.Field);index=find(sample.ComponentIds==request.Component,1);
                if isempty(index),continue;end
                sample.Values=sample.Values(index,:);sample.ComponentIds=1;
                label="Numerical reference (verified time)";if isfield(fixed,'Label'),label=string(fixed.Label);end
                answer=struct('Samples',sample,'Time',fixed.Time,'Label',label,'Kind',"numerical");return;
            end
            if ~any(strcmp(types,'exact'))||~isfield(plot.Exacts,request.Field)||isempty(request.Samples),return;end
            sample=request.Samples;
            if isfield(sample,'Coordinates'),coordinates=sample.Coordinates;
            else
                axes=sample.Axes;points=cell(size(axes));[points{:}]=ndgrid(axes{:});coordinates=zeros(numel(axes),numel(points{1}));
                for k=1:numel(axes),coordinates(k,:)=points{k}(:).';end
            end
            values=mdemat.custom.execution.previewReferenceValues(plot.Exacts.(request.Field),coordinates,request.Time);
            if request.Component<=size(values,1),answer=values(request.Component,:);end
        end

        function setObservation(obj, kind, patch)
            obj.assertIdle('change observation bindings');
            obj.setModelObservation(kind, patch);
        end

        function state = prepare(~, state)
            %PREPARE Rebuild owner caches using the unchanged accepted state.
            % Owners may construct assemblies and callbacks here. They must
            % preserve coefficients, histories, spaces and the accepted clock.
        end

        function state = initialize(obj, ~)
            error('mdemat:execution:Scheme:NotImplemented', ...
                'initialize is not implemented by %s.', class(obj));
        end

        function state = preStep(obj, ~)
            error('mdemat:execution:Scheme:NotImplemented', ...
                'preStep is not implemented by %s.', class(obj));
        end

        function state = step(obj, ~)
            error('mdemat:execution:Scheme:NotImplemented', ...
                'step is not implemented by %s.', class(obj));
        end

        function state = postStep(obj, ~)
            error('mdemat:execution:Scheme:NotImplemented', ...
                'postStep is not implemented by %s.', class(obj));
        end

        function state = finalize(~, state)
            %FINALIZE Optional numerical completion hook; output policy is external.
        end
    end

    methods
        function assertComponentIdentity(~,fine,coarse,field)
            %ASSERTCOMPONENTIDENTITY Ordinary fields have fixed column labels.
            % Model owners explicitly authorize any modal zero extension.
            if size(fine.Dofs.(field),2)~=size(coarse.Dofs.(field),2)
                error('mdemat:execution:assessState:ComponentBasis', ...
                    'Different component counts need an owner-defined embedding.');
            end
        end
    end

    methods (Hidden)
        function reporter=runtimeReporter(obj,settings,varargin)
            reporter=obj.createRuntimeReporter(settings,varargin{:});
        end
        function value=captureAcceptedStep(obj,state)
            value=struct('State',state.captureWorkspace(),'Method',obj.captureMethodWorkspace(), ...
                'RuntimeValues',obj.RuntimeValues,'DerivedValues',obj.DerivedValues);
        end
        function restoreAcceptedStep(obj,state,value)
            % Synchronous numeric rollback; external callback effects and IO
            % are deliberately outside this accepted-workspace contract.
            state.restoreWorkspace(value.State);
            obj.restoreMethodWorkspace(value.Method);
            obj.RuntimeValues=value.RuntimeValues;obj.DerivedValues=value.DerivedValues;
        end
        function validateAcceptedStep(~,state)
            fields=struct2cell(state.Dofs);
            if ~all(cellfun(@(x)isnumeric(x)&&all(isfinite(x),'all'),fields))
                error('mdemat:execution:InvalidCandidate','Every accepted numerical field must be finite.');
            end
        end
        function guard = executionScope(obj)
            obj.requireConstruction();
            %EXECUTIONSCOPE Reject reentrant execution without clearing user state.
            if obj.IsRunning || (obj.IsStudying && ~obj.StudySolveAllowed)
                error('mdemat:execution:ReentrantRun', 'This Scheme is already executing a run or study.');
            end
            obj.StudySolveAllowed = false;
            obj.IsRunning = true;
            guard = onCleanup(@() obj.releaseExecution());
        end

        function assertIdle(obj, operation)
            if obj.IsRunning || obj.IsStudying
                error('mdemat:execution:ReentrantMutation', ...
                    'Cannot %s during numerical execution or assessment.', operation);
            end
        end

        function guard = studyScope(obj)
            obj.requireConstruction();
            obj.assertIdle('start another study');
            obj.IsStudying = true;
            guard = onCleanup(@() obj.releaseStudy());
        end

        function storeStudyReport(obj, report)
            obj.LastStudyReport = report;
        end

        function storeRunReport(obj, report)
            obj.LastRunReport = report;
        end
    end

    methods (Access = protected, Sealed)
        function completeConstruction(obj, ownerClass)
            %COMPLETECONSTRUCTION Seal only the actual owner's constructor.
            % Each concrete constructor calls this after setting its own
            % fields. Parent constructors therefore never dispatch into an
            % incompletely initialized descendant.
            if ~strcmp(class(obj), ownerClass), return; end
            if obj.IsFrozen, return; end
            if obj.IsCompleting
                error('mdemat:execution:Scheme:NestedConstruction', ...
                    'Construction cannot recursively complete itself.');
            end
            obj.IsCompleting = true;
            guard = onCleanup(@() obj.releaseConstruction());
            options = obj.ConstructionOptions;
            obj.setup();
            obj.load(file=options.file, config=options.config);
            obj.Observers = observerPatch(obj.Observers, options.observers);
            names = fieldnames(options.observation);
            for index = 1:numel(names)
                obj.setObservation(names{index}, options.observation.(names{index}));
            end
            obj.bindConfiguredResources();
            obj.IsFrozen = true;
            obj.ConstructionOptions = struct();
            clear guard
        end

        function requireConstruction(obj)
            if ~obj.IsFrozen && ~obj.IsCompleting
                error('mdemat:execution:Scheme:ConstructionIncomplete', ...
                    ['The concrete Scheme constructor must call ' ...
                    'completeConstruction with its class name after setting its own fields.']);
            end
        end

    end

    methods (Access = protected)
        function bindConfiguredResources(~)
            % Concrete owners bind resources only after configuration succeeds.
        end

        function keys=nonModelConfigurationKeys(~)
            % Only policies explicitly declared by this owner are excluded.
            keys={'verbose'};
        end
        function reporter=createRuntimeReporter(obj,settings,varargin)
            reporter=mdemat.custom.execution.runtimeReport(settings,varargin{:},scheme=class(obj));
        end
        function value=captureMethodWorkspace(~),value=struct();end
        function restoreMethodWorkspace(~,value)
            if ~isstruct(value)||~isscalar(value)||~isempty(fieldnames(value))
                error('mdemat:execution:MethodWorkspace','Unknown method workspace.');
            end
        end
        function [state, report] = runStudyLevel(obj, state)
            % Internal single-use permission; assessment callbacks cannot run.
            if ~obj.IsStudying || obj.IsRunning
                error('mdemat:execution:ReentrantRun', 'A study level needs its idle owning study scope.');
            end
            obj.StudySolveAllowed = true;
            guard = onCleanup(@() obj.clearStudyPermission());
            [state, report] = obj.run(state);
        end


        function session = automaticVisualizer(obj)
            session = obj.Observers.visualizer;
            if isempty(session)
                session = mdemat.utils.visual.Visualizer(visible=string(get(groot, 'DefaultFigureVisible')));
                obj.Observers.visualizer = session;
            end
        end

        function bindGeneratedLayouts(obj, session, layouts)
            % Only replace an empty or still execution-owned specification.
            generated = ~isempty(obj.GeneratedLayoutSession) && ...
                isvalid(obj.GeneratedLayoutSession) && session == obj.GeneratedLayoutSession && ...
                isequaln(session.Layouts, obj.GeneratedLayouts);
            if ~isempty(session.Layouts) && ~generated, return; end
            if generated&&isequaln(layouts,obj.GeneratedLayoutRequest),return;end
            session.setLayouts(layouts);
            obj.GeneratedLayoutSession = session;
            obj.GeneratedLayouts = session.Layouts;
            obj.GeneratedLayoutRequest=layouts;
        end


        function setModelDerived(obj, name, value)
            %SETDERIVED Update derived workspace without changing model bindings.
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                name {mustBeTextScalar}
                value
            end
            name = char(name);
            if ~isvarname(name) || obj.Configuration.has(name) || ...
                    ismember(name, {'timer', 'visualizer', 'analyzer'})
                error('mdemat:execution:Scheme:ReservedKey', ...
                    'Derived key "%s" cannot replace a declared input or resource.', name);
            end
            if obj.IsLoading
                obj.WorkingDerived.(name) = value;
            else
                obj.DerivedValues.(name) = value;
                obj.refreshSnapshot();
            end
        end

        function setModelObservation(obj, kind, patch)
            %SETOBSERVATION Shallow-merge only supplied plot/analysis settings.
            arguments
                obj (1, 1) mdemat.custom.execution.Scheme
                kind {mustBeTextScalar}
                patch (1, 1) struct
            end
            switch lower(char(kind))
                case 'plot', kind = 'Plot';
                case 'analysis', kind = 'Analysis';
                case 'runtime', kind = 'Runtime';
                otherwise
                    error('mdemat:execution:Scheme:UnknownObservation', ...
                        'Observation kind must be plot, analysis or runtime.');
            end
            current = obj.Observation.(kind);
            if strcmp(kind, 'Runtime')
                obj.Observation.Runtime = mdemat.utils.analyze.progressSettings(combine(current, patch));
                return;
            end
            names = fieldnames(patch);
            for index = 1:numel(names)
                name = names{index};
                if ~isfield(current, name)
                    error('mdemat:execution:Scheme:UnknownObservationKey', ...
                        'Unknown %s setting "%s".', kind, name);
                end
                validateObservation(name, patch.(name));
                current.(name) = patch.(name);
            end
            obj.Observation.(kind) = current;
        end

        function prepareObservers(obj, ~)
            % Explicit run/converge operations opt in to observation resources.
            % Carry only the ordinary display resolution to accepted-result
            % previews; this never changes analysis, quadrature or the State.
            control=mdemat.common.execution.currentControl();
            if ~isempty(control)
                control.addVisualization('DisplayResolution',obj.Observation.Plot.PointsPerDimension);
                control.addVisualization('ReferenceSampler',obj.displayReferenceSource());
            end
            if isempty(obj.Observers.timer)
                obj.Observers.timer = mdemat.utils.analyze.Timer();
            end
            if ~isempty(obj.Observation.Plot.Modes) && isempty(obj.Observers.visualizer)
                obj.automaticVisualizer();
            end
        end

        function obj = setup(obj)
            obj.addConfig('verbose', default=0, ...
                validator=@(value) isnumeric(value) && isreal(value) && isscalar(value) && ...
                isfinite(value) && value >= 0);
        end

        function obj = configure(obj)
            % Subclasses normalize candidates and check cross-key constraints.
        end
    end

    methods (Access = private)
        function releaseConstruction(obj)
            obj.IsCompleting = false;
        end

        function clearStudyPermission(obj)
            obj.StudySolveAllowed = false;
        end

        function releaseStudy(obj)
            obj.IsStudying = false;
            obj.StudySolveAllowed = false;
        end

        function releaseExecution(obj)
            obj.IsRunning = false;
        end

        function requireUnfrozen(obj)
            if obj.IsFrozen
                error('mdemat:execution:Scheme:FrozenConfiguration', ...
                    'Numerical bindings are frozen. Configure and construct a new Scheme.');
            end
        end

        function refreshSnapshot(obj)
            obj.RuntimeValues = combine(obj.Stored.toStruct(), obj.DerivedValues);
        end

        function discardCandidate(obj, observation, observers)
            if obj.IsLoading
                obj.Observation = observation;
                obj.Observers = observers;
                obj.IsLoading = false;
            end
            obj.Working = mdemat.utils.environment.Config();
            obj.WorkingDerived = struct();
        end
    end
end

function result = combine(result, patch)
names = fieldnames(patch);
for index = 1:numel(names), result.(names{index}) = patch.(names{index}); end
end

function tf = isReserved(name)
tf = ismember(name, {'timer', 'visualizer', 'analyzer', 'bcType', ...
    'xId', 'vId', 'sId', 'titlePrefix', 'M', 'N'});
end

function observers = observerPatch(observers, patch)
names = fieldnames(patch);
for index = 1:numel(names)
    name = names{index};
    value = patch.(name);
    switch name
        case 'timer', expected = 'mdemat.utils.analyze.Timer';
        case 'visualizer', expected = 'mdemat.utils.visual.Visualizer';
        otherwise
            error('mdemat:execution:Scheme:UnknownObserver', 'Unknown observer "%s".', name);
    end
    if ~isempty(value) && (~isa(value, expected) || ~isscalar(value) || ~isvalid(value))
        error('mdemat:execution:Scheme:InvalidObserver', ...
            'Observer "%s" must be [] or a scalar %s.', name, expected);
    end
    observers.(name) = value;
end
end

function settings = observationDefaults()
settings.Plot = struct('PointsPerDimension', 0, 'Components', struct(), ...
    'Exacts', struct(), 'DatasetTypes', struct(), 'FixedData', struct(), ...
    'Times', [], 'Modes', {{}}, 'Title', '', 'ShowMesh',true,'MaxFrameRate',10);
settings.Analysis = struct('PointsPerDimension', 0, 'NLevels', 2, ...
    'Components', struct(), 'Reductions', struct(), 'Exacts', struct());
settings.Runtime = mdemat.utils.analyze.progressSettings();
end

function validateObservation(name, value)
switch name
    case 'PointsPerDimension'
        valid = isnumeric(value) && isreal(value) && isvector(value) && ...
            ~isempty(value) && all(isfinite(value)) && all(value == fix(value)) && ...
            ((isscalar(value) && value == 0) || all(value > 0));
    case 'NLevels'
        valid = isnumeric(value) && isreal(value) && isscalar(value) && ...
            isfinite(value) && value >= 1 && value == fix(value);
    case 'ShowMesh'
        valid=islogical(value)&&isscalar(value);
    case 'MaxFrameRate'
        valid=isnumeric(value)&&isreal(value)&&isscalar(value)&&~isnan(value)&&value>0;
    case {'Components', 'Exacts', 'DatasetTypes', 'FixedData', 'Reductions'}
        valid = isstruct(value) && isscalar(value);
    case 'Times'
        valid = isnumeric(value) && isreal(value) && (isempty(value) || isvector(value)) && ...
            all(isfinite(value), 'all');
    case 'Modes'
        valid = iscell(value) || isstring(value);
    case 'Title'
        valid = (ischar(value) && (isrow(value) || isempty(value))) || ...
            (isstring(value) && isscalar(value) && ~ismissing(value));
    otherwise
        valid = false;
end
if ~valid
    error('mdemat:execution:Scheme:InvalidObservation', ...
        'Observation setting "%s" is invalid.', name);
end
end

