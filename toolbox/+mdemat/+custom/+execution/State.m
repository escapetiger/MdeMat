classdef State < matlab.mixin.Copyable
    % STATE Mutable numeric workspace for numerical method owners.
    %
    %   State encapsulates the fundamental solution state components
    %   including degrees of freedom and coefficients. It provides
    %   numerical state management and validated numeric snapshots. describe
    %   returns value metadata; execution owns progress/output and IO policy.
    %
    %   Handle identity supports mutable workspaces. Numeric snapshots are values;
    %   represented matrix/HT/TT solutions need not inherit this class.
    %
    % See also:
    %   mdemat.custom.execution.KineticState, mdemat.custom.execution.SpatialState
    
    properties
        Dofs (1, 1) struct    % Degrees of freedom structure
        Coefs (1, 1) struct   % Coefficients structure
        History (1, 1) struct % Diagnostic samples, including their time labels; not an integration clock
    end
    properties (Dependent,SetAccess=private)
        AcceptedTime % Read-only view of the bound integrator's committed time
    end
    properties (Access=private)
        TimeSource = [] % Runtime-only accessor, deliberately omitted from numeric snapshots
    end
    
    methods
        function obj = State()
            % STATE Construct an instance of State.
            %
            %   obj = State() creates a base solution state object with
            %   empty degrees of freedom and coefficients structures.
            
            obj.Dofs = struct();
            obj.Coefs = struct();
            obj.History = struct();
        end
        
        function obj = setDof(obj, name, value)
            % SETDOF Set degree of freedom in state.
            %
            %   obj = setDof(obj, name, value) sets a named degree of
            %   freedom with the specified @a value in the state.
            
            arguments
                obj mdemat.custom.execution.State
                name {mustBeTextScalar}
                value {mustBeNumeric} = []
            end
            
            obj.Dofs.(char(name)) = value;
        end

        function bindTimeSource(obj,source)
            %BINDTIMESOURCE Bind a read-only accepted-time view, never a second clock.
            %   source() reads the actual integrator. Empty source unbinds it.
            %   History.time remains the timestamp axis of diagnostic samples;
            %   changing it does not advance the numerical method. A restored
            %   numeric State is unbound until its method owner prepares a run.
            if isempty(source),obj.TimeSource=[];return;end
            if ~isa(source,'function_handle')||~isscalar(source)
                error('mdemat:state:InvalidTimeSource','Time source must be empty or a scalar function handle.');
            end
            time=source();validateAcceptedTime(time);
            obj.TimeSource=source;
        end

        function time=get.AcceptedTime(obj)
            time=[];
            if ~isempty(obj.TimeSource),time=obj.TimeSource();validateAcceptedTime(time);end
        end
        
        function obj = setCoefficient(obj, name, value)
            % SETCOEFFICIENT Set numeric coefficient data or an evaluation callback.
            %
            %   setCoefficient(obj, name, value) sets a named coefficient
            %   with the specified @a value in the state.
            
            arguments
                obj mdemat.custom.execution.State
                name {mustBeTextScalar}
                value {mustBeA(value, {'numeric', 'function_handle'})} = []
            end
            
            obj.Coefs.(char(name)) = value;
        end

        function obj = setHistory(obj, name, value)
            % SETHISTORY Set time series data in state history.
            %
            %   obj = setHistory(obj, name, value) sets a named time
            %   series @a value in the state's history.

            arguments
                obj mdemat.custom.execution.State
                name {mustBeTextScalar}
                value {mustBeNumeric} = []
            end

            obj.History.(char(name)) = value;
        end
        
        function description = describe(obj)
            %DESCRIBE Return workspace metadata without printing or copying arrays.
            description = struct('Type', class(obj), 'DofNames', {fieldnames(obj.Dofs)}, ...
                'CoefficientNames', {fieldnames(obj.Coefs)}, 'HistoryNames', {fieldnames(obj.History)});
        end

        function record = snapshot(obj, options)
            %SNAPSHOT Produce a versioned value description without mutable caches.
            %   Callbacks are refused unless omitCallbacks=true; their names then
            %   become mandatory explicit inputs to load/fromRecord.
            arguments
                obj mdemat.custom.execution.State
                options.omitCallbacks (1, 1) logical = false
            end
            obj.validateRecordData();
            coefficients = obj.Coefs;
            names = fieldnames(coefficients);
            callbacks = cell(0, 1);
            for index = 1:numel(names)
                if isa(coefficients.(names{index}), 'function_handle')
                    if ~options.omitCallbacks
                        error('mdemat:persistence:UnsupportedCallback', ...
                            'Coefficient %s is callable; use omitCallbacks=true explicitly.', names{index});
                    end
                    callbacks{end+1, 1} = names{index}; %#ok<AGROW>
                    coefficients = rmfield(coefficients, names{index});
                end
            end
            if ~all(structfun(@isnumeric, obj.Dofs)) || ...
                    ~all(structfun(@isnumeric, coefficients)) || ...
                    ~all(structfun(@isnumeric, obj.History))
                error('mdemat:persistence:InvalidState', ...
                    'DOFs, coefficient values and histories must contain numeric arrays.');
            end
            record = struct('format', 'mdemat.state', 'schemaVersion', 1, 'kind', 'base', ...
                'dofs', obj.Dofs, 'coefs', coefficients, 'history', obj.History, ...
                'callbackNames', {callbacks}, 'spaces', struct(), 'parameters', struct());
            record = mdemat.custom.execution.State.validateRecord(record, 'base');
        end

        function obj = save(obj, filename, options)
            %SAVE Write a data-only snapshot; refuse overwrite by default.
            %   Existing opaque MAT state files are not this versioned format.
            arguments
                obj mdemat.custom.execution.State
                filename {mustBeTextScalar}
                options.overwrite (1, 1) logical = false
                options.createDirectory (1, 1) logical = false
                options.omitCallbacks (1, 1) logical = false
            end
            record = obj.snapshot(omitCallbacks=options.omitCallbacks);
            mdemat.utils.io.writeRecord(filename, record, overwrite=options.overwrite, ...
                createDirectory=options.createDirectory);
        end
    end
    
    methods (Sealed)
        function workspace=captureWorkspace(obj)
            %CAPTUREWORKSPACE Trusted in-memory accepted data, never a file format.
            % Numeric arrays retain MATLAB copy-on-write. Callback/resource
            % aliases are not an external-side-effect rollback guarantee.
            workspace=struct('Owner',obj,'Class',class(obj),'Dofs',obj.Dofs,'Coefs',obj.Coefs, ...
                'History',obj.History,'TimeSource',obj.TimeSource, ...
                'Additional',obj.captureAdditionalWorkspace());
        end
        function restoreWorkspace(obj,workspace)
            expected={'Owner';'Class';'Dofs';'Coefs';'History';'TimeSource';'Additional'};
            if ~isstruct(workspace)||~isscalar(workspace)|| ...
                    ~isequal(sort(fieldnames(workspace)),sort(expected))|| ...
                    ~strcmp(workspace.Class,class(obj))|| ...
                    ~isa(workspace.Owner,'mdemat.custom.execution.State')||~isscalar(workspace.Owner)|| ...
                    ~isvalid(workspace.Owner)||workspace.Owner~=obj
                error('mdemat:state:RuntimeWorkspace','An accepted workspace must belong to this actual state type.');
            end
            candidate=obj.copy();
            candidate.Dofs=workspace.Dofs;candidate.Coefs=workspace.Coefs;candidate.History=workspace.History;
            candidate.restoreAdditionalWorkspace(workspace.Additional);
            obj.restoreAdditionalWorkspace(candidate.captureAdditionalWorkspace());
            obj.Dofs=candidate.Dofs;obj.Coefs=candidate.Coefs;obj.History=candidate.History;
            obj.TimeSource=workspace.TimeSource;
        end
        function restoreSnapshot(obj,record,options)
            %RESTORESNAPSHOT Rebind data to an explicit trusted actual state.
            % Saved metadata never selects a constructor. Extra mathematical
            % invariants belong in the owner's snapshot.parameters record.
            arguments
                obj
                record (1,1) struct
                options.callbacks (1,1) struct = struct()
                options.restoreSpaces (1,1) logical = false
            end
            expected=obj.snapshot(omitCallbacks=true);
            record=mdemat.custom.execution.State.validateRecord(record,expected.kind);
            if ~isequaln(orderedRecord(record.parameters),orderedRecord(expected.parameters))
                error('mdemat:persistence:StateIdentity','State mathematical parameters differ from the trusted prototype.');
            end
            if ~options.restoreSpaces&&~isequaln(orderedRecord(record.spaces),orderedRecord(expected.spaces))
                error('mdemat:persistence:StateIdentity','State spaces differ from the trusted prototype.');
            end
            record=mdemat.custom.execution.State.bindCallbacks(record,options.callbacks);
            candidate=obj.copy();
            if options.restoreSpaces
                if isfield(record.spaces,'x'),candidate.XDisc=restoreRecordedRepresentation(record.spaces.x,obj.XDisc);end
                if isfield(record.spaces,'v'),candidate.VDisc=restoreRecordedRepresentation(record.spaces.v,obj.VDisc);end
            end
            candidate.restoreRecordData(record);candidate.validateRecordData();
            if options.restoreSpaces
                if isfield(record.spaces,'x'),obj.XDisc=candidate.XDisc;end
                if isfield(record.spaces,'v'),obj.VDisc=candidate.VDisc;end
            end
            obj.restoreRecordData(record);obj.TimeSource=[];
        end
    end

    methods (Static)
        function obj = load(filename, options)
            %LOAD Read this fixed state kind without MATLAB object deserialization.
            arguments
                filename {mustBeTextScalar}
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.utils.io.readRecord(filename);
            obj = mdemat.custom.execution.State.fromRecord(record, callbacks=options.callbacks);
        end

        function obj = fromRecord(record, options)
            %FROMRECORD Reconstruct a base state from a validated plain record.
            arguments
                record (1, 1) struct
                options.callbacks (1, 1) struct = struct()
            end
            record = mdemat.custom.execution.State.validateRecord(record, 'base');
            record = mdemat.custom.execution.State.bindCallbacks(record, options.callbacks);
            if ~isempty(fieldnames(record.spaces)) || ~isempty(fieldnames(record.parameters))
                error('mdemat:persistence:InvalidState', 'Base state must not contain spaces/parameters.');
            end
            obj = mdemat.custom.execution.State();
            obj.restoreRecordData(record);
        end
    end

    methods (Static)
        function description = describeRepresentation(object)
            %DESCRIBEREPRESENTATION Fixed owner dispatch for numeric snapshots.
            % No saved class name is evaluated; numerical method owners keep
            % their own representation grammars below this custom boundary.
            if isa(object,'mdemat.custom.sldg.CharacteristicElement')
                description=mdemat.custom.sldg.describeElement(object);
            elseif isa(object,'mdemat.custom.kinetic.WeightedSumSpace') || ...
                    isa(object,'mdemat.custom.kinetic.ScaledAffineSpace') || ...
                    isa(object,'mdemat.custom.kinetic.AngularSampleSpace')
                description=mdemat.custom.kinetic.describeRepresentation(object);
            elseif isa(object,'mdemat.common.spm.SpectralSpace') || ...
                    isa(object,'mdemat.common.spm.HermiteProjection')
                description=mdemat.common.spm.describeSpace(object);
            elseif isa(object,'mdemat.common.fem.Space') || isa(object,'mdemat.common.fem.Element')
                description=mdemat.common.fem.describeSpace(object);
            elseif startsWith(class(object),'mdemat.data.function.')
                description=mdemat.data.function.describeRepresentation(object);
            elseif startsWith(class(object),'mdemat.data.geometry.')
                description=mdemat.data.geometry.describeRepresentation(object);
            elseif startsWith(class(object),'mdemat.data.mesh.')
                description=mdemat.data.mesh.describeRepresentation(object);
            elseif startsWith(class(object),'mdemat.common.integrate.')
                description=mdemat.common.integrate.describeRepresentation(object);
            else
                error('mdemat:persistence:UnsupportedRepresentation', ...
                    'No State representation owner is declared for %s.',class(object));
            end
        end

        function object = restoreRepresentation(description,options)
            %RESTOREREPRESENTATION Decode a plain, allowlisted representation.
            arguments
                description (1,1) struct
                options.prototype = []
            end
            if ~plainRepresentation(description) || ...
                    ~isequal(sort(fieldnames(description)),{'data';'schemaVersion';'type'}) || ...
                    ~ischar(description.type) || ~isrow(description.type) || ...
                    ~isstruct(description.data) || ~isscalar(description.data) || ...
                    ~isscalar(description.schemaVersion) || ...
                    ~ismember(description.schemaVersion,[1,2,3,4,5])
                error('mdemat:persistence:InvalidDescriptor','Invalid representation envelope.');
            end
            data=description.data; tag=description.type;
            if strcmp(tag,'element.sl-orthotope')
                object=mdemat.custom.sldg.restoreElement(description);
            elseif strcmp(tag,'space.fem') && isfield(data,'element') && ...
                    isstruct(data.element) && isscalar(data.element) && ...
                    isfield(data.element,'type') && isequal(data.element.type,'element.sl-orthotope')
                if ~isequal(description.schemaVersion,1) || ...
                        ~isequal(sort(fieldnames(data)),{'element';'mesh'})
                    error('mdemat:persistence:InvalidDescriptor','Invalid characteristic-space envelope.');
                end
                characteristic=mdemat.custom.sldg.restoreElement(data.element);
                object=mdemat.common.fem.Space( ...
                    mdemat.common.geometry.restoreMesh(data.mesh),characteristic.ReferenceElement);
            elseif ismember(tag,{'space.sum','space.scaled-global','space.affine', ...
                    'space.scaled','space.angular-samples'}) || legacyCustomRepresentation(description)
                object=mdemat.custom.kinetic.restoreRepresentation(description,prototype=options.prototype);
            elseif ismember(tag,{'space.spectral-global','space.spectral-method','space.spectral', ...
                    'element.l2','element.l2-orthotope','element.l2-sphere','quadrature.hermite-physical'})
                object=mdemat.common.spm.restoreSpace(description,prototype=options.prototype);
            elseif ismember(tag,{'space.fem','element.recipe','element.expansion'})
                object=mdemat.common.fem.restoreSpace(description,prototype=options.prototype);
            elseif startsWith(tag,'basis.') || startsWith(tag,'function.')
                object=mdemat.data.function.restoreRepresentation(description);
            elseif startsWith(tag,'geometry.')
                object=mdemat.data.geometry.restoreRepresentation(description);
            elseif startsWith(tag,'mesh.')
                object=mdemat.common.geometry.restoreMesh(description);
            elseif ismember(tag,{'graph','graph.separable'})
                object=mdemat.data.mesh.restoreRepresentation(description);
            elseif startsWith(tag,'quadrature.')
                object=mdemat.common.integrate.restoreRepresentation(description,prototype=options.prototype);
            else
                error('mdemat:persistence:UnsupportedTag','Unknown State representation tag: %s.',tag);
            end
        end
    end

    methods (Static, Hidden)
        function record = validateRecord(record, kind)
            %VALIDATERECORD Check the shared v1 State value schema without binding code.
            %   Kind/space/application parameters are selected by explicit fromRecord calls.
            arguments
                record (1,1) struct
                kind {mustBeTextScalar}
            end
            expected = {'format','schemaVersion','kind','dofs','coefs','history', ...
                'callbackNames','spaces','parameters'};
            if ~isequal(sort(fieldnames(record)),sort(expected(:))) || ...
                    ~isequal(record.format,'mdemat.state') || ~isequal(record.schemaVersion,1) || ...
                    ~isequal(record.kind,char(kind)) || ~numericStruct(record.dofs) || ...
                    ~numericStruct(record.coefs) || ~numericStruct(record.history) || ...
                    ~isstruct(record.spaces) || ~isscalar(record.spaces) || ...
                    ~isstruct(record.parameters) || ~isscalar(record.parameters)
                error('mdemat:persistence:InvalidState','State schema/kind/data does not match this loader.');
            end
            names = record.callbackNames;
            if ~iscell(names) || ~all(cellfun(@(name) ischar(name) && isvarname(name),names),'all') || ...
                    numel(unique(names)) ~= numel(names) || any(ismember(names(:),fieldnames(record.coefs)))
                error('mdemat:persistence:InvalidState','Invalid required callback names.');
            end
        end

        function record = bindCallbacks(record, callbacks)
            %BINDCALLBACKS Bind exactly the callback names in a validated State record.
            %   Saved metadata never supplies code or constructors. The caller supplies all
            %   callbacks explicitly, and no numeric coefficient can be overwritten.
            arguments
                record (1,1) struct
                callbacks (1,1) struct = struct()
            end
            names = record.callbackNames;
            if ~isequal(sort(fieldnames(callbacks)),sort(names(:))) || ...
                    ~all(structfun(@(value) isa(value,'function_handle'),callbacks)) || ...
                    any(ismember(names(:),fieldnames(record.coefs)))
                error('mdemat:persistence:CallbacksRequired', ...
                    'Supply exactly the recorded coefficient callbacks: %s.',strjoin(names,', '));
            end
            for index = 1:numel(names)
                record.coefs.(names{index}) = callbacks.(names{index});
            end
        end
    end

    methods (Access = protected)
        function result=copyElement(obj)
            % MATLAB copies the actual dynamic class, including its private
            % numeric parameters; subclasses deep-copy their owned resources.
            result=copyElement@matlab.mixin.Copyable(obj);
            result.TimeSource=[];
        end
        function clearNumericData(obj)
            % A fresh numerical workspace has no registered field slots.
            obj.Dofs=struct();
            obj.Coefs=struct();
            obj.History=struct();
            obj.TimeSource=[];
        end
        function clearNumericValues(obj)
            % Physical state families retain their declared empty slots.
            % Generic/refinement scratch instead uses clearNumericData.
            for name={'Dofs','Coefs','History'}
                values=obj.(name{1});fields=fieldnames(values);
                for k=1:numel(fields),values.(fields{k})=[];end
                obj.(name{1})=values;
            end
            obj.TimeSource=[];
        end
        function value=captureAdditionalWorkspace(~),value=struct();end
        function restoreAdditionalWorkspace(~,value)
            if ~isstruct(value)||~isscalar(value)||~isempty(fieldnames(value))
                error('mdemat:state:RuntimeWorkspace','Unknown additional state workspace.');
            end
        end
        function validateRecordData(obj)
            % Mutable numeric slots are checked at snapshot/restore boundaries.
            if ~all(structfun(@isnumeric, obj.Dofs)) || ...
                    ~all(structfun(@isnumeric, obj.History)) || ...
                    ~all(structfun(@(x) isnumeric(x) || isa(x, 'function_handle'), obj.Coefs))
                error('mdemat:persistence:InvalidState', ...
                    'State slots require numeric values or explicitly supported coefficient callbacks.');
            end
        end

        function restoreRecordData(obj, record)
            % Internal assignment occurs only after schema/callback validation.
            obj.Dofs = record.dofs;
            obj.Coefs = record.coefs;
            obj.History = record.history;
        end
    end
end

function valid = numericStruct(value)
valid = isstruct(value) && isscalar(value);
if valid
    valid = all(structfun(@isnumeric, value));
end
end

function result = plainRepresentation(value)
if ismember(class(value),{'double','single','logical','char','string','int8','uint8','int16','uint16','int32','uint32','int64','uint64'})
    result=true;
elseif iscell(value)
    result=all(cellfun(@plainRepresentation,value),'all');
elseif isstruct(value)
    result=all(cellfun(@plainRepresentation,struct2cell(value)),'all');
else
    result=false;
end
end

function result = legacyCustomRepresentation(description)
result=false;
if strcmp(description.type,'element.l2-sphere')
    data=description.data;
elseif strcmp(description.type,'space.spectral')
    data=description.data;
    if ~isfield(data,'element') || ~isstruct(data.element) || ~isscalar(data.element), return; end
    element=data.element;
    if isfield(element,'type') && isequal(element.type,'element.sl-orthotope')
        result=true;return;
    end
    if ~isfield(element,'type') || ~isequal(element.type,'element.l2-sphere') || ...
            ~isfield(element,'data') || ~isstruct(element.data) || ~isscalar(element.data), return; end
    data=element.data;
else
    return;
end
if isfield(data,'approximator') && isstruct(data.approximator) && ...
        isscalar(data.approximator) && isfield(data.approximator,'type')
    result=isequal(data.approximator.type,'approximation.nodal');
end
end

function validateAcceptedTime(time)
if ~isnumeric(time)||~isreal(time)||~isscalar(time)||~isfinite(time)
    error('mdemat:state:InvalidTimeSource','Accepted time must be a finite real scalar.');
end
end

function value=orderedRecord(value)
% Canonicalize plain record field order without interpreting stored code.
if isstruct(value)
    value=orderfields(value);names=fieldnames(value);
    for k=1:numel(value)
        for j=1:numel(names),value(k).(names{j})=orderedRecord(value(k).(names{j}));end
    end
elseif iscell(value)
    value=cellfun(@orderedRecord,value,UniformOutput=false);
end
end

function value=restoreRecordedRepresentation(description,prototype)
% A cross-space import restores saved builtin data, not the target geometry.
% Only unknown executable behavior requires the caller's exact trusted object.
try
    value=mdemat.custom.execution.State.restoreRepresentation(description);
catch failure
    if ~ismember(failure.identifier,{'mdemat:persistence:UnsupportedRepresentation', ...
            'mdemat:persistence:PrototypeRequired'})
        rethrow(failure);
    end
    value=mdemat.custom.execution.State.restoreRepresentation(description,prototype=prototype);
end
end
