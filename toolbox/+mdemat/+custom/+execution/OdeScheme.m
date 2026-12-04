classdef OdeScheme < mdemat.custom.execution.Scheme
    % ODESCHEME Base class for ODE integration schemes.
    %
    %   OdeScheme provides the fundamental framework for ordinary
    %   differential equation integration schemes. It defines the common
    %   interface and workflow for all concrete ODE scheme implementations.
    %
    %   The class manages temporal discretization through various ODE
    %   integration methods including backward Euler, BDF, SDIRK, forward
    %   Euler, Heun, and SSPRK schemes. It also supports operator splitting
    %   methods for multi-physics problems.
    %
    % See also:
    %   mdemat.custom.execution.Scheme, mdemat.common.dae.structured.ConstrainedIntegrator

    properties
        L % Linear term
        F % Nonlinear term
        S % Source term
        M % Mass term
    end

    properties (Access = private)
        TemporalMethod = []
        SuppliedIntegrator = []
    end

    properties (Dependent)
        TDisc % Actual temporal method; rebinding validates frozen configuration.
        IsFullyImplicit % Check fully implicit temporal discretization
        IsBdf % Check BDF temporal discretization
        IsDirk % Check DIRK temporal discretization
        IsSplitting % Check splitting scheme
        IsImex % Check IMEX scheme
    end

    methods
        function obj = OdeScheme(options)
            % ODESCHEME Constructor for OdeScheme.
            %
            %   obj = OdeScheme() creates an ODE scheme with default
            %   configuration.
            %
            %   obj = OdeScheme(file=file) creates an ODE scheme and loads
            %   configuration from the specified filename.
            %
            %   obj = OdeScheme(config=config) creates an ODE scheme with
            %   the specified config configuration.
            %
            %   obj = OdeScheme(file=file, config=config) loads
            %   configuration from file and then overrides with struct
            %   values.

            arguments
                options.file {mustBeTextScalar} = ''
                options.config = struct()
                options.observers (1, 1) struct = struct()
                options.observation (1, 1) struct = struct()
                options.integrator = []
            end

            % The actual method owns the time horizon. Bind it before the
            % completed owner validates/freezes configuration, never after.
            configuration=options.config;
            if ~isempty(options.integrator)
                if ~isscalar(options.integrator)|| ...
                        (~isa(options.integrator,'mdemat.common.dae.structured.ConstrainedIntegrator')&& ...
                        ~isa(options.integrator,'mdemat.common.splitting.SeparableIntegrator'))|| ...
                        ~isvalid(options.integrator)
                    error('mdemat:execution:MethodForm','This discrete Scheme uses one actual structured or split method.');
                end
                clock = options.integrator.Time;
                if ~isstruct(clock) || ~isscalar(clock) || ~isfield(clock,'Final')
                    error('mdemat:execution:MethodForm', ...
                        'A discrete Scheme requires an actual accepted-step temporal workspace.');
                end
                configuration=injectedConfiguration(configuration,clock.Final);
            end
            obj@mdemat.custom.execution.Scheme(file=options.file, config=configuration, ...
                observers=options.observers, observation=options.observation);

            obj.SuppliedIntegrator = options.integrator;
            obj.completeConstruction('mdemat.custom.execution.OdeScheme');
        end

        function method = get.TDisc(obj)
            obj.requireConstruction();
            method = obj.TemporalMethod;
        end

        function set.TDisc(obj, method)
            % Rebind the actual method only between numerical runs. No old
            % assembled term may survive a change of temporal owner/layout.
            obj.assertIdle('replace the temporal method');
            config = obj.Config;
            structured = isa(method,'mdemat.common.dae.structured.ConstrainedIntegrator');
            split = isa(method,'mdemat.common.splitting.SeparableIntegrator');
            if ~(isscalar(method) && (structured || split) && isvalid(method))
                error('mdemat:execution:TemporalMethod', ...
                    'Provide one valid actual structured or split time method.');
            end
            clock = method.Time;
            if ~isstruct(clock) || ~isscalar(clock) || ~isfield(clock,'Final') || ...
                    clock.Final ~= config.tFinal
                error('mdemat:execution:TemporalMethod', ...
                    'The temporal method final time must equal frozen Config.tFinal.');
            end
            expectsSplit = ~isempty(config.tSplitName);
            if split ~= expectsSplit || (split && method.NFactors ~= numel(config.tOdeIntName))
                error('mdemat:execution:TemporalMethod', ...
                    'The actual temporal method must preserve the configured factor layout.');
            end
            if ~isempty(obj.TemporalMethod) && isvalid(obj.TemporalMethod) && obj.TemporalMethod == method, return; end
            obj.TemporalMethod = method;
            if split
                terms = cell(1, method.NFactors);
            else
                terms = [];
            end
            obj.L = terms; obj.F = terms; obj.M = terms; obj.S = terms;
        end

        function tf = get.IsFullyImplicit(obj)
            % GET.ISFULLYIMPLICIT True if fully implicit temporal
            % discretization.

            tf = isa(obj.TDisc, 'mdemat.common.dae.structured.BeIntegrator') || ...
                isa(obj.TDisc, 'mdemat.common.dae.structured.BdfIntegrator') || ...
                isa(obj.TDisc, 'mdemat.common.dae.structured.DirkIntegrator');
        end

        function tf = get.IsBdf(obj)
            % GET.ISBDF True if BDF temporal discretization.

            tf = isa(obj.TDisc, 'mdemat.common.dae.structured.BeIntegrator') || ...
                isa(obj.TDisc, 'mdemat.common.dae.structured.BdfIntegrator');
        end

        function tf = get.IsDirk(obj)
            % GET.ISDIRK True if DIRK temporal discretization.

            tf = isa(obj.TDisc, 'mdemat.common.dae.structured.BeIntegrator') || ...
                isa(obj.TDisc, 'mdemat.common.dae.structured.DirkIntegrator');
        end
    
        function tf = get.IsSplitting(obj)
            % GET.ISSPLITTING True if splitting scheme.

            tf = isa(obj.TDisc,'mdemat.common.splitting.SeparableIntegrator');
        end

        function tf = get.IsImex(obj)
            % GET.ISIMEX True if IMEX scheme.

            tf = isa(obj.TDisc, 'mdemat.common.dae.structured.ImexrkIntegrator');
        end
    end

    methods (Access = protected)
        function bindConfiguredResources(obj)
            bindConfiguredResources@mdemat.custom.execution.Scheme(obj);
            if ~isempty(obj.SuppliedIntegrator)
                method = obj.SuppliedIntegrator;
            else
                config = obj.Config;
                methods = cell(size(config.tOdeIntName));
                for index = 1:numel(methods)
                    methods{index} = mdemat.common.dae.structured.createIntegrator( ...
                        config.tOdeIntName{index}, config.tFinal);
                end
                if isempty(config.tSplitName)
                    method = methods{1};
                else
                    method = mdemat.common.splitting.createIntegrator( ...
                        config.tSplitName, config.tFinal, factors=methods);
                end
            end
            obj.TDisc = method;
            obj.SuppliedIntegrator = [];
        end

        function value=captureMethodWorkspace(obj)
            value=struct('Method',obj.TDisc,'Workspace',obj.TDisc.captureWorkspace(), ...
                'L',{obj.L},'F',{obj.F},'S',{obj.S},'M',{obj.M});
        end
        function restoreMethodWorkspace(obj,value)
            if ~strcmp(class(obj.TDisc),class(value.Method))||obj.TDisc~=value.Method
                error('mdemat:execution:MethodWorkspace','The actual temporal owner changed during an active step.');
            end
            obj.TDisc.restoreWorkspace(value.Workspace);
            obj.L=value.L;obj.F=value.F;obj.S=value.S;obj.M=value.M;
        end
        function obj = setup(obj)
            % SETUP Setup default configuration options for ODE schemes.
            
            %< Call parent setup
            obj = setup@mdemat.custom.execution.Scheme(obj);
            
            %< Add ODE-specific configuration options
            obj = obj.addConfig('tOdeIntName', default='be', ...
                validator=@mdemat.custom.execution.OdeScheme.validateOdeIntName);
            obj = obj.addConfig('tFinal', default=0, ...
                validator=@(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x >= 0);
            obj = obj.addConfig('tSplitName', default=[], ...
                validator=@mdemat.custom.execution.OdeScheme.validateSplitName);
        end

        function obj = configure(obj)
            % CONFIGURE Generate ODE-specific configuration dependencies.
            
            %< Call parent configure
            obj = configure@mdemat.custom.execution.Scheme(obj);
            
            obj.validateConfig({'tFinal', 'tOdeIntName', 'tSplitName'});
            names = integratorNames(obj.Config.tOdeIntName);
            if isempty(obj.Config.tSplitName)
                if numel(names) ~= 1
                    error('mdemat:execution:OdeScheme:InvalidSplitting', ...
                        'A single integrator is required without operator splitting.');
                end
                obj.setConfig('tSplitName', []);
            elseif numel(names) < 2
                error('mdemat:execution:OdeScheme:InvalidSplitting', ...
                    'Operator splitting requires at least two integrators.');
            end
            obj.setConfig('tOdeIntName', names);
        end
    end

    methods (Static)
        function tf = validateOdeIntName(value)
            %VALIDATEODEINTNAME Pure predicate, independent of Scheme handles.
            try
                names = integratorNames(value);
                tf = all(cellfun(@mdemat.custom.execution.OdeScheme.isValidOdeIntName, names));
            catch
                tf = false;
            end
        end

        function tf = validateSplitName(value)
            tf = isempty(value) || mdemat.custom.execution.OdeScheme.isValidSplitName(value);
        end

        function cls = getOdeIntClass(name)
            % GETODEINTCLASS Map odeInt name to class name.

            entry = catalogEntry(name, false);
            cls = char(entry.ClassName);
        end

        function cls = getSplitClass(name)
            % GETSPLITCLASS Map splitting name to class name.

            entry = catalogEntry(name, true);
            cls = char(entry.ClassName);
        end

        function tf = isValidOdeIntName(name)
            % ISVALIDODEINTNAME Check if ODE integrator name is valid.
            
            tf = validCatalogName(name, false);
        end
        
        function tf = isValidSplitName(name)
            % ISVALIDSPLITNAME Check if splitting method name is valid.
            
            tf = validCatalogName(name, true);
        end
    end
end

function names = integratorNames(value)
if ischar(value)
    value = {value};
elseif isstring(value) && isvector(value)
    value = num2cell(value);
end
if ~iscell(value) || isempty(value) || ~isvector(value) || ...
        ~all(cellfun(@isTextScalar, value), 'all')
    error('mdemat:execution:OdeScheme:InvalidInput', ...
        'Integrator names must be a nonempty text vector.');
end
names = reshape(cellfun(@char, value, 'UniformOutput', false), 1, []);
end

function tf = isTextScalar(value)
tf = (ischar(value) && isrow(value) && ~isempty(value)) || ...
    (isstring(value) && isscalar(value) && ~ismissing(value) && strlength(value) > 0);
end

function entry = catalogEntry(name, split)
catalog = mdemat.common.dae.structured.methodCatalog();
if split
    catalog=struct('Name',{"lie_trotter","strang"},'ClassName',{"LieTrotterIntegrator","StrangIntegrator"}, ...
        'Order',{1,2},'Family',{"split","split"},'OneStep',{true,true});
end
selected = isfinite([catalog.Order]) & (([catalog.Family] == "split") == split);
match = selected & (strcmpi(string(name), [catalog.Name]) | strcmpi(string(name), [catalog.ClassName]));
if ~isTextScalar(name) || ~any(match)
    error('mdemat:execution:OdeScheme:InvalidInput', 'Unknown configured time method: %s.', string(name));
end
entry = catalog(find(match, 1));
end
function valid = validCatalogName(name, split)
if ~isTextScalar(name), valid = false; return; end
try
    catalogEntry(name, split); valid = true;
catch
    valid = false;
end
end

function configuration=injectedConfiguration(configuration,finalTime)
if isstruct(configuration)&&isscalar(configuration)
    configuration.tFinal=finalTime;
elseif isa(configuration,'mdemat.utils.environment.Config')&&isscalar(configuration)
    if configuration.has('tFinal'),configuration=configuration.set('tFinal',finalTime);
    else,configuration=configuration.define('tFinal',finalTime);end
else
    error('mdemat:execution:Scheme:InvalidConfiguration','config must be a scalar struct or Config value.');
end
end
