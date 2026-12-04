function object=restoreRepresentation(description,restoreChild,options)
%RESTOREREPRESENTATION Decode an allowlisted numeric leaf record.
arguments
    description (1,1) struct
    restoreChild = @mdemat.common.integrate.restoreRepresentation
    options.prototype = []
end
prototype=options.prototype;
try
    if ~valueTree(description), invalid('Descriptors must contain plain values.'); end
    fields(description,{'schemaVersion','type','data'});
    if ~isequal(description.schemaVersion,1)||~ischar(description.type)||~isrow(description.type)
        invalid('Invalid numeric leaf schema.');
    end
    data=description.data;
    switch description.type
        case 'quadrature.custom-rule'
            fields(data,{'identity'});requirePrototype(prototype,data.identity,'mdemat.common.integrate.IntegrationRule');
            object=prototype.copy();
        case 'quadrature.custom-integrator'
            fields(data,{'identity','rule','nodes','weights'});
            requirePrototype(prototype,data.identity,'mdemat.common.integrate.Integrator');
            rule=mdemat.common.integrate.restoreRepresentation(data.rule,restoreChild,prototype=prototype.Rule);
            if ~isequaln(rule.algorithmIdentity(),prototype.Rule.algorithmIdentity()),invalid('Prototype rule differs.');end
            object=prototype.copy();object.setData(data.nodes,data.weights);
        case 'quadrature.custom-multilevel'
            fields(data,{'identity','integrators'});
            requirePrototype(prototype,data.identity,'mdemat.common.integrate.MultiLevelIntegrator');
            if ~iscell(data.integrators)||numel(data.integrators)~=prototype.NLevels,invalid('Prototype level count differs.');end
            parts=cell(1,numel(data.integrators));
            for k=1:numel(parts)
                parts{k}=mdemat.common.integrate.restoreRepresentation(data.integrators{k},restoreChild,prototype=prototype.Integrators(k));
            end
            object=prototype.copy();object.Integrators=[parts{:}];
        case 'quadrature.integrator'
            fields(data, {'rule', 'nodes', 'weights'});
            if ~isnumeric(data.nodes) || ~isnumeric(data.weights) || ...
                    ~ismatrix(data.nodes) || numel(data.weights) ~= size(data.nodes, 2)
                invalid('Quadrature coordinates and weights have inconsistent axes.');
            end
            if isempty(prototype),rule=restoreChild(data.rule);
            else
                if ~strcmp(class(prototype),'mdemat.common.integrate.Integrator') %#ok<STISA> Builtin records never downgrade a derived algorithm.
                    invalid('A builtin integrator needs its exact builtin prototype.');
                end
                rule=mdemat.common.integrate.restoreRepresentation(data.rule,restoreChild,prototype=prototype.Rule);
            end
            object = mdemat.common.integrate.Integrator(rule);
            object.setData(data.nodes,data.weights);
        case 'quadrature.richardson'
            fields(data,{'integrators','errorPowers'});
            parts=restoreLevels(data.integrators,restoreChild,prototype);
            if isempty(parts),invalid('Richardson quadrature needs at least one level.');end
            object=mdemat.common.integrate.RichardsonIntegrator(parts{1}.Rule, ...
                nLevels=numel(parts),errorPowers=data.errorPowers);
            object.Integrators=[parts{:}];
        case 'quadrature.multilevel'
            fields(data, {'integrators'});
            parts = restoreLevels(data.integrators,restoreChild,prototype);
            object = mdemat.common.integrate.MultiLevelIntegrator(parts{1}.Rule, nLevels=numel(parts));
            object.Integrators = [parts{:}];
        case 'quadrature.rule'
            fields(data, {'kind', 'dimensions', 'coordinates', 'seed'});
            object = restoreRule(data);
        otherwise
            error('mdemat:persistence:UnsupportedTag','Unknown numeric leaf tag: %s.',description.type);
    end
catch exception
    if startsWith(exception.identifier,'mdemat:persistence:'), rethrow(exception); end
    failure=MException('mdemat:persistence:InvalidDescriptor','Numeric leaf reconstruction failed.');
    throwAsCaller(addCause(failure,exception));
end
end

function values=restoreArray(records,restoreChild)
if ~iscell(records), invalid('Record children must be a cell array.'); end
values=cell(1,numel(records));
for k=1:numel(records), values{k}=restoreChild(records{k}); end
end

function object = restoreRule(data)
switch data.kind
    case 'GaussLegendreRule', object = mdemat.common.integrate.GaussLegendreRule(data.dimensions);
    case 'GaussLobattoRule', object = mdemat.common.integrate.GaussLobattoRule(data.dimensions);
    case 'ClosedNewtonCotesRule', object = mdemat.common.integrate.ClosedNewtonCotesRule(data.dimensions);
    case 'PeriodicTrapezoidalRule', object = mdemat.common.integrate.PeriodicTrapezoidalRule(data.dimensions);
    case 'GaussHermiteRule', object = mdemat.common.integrate.GaussHermiteRule(data.dimensions);
    case 'LebedevRule', object = mdemat.common.integrate.LebedevRule(coord=data.coordinates);
    case 'GaussTrapezoidalRule'
        object = mdemat.common.integrate.GaussTrapezoidalRule(data.dimensions, coord=data.coordinates);
    case 'MonteCarloOrthotopeRule'
        object = mdemat.common.integrate.MonteCarloOrthotopeRule(data.dimensions, seed=data.seed);
    case 'MonteCarloSphereRule'
        object = mdemat.common.integrate.MonteCarloSphereRule( ...
            data.dimensions, seed=data.seed, coord=data.coordinates);
    otherwise, error('mdemat:persistence:UnsupportedTag', 'Unknown quadrature rule tag.');
end
if object.NDims ~= data.dimensions, invalid('Quadrature dimension changed.'); end
end

function fields(data, expected)
if ~isstruct(data) || ~isscalar(data) || ~isequal(sort(fieldnames(data)), sort(expected(:)))
    invalid('Descriptor fields do not match the registered schema.');
end
end

function invalid(message)
error('mdemat:persistence:InvalidDescriptor', '%s', message);
end

function valid = valueTree(value)
allowed = {'double', 'single', 'logical', 'char', 'string', 'int8', 'uint8', ...
    'int16', 'uint16', 'int32', 'uint32', 'int64', 'uint64'};
if ismember(class(value), allowed)
    valid = true;
elseif iscell(value)
    valid = all(cellfun(@valueTree, value), 'all');
elseif isstruct(value)
    valid = all(cellfun(@valueTree, struct2cell(value)), 'all');
else
    valid = false;
end
end

function requirePrototype(prototype,identity,parent)
if isempty(prototype)||~isscalar(prototype)||~isa(prototype,parent)
    error('mdemat:persistence:PrototypeRequired','This custom algorithm needs an explicit trusted concrete prototype.');
end
if ~isequaln(identity,prototype.algorithmIdentity())
    error('mdemat:persistence:PrototypeMismatch','Concrete class, version or mathematical configuration differs.');
end
end
function parts=restoreLevels(records,restoreChild,prototype)
if isempty(prototype),parts=restoreArray(records,restoreChild);return;end
if ~isa(prototype,'mdemat.common.integrate.MultiLevelIntegrator')||~iscell(records)||numel(records)~=prototype.NLevels
    invalid('Prototype levels differ.');
end
parts=cell(1,numel(records));
for k=1:numel(parts)
    parts{k}=mdemat.common.integrate.restoreRepresentation(records{k},restoreChild,prototype=prototype.Integrators(k));
end
end
