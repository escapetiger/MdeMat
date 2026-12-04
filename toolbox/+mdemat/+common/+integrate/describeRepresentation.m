function description=describeRepresentation(object,describeChild)
%DESCRIBEREPRESENTATION Fixed numeric records owned by this package.
if nargin<2, describeChild=@mdemat.common.integrate.describeRepresentation; end
type=class(object); data=struct(); schemaVersion=1;
switch type
    case 'mdemat.common.integrate.Integrator'
        tag = 'quadrature.integrator';
        data.rule = describeChild(object.Rule);
        data.nodes = object.Nodes; data.weights = object.Weights;
    case 'mdemat.common.integrate.RichardsonIntegrator'
        tag='quadrature.richardson';data.integrators=describeArray(object.Integrators,describeChild);
        data.errorPowers=object.ErrorPowers;
    case 'mdemat.common.integrate.MultiLevelIntegrator'
        tag = 'quadrature.multilevel'; data.integrators = describeArray(object.Integrators,describeChild);
    case {'mdemat.common.integrate.GaussLegendreRule', 'mdemat.common.integrate.GaussLobattoRule', ...
            'mdemat.common.integrate.ClosedNewtonCotesRule', ...
            'mdemat.common.integrate.PeriodicTrapezoidalRule', ...
            'mdemat.common.integrate.GaussHermiteRule', 'mdemat.common.integrate.LebedevRule', ...
            'mdemat.common.integrate.GaussTrapezoidalRule', ...
            'mdemat.common.integrate.MonteCarloOrthotopeRule', ...
            'mdemat.common.integrate.MonteCarloSphereRule'}
        tag = 'quadrature.rule';
        data.kind = erase(type, 'mdemat.common.integrate.');
        data.dimensions = object.NDims;
        data.coordinates = ''; data.seed = [];
        if isa(object, 'mdemat.common.integrate.SphereRule'), data.coordinates = object.Coord; end
        if isprop(object, 'Seed'), data.seed = object.Seed; end
    otherwise
        if isa(object,'mdemat.common.integrate.IntegrationRule')
            tag='quadrature.custom-rule';data.identity=object.algorithmIdentity();
        elseif isa(object,'mdemat.common.integrate.Integrator')
            tag='quadrature.custom-integrator';data.identity=object.algorithmIdentity();
            data.rule=describeChild(object.Rule);data.nodes=object.Nodes;data.weights=object.Weights;
        elseif isa(object,'mdemat.common.integrate.MultiLevelIntegrator')
            tag='quadrature.custom-multilevel';data.identity=object.algorithmIdentity();
            data.integrators=describeArray(object.Integrators,describeChild);
        else
            error('mdemat:persistence:UnsupportedRepresentation','Unsupported numeric leaf %s.',type);
        end
end
description=struct('schemaVersion',schemaVersion,'type',tag,'data',data);
end

function records=describeArray(objects,describeChild)
records=cell(1,numel(objects));
for k=1:numel(objects)
    if iscell(objects), value=objects{k}; else, value=objects(k); end
    records{k}=describeChild(value);
end
end
