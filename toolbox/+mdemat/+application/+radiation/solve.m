function [result, scheme] = solve(record, options)
%SOLVE Advance the complete macro/micro DG radiation model.
%   record is produced by radiation.problem. All original decomposition,
%   scattering, absorption, source, boundary, filter and positivity kernels
%   remain available through record.config. No reference solution is needed.
%   runtime=struct(...) explicitly enables execution reporting; defaults are silent.
arguments
    record (1, 1) struct
    options.observe = []
    options.callback = []
    options.runtime (1, 1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.maxSteps (1, 1) {mustBePositive, mustBeInteger} = 1000000
end
fields = {'schemaVersion'; 'model'; 'spatialSpace'; 'velocitySpace'; ...
    'initial'; 'finalTime'; 'timeStep'; 'config'};
assert(isequal(sort(fieldnames(record)), sort(fields)) && ...
    isequal(record.model, 'linear-radiation') && isequal(record.schemaVersion, 1) && ...
    isstruct(record.config) && isscalar(record.config), ...
    'MdeMat:Radiation:InvalidProblem', 'Expected a radiation problem record.');
record = mdemat.application.radiation.problem(record.spatialSpace, record.velocitySpace, ...
    record.initial, record.finalTime, record.timeStep, config=record.config);
config = record.config;
config.ic = record.initial;
config.tFinal = record.finalTime;
config.dt = record.timeStep;
config.cfl = [];
config.nDims = record.spatialSpace.NDims;
config.xBasisType = record.spatialSpace.Element.RepresentationType;
basis = record.spatialSpace.Element.Basis;
if isa(basis, 'mdemat.data.function.SeparableFunction')
    counts = basis.NFactorCodims;
    assert(all(counts==counts(1)), 'MdeMat:Radiation:SpatialOrderMetadata', ...
        'The current radiation configuration requires equal per-axis basis sizes.');
    assert(~isfield(config,'xBasisOrder') || config.xBasisOrder==counts(1), ...
        'MdeMat:Radiation:SpatialOrderMetadata', ...
        'xBasisOrder must equal the per-axis basis size, not total local DOFs.');
    assert(~isfield(config,'xBasisPattern') || strcmp(config.xBasisPattern,basis.PatternKind), ...
        'MdeMat:Radiation:SpatialOrderMetadata', ...
        'xBasisPattern must describe the supplied spatial basis.');
    config.xBasisOrder = counts(1);
    config.xBasisPattern = basis.PatternKind;
else
    assert(isfield(config,'xBasisOrder'), 'MdeMat:Radiation:SpatialOrderMetadata', ...
        'Provide xBasisOrder explicitly for a basis without separable polynomial metadata.');
    counts = [];
end
space = record.velocitySpace;
if space.NLhsDofs > 0
    geometry = space.Lhs.Domain;
    reduction = space.Lhs.DimReduction;
else
    geometry = space.Rhs.Domain;
    reduction = space.Rhs.DimReduction;
end
if ~isfield(config, 'vDimReduction')
    config.vDimReduction = reduction;
end
if ~isfield(config, 'E')
    config.E = 1/geometry.magnitude();
end
if space.NLhsDofs == 0
    config.nu = 0;
elseif config.nDims == 1
    config.nu = space.NLhsDofs;
elseif config.nDims == 2 && strcmp(config.vDimReduction, 'topology')
    config.nu = (space.NLhsDofs+1)/2;
else
    config.nu = sqrt(space.NLhsDofs);
end
config.nv = space.NRhsDofs;
assert(config.nu == fix(config.nu), 'MdeMat:Radiation:InvalidMacroSpace', ...
    'The macro space must contain complete degree blocks for this geometry.');
scheme = mdemat.application.radiation.MmDgScheme(config=config);
ownedVelocitySpace=space.copy();
state = mdemat.application.radiation.MacroMicroState(record.spatialSpace, ownedVelocitySpace);
result = mdemat.custom.execution.compute(scheme, state, observe=options.observe, ...
    callback=options.callback, runtime=options.runtime, maxSteps=options.maxSteps);
result.spatialBasis = struct('LocalDofs',record.spatialSpace.NLocalDofs, ...
    'PerAxisSizes',counts,'Pattern',scheme.Config.xBasisPattern, ...
    'ConfiguredOrder',config.xBasisOrder);
end
