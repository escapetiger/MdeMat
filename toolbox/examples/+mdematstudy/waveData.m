function data=waveData(options)
%WAVEDATA Resolve physical bounds and wave numbers for the retained box data.
% Bounds are [a1,b1,...,ad,bd], with no half-length convention in the API.
% Harmonic/sine data occupy [-1,1]^d; affine/rest/discontinuous data use
% [0,1]^d. The preserved discontinuous reference has unit spatial period.
d=options.dimension;bounds=options.domainBounds;
if isempty(bounds)
    pair=[-1,1];
    if ismember(options.dataPreset,["affine-sine","rest","discontinuous"]),pair=[0,1];end
    bounds=repmat(pair,1,d);
end
assert(numel(bounds)==2*d,'mdemat:example:DomainBounds', ...
    'domainBounds requires one lower/upper pair per physical coordinate.');
bounds=reshape(bounds,1,[]);width=bounds(2:2:end)-bounds(1:2:end);
assert(all(width>0)&&all(isfinite(width)),'mdemat:example:DomainBounds', ...
    'Every physical interval must have positive finite width.');
periodic=options.boundary=="periodic";factor=1;
if periodic&&options.dataPreset~="discontinuous",factor=2;end
lengths=width/factor;omega=options.waveNumbers;
if isempty(omega)
    omega=2*pi./width;
    if options.dataPreset=="affine-sine",omega=pi./width;end
end
if options.dataPreset=="discontinuous"
    if isempty(options.waveNumbers),omega=2*pi./width;end
end
if isscalar(omega),omega=repmat(omega,1,d);end
assert(numel(omega)==d&&all(isfinite(omega))&&all(omega>0), ...
    'mdemat:example:WaveNumbers','Supply one positive finite wave number per coordinate.');
omega=reshape(omega,1,[]);
if periodic&&~ismember(options.dataPreset,["discontinuous","rest"])
    turns=omega.*width/(2*pi);
    nearest=round(turns);
    assert(all(nearest>=1)&&all(abs(turns-nearest)<=64*eps(max(1,abs(turns)))), ...
        'mdemat:example:PeriodicReference', ...
        'The smooth periodic exact field requires integer complete waves on every physical interval.');
end
if options.dataPreset=="rest",omega=[];end
data=struct('Bounds',bounds,'WaveNumbers',omega,'Boundary',options.boundary, ...
    'DataPreset',options.dataPreset,'LegacyLength',lengths(1));
end
