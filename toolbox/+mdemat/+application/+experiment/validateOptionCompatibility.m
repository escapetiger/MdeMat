function values=validateOptionCompatibility(entryFile,values)
%VALIDATEOPTIONCOMPATIBILITY Check inexpensive mathematical option relations.
% Owners still validate operators, spaces and PDE-specific coefficients.
% dt and CFL may coexist. Each owner retains its precedence/stability cap.
arguments
    entryFile (1,1) string
    values (1,1) struct
end
[~,entry]=fileparts(entryFile);dimension=[];
if isfield(values,'meshSeed')
    require(isnumeric(values.meshSeed)&&isreal(values.meshSeed)&&isscalar(values.meshSeed)&& ...
        isfinite(values.meshSeed)&&values.meshSeed>=0&&values.meshSeed<=double(intmax('uint32'))&& ...
        values.meshSeed==fix(values.meshSeed), ...
        'meshSeed requires an integer in the uint32 range.');
end
for key=["xPenaltyType","penaltyType","operatorA","operatorB"]
    if ~isfield(values,key),continue;end
    matrix=values.(key);require(iscell(matrix)&&isequal(size(matrix),[2,2]),key+" requires a 2-by-2 text cell matrix.");
    allowed={["boundary","boundaryw","all","allw"],["central","right","left"]; ...
        ["central","right","left"],strings(1,0)};
    for slot=1:4
        value=matrix{slot};text=ischar(value)&&(isrow(value)||isempty(value))|| ...
            isstring(value)&&isscalar(value)&&~ismissing(value);
        require(text,key+" requires one text value per slot.");
        require(strlength(string(value))==0||any(string(value)==allowed{slot},'all'), ...
            key+" has an unsupported flux or penalty in slot "+slot+".");
    end
end
for key=["checkpointPrefix","checkpointPostfix","checkpointFigureName"]
    if ~isfield(values,key),continue;end
    name=string(values.(key));require(isscalar(name)&&~ismissing(name)&& ...
        isempty(regexp(char(name),'[\\/:*?"<>|]','once')), ...
        key+" is a file basename, without path separators or reserved filename characters.");
end

if isfield(values,'dimension'),dimension=values.dimension;end
if isfield(values,'resolution')&&~isempty(values.resolution)&&~isempty(dimension)
    assert(isscalar(values.resolution)||numel(values.resolution)==dimension, ...
        'mdemat:example:Resolution','resolution needs one count or one count per physical coordinate.');
end
if isfield(values,'method')&&isfield(values,'degree')&&string(values.method)=="fdm"&&~isempty(values.degree)
    assert(false,'mdemat:example:InapplicableDegree','degree is a finite-element option; omit it for method="fdm".');
end
if isfield(values,'method')&&isfield(values,'degree')&&string(values.method)=="h1"&&~isempty(values.degree)
    assert(all(values.degree>=1),'mdemat:example:InapplicableDegree','Continuous H1 elements require degree at least one.');
end
for key=["domain","domainBounds"]
    if ~isfield(values,key)||isempty(values.(key)),continue;end
    domain=values.(key);
    assert(isnumeric(domain)&&isreal(domain)&&isvector(domain)&&mod(numel(domain),2)==0&& ...
        all(isfinite(domain))&&all(domain(2:2:end)>domain(1:2:end)), ...
        'mdemat:example:Domain','%s requires finite increasing coordinate pairs.',key);
    if ~isempty(dimension)
        assert(numel(domain)==2*dimension,'mdemat:example:Domain','%s must match the physical dimension.',key);
    end
end
if isfield(values,'experiment')&&ismember(string(values.experiment),["time","joint"])&&string(entry)=="ellipticStudy"
    error('mdemat:example:StationaryTime','A stationary elliptic problem has no time-refinement experiment.');
end
if isfield(values,'plotTimes')||isfield(values,'plotInterval')
    mdemat.application.experiment.observationPlan(values);
end
if ismember(string(entry),["poissonStudy","transportStudy","heatStudy"])
    if ~isempty(values.waveNumbers)
        assert(isscalar(values.waveNumbers)||numel(values.waveNumbers)==values.dimension, ...
            'mdemat:example:WaveNumbers','Supply one wave number or one per physical coordinate.');
    end
    if string(entry)=="poissonStudy"&&values.dataPreset=="affine-sine"&&values.boundary=="periodic"
        error('mdemat:example:PeriodicReference','The affine-sine stationary reference is not periodic.');
    elseif string(entry)=="transportStudy"&&values.dataPreset=="discontinuous"
        assert(values.experiment=="simulation",'mdemat:example:DiscontinuousStudy', ...
            'Use simulation for discontinuous data; use smooth data to study convergence.');
        assert(isempty(values.domainBounds)||isequal(values.domainBounds,repmat([0,1],1,values.dimension)), ...
            'mdemat:example:DiscontinuousDomain','The preserved discontinuous reference uses the unit box.');
        assert(isequal(values.amplitude,[0,1]),'mdemat:example:DataPreset', ...
            'The discontinuous preset has fixed initial data; leave amplitude unchanged.');
    elseif string(entry)=="transportStudy"
        assert(strlength(values.outputFile)==0&&strlength(values.referenceFile)==0&&~values.saveAsRef, ...
            'mdemat:example:DataPreset','outputFile, referenceFile and saveAsRef apply only to discontinuous data.');
    elseif string(entry)=="heatStudy"&&values.dataPreset=="rest"
        assert(isempty(values.waveNumbers)&&isequal(values.amplitude,[0,1]), ...
            'mdemat:example:DataPreset','The rest preset has no wave: leave waveNumbers empty and amplitude unchanged.');
        assert(all(values.resolution>=2&mod(values.resolution,2)==0), ...
            'mdemat:example:SelfComparisonResolution', ...
            'Rest-preset resolution uses even fine-grid counts; the first coarse grid has half as many cells.');
    end
end
if ismember(string(entry),["beamRadiationExample","gaussianRadiationExample"])
    changed=false;
    for key=["absorption","source"]
        if ~isfield(values,key)||isempty(values.(key)),continue;end
        coefficient=values.(key);
        require(isnumeric(coefficient)&&isreal(coefficient)&&isscalar(coefficient)&&isfinite(coefficient)|| ...
            isa(coefficient,'function_handle')&&isscalar(coefficient), ...
            key+" requires [], one finite real coefficient, or a native MATLAB callback.");
        changed=true;
    end
    if changed&&isfield(values,'reference')&&values.reference
        error('mdemat:example:ModifiedReference','Nonempty absorption/source changes the model; use reference=false because the original reference has different coefficients.');
    end
end
nativeMethodEntries=["burgersExample","coupledConservationExample", ...
    "affineDiffusionExample","heatConservationStudy","porousMediumExample"];
if ismember(string(entry),nativeMethodEntries)&&isfield(values,'integrator')&&~isempty(values.integrator)&& ...
        (ischar(values.integrator)||isstring(values.integrator))
    assert(isscalar(string(values.integrator)),'mdemat:experiment:InvalidParameter','Select one concrete time method.');
    try
        mdemat.common.ode.methodData(string(values.integrator));
    catch failure
        error('mdemat:experiment:InvalidParameter','Unknown or incompatible built-in time method: %s',failure.message);
    end
end
if isfield(values,'runTests')
    record=values.runTests;names={'parity','joint','dt','tail'};
    assert(isstruct(record)&&isscalar(record)&&isequal(sort(fieldnames(record)),sort(names(:)))&& ...
        all(structfun(@(v)islogical(v)&&isscalar(v),record)), ...
        'mdemat:examples:DiagnosticBranches','runTests requires parity/joint/dt/tail logical fields.');
end
if isfield(values,'velocityPairs')&&~isempty(values.velocityPairs)
    pair=values.velocityPairs;
    if isvector(pair)&&ismember(numel(pair),[2,3]),pair=reshape(pair,1,[]);values.velocityPairs=pair;end
    sphere=false;
    if ~isempty(dimension)
        sphere=dimension==3;
        if dimension==2&&isfield(values,'velocityReduction')
            sphere=string(values.velocityReduction)=="symmetry";
        end
    end
    columns=size(pair,2);validColumns=columns==2||(sphere&&columns==3);
    assert(isnumeric(pair)&&ismatrix(pair)&&validColumns&&all(isfinite(pair)&pair>=0&pair==fix(pair),'all'), ...
        'mdemat:example:VelocityPairs','velocityPairs requires [nu,nv], or [nu,nv1,nv2] for a spherical angular chart.');
    nodal=pair(:,2:end);
    assert(all(all(nodal==0,2)|all(nodal>0,2))&&all(pair(:,1)>0|all(nodal>0,2)), ...
        'mdemat:example:VelocityPairs','Each angular space needs positive modal order or a complete positive nodal grid.');
end
end

function require(condition,message)
if ~condition,error('mdemat:experiment:InvalidParameter','%s',message);end
end
