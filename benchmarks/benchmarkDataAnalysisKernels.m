function report = benchmarkDataAnalysisKernels(options)
%BENCHMARKDATAANALYSISKERNELS Paired-source norm and graph-expansion study.
% Run this identical helper in fresh baseline/current MATLAB processes.
% Public input validation and complete returned arrays are timed. Mathematical
% oracles, source hashing and profiling are separate from TIMEIT estimates.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.repeats,3),mustBeFinite} = 3
    options.outputFile (1,1) string = ""
end
entries = {'mdemat.utils.analyze.weightedError','mdemat.data.mesh.SeparableGraph', ...
    'mdemat.data.mesh.Triangulation','mdemat.utils.array.khatrirao'};
paths = cellfun(@which,entries,UniformOutput=false);
assert(all(~cellfun(@isempty,paths)), 'mdemat:benchmark:MissingSource', ...
    'Load one complete MdeMat source tree before running this study.');
x = linspace(-2,3,32768);
reference = [sin(x);cos(x);sin(2*x);cos(2*x)];
error = [.01*x;.02*x.^2;.03*sin(x);.04*cos(x)];
values = reference+error;
weights = .25+(.5+.1*x).^2;
ordinary = @() mdemat.utils.analyze.weightedError(values,reference,weights);
actual = ordinary();
expectedL1 = abs(values-reference)*weights.';
expectedL2 = zeros(4,1);
for row=1:4,expectedL2(row)=norm((values(row,:)-reference(row,:)).*sqrt(weights),2);end
assert(norm(actual.ComponentL1-expectedL1,Inf)<1e-12 && ...
    norm(actual.ComponentL2-expectedL2,Inf)<1e-12, ...
    'mdemat:benchmark:NormOracle','Physical component norms disagree with direct stable norms.');
normValidation = struct('ComponentL1',actual.ComponentL1,'ComponentL2',actual.ComponentL2, ...
    'L1',actual.L1,'L2',actual.L2,'ReferenceL2',actual.ReferenceL2, ...
    'RelativeDefined',actual.RelativeDefined,'AllFinite',actual.FiniteNorms);

extreme = @() mdemat.utils.analyze.weightedError(complex(realmax,realmax),0,1e-300);
actualExtreme = extreme();
assert(isfinite(actualExtreme.L2) && ...
    abs(actualExtreme.L2/(sqrt(2)*(realmax*1e-150))-1)<4e-13 && isinf(actualExtreme.LInf), ...
    'mdemat:benchmark:ScaledNormOracle','The exceptional weighted norm lost its scaled arithmetic contract.');

counts = [65,49,33];
vertices = arrayfun(@(n)linspace(-1,2,n).',counts,UniformOutput=false);
edges = arrayfun(@(n)[(1:n-1).',(2:n).'],counts,UniformOutput=false);
graph = mdemat.data.mesh.SeparableGraph(vertices,edges);
expand = @() graph.full();
actualGraph = expand();
nv=prod(counts);ne=sum((counts-1).*prod(counts)./counts);
assert(actualGraph.NVertices==nv && actualGraph.NEdges==ne && ...
    isequal(actualGraph.Vertices(1,:),[-1,-1,-1]) && ...
    isequal(actualGraph.Vertices(end,:),[2,2,2]) && ...
    isequal(actualGraph.Edges(1,:),[1,2]) && ...
    isequal(actualGraph.Edges(end,:),[nv-counts(1)*counts(2),nv]), ...
    'mdemat:benchmark:GraphOracle','Tensor graph counts, endpoints or factor ordering disagree.');

mesh=mdemat.common.geometry.boxMesh([0,1,0,2],[40,28],type="unstructured",seed=3);
minimumLength=@()mesh.computeMeasure();
meshGraph=mesh.graphify();
edgeLengths=vecnorm(meshGraph.Vertices(meshGraph.Edges(:,1),:)- ...
    meshGraph.Vertices(meshGraph.Edges(:,2),:),2,2);
expectedLength=min(edgeLengths);actualLength=minimumLength();
assert(abs(actualLength-expectedLength)<4*eps, ...
    'mdemat:benchmark:LengthOracle','The scalar scale differs from the actual unique mesh edges.');
khatriFactors={reference(1:2,:),reference(2:4,:)};
columnProduct=@()mdemat.utils.array.khatrirao(khatriFactors);
actualProduct=columnProduct();
expectedProduct=[reference(1,:).*reference(2:4,:);reference(2,:).*reference(2:4,:)];
assert(isequal(actualProduct,expectedProduct), ...
    'mdemat:benchmark:ColumnProductOracle','Column products lost factor row ordering or multiplication values.');
actions = {ordinary,extreme,expand,minimumLength,columnProduct};
names = {'weighted-error-ordinary-four-components','weighted-error-scaled-overflow', ...
    'tensor-graph-expansion-3d','simplex-minimum-edge-length','dense-column-products'};
inputs = {struct('Components',4,'Points',numel(x),'ActivePoints',numel(x),'NumericType','double'), ...
    struct('Components',1,'Points',1,'Weight',1e-300,'NumericType','complex double'), ...
    struct('FactorVertexCounts',counts,'ProductVertices',nv,'ProductEdges',ne,'NumericType','double'), ...
    struct('Dimension',2,'MeshElements',mesh.NElements,'Vertices',mesh.NVertices, ...
    'MeshSeed',3,'Resolution',[40,28]), ...
    struct('LeftRows',2,'RightRows',3,'Columns',numel(x),'NumericType','double')};
validations = {normValidation,actualExtreme,struct('Vertices',nv,'Edges',ne, ...
    'FirstVertex',actualGraph.Vertices(1,:),'LastVertex',actualGraph.Vertices(end,:), ...
    'FirstEdge',actualGraph.Edges(1,:),'LastEdge',actualGraph.Edges(end,:)), ...
    struct('MinimumLength',actualLength,'UniqueEdgeOracle',expectedLength), ...
    struct('OutputShape',size(actualProduct),'MaximumAbsoluteError',max(abs(actualProduct-expectedProduct),[],'all'))};
clear actualGraph meshGraph edgeLengths actualProduct expectedProduct
for index=1:numel(actions),warm=actions{index}();end %#ok<NASGU>
seconds=zeros(options.repeats,numel(actions));
for sample=1:options.repeats
    order=1:numel(actions);if mod(sample,2)==0,order=fliplr(order);end
    for index=order,seconds(sample,index)=timeit(actions{index},1);end
end
cases=repmat(struct('Name','','Input',struct(),'Validation',struct(), ...
    'RawSeconds',[],'MedianSeconds',0,'Profile',struct()),1,numel(actions));
for index=1:numel(actions)
    cases(index)=struct('Name',names{index},'Input',inputs{index},'Validation',validations{index}, ...
        'RawSeconds',seconds(:,index).','MedianSeconds',median(seconds(:,index)), ...
        'Profile',profileAction(actions{index}));
end
source=repmat(struct('Path','','SHA256',''),1,numel(paths)+1);
for index=1:numel(paths),source(index)=struct('Path',paths{index},'SHA256',fileDigest(paths{index}));end
source(end)=struct('Path',[mfilename('fullpath'),'.m'],'SHA256',fileDigest([mfilename('fullpath'),'.m']));
report=struct('Schema','MdeMat.dataAnalysisKernelBenchmark','Version',1,'Completed',true, ...
    'MATLAB',version,'Release',version('-release'),'Computer',computer, ...
    'GeneratedAt',char(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'Repeats',options.repeats,'SourceIdentity',source,'Cases',cases, ...
    'MemoryMeasured',false,'OutputGraphPayloadBytes',8*(3*nv+2*ne), ...
    'MemoryScope',['Output payload only. The current graph implementation avoids retaining all ' ...
    'NDGRID coordinate arrays and multi-index tables. No allocator peak, process-exclusive ' ...
    'memory or copy-on-write behavior was measured.'], ...
    'TimingScope',['Complete public calls and returned values, setup/oracles excluded; three TIMEIT ' ...
    'estimates with alternating workload order. Profiler instrumentation runs afterward. ' ...
    'Exceptional scaled arithmetic is a separate case. No hardware-dependent timing assertion.']);
if strlength(options.outputFile)>0,writeBuildEvidence(options.outputFile,report);end
end

function record=profileAction(action)
profile clear
profile on
guard=onCleanup(@()profile('off'));
value=action(); %#ok<NASGU>
profile off
data=profile('info');functions=data.FunctionTable;
[~,order]=sort([functions.TotalTime],'descend');order=order(1:min(20,numel(order)));
rows=repmat(struct('Function','','File','','Calls',0,'InstrumentedSeconds',0),1,numel(order));
for j=1:numel(order)
    f=functions(order(j));rows(j)=struct('Function',f.FunctionName,'File',f.FileName, ...
        'Calls',f.NumCalls,'InstrumentedSeconds',f.TotalTime);
end
record=struct('FunctionCount',numel(functions),'TopFunctions',rows,'UseForSpeedRatio',false);
clear guard
end

function value=fileDigest(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:benchmark:SourceRead','Cannot hash %s.',file);
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
algorithm=java.security.MessageDigest.getInstance('SHA-256');
algorithm.update(typecast(fread(stream,Inf,'*uint8'),'int8'));
value=lower(reshape(dec2hex(typecast(algorithm.digest(),'uint8'),2).',1,[]));
end
