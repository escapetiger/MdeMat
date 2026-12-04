function result=pdeStudy(problem,options)
%PDESTUDY Accuracy, boundary and performance experiments for general PDEs.
%   R=pdeStudy("diffusion",resolvedOptions) executes the owning public
%   example's already resolved options; no second defaults layer is applied.
%   refines the nominal mesh scale h=1/n. Space studies check time pollution;
%   time studies use a fixed-space, independently refined temporal reference.
%   Joint rates are measured along dt~h^couplingExponent, relative to h.
%   Default runs create neither figures nor files. outputDirectory exports
%   CSV, exact MATLAB tables and a manifest. See docs/examples.md for scope.
arguments
    problem (1,1) string {mustBeMember(problem,["elliptic","diffusion","conservation"])}
    options (1,1) struct
end
validateattributes(options.resolution,{'double'},{'scalar','finite','integer','positive'});
validateattributes(options.levels,{'double'},{'scalar','finite','integer','>=',2});
validateattributes(options.degree,{'double'},{'scalar','finite','integer','positive'});
validateattributes(options.repetitions,{'double'},{'scalar','finite','integer','positive'});
stationary=problem=="elliptic";mode=options.experiment;
if options.plot&&ismember(mode,["boundary","benchmark"])
    error('mdemat:example:StudyPlot','Study plots show accuracy; use the single-case examples for solution fields.');
end
if stationary&&ismember(mode,["time","joint"])
    error('mdemat:example:StationaryTime','A stationary elliptic equation has no temporal refinement.');
end
method=options.method;
if method=="auto"
    method="h1";if problem=="conservation",method="dg";end
end
if stationary
    % A steady equation has no time method, step or temporal error control.
    % Keep the physical case representation explicit rather than accepting
    % public time options that cannot influence this mathematical problem.
    timeMethod="none";finalTime=0;initialDt=0;
else
    validateattributes(options.finalTime,{'double'},{'scalar','finite','positive'});
    validateattributes(options.dt,{'double'},{'scalar','finite','positive'});
    validateattributes(options.couplingExponent,{'double'},{'scalar','finite','positive'});
    validateattributes(options.controlFraction,{'double'},{'scalar','finite','>',0,'<',1});
    timeMethod=options.timeMethod;
    if timeMethod=="auto"
        timeMethod="be";if mode=="space",timeMethod="sdirk3";end
    end
    finalTime=options.finalTime;initialDt=min(options.dt,finalTime);
end
providers=struct('elliptic',@mdematstudy.ellipticCase, ...
    'diffusion',@mdematstudy.diffusionCase,'conservation',@mdematstudy.conservationCase);
solveCase=providers.(problem);
item=struct('Problem',problem,'Mode',mode,'MeshType',options.meshType,'Dimension',options.dimension, ...
    'Resolution',options.resolution,'MeshSeed',options.meshSeed,'Degree',options.degree,'Method',method,'Boundary',options.boundary, ...
    'FinalTime',finalTime,'Dt',initialDt,'H',1/options.resolution,'TimeMethod',timeMethod);
cases=repmat(item,1,options.levels);
for k=1:options.levels
    if mode~="time"
        cases(k).Resolution=options.resolution*2^(k-1);cases(k).H=1/cases(k).Resolution;
    end
    if mode=="time",cases(k).Dt=initialDt/2^(k-1);
    elseif mode=="joint",cases(k).Dt=initialDt/2^((k-1)*options.couplingExponent);end
end
% Physical observation belongs only to the final primary accuracy case.
% The default plot=false record and every mathematical solve remain unchanged.
if options.plot&&~stationary&&ismember(mode,["space","time","joint"])
    schedule=mdemat.application.experiment.observationPlan(options);
    cases(end).Plot=true;cases(end).PlotTimes=schedule.RequestedTimes;
end
reference=[];referenceControl=[];referenceStep=min([cases.Dt])/4;
if ismember(mode,["space","time","joint"])
    if stationary
        result=mdemat.common.execution.accuracyStudy(cases,@assess,mode=mode, ...
            stationary=true,runtime=options.runtime);
    else
        result=mdemat.common.execution.accuracyStudy(cases,@assess,mode=mode, ...
            controlFraction=options.controlFraction,runtime=options.runtime);
    end
    result.Report.ActualSolves=numel(cases);
    if mode=="space"&&~stationary,result.Report.ActualSolves=2*numel(cases);
    elseif mode=="time",result.Report.ActualSolves=numel(cases)+2;end
elseif mode=="boundary"
    boundaries=["periodic","dirichlet","neumann","robin","mixed"];
    if problem=="conservation",boundaries=["periodic","exterior"];end
    cases=repmat(item,1,numel(boundaries));
    for k=1:numel(cases),cases(k).Boundary=boundaries(k);end
    owner=mdemat.common.execution.Study(cases,@measure,runtime=options.runtime);
    [records,~,report]=owner.run();
    % CSV columns remain primitive; mathematical context belongs to table
    % metadata, where writeTables can preserve the ordinary record exactly.
    rows=cellfun(@(x)struct2table(rmfield(x,'Metadata')),records,'UniformOutput',false);
    boundaryTable=vertcat(rows{:});
    boundaryTable.Properties.UserData=struct('Problem',problem, ...
        'Cases',{cellfun(@(x)x.Metadata,records,'UniformOutput',false)});
    result=struct('Version','1.0.0','Tables',struct('Boundary',boundaryTable), ...
        'Report',report,'Cases',cases,'Results',{records});
    result.Report.ScientificStatus="MEASURED";
else
    rows=cell(options.levels,1);measurements=cell(options.levels,1);
    for k=1:numel(cases)
        current=cases(k);measurement=mdemat.utils.analyze.benchmark(@()solveCase(current,k), ...
            repetitions=options.repetitions,scope="mesh + assembly + solve + physical assessment; no graphics/IO");
        measurements{k}=measurement;
        rows{k}=table(repmat(k,options.repetitions,1),(1:options.repetitions).', ...
            repmat(current.H,options.repetitions,1),repmat(current.Dt,options.repetitions,1), ...
            measurement.Seconds,'VariableNames',{'Level','Repetition','H','Dt','Seconds'});
    end
    result=struct('Version','1.0.0','Tables',struct('Benchmark',vertcat(rows{:})), ...
        'Report',struct('Status','COMPLETED','ScientificStatus','TIMING_ONLY'), ...
        'Cases',cases,'Results',{measurements});
end
result.Problem=problem;result.Experiment=mode;result.Manifest=struct();result.Visualization=[];
for name=fieldnames(result.Tables).'
    info=result.Tables.(name{1}).Properties.UserData;
    if ~isstruct(info)||~isscalar(info),info=struct();end
    info.Problem=problem;info.Experiment=mode;info.CaseDefinitions=cases;
    info.CodeVersion=options.codeVersion;
    if mode~="benchmark",info.Model=result.Results{1}.Metadata;end
    if mode=="time"
        info.TimeReference=struct('Method',"sdirk3",'Step',referenceStep/2, ...
            'ControlStep',referenceStep,'Kind','same-space numerical reference');
    end
    result.Tables.(name{1}).Properties.UserData=info;
end
% Persist ordinary configuration, never an external progress resource. Export
% precedes creation of an owned figure, so an IO error cannot strand a window.
if strlength(options.outputDirectory)>0
    portableOptions=rmfield(options,'runtime');
    result.Manifest=mdemat.utils.io.writeTables(options.outputDirectory,result.Tables, ...
        prefix=problem+"_"+mode,metadata=struct('Version','1.0.0','Options',portableOptions, ...
        'Problem',problem,'ScientificStatus',result.Report.ScientificStatus), ...
        createDirectory=true,overwrite=options.overwrite);
end
if options.plot
    if ~isfield(result.Tables,'Accuracy')
        error('mdemat:example:StudyPlot','Study plots show accuracy; use the single-case examples for solution fields.');
    end
    fig=mdemat.utils.visual.createFigure(name=problem+" "+mode+" accuracy");
    try
        ax=axes('Parent',fig);tab=result.Tables.Accuracy;axisValues=tab.H;
        if mode=="time",axisValues=tab.Dt;end
        mdemat.utils.visual.plotConvergence(ax,axisValues,tab.L2,label="physical L2");
        xlabel(ax,result.Tables.Accuracy.Properties.UserData.RateAxis);
        result.Visualization=fig;
    catch failure
        delete(fig);rethrow(failure);
    end
end
    raw=result;
    details=rmfield(raw,intersect(fieldnames(raw),{'Version','Tables','Report','Manifest','Visualization'}));
    result=mdemat.common.execution.exampleResult(problem,mode,options.meshType, ...
        tables=raw.Tables,report=raw.Report,manifest=raw.Manifest, ...
        visualization=raw.Visualization,details=details);
    function [record,report]=assess(current,index)
        [record,report]=solveCase(current,index);
        if mode=="space"&&~stationary
            finer=current;finer.Dt=current.Dt/2;
            if isfield(finer,'Plot'),finer.Plot=false;end
            [control,~]=solveCase(finer,index);
            difference=compare(record,control);
            record=controls(record,difference);
            record.ControlInterpretation='dt halving difference; empirical temporal pollution indicator';
        elseif mode=="time"
            if isempty(reference)
                finer=current;finer.TimeMethod="sdirk3";finer.Dt=referenceStep;
                if isfield(finer,'Plot'),finer.Plot=false;end
                [coarseReference,~]=solveCase(finer,index);finer.Dt=referenceStep/2;
                [reference,~]=solveCase(finer,index);
                referenceControl=compare(coarseReference,reference);
            end
            errors=compare(record,reference);
            record.L1=errors.L1;record.L2=errors.L2;record.LInf=errors.LInf;
            record=controls(record,referenceControl);
            record.ControlInterpretation='same-space SDIRK3 reference; independent reference-step halving';
        end
        record=compact(record);
    end
    function [record,report]=measure(current,index)
        [record,report]=solveCase(current,index);record=compact(record);
        record.Boundary=current.Boundary;
    end
end
function errors=compare(a,b)
if ~isequal(a.Coordinates,b.Coordinates)||~isequal(a.Weights,b.Weights)||a.Time~=b.Time
    error('mdemat:example:ReferenceGrid','Reference samples must have identical physical nodes, weights and endpoint.');
end
errors=mdemat.utils.analyze.weightedError(a.Values,b.Values,a.Weights);
end
function value=controls(value,errors)
value.ControlL1=errors.L1;value.ControlL2=errors.L2;value.ControlLInf=errors.LInf;
end
function value=compact(value)
for name={'Values','Coordinates','Weights'}
    if isfield(value,name{1}),value=rmfield(value,name{1});end
end
end
