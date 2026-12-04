function report=scientificReport(result,options)
%SCIENTIFICREPORT Compact exact measurements, separate from runtime internals.
% Only declared scalar diagnostics and the retained scientific table columns
% enter this plain record. Checkpoints, coefficient caches, callback slots,
% source-file inventories and GUI bookkeeping never enter the default report.
% Full accepted values remain available through explicit portableResult MAT.
% A bounded DisplayCapture summary separates requested and observed times
% from supporting accepted times for retained physical observations. Sampled
% fields and rendering resources stay out.
arguments
    result = []
    options.observation (1,1) struct = struct()
    options.error (1,1) struct = struct()
end
report=struct('Schema','MdeMat.scientificExperimentReport','Version','1.0.0', ...
    'Problem',"",'Experiment',"",'MeshType',"",'Status',"",'AcceptedTime',[], ...
    'Accuracy',struct(),'Diagnostics',struct(),'Runtime',struct(),'Provenance',struct(),'Error',struct());
if ~isempty(result)
    assert(isstruct(result)&&isscalar(result)&&all(isfield(result,{'Problem','Experiment','MeshType','Tables','Report','Solution'})), ...
        'mdemat:experiment:ScientificReport','Supply one standard example result.');
    for key=["Problem","Experiment","MeshType"],report.(key)=string(result.(key));end
    report.Diagnostics=diagnostics(result.Report,0);
    for key=["Status","ScientificStatus"]
        if isfield(result.Report,key)&&isText(result.Report.(key)),report.(key)=string(result.Report.(key));end
    end
    report.AcceptedTime=retainedTime(result);
    tables=mdemat.application.experiment.scientificTables(result.Tables);
    for name=reshape(string(fieldnames(tables)),1,[])
        tab=tables.(name);columns=struct();
        for key=string(tab.Properties.VariableNames)
            value=tab.(key);
            if mdemat.utils.base.isPlainValue(value),columns.(key)=value;end
        end
        entry=struct('Rows',height(tab),'Columns',columns,'Description',tab.Properties.Description, ...
            'VariableUnits',{tab.Properties.VariableUnits},'VariableDescriptions',{tab.Properties.VariableDescriptions});
        if mdemat.utils.base.isPlainValue(tab.Properties.UserData),entry.Mathematics=tab.Properties.UserData;end
        keys=lower(string(tab.Properties.VariableNames));
        if any(errorColumns(keys,tab.Properties.UserData))
            report.Accuracy.(name)=entry;
        else
            report.Diagnostics.(name)=entry;
        end
    end
    report.Runtime.Numerical=runtime(result.Report,0);
    if isfield(result.Report,'Time')&&isstruct(result.Report.Time)&&isscalar(result.Report.Time)
        report.Runtime.Time=runtime(result.Report.Time,0);
    end
    if isfield(result.Report,'Runtime')&&isstruct(result.Report.Runtime)&&isscalar(result.Report.Runtime)
        report.Runtime.Solver=runtime(result.Report.Runtime,0);
    end
    if isfield(result.Report,'ObservationReport')&&isstruct(result.Report.ObservationReport)&& ...
            isscalar(result.Report.ObservationReport)
        report.Runtime.NumericalObservation=runtime(result.Report.ObservationReport,0);
    end
    if isfield(result,'Details')&&isstruct(result.Details)&&isscalar(result.Details)&& ...
            isfield(result.Details,'FrameCaptureReport')
        capture=displayCapture(result.Details.FrameCaptureReport);
        if ~isempty(fieldnames(capture)),report.DisplayCapture=capture;end
    end
    if isfield(result,'Details')&&isstruct(result.Details)&&isscalar(result.Details)&& ...
            isfield(result.Details,'Options')
        report.Provenance.Options=optionProvenance(result.Details.Options);
    end
end
if ~isempty(fieldnames(options.observation))
    report.Runtime.Experiment=runtime(options.observation,0);
    if isfield(options.observation,'Time')&&~isempty(scalar(options.observation.Time))
        report.AcceptedTime=scalar(options.observation.Time);
    end
    if isfield(options.observation,'Status')&&isText(options.observation.Status)
        report.Status=string(options.observation.Status);
    end
    if isfield(options.observation,'SourceIdentity')&&isstruct(options.observation.SourceIdentity)&& ...
            isscalar(options.observation.SourceIdentity)
        source=options.observation.SourceIdentity;compact=struct();
        for key=["StartStamp","EndStamp","Consistent","ChangedFiles"]
            if isfield(source,key)&&mdemat.utils.base.isPlainValue(source.(key)),compact.(key)=source.(key);end
        end
        report.Provenance.SourceIdentity=compact;
    end
    if isfield(options.observation,'Configuration')&&isstruct(options.observation.Configuration)&& ...
            isscalar(options.observation.Configuration)
        configuration=options.observation.Configuration;
        for key=["Id","Parameters","Source","SourceStamp"]
            if isfield(configuration,key)&&mdemat.utils.base.isPlainValue(configuration.(key))
                report.Provenance.(key)=configuration.(key);
            end
        end
        if ~isfield(report.Provenance,'Options')&&isfield(configuration,'Options')
            % A failed pre-invocation request is reviewed input, not proof
            % that these values reached an accepted numerical computation.
            report.Provenance.ReviewedOptions=optionProvenance(configuration.Options);
        end
    end
    if isfield(options.observation,'Visualization')&&isstruct(options.observation.Visualization)&& ...
            isscalar(options.observation.Visualization)&&isfield(options.observation.Visualization,'NodeCapture')
        capture=displayCapture(options.observation.Visualization.NodeCapture);
        if ~isempty(fieldnames(capture)),report.DisplayCapture=capture;end
    end
end

for key=["Identifier","Message"]
    if isfield(options.error,key)&&isText(options.error.(key)),report.Error.(key)=string(options.error.(key));end
end
report.Scope='Retained error accuracy, physical diagnostics, requested/accepted observation times and measured runtime; full sampled fields and raw accepted values are a separate explicit export.';
end

function record=optionProvenance(value)
% Keep reproducible public inputs, without duplicate defaults or source trees.
record=struct();
if ~isstruct(value)||~isscalar(value),return;end
for key=["EntrySHA256","DefaultSHA256","File","FileSHA256","Effective", ...
        "ExplicitKeys","FileKeys","Origins","AppliedPolicy","Execution"]
    if isfield(value,key)&&mdemat.utils.base.isPlainValue(value.(key)),record.(key)=value.(key);end
end
end

function output=displayCapture(input)
% Read only allowlisted primitive fields. Unknown callbacks/resources are
% neither copied nor invoked, including inside a recognized record array.
output=struct();if ~isstruct(input)||~isscalar(input),return;end
if ~isfield(input,'Mode')||~isText(input.Mode)||ismissing(string(input.Mode))|| ...
        string(input.Mode)~="timeNodes",return;end
truncated=strings(1,0);
for key=["Mode","RetentionError","TimePolicy","MemoryScope"]
    if ~isfield(input,key),continue;end
    [value,valid,cut]=captureValue(input.(key),"text",4096);
    if valid,output.(key)=value;end
    if cut,truncated(end+1)=key;end %#ok<AGROW>
end
for key=["CapturedFrameCount","RetainedBytes","MaximumBytes","MaximumFrames"]
    if ~isfield(input,key),continue;end
    [value,valid]=captureValue(input.(key),"scalar",1);
    if valid,output.(key)=value;end
end
for key=["RetentionLimitReached","AllObservedNodesRetained"]
    if isfield(input,key)&&islogical(input.(key))&&isscalar(input.(key)),output.(key)=input.(key);end
end
for key=["RequestedTimes","UnreachedTimes"]
    if ~isfield(input,key),continue;end
    limit=512;if key=="UnreachedTimes",limit=512^2;end
    [value,valid,cut]=captureValue(input.(key),"times",limit);
    if valid,output.(key)=value;end
    if cut,truncated(end+1)=key;end %#ok<AGROW>
end
if isfield(input,'Records')&&isstruct(input.Records)
    schema=struct('Index',[],'RequestedTimes',[],'AcceptedTime',[],'Pass',[], ...
        'ProcessId',[],'Method',"",'Bytes',[]);
    if isfield(input.Records,'ObservationTime')
        schema.ObservationTime=[];schema.Interpolation=false;schema.SourceTimes=[];schema.Fraction=[];
    end
    [output.Records,cut]=captureRecords(input.Records,schema);
    if cut,truncated(end+1)="Records";end
end
if isfield(input,'Passes')&&isstruct(input.Passes)
    schema=struct('Pass',[],'ProcessId',[],'Method',"",'LastObservedTime',[], ...
        'CapturedNodeCount',[],'UnreachedTimes',[]);
    [output.Passes,cut]=captureRecords(input.Passes,schema);
    if cut,truncated(end+1)="Passes";end
end
if isempty(fieldnames(output)),return;end
output.SummaryTruncated=~isempty(truncated);output.TruncatedFields=truncated;
output.Scope=['Requested nodes, actual accepted endpoints and retention outcomes only. ', ...
    'At most 512 records and passes are shown; raw sampled fields, callbacks and GUI state are excluded.'];
end

function [rows,truncated]=captureRecords(input,schema)
count=min(numel(input),512);rows=repmat(schema,1,count);truncated=numel(input)>count;
for index=1:count
    for key=reshape(string(fieldnames(schema)),1,[])
        if ~isfield(input,key),continue;end
        kind="scalar";limit=1;
        if key=="Method",kind="text";limit=256;
        elseif key=="Interpolation",kind="flag";
        elseif key=="SourceTimes",kind="times";limit=2;
        elseif ismember(key,["RequestedTimes","UnreachedTimes"]),kind="times";limit=512;end
        [value,valid,cut]=captureValue(input(index).(key),kind,limit);
        if valid,rows(index).(key)=value;end
        truncated=truncated||cut;
    end
end
end

function [value,valid,truncated]=captureValue(input,kind,limit)
value=[];valid=false;truncated=false;
if kind=="text"
    if ~isText(input)||ismissing(string(input)),return;end
    valid=true;value=input;
    if strlength(string(input))>limit,value=extractBefore(string(input),limit+1);truncated=true;end
elseif kind=="flag"
    valid=islogical(input)&&isscalar(input);if valid,value=input;end
elseif isnumeric(input)&&isreal(input)&&all(isfinite(input),'all')&&all(input>=0,'all')
    if kind=="scalar"
        valid=isscalar(input)||isempty(input);if valid,value=input;end
    elseif isempty(input)||isvector(input)
        valid=true;value=reshape(input,1,[]);
        if numel(value)>limit,value=value(1:limit);truncated=true;end
    end
end
end

function output=diagnostics(input,depth)
output=struct();if ~isstruct(input)||~isscalar(input)||depth>2,return;end
keys=["InitialMass","FinalMass","MassChange","InitialComponentMass","FinalComponentMass", ...
    "ComponentMassChange","InitialEnergy","FinalEnergy","Energy","ResidualNorm", ...
    "BoundaryResidualNorm","Converged","Steps","CompletedCases","FinalTime", ...
    "Iterations","ActualSolves","TimeControlInterpretation","MassScope"];
for key=keys
    if ~isfield(input,key),continue;end
    value=input.(key);
    if isText(value)||(isnumeric(value)||islogical(value))&&isvector(value)&&numel(value)<=64
        output.(key)=value;
    end
end
for key=["H1","LDG","Linear","Time"]
    if isfield(input,key)&&isstruct(input.(key))&&isscalar(input.(key))
        child=diagnostics(input.(key),depth+1);
        if ~isempty(fieldnames(child)),output.(key)=child;end
    end
end
end

function output=runtime(input,depth)
output=struct();if ~isstruct(input)||~isscalar(input)||depth>2,return;end
for key=["Status","Phase","Time","ElapsedSeconds","WallSeconds","CPUSeconds", ...
        "AssemblySeconds","SolveSeconds","AcceptedSteps","AcceptedStep","CompletedCases", ...
        "RequestedCases","Progress","CurrentBytes","MaximumSampledBytes","InitialBytes", ...
        "FinalBytes","DeltaBytes","Samples","Available","Supported","Source","Scope", ...
        "Measured","ProcessBytes","ResidentBytes","PrivateBytes","PeakScope", ...
        "StartBytes","EndBytes","SampledMaxBytes","SampleCount","PeakMeasured","Reason", ...
        "FirstAvailableBytes","FirstAvailableElapsedSeconds"]
    if ~isfield(input,key),continue;end
    value=input.(key);
    if isText(value)||(isnumeric(value)||islogical(value))&&isscalar(value),output.(key)=value;end
end
for key=["Memory","SampledMemory","Runtime","Stages"]
    if isfield(input,key)&&isstruct(input.(key))&&isscalar(input.(key))
        child=runtime(input.(key),depth+1);
        if ~isempty(fieldnames(child)),output.(key)=child;end
    end
end
for key=["StageSeconds","Stages"]
    if ~isfield(input,key)||~isstruct(input.(key))||~isscalar(input.(key)),continue;end
    stage=struct();
    for name=reshape(string(fieldnames(input.(key))),1,[])
        value=input.(key).(name);
        if isnumeric(value)&&isreal(value)&&isscalar(value),stage.(name)=value;end
    end
    if ~isempty(fieldnames(stage)),output.(key)=stage;end
end
end
function value=scalar(value)
if ~isnumeric(value)||~isreal(value)||~isscalar(value)||~isfinite(value),value=[];end
end
function yes=isText(value)
yes=ischar(value)&&isrow(value)||isstring(value)&&isscalar(value);
end
