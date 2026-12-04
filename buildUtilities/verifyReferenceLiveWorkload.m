function report=verifyReferenceLiveWorkload(options)
%VERIFYREFERENCELIVEWORKLOAD Verify genuine reference frames through worker IPC.
% Two unmodified physical examples share one owned numerical MATLAB process.
% Exact-value oracles below come directly from the original PDE definitions,
% independently of reference suppliers. Only compact plain evidence is kept;
% no numerical process is slowed, no full State or source snapshot is saved.
arguments
    options.OutputDirectory (1,1) string = ""
    options.Timeout (1,1) double {mustBePositive,mustBeFinite} = 180
    options.CleanupTimeout (1,1) double {mustBePositive,mustBeFinite} = 30
end
root=string(fileparts(fileparts(mfilename('fullpath'))));
priorPath=path;priorRng=rng;priorThreads=maxNumCompThreads();priorFigure=get(groot,'CurrentFigure');
environment=onCleanup(@()restoreEnvironment(priorPath,priorRng,priorThreads,priorFigure));
addpath(root);setupMdeMat();
originalFigures=findall(groot,'Type','figure');originalTimers=timerfindall;
caller=figure('Visible','off','Name','Reference IPC caller sentinel');
callerGuard=onCleanup(@()deleteFigure(caller));
figures=findall(groot,'Type','figure');
[~,reviewed]=mdemat.application.experiment.refreshExampleCatalog(force=true);
report=struct('Schema','MdeMat.referenceLiveWorkload','Version','1.0.0','Status','RUNNING', ...
    'Release',version('-release'),'Computer',computer,'ParentPID',feature('getpid'), ...
    'SourceStamp',reviewed.Stamp,'ProductionSourceStamp',reviewed.Snapshot.Production.Stamp, ...
    'MetadataSHA256',reviewed.Snapshot.MetadataSHA256,'Cases',struct([]), ...
    'Scope','Real accepted frames through production worker binary IPC and portable partial results. Independent exact PDE oracles; no rendering benchmark or synthetic delay.');
file="";
if strlength(options.OutputDirectory)>0
    if ~isfolder(options.OutputDirectory),mkdir(options.OutputDirectory);end
    file=fullfile(options.OutputDirectory,'reference-live-report.json');
    assert(~isfile(file),'mdemat:build:ReferenceEvidenceExists','Use a new reference evidence file.');
end
session=mdemat.application.experiment.WorkerSession(workerThreads=1);
sessionGuard=onCleanup(@()closeSession(session,options.CleanupTimeout,false));
try
    first=verifyCase(session,"transport",reviewed.Stamp,options.Timeout,figures,originalTimers,caller);
    report.Cases=first;writeReport(file,report);
    second=verifyCase(session,"diffusion",reviewed.Stamp,options.Timeout,figures,originalTimers,caller);
    report.Cases=[first,second];
    assert(first.WorkerPID==second.WorkerPID&&first.WorkerPID==session.PID&&second.ProcessReused, ...
        'mdemat:build:ReferenceWorkerReuse','The second physical problem did not reuse the same genuine numerical worker.');
    assert(isempty(session.PollErrors),'mdemat:build:ReferenceSessionErrors', ...
        'The reusable session reported an IPC failure: %s',join(session.PollErrors,newline));
    [~,after]=mdemat.application.experiment.refreshExampleCatalog(force=true);
    assert(after.Stamp==reviewed.Stamp&&after.Snapshot.Production.Stamp==reviewed.Snapshot.Production.Stamp, ...
        'mdemat:build:ReferenceSourceChanged','Source changed during reference acceptance.');
    closeSession(session,options.CleanupTimeout,true);clear sessionGuard
    assert(isgraphics(caller)&&sameHandles(timerfindall,originalTimers)&& ...
        sameHandles(findall(groot,'Type','figure'),figures), ...
        'mdemat:build:ReferenceHostOwnership','The worker changed caller-owned Figures or timers.');
    assert(isequal(rng,priorRng)&&maxNumCompThreads()==priorThreads, ...
        'mdemat:build:ReferenceHostEnvironment','The worker changed caller RNG or numerical threads.');
    clear callerGuard
    assert(sameHandles(findall(groot,'Type','figure'),originalFigures), ...
        'mdemat:build:ReferenceFigureCleanup','The reference verifier leaked its own Figure.');
    report.Status='PASS';report.SameWorkerPID=true;report.SourceUnchanged=true;
    report.HostFiguresPreserved=true;report.HostTimersPreserved=true;
    report.HostRngPreserved=true;report.HostThreadsPreserved=true;report.WorkerAndIpcReleased=true;
    assert(mdemat.utils.base.isPlainValue(report),'mdemat:build:ReferencePlainReport','Evidence must remain plain.');
    writeReport(file,report);
catch failure
    report.Status='FAILED';report.Error=struct('Identifier',failure.identifier,'Message',failure.message, ...
        'Report',getReport(failure,'extended','hyperlinks','off'));
    writeReport(file,report);rethrow(failure);
end
clear environment
end

function record=verifyCase(session,kind,stamp,timeout,figures,timers,caller)
if kind=="transport"
    parameters=struct('method',"uwdg",'integrator',"exrk4",'dimension',1,'resolution',32, ...
        'degree',2,'levels',1,'plot',false,'outputDirectory',"", ...
        'finalTime',100,'dt',.0001,'cfl',[],'verbose',0);
    parameters.boundary="periodic";parameters.dataPreset="harmonic";parameters.experiment="space";
    parameters.domainBounds=[-1,1];parameters.waveNumbers=pi;parameters.advection=1;parameters.amplitude=[0,1];
    id="transportStudy";definition="u_t+u_x=0, u(x,0)=sin(pi*x), x in [-1,1], periodic; exact sin(pi*(x-t))";
else
    parameters=struct('method',"h1",'meshType',"structured",'resolution',8,'degree',1, ...
        'finalTime',100,'dt',.001,'plot',false,'outputDirectory',"");
    id="affineDiffusionExample";definition="2*u_t-div([2,.25;.25,1]*grad(u))+3*u=2+3*(1+x+y+t); exact 1+x+y+t on [0,1]^2";
end
owner=mdemat.application.experiment.ExperimentRun( ...
    mdemat.application.experiment.validateRequest(id,parameters),sourceStamp=stamp);
ownerGuard=onCleanup(@()deleteOwner(owner));
frames=struct([]);sequence=0;selected="";selectedSequence=0;numericSeen=false;
referenceTimes=[];stopped=false;clock=tic;
owner.queue(isolated=true,session=session,workerThreads=1,autoPoll=false, ...
    liveVisualization=true,maxPlotPoints=32000,visualizationInterval=.1,visualizationFraction=.25);
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<timeout
    pause(.025);owner.pollWorker();
    collect();
    if ~stopped&&numel(unique(referenceTimes))>=2&&owner.State=="RUNNING"
        owner.cancel();stopped=true;
    end
end
assert(~ismember(owner.State,["QUEUED","RUNNING"]),'mdemat:build:ReferenceLiveTimeout', ...
    'The real reference workload did not reach a terminal within %.3g seconds.',timeout);
collect();
assert(stopped&&owner.State=="PARTIAL"&&isempty(fieldnames(owner.Error))&&isempty(owner.ObservationErrors), ...
    'mdemat:build:ReferencePartial','The genuine cooperative stop did not retain a clean partial result. %s %s', ...
    owner.State,failureText(owner));
assert(numericSeen&&numel(unique(referenceTimes))>=2,'mdemat:build:ReferenceActualFrames', ...
    'At least two genuinely distinct accepted comparison times must cross IPC.');
assert(~owner.WorkerInfo.HasFigures&&sameHandles(findall(groot,'Type','figure'),figures)&& ...
    sameHandles(timerfindall,timers)&&isgraphics(caller), ...
    'mdemat:build:ReferenceNoWorkerFigures','An independent worker changed host graphics/timers or retained a native worker Figure.');
assert(owner.WorkerInfo.ResultConsumed&&owner.WorkerInfo.Persistent, ...
    'mdemat:build:ReferenceConsumed','The real persistent terminal was not consumed.');
identity=owner.ObservationReport.SourceIdentity;
assert(identity.Consistent&&identity.StartStamp==stamp&&identity.EndStamp==stamp, ...
    'mdemat:build:ReferenceIdentity','Worker frames and terminal must belong to the reviewed source.');
assert(owner.ObservationReport.Visualization.FinalFrameCaptured&&strlength(owner.FrameError)==0, ...
    'mdemat:build:ReferenceFinalFrame','The selected reference comparison must survive the actual terminal frame: %s',owner.FrameError);
partial=owner.PartialResult;time=owner.ObservationReport.Time;terminal=owner.LatestFrame;
assert(time>0&&time<100&&terminal.Data.Time==time, ...
    'mdemat:build:ReferenceAcceptedTime','The final comparison does not match the committed stop time.');
assert(isstruct(partial.Visualization)&&~isfield(partial.Visualization,'ReferenceSampler')&& ...
    ~isfield(partial.Visualization,'LastReference'), ...
    'mdemat:build:ReferencePortableScope','A runtime reference supplier leaked into retained results.');
assert(isfield(partial.Details,'References')&&~isempty(partial.Details.References)&& ...
    ~isfield(partial.Details,'ReferenceErrors'), ...
    'mdemat:build:ReferenceRetained','The stopped example must retain actual plain comparison samples.');
recordValue=mdemat.application.experiment.portableResult(partial);
restored=mdemat.application.experiment.restorePortableResult(recordValue);
assert(mdemat.utils.base.isPlainValue(recordValue)&&isequaln(restored.Details.References,partial.Details.References), ...
    'mdemat:build:ReferencePortableValues','Portable inspection changed the genuine reference packet.');
presentation=mdemat.application.experiment.resultPresentation(restored);
view=presentation.Views(find(string({presentation.Views.Id})==string(terminal.ViewId),1));
assert(~isempty(view),'mdemat:build:ReferenceRetainedView','The final selection is absent from portable postprocessing.');
post=mdemat.application.experiment.resultFrame(restored,view,maxPoints=32000);
assert(post.Data.Time==time&&isequaln(post.Data.Samples,terminal.Data.Samples)&& ...
    isequaln(post.Data.References,terminal.Data.References), ...
    'mdemat:build:ReferenceFinalValues','Wire final and portable postprocessing differ in time, geometry, numerical or reference values.');
if kind=="diffusion"
    assert(string(terminal.Kind)=="reference"&&string(terminal.ViewId)==selected&& ...
        terminal.SelectionSequence==selectedSequence, ...
        'mdemat:build:ReferenceSelection','The final packet lost the explicit reference selection.');
end
summary=validateFrame(terminal,kind,toc(clock));
record=struct('Id',id,'Status','PASS','Definition',definition,'Input',parameters, ...
    'WorkerPID',owner.WorkerInfo.PID,'ProcessReused',owner.WorkerInfo.ProcessReused, ...
    'Frames',frames,'AcceptedComparisonTimes',unique(referenceTimes), ...
    'FinalTime',time,'FinalFrame',summary,'SelectedViewId',selected,'SelectionSequence',selectedSequence, ...
    'PortableReferenceCount',numel(restored.Details.References),'HostWorkerFigures',0, ...
    'SourceIdentity',struct('StartStamp',identity.StartStamp,'EndStamp',identity.EndStamp,'Consistent',identity.Consistent), ...
    'WorkerValueWrites',owner.ObservationReport.Visualization.ValueWrites, ...
    'WorkerGeometryWrites',owner.ObservationReport.Visualization.GeometryWrites, ...
    'ObservedWallSeconds',toc(clock),'FinalEqualsPortable',true,'RuntimeSupplierExcluded',true);
clear ownerGuard

    function collect()
        if owner.FrameSequence<=sequence,return;end
        frame=owner.LatestFrame;sequence=owner.FrameSequence;
        assert(isfield(frame,'SourceStamp')&&string(frame.SourceStamp)==stamp&& ...
            mdemat.utils.base.isPlainValue(frame),'mdemat:build:ReferenceFrameIdentity', ...
            'Every received packet needs the reviewed identity and plain physical values.');
        assert(~isempty(frame.Data.Time)&&frame.Data.Time>0, ...
            'mdemat:build:ReferenceAcceptedFrame','An actual positive accepted time is required.');
        value=validateFrame(frame,kind,toc(clock));
        if isempty(frames),frames=value;else,frames(end+1)=value;end %#ok<AGROW>
        if kind=="transport"
            numericSeen=true;referenceTimes(end+1)=frame.Data.Time; %#ok<AGROW>
        elseif string(frame.Kind)~="reference"
            numericSeen=true;
            assert(isempty(frame.Data.References),'mdemat:build:ReferenceIndependentViews', ...
                'The ordinary multidimensional numeric frame must not append an unused reference surface.');
            if strlength(selected)==0&&owner.State=="RUNNING"
                views=owner.LiveViews;index=find(string({views.Kind})=="reference",1);
                assert(~isempty(index),'mdemat:build:ReferenceChoice','The physical reference must be an explicit live choice.');
                selected=string(views(index).Id);owner.selectLiveView(selected);selectedSequence=owner.ViewRequestSequence;
            end
        else
            assert(numericSeen&&strlength(selected)>0&&string(frame.ViewId)==selected&& ...
                frame.SelectionSequence==selectedSequence,'mdemat:build:ReferenceSelectionSequence', ...
                'A reference packet must acknowledge the selected physical view and request sequence.');
            referenceTimes(end+1)=frame.Data.Time; %#ok<AGROW>
        end
    end
end

function record=validateFrame(frame,kind,seconds)
assert(isstruct(frame.Data.Samples)&&~isempty(frame.Data.Samples), ...
    'mdemat:build:ReferenceSamples','A physical comparison requires its true sample coordinates.');
coordinates=sampleCoordinates(frame.Data.Samples);time=frame.Data.Time;
assert(size(coordinates,2)==numel(frame.Data.Samples.Values), ...
    'mdemat:build:ReferenceCoordinateCount','Every numerical value needs its physical coordinate.');
referenceCount=numel(frame.Data.References);referenceKind="";referenceError=[];
if kind=="transport"
    assert(referenceCount==1,'mdemat:build:ReferenceMissingOnWire','A true one-dimensional comparison lost its reference on IPC.');
    reference=frame.Data.References;
    assert(string(reference.Kind)=="analytic"&&reference.Time==time, ...
        'mdemat:build:ReferenceProvenance','Transport comparison must be analytic at the same accepted time.');
    X=sampleCoordinates(reference.Samples);exact=sin(pi*(X(1,:)-time));
    referenceError=max(abs(reference.Samples.Values-exact));referenceKind=string(reference.Kind);
    assert(isequaln(X,coordinates),'mdemat:build:ReferenceTransportCoordinates', ...
        'This analytic transport producer must use the selected physical cell traces.');
    assert(referenceError<=3e-13,'mdemat:build:ReferenceTransportExact', ...
        'Transport reference differs from the independently evaluated original PDE: %.17g.',referenceError);
    numericError=max(abs(frame.Data.Samples.Values-sin(pi*(coordinates(1,:)-time))));
elseif string(frame.Kind)=="reference"
    assert(referenceCount==0&&contains(string(frame.Data.Note),"analytic"), ...
        'mdemat:build:ReferenceStandaloneProvenance','The selected analytic surface must be independent and retain its provenance note.');
    exact=1+coordinates(1,:)+coordinates(2,:)+time;
    referenceError=max(abs(frame.Data.Samples.Values-exact));referenceKind="analytic";numericError=[];
    assert(referenceError<=3e-13,'mdemat:build:ReferenceDiffusionExact', ...
        'Diffusion reference differs from its independently evaluated affine solution: %.17g.',referenceError);
else
    assert(size(coordinates,1)==2,'mdemat:build:ReferenceSpatialDimension','The second problem must be a genuine two-dimensional field.');
    numericError=max(abs(frame.Data.Samples.Values-(1+coordinates(1,:)+coordinates(2,:)+time)));
    assert(numericError<=2e-10,'mdemat:build:ReferenceAffineField','The original affine patch accuracy contract failed: %.17g.',numericError);
end
record=struct('Sequence',frame.Sequence,'SelectionSequence',frame.SelectionSequence, ...
    'HostElapsedSeconds',seconds,'AcceptedTime',time,'ViewId',string(frame.ViewId), ...
    'Kind',string(frame.Kind),'GeometryId',string(frame.GeometryId),'Points',size(coordinates,2), ...
    'CoordinateMinimum',min(coordinates,[],2).','CoordinateMaximum',max(coordinates,[],2).', ...
    'CoordinateSHA256',string(mdemat.utils.base.hash(coordinates)), ...
    'ValuesSHA256',string(mdemat.utils.base.hash(frame.Data.Samples.Values)), ...
    'ReferenceCount',referenceCount,'ReferenceKind',referenceKind,'ReferenceMaximumError',referenceError, ...
    'NumericMaximumError',numericError,'ProvenanceNote',string(frame.Data.Note));
end
function coordinates=sampleCoordinates(sample)
assert(isstruct(sample)&&isscalar(sample)&&isfield(sample,'Values'), ...
    'mdemat:build:ReferencePhysicalData','A reference requires its true numerical sample record.');
if isfield(sample,'Coordinates'),coordinates=sample.Coordinates;
else
    assert(isfield(sample,'Axes')&&iscell(sample.Axes),'mdemat:build:ReferencePhysicalData','Actual axes are required.');
    axes=sample.Axes;points=cell(size(axes));[points{:}]=ndgrid(axes{:});
    coordinates=zeros(numel(axes),numel(points{1}));
    for k=1:numel(axes),coordinates(k,:)=points{k}(:).';end
end
end
function closeSession(session,limit,strict)
if ~isvalid(session),return;end
session.close();clock=tic;
while (session.IsRunning||isfolder(session.Directory))&&toc(clock)<limit,pause(.05);end
if strict
    assert(~session.IsRunning&&~isfolder(session.Directory), ...
        'mdemat:build:ReferenceWorkerCleanup','The owned numerical worker or its IPC directory was not reclaimed.');
end
end
function deleteOwner(owner)
if ~isempty(owner)&&isvalid(owner),delete(owner);end
end
function deleteFigure(figure)
if isgraphics(figure),delete(figure);end
end
function yes=sameHandles(a,b)
yes=isempty(setdiff(a,b))&&isempty(setdiff(b,a));
end
function restoreEnvironment(priorPath,priorRng,priorThreads,priorFigure)
path(priorPath);rng(priorRng);maxNumCompThreads(priorThreads);
if isempty(priorFigure)||isgraphics(priorFigure),set(groot,'CurrentFigure',priorFigure);end
end
function text=failureText(owner)
text="";if isfield(owner.Error,'Report'),text=string(owner.Error.Report);end
end
function writeReport(file,report)
if strlength(file)>0,writeBuildEvidence(file,report);end
end
