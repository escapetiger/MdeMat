function presentation=resultPresentation(result,definition)
%RESULTPRESENTATION Describe actual research results without sampling a field.
%   Views are small data-only selectors for plotResultView. No numerical
%   method is rerun, no unknown object is reflected, and no kinetic tensor is
%   expanded. Tables and output paths describe only retained results.
arguments
    result
    definition (1,1) struct = struct()
end
blank=struct('Id',"",'Title',"",'Kind',"",'Path',{{}},'SpacePath',{{}}, ...
    'Field',"",'Component',1,'Index',1,'X',"",'Y',"",'Note',"", ...
    'Transform',"value",'Weights',[],'Velocity',[],'Scale',"linear",'Rows',[], ...
    'SeriesKey',"",'Category',"",'ReferenceOf',"",'ReferenceId',"");
views=repmat(blank,1,0);limits=strings(0,1);
if (isnumeric(result)||isstruct(result))&&isempty(result)
    presentation=struct('Version','1.0.0','Title',"No results yet", ...
        'Summary',"No accepted result is available. Select and run a problem to inspect its actual solution and diagnostics.", ...
        'Tables',struct('Id',{},'Title',{},'Rows',{},'Columns',{}),'Views',views,'DefaultViews',strings(1,0), ...
        'Artifacts',strings(0,1),'Limitations',strings(0,1));return;
end
required={'Problem','Experiment','MeshType','State','Solution','Tables','Report','Manifest','Details'};
assert(isstruct(result)&&isscalar(result)&&all(isfield(result,required)), ...
    'mdemat:experiment:ResultPresentation','Supply one standard example result.');
title=string(result.Problem)+" · "+string(result.Experiment);
if isfield(definition,'Title'),title=string(definition.Title);end
summary=["Problem: "+string(result.Problem);"Study: "+string(result.Experiment);"Mesh: "+string(result.MeshType)];
if isfield(result.Details,'Partial')&&isequal(result.Details.Partial,true)
    summary(end+1,1)="Partial result: only actual accepted states and completed cases are shown.";
end
time=acceptedTime(result);
if ~isempty(time),summary(end+1,1)="Accepted time: "+string(sprintf('%.17g',time));end
if isfield(result.Details,'ReferenceStatus')&&isstruct(result.Details.ReferenceStatus)&& ...
        isfield(result.Details.ReferenceStatus,'Available')&&~result.Details.ReferenceStatus.Available
    limits(end+1)="Reference display unavailable: "+string(result.Details.ReferenceStatus.Reason);
end
if isfield(result.Details,'ReferenceErrors')
    limits=[limits;"Reference sampling: "+reshape(string(result.Details.ReferenceErrors),[],1)];
end
if isstruct(result.Report)&&isscalar(result.Report)
    for key=["Status","ScientificStatus"]
        if isfield(result.Report,key)&&(ischar(result.Report.(key))||isstring(result.Report.(key)))
            summary(end+1,1)=key+": "+string(result.Report.(key));
        end
    end
    summary=[summary(:);reportSummary(result.Report,"")];
end
if isfield(result.Details,'Solver')&&isstruct(result.Details.Solver)&&isscalar(result.Details.Solver)
    for key=["Method","Class","Integrator"]
        if isfield(result.Details.Solver,key)&&(ischar(result.Details.Solver.(key))||isstring(result.Details.Solver.(key)))
            summary(end+1,1)="Actual algorithm "+key+": "+string(result.Details.Solver.(key));
        end
    end
end

% The trajectory examples retain method histories explicitly. Convergence
% studies which did not retain trajectories keep their actual tables only.
if isfield(result.Details,'times')&&isfield(result.Details,'solutions')&& ...
        iscell(result.Details.times)&&iscell(result.Details.solutions)
    for method=1:min(numel(result.Details.times),numel(result.Details.solutions))
        values=result.Details.solutions{method};times=result.Details.times{method};
        if ~isnumeric(values)||~ismatrix(values)||~isnumeric(times)||size(values,2)~=numel(times),continue;end
        label="Method "+method;
        if isfield(result.Details,'names')&&numel(result.Details.names)>=method,label=string(result.Details.names{method});end
        for component=1:size(values,1)
            add("trajectory",{'Details','solutions'},"",component,method,"","", ...
                label+" · u_"+component+"(t)","Retained accepted trajectory; display sampling preserves the original history.");
            views(end).Id=trajectoryId("trajectory",label,component);
            views(end).SeriesKey=lower(label);
            if isfield(result.Details,'referenceValues')&&iscell(result.Details.referenceValues)&& ...
                    numel(result.Details.referenceValues)>=method&& ...
                    isnumeric(result.Details.referenceValues{method})&& ...
                    isequal(size(result.Details.referenceValues{method}),size(values))
                add("trajectoryError",{'Details','solutions'},"referenceValues",component,method,"","AbsoluteError", ...
                    label+" · absolute error over time","Compare retained reference values at the same accepted times; no reintegration or reference callbacks.");
                views(end).Id=trajectoryId("trajectoryError",label,component);
                views(end).SeriesKey=lower(label);views(end).Scale="semilogy";
            end
        end
        if size(values,1)==2
            add("phase",{'Details','solutions'},"",1,method,"","", ...
                label+" · phase portrait", "Coordinates are the two retained state components; this is not a limit-cycle accuracy claim.");
            views(end).Id=trajectoryId("phase",label,1);
            views(end).SeriesKey=lower(label);
        end
    end
elseif isstruct(result.Solution)&&isscalar(result.Solution)&& ...
        all(isfield(result.Solution,{'Times','Trajectory'}))
    method=acceptedMethod(result);
    for component=1:size(result.Solution.Trajectory,1)
        add("trajectory",{'Solution','Trajectory'},"",component,1,"","", ...
            "Accepted trajectory · u_"+component,"Contains only times accepted before stopping.");
        views(end).Id=trajectoryId("trajectory",method,component);
        views(end).SeriesKey=lower(method);
        if isfield(result.Solution,'ReferenceValues')&&isnumeric(result.Solution.ReferenceValues)&& ...
                isequal(size(result.Solution.ReferenceValues),size(result.Solution.Trajectory))
            add("trajectoryError",{'Solution','Trajectory'},"ReferenceValues",component,1,"","AbsoluteError", ...
                method+" · absolute error over time","Compare retained values and references at matching accepted times; no future errors are invented.");
            views(end).Id=trajectoryId("trajectoryError",method,component);
            views(end).SeriesKey=lower(method);views(end).Scale="semilogy";
        end
    end
    if size(result.Solution.Trajectory,1)==2
        add("phase",{'Solution','Trajectory'},"",1,1,"","", ...
            method+" · phase portrait","Coordinates are the two saved accepted components; unaccepted stages are not reconstructed.");
        views(end).Id=trajectoryId("phase",method,1);
        views(end).SeriesKey=lower(method);
    end
elseif isstruct(result.Solution)&&isscalar(result.Solution)&& ...
        all(isfield(result.Solution,{'U','Time'}))&&isnumeric(result.Solution.U)&& ...
        isvector(result.Solution.U)&&numel(result.Solution.U)<=8&& ...
        ~any(isfield(result.Solution,{'Space','Grid'}))
    summary(end+1,1)="Accepted solution U: "+string(mat2str(result.Solution.U,8));
    for component=1:numel(result.Solution.U)
        add("accepted",{'Solution'},"U",component,1,"","", ...
            "Accepted sample · u_"+component,"Only this accepted sample was retained; a trajectory is not invented.");
    end
elseif isnumeric(result.Solution)&&ismatrix(result.Solution)&& ...
        isfield(result.Details,'x')&&size(result.Solution,2)==numel(result.Details.x)
    for method=1:min(20,size(result.Solution,1))
        label="Method "+method;
        if isfield(result.Details,'names')&&numel(result.Details.names)>=method,label=string(result.Details.names{method});end
        add("profile",{'Solution'},"",1,method,"","",label+" · retained spatial solution", ...
            "Plot retained physical-space nodes only; unsaved boundary values are not inferred.");
        views(end).SeriesKey=lower(label);
        for reference=["continuousExact","semiDiscreteExact"]
            if ~isfield(result.Details,reference)||~isnumeric(result.Details.(reference))|| ...
                    ~isvector(result.Details.(reference))||numel(result.Details.(reference))~=numel(result.Details.x)
                continue;
            end
            meaning="Exact continuous solution";if reference=="semiDiscreteExact",meaning="Exact semidiscrete evolution";end
            add("profileError",{'Solution'},reference,1,method,"","AbsoluteError", ...
                label+" · absolute error against "+meaning, ...
                "Pointwise errors on retained nodes. Continuous PDE and temporal errors use different reference meanings.");
            views(end).SeriesKey=lower(label);views(end).Scale="semilogy";
        end
    end
end

available=~isfield(result.Details,'StateAvailable')||~isequal(result.Details.StateAvailable,false);
if available
    describeSolution(result.Solution,{'Solution'},{});
    state=result.State;
    if knownState(state)
        if isa(state,'mdemat.application.radiation.MacroMicroState')
            add("kinetic",{'State'},"Density",1,1,"","","Radiation angular-integrated density", ...
                "Use the original physical angular integral without constructing the full phase-space intensity.");
        elseif isa(state,'mdemat.application.plasma.HermiteState')||isa(state,'mdemat.application.plasma.ApHermiteState')
            add("kinetic",{'State'},"Density",1,1,"","","Plasma density", ...
                "Use the zeroth physical moment; the AP representation includes equilibrium scaling.");
            add("kinetic",{'State'},"ElectricField",1,1,"","","Plasma electric field", ...
                "Use the physical electric field and its actual scaling; Hermite coefficients are not distribution values.");
            add("kinetic",{'State'},"Potential",1,1,"","","Plasma potential", ...
                "Use the physical potential with its representation scaling.");
            if isa(state,'mdemat.application.plasma.ApHermiteState')
                views(end-1).Title="Plasma electric-field perturbation";
                views(end-1).Note="E_pert=√T₀ √ρ∞ Q; the equilibrium background is not added to the perturbation.";
                views(end).Title="Plasma potential perturbation";
                views(end).Note="P_pert=T₀ Ψ/√ρ∞; the scaled unknown Ψ is not itself the physical potential.";
            end
        elseif isa(state,'mdemat.custom.execution.SpatialState')&&strcmp(class(state.XDisc),'mdemat.common.fem.Space')
            addCoefficients(state.Dofs,{'State','Dofs'},{'State','XDisc'},"Accepted state");
        end
        if isa(state,'mdemat.application.radiation.MacroMicroState')|| ...
                isa(state,'mdemat.application.plasma.HermiteState')||isa(state,'mdemat.application.plasma.ApHermiteState')
            directions=kineticDirections(state);
            for direction=1:size(directions,2)
                velocity=directions(:,direction);
                add("kinetic",{'State'},"Distribution",1,direction,"","", ...
                    "Distribution slice · v="+string(mat2str(velocity.',6)), ...
                    "Reconstruct the physical distribution at the selected native angle/velocity, rather than interpreting modal coefficients as values.");
                views(end).Velocity=velocity;
                views(end).Id="kinetic:State:Distribution:"+join(compose("%.17g",velocity),",");
            end
            limits(end+1)="Directional views reconstruct one native angle/velocity at a time, without expanding the entire phase space.";
        end
        if isfield(state.History,'time')&&isnumeric(state.History.time)
            times=state.History.time;
            for key=reshape(string(fieldnames(state.History)),1,[])
                values=state.History.(key);
                if key=="time"||~isnumeric(values)||~isvector(values)||numel(values)~=numel(times)||isempty(values),continue;end
                add("history",{'State','History'},key,1,1,"time",key, ...
                    "Physical history · "+key,"Original recorded diagnostics; a change is not automatically a conservation error.");
                if isreal(values),summary(end+1,1)=key+" final value: "+string(sprintf('%.8g',values(end)));end
            end
        end
    end
else
    limits(end+1)="The borrowed working state is no longer available; show only independently retained data and completed tables.";
end

% Reference records are numerical samples with their own physical geometry.
% In multiple dimensions a comparison gets its own Figure rather than a
% second overlapping surface. One-dimensional references accompany the
% numerical curve directly in resultViewData.
originalViews=views;
if isfield(result.Details,'References')&&isstruct(result.Details.References)
    for referenceIndex=1:numel(result.Details.References)
        item=result.Details.References(referenceIndex);
        if ~all(isfield(item,{'Id','Label','Kind','Time','Samples','TargetViewId'}))||isempty(item.Samples),continue;end
        base=find(string({originalViews.Id})==string(item.TargetViewId),1);
        if isempty(base)||referenceDimension(item.Samples)<2,continue;end
        sourceView=originalViews(base);
        add("reference",{'Details','References'},sourceView.Field,sourceView.Component,referenceIndex,"","", ...
            string(item.Label)+" · "+sourceView.Title, ...
            "Retained reference samples preserve their coordinates, provenance and comparison time; no callbacks or new solve.");
        views(end).Id=string(item.Id);views(end).ReferenceOf=sourceView.Id;
        views(end).ReferenceId=string(item.Id);
    end
end
% During a live execution the producer declares possible references, while
% the trusted execution capture samples only the selected one. No callback
% is stored in this descriptor or invoked by ordinary postprocessing.
if isfield(result.Details,'ReferenceFields')
    fields=string(result.Details.ReferenceFields);
    for sourceView=originalViews
        if ~ismember(sourceView.Field,fields)||~multipleSpatialDimensions(result,sourceView),continue;end
        id=sourceView.Id+":reference";
        if any(string({views.Id})==id),continue;end
        add("reference",{},sourceView.Field,sourceView.Component,1,"","", ...
            "Reference · "+sourceView.Title,"Sampled by the original producer at the selected physical coordinates and accepted time.");
        views(end).Id=id;views(end).ReferenceOf=sourceView.Id;views(end).ReferenceId=id;
    end
end

scientific=mdemat.application.experiment.scientificTables(result.Tables);
tableNames=fieldnames(scientific);tables=repmat(struct('Id',"",'Title',"",'Rows',0,'Columns',strings(0,1)),1,0);
for index=1:numel(tableNames)
    name=tableNames{index};tab=scientific.(name);if ~istable(tab),continue;end
    tables(end+1)=struct('Id',string(name),'Title',string(name),'Rows',height(tab), ...
        'Columns',string(tab.Properties.VariableNames)); %#ok<AGROW>
    if height(tab)==0,continue;end
    numericNames=strings(1,0);
    for key=string(tab.Properties.VariableNames)
        value=tab.(key);
        if isnumeric(value)&&isreal(value)&&ismatrix(value)&&size(value,2)==1,numericNames(end+1)=key;end %#ok<AGROW>
    end
    metadata=tab.Properties.UserData;
    [x,scale]=curveAxis(tab,numericNames);
    for key=numericNames
        if key==x||~isMetric(key,metadata),continue;end
        category="";
        if strlength(x)==0,category=categoryColumn(tab);end
        groups=tableGroups(tab,strlength(category)>0);
        for group=1:numel(groups)
            measured=tab.(key);
            if ~any(isfinite(measured(groups(group).Rows)))
                limits(end+1)="Table "+name+" / "+key+" has no finite evaluations in this group; no empty error plot is created. Original rows and failure diagnostics remain available.";
                continue;
            end
            label=string(name)+" · "+key;
            if strlength(groups(group).Title)>0,label=label+" · "+groups(group).Title;end
            add("table",{'Tables',name},"",1,group,x,key,label, ...
                "Connect actual values within the same group only; original table metadata defines errors and references.");
            views(end).Rows=groups(group).Rows;
            views(end).Category=category;
            if ismember("Method",string(tab.Properties.VariableNames))&&strlength(category)==0
                views(end).SeriesKey=lower(string(tab.Method(groups(group).Rows(1))));
            end
            if isErrorMetric(key,metadata)||declaredValue(key,metadata),views(end).Scale=scale;end
            if strlength(category)>0,views(end).Scale="linear";end
        end
    end
end
summary(end+1,1)="Retained tables: "+numel(tables)+"; available views: "+numel(views);
if isempty(views)
    limits(end+1)="This result contains no recognized retained field or curve. Postprocessing does not rerun the problem.";
elseif ~any(ismember([views.Kind],["fem","fdm","kinetic","trajectory","profile","phase","accepted","trajectoryError","profileError"]))
    limits(end+1)="This study retained diagnostics, errors or timings rather than the full solution field.";
end
limits(end+1)="3D fields use actual sample clouds. Explicit point budgets bound displays; unknown objects and low-rank tensors are not automatically densified.";
limits(end+1)="Views list actual solution variables, physical diagnostics and errors. Runtime details and raw numerical records are inspected separately.";
presentation=struct('Version','1.0.0','Title',title,'Summary',summary(:),'Tables',tables, ...
    'Views',views,'DefaultViews',defaultViews(views),'Artifacts',artifacts(result.Manifest),'Limitations',unique(limits(:),'stable'));

    function add(viewKind,viewPath,viewField,viewComponent,viewIndex,viewX,viewY,viewLabel,viewNote,viewSpacePath)
        if nargin<10,viewSpacePath={};end
        newView=blank;newView.Id=viewKind+":"+join(string(viewPath),".")+":"+viewField+":"+viewComponent+":"+viewIndex+":"+viewX+":"+viewY;newView.Title=viewLabel;newView.Kind=viewKind;
        newView.Path=viewPath;newView.SpacePath=viewSpacePath;newView.Field=viewField;newView.Component=viewComponent;
        newView.Index=viewIndex;newView.X=viewX;newView.Y=viewY;newView.Note=viewNote;views(end+1)=newView;
    end
    function describeSolution(solutionValue,solutionPath,solutionSpacePath)
        if ~isstruct(solutionValue)||~isscalar(solutionValue),return;end
        if isfield(solutionValue,'Grid')&&isfield(solutionValue,'Values')&&isnumeric(solutionValue.Values)
            for solutionComponent=1:size(solutionValue.Values,2)
                add("fdm",solutionPath,"Values",solutionComponent,1,"","", ...
                    "Nodal solution · component "+solutionComponent,"Actual retained node/cell-center data and mesh.");
            end
            return;
        end
        if isfield(solutionValue,'Space')&&strcmp(class(solutionValue.Space),'mdemat.common.fem.Space')
            solutionSpacePath=[solutionPath,{'Space'}];
        end
        if isempty(solutionSpacePath)&&isfield(result.Details,'Space')&&strcmp(class(result.Details.Space),'mdemat.common.fem.Space')
            solutionSpacePath={'Details','Space'};
        end
        if ~isempty(solutionSpacePath)
            solutionLabel="Solution field";
            if numel(solutionPath)>1,solutionLabel=string(solutionPath{end})+" · solution field";end
            if all(isfield(solutionValue,{'U','Velocity','VelocityWeights'}))&& ...
                    coefficientVelocityFields(solutionValue,readPath(result,solutionSpacePath))
                add("fem",solutionPath,"U",1,1,"","",solutionLabel+" · weighted total density", ...
                    "ρ(x)=Σ_r w_r f_r(x), using the retained physical velocity weights; this is not an unweighted direction average.",solutionSpacePath);
                views(end).Transform="weightedSum";views(end).Weights=solutionValue.VelocityWeights(:);
                views(end).Id=views(end).Id+":weightedSum";
            end
            addCoefficients(solutionValue,solutionPath,solutionSpacePath,solutionLabel);return;
        end
        for solutionName=reshape(string(fieldnames(solutionValue)),1,[])
            if ~isstruct(solutionValue.(solutionName))||~isscalar(solutionValue.(solutionName)),continue;end
            associatedSpacePath={};
            if isfield(result.Details,'Spaces')&&isfield(result.Details.Spaces,solutionName)&& ...
                    strcmp(class(result.Details.Spaces.(solutionName)),'mdemat.common.fem.Space')
                associatedSpacePath={'Details','Spaces',char(solutionName)};
            end
            if numel(solutionPath)<3
                describeSolution(solutionValue.(solutionName),[solutionPath,{char(solutionName)}],associatedSpacePath);
            end
        end
    end
    function addCoefficients(coefficientFields,coefficientPath,coefficientSpacePath,coefficientPrefix)
        coefficientSpace=readPath(result,coefficientSpacePath);coefficientKeys=fieldnames(coefficientFields);
        if ~strcmp(coefficientPath{end},'Dofs')
            coefficientKeys=intersect(coefficientKeys,{'U','Coefficients','Q','Gradient','Flux','Potential','Pressure'},'stable');
        end
        if isfield(coefficientFields,'U')
            coefficientKeys=[{'U'};setdiff(coefficientKeys,{'U','Coefficients'},'stable')];
        end
        for coefficientKeyIndex=1:numel(coefficientKeys)
            coefficientName=coefficientKeys{coefficientKeyIndex};coefficientValue=coefficientFields.(coefficientName);
            if ~isnumeric(coefficientValue)||~ismatrix(coefficientValue)||isempty(coefficientValue)|| ...
                    size(coefficientValue,1)~=coefficientSpace.NGlobalDofs,continue;end
            coefficientCount=coefficientSpace.Element.ValueShape*size(coefficientValue,2);
            for coefficientComponent=1:coefficientCount
                add("fem",coefficientPath,string(coefficientName),coefficientComponent,1,"","", ...
                    coefficientPrefix+" · "+coefficientName+" ["+coefficientComponent+"]", ...
                    "Reconstruct the retained discrete field, preserving independent DG traces without averaging across interfaces.",coefficientSpacePath);
                if strcmp(coefficientName,'U')&&coefficientVelocityFields(coefficientFields,coefficientSpace)
                    velocity=coefficientFields.Velocity(:,coefficientComponent);
                    views(end).Title=coefficientPrefix+" · f(x,v="+string(mat2str(velocity.',6))+")";
                    views(end).Note="Discrete-velocity branch "+coefficientComponent+"; directions exchange mass at reflecting walls.";
                    views(end).Velocity=velocity;
                end
            end
        end
    end
end

function d=referenceDimension(sample)
d=0;if isfield(sample,'Axes'),d=numel(sample.Axes);
elseif isfield(sample,'Coordinates'),d=size(sample.Coordinates,1);end
end
function yes=multipleSpatialDimensions(result,view)
yes=false;
if view.Kind=="fem"
    % Exact supported types prevent postprocessing from invoking arbitrary
    % subclass getters while interpreting a saved numerical record.
    space=readPath(result,view.SpacePath);
    yes=strcmp(class(space),'mdemat.common.fem.Space')&&space.NDims>1; %#ok<STISA>
elseif view.Kind=="fdm"
    value=readPath(result,view.Path);yes=isstruct(value)&&isfield(value,'Grid')&&value.Grid.NDims>1;
elseif view.Kind=="kinetic"
    value=readPath(result,view.Path);yes=knownState(value)&&value.XDisc.NDims>1;
end
end

function yes=knownState(value)
yes=ismember(string(class(value)),["mdemat.custom.execution.State","mdemat.custom.execution.SpatialState", ...
    "mdemat.custom.execution.KineticState","mdemat.application.plasma.HermiteState", ...
    "mdemat.application.plasma.ApHermiteState","mdemat.application.radiation.MacroMicroState"])&& ...
    isscalar(value)&&isvalid(value);
end
function value=readPath(value,path)
for k=1:numel(path)
    key=path{k};
    if isstruct(value)&&isscalar(value)&&isfield(value,key)
        value=value.(key);
    elseif knownState(value)&&ismember(string(key),["XDisc","Dofs","History"])
        value=value.(key);
    else
        error('mdemat:experiment:ResultPath','The retained result path is unavailable.');
    end
end
end

function yes=coefficientVelocityFields(value,space)
yes=space.Element.ValueShape==1&&all(isfield(value,{'U','Velocity','VelocityWeights'}))&& ...
    isnumeric(value.U)&&ismatrix(value.U)&&size(value.U,1)==space.NGlobalDofs&& ...
    isnumeric(value.Velocity)&&size(value.Velocity,1)==space.NDims&& ...
    size(value.Velocity,2)==size(value.U,2)&&isnumeric(value.VelocityWeights)&& ...
    numel(value.VelocityWeights)==size(value.U,2)&&all(isfinite(value.VelocityWeights))&& ...
    all(value.VelocityWeights>0);
end
function id=trajectoryId(kind,method,component)
id=kind+":method:"+method+":component:"+component;
end
function method=acceptedMethod(result)
method="Method 1";
if isfield(result.Solution,'Method')&& ...
        (ischar(result.Solution.Method)||isstring(result.Solution.Method)&&isscalar(result.Solution.Method))
    method=string(result.Solution.Method);
elseif isfield(result.Details,'AcceptedBoundary')&&isfield(result.Details.AcceptedBoundary,'Method')
    method=string(result.Details.AcceptedBoundary.Method);
end
end

function directions=kineticDirections(state)
% Register native velocity/chart nodes, never Hermite mode numbers. Each
% selected view evaluates one direction, without a full phase-space tensor.
space=state.VDisc;
if isa(state,'mdemat.application.radiation.MacroMicroState')
    if ~isempty(space.Rhs),space=space.Rhs;else,space=space.Lhs;end
end
directions=[];
if isempty(space),return;end
projection=space.Projection;
if ~isempty(projection),directions=projection.Nodes;end
if ~isnumeric(directions)||~ismatrix(directions)||any(~isfinite(directions),'all'),directions=[];end
end

function ids=defaultViews(views)
ids=strings(1,0);if isempty(views),return;end
physical=ismember([views.Kind],["fem","fdm","kinetic","trajectory","phase","accepted","profile"]);
% All physical selectors remain available. Defaults favour true density and
% named physical variables; native angular slices are intentionally on demand.
primary=physical&[views.Transform]=="weightedSum";
primary=primary|(physical&[views.Kind]=="kinetic"&[views.Field]~="Distribution");
primary=primary|(physical&[views.Kind]~="kinetic"&[views.Component]==1);
ids=[string({views(primary).Id}),string({views(physical&~primary).Id})];
end

function [x,scale]=curveAxis(tab,names)
x="";scale="linear";info=tab.Properties.UserData;preferred=strings(1,0);
if isstruct(info)&&isscalar(info)
    if isfield(info,'PlotXAxis')
        declared=string(info.PlotXAxis);
        assert(isscalar(declared)&&ismember(declared,names), ...
            'mdemat:experiment:CurveAxis','PlotXAxis must name one retained numeric scalar column.');
        x=declared;
    elseif isfield(info,'RateAxis')&&ismember(string(info.RateAxis),["h","dt"])
        if string(info.RateAxis)=="dt",preferred=["Dt","dt","TimeStep"];else,preferred=["H","h","Scale"];end
    elseif isfield(info,'Mode')&&string(info.Mode)=="time"
        preferred=["Dt","dt","TimeStep"];
    end
end
if isempty(preferred),preferred=["H","h","Scale","Dt","dt","TimeStep"];end
if strlength(x)==0
    for key=[preferred,"Time","time","nx","Nx","Level","k","Repetition","Component","Direction"]
        if ~ismember(key,names),continue;end
        values=tab.(key);
        if height(tab)>1&&numel(unique(values(isfinite(values))))<2,continue;end
        x=key;break;
    end
end
if ismember(x,["H","h","Scale","Dt","dt","TimeStep","nx","Nx"]),scale="loglog";end
if isstruct(info)&&isscalar(info)&&isfield(info,'PlotScale')
    scale=string(info.PlotScale);
    assert(isscalar(scale)&&ismember(scale,["linear","loglog","semilogx","semilogy"]), ...
        'mdemat:experiment:CurveScale','PlotScale must declare linear, loglog, semilogx or semilogy.');
end
end

function yes=isErrorMetric(key,metadata)
name=lower(string(key));
yes=errorColumns(name,metadata)&& ...
    ~any(contains(name,["order","control","reference"]));
end

function yes=isMetric(key,metadata)
name=lower(string(key));
yes=isErrorMetric(key,metadata)||declaredValue(key,metadata)|| ...
    any(contains(name,["masschange","energy","entropy","distance","residual"]));
end
function yes=declaredValue(key,metadata)
yes=false;
if isstruct(metadata)&&isscalar(metadata)&&isfield(metadata,'ValueColumns')&& ...
        (ischar(metadata.ValueColumns)||isstring(metadata.ValueColumns)||iscellstr(metadata.ValueColumns))
    yes=ismember(lower(string(key)),lower(string(metadata.ValueColumns)));
end
end
function key=categoryColumn(tab)
key="";
for name=["Method","Boundary","Case","Solver"]
    if ~ismember(name,string(tab.Properties.VariableNames)),continue;end
    values=tab.(name);
    if isstring(values)||iscellstr(values)||iscategorical(values)
        if size(values,2)==1,key=name;return;end
    end
end
end
function groups=tableGroups(tab,categoricalComparison)
rows=(1:height(tab)).';
metadata=tab.Properties.UserData;
if isstruct(metadata)&&isscalar(metadata)&&isfield(metadata,'PlotRows')
    rows=metadata.PlotRows;
    if ~isempty(rows),validateattributes(rows,{'double'},{'vector','integer','positive','<=',height(tab)});end
    rows=unique(rows(:),'stable');
end
if isempty(rows),groups=repmat(struct('Rows',[],'Title',""),1,0);return;end
if categoricalComparison
    groups=struct('Rows',rows,'Title',"");return;
end
labels=repmat("",height(tab),1);
for key=["Method","Solver","Boundary","Case"]
    if ~ismember(key,string(tab.Properties.VariableNames)),continue;end
    values=tab.(key);
    if ~(isstring(values)||iscellstr(values)||iscategorical(values)),continue;end
    if size(values,2)~=1,continue;end
    labels=labels+" "+key+"="+string(values);
end
names=unique(labels(rows),'stable');groups=repmat(struct('Rows',[],'Title',""),1,numel(names));
for k=1:numel(names),groups(k)=struct('Rows',rows(labels(rows)==names(k)),'Title',strtrim(names(k)));end
end
function time=acceptedTime(result)
time=retainedTime(result);
end
function paths=artifacts(value)
paths=strings(0,1);if ~isstruct(value)||~isscalar(value),return;end
for name=reshape(string(fieldnames(value)),1,[])
    entry=value.(name);
    if isstruct(entry)&&isscalar(entry),paths=[paths;artifacts(entry)]; %#ok<AGROW>
    elseif (contains(lower(name),"file")||contains(lower(name),"directory")||name=="Artifacts")&& ...
            (ischar(entry)||isstring(entry)||iscellstr(entry))
        items=string(entry);items=items(strlength(items)>0);paths=[paths;items(:)]; %#ok<AGROW>
    end
end
paths=unique(paths(:),'stable');
end
function lines=reportSummary(report,prefix)
lines=strings(0,1);
for key=["InitialMass","FinalMass","MassChange","InitialEnergy","FinalEnergy", ...
        "Energy","ResidualNorm","BoundaryResidualNorm","Converged","Steps","CompletedCases","FinalTime"]
    if ~isfield(report,key),continue;end
    value=report.(key);
    if (isnumeric(value)||islogical(value))&&isreal(value)&&numel(value)<=8&&~isempty(value)
        lines(end+1,1)=prefix+key+": "+string(mat2str(value,8)); %#ok<AGROW>
    end
end
if strlength(prefix)==0
    for key=["H1","LDG"]
        if isfield(report,key)&&isstruct(report.(key))&&isscalar(report.(key))
            lines=[lines(:);reportSummary(report.(key),key+" · ")]; %#ok<AGROW>
        end
    end
end
end
