function data=resultViewData(result,view,options)
%RESULTVIEWDATA Sample one retained-result view without graphics or a solver.
%   Descriptors come from resultPresentation. Sampling is explicitly bounded;
%   finite-element traces stay independent and kinetic views use physical
%   moments. Native axes preserve MATLAB ndgrid column-major ordering.
arguments
    result (1,1) struct
    view (1,1) struct
    options.maxPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPoints,2)} = 200000
end
assert(all(isfield(view,{'Kind','Path','SpacePath','Field','Component','Index','X','Y','Title','Note'})), ...
    'mdemat:experiment:ResultView','Use a descriptor returned by resultPresentation.');
assert(isnumeric(view.Component)&&isscalar(view.Component)&&isfinite(view.Component)&& ...
    view.Component>=1&&view.Component==fix(view.Component)&& ...
    isnumeric(view.Index)&&isscalar(view.Index)&&isfinite(view.Index)&&view.Index>=1&&view.Index==fix(view.Index), ...
    'mdemat:experiment:ResultView','Indices must be positive integer scalars.');
source=readPath(result,view.Path);time=[];samples=[];x=[];y=[];phase=false;stemPlot=false;originalPoints=[];
tickLabels=strings(0,1);ticks=[];references=emptyReferences();
switch string(view.Kind)
    case "reference"
        assert(isstruct(source)&&view.Index<=numel(source), ...
            'mdemat:experiment:ResultReference','The retained reference is unavailable.');
        selected=source(view.Index);validateReference(selected);
        samples=selected.Samples;x=selected.X;y=selected.Y;time=selected.Time;
        originalPoints=numel(y);if ~isempty(samples),originalPoints=size(samples.Values,2);end
        assert(originalPoints<=options.maxPoints, ...
            'mdemat:experiment:PlotBudget','The retained reference needs %d display points; increase the display budget.',originalPoints);
    case "accepted"
        assert(isstruct(source)&&isscalar(source)&&isnumeric(source.U)&&view.Component<=numel(source.U), ...
            'mdemat:experiment:ResultView','The accepted scalar/vector value is unavailable.');
        x=source.Time;y=source.U(view.Component);time=source.Time;
    case {"trajectory","phase","trajectoryError"}
        if iscell(source)
            assert(view.Index<=numel(source),'mdemat:experiment:ResultView','The saved method is unavailable.');
            y=source{view.Index};x=result.Details.times{view.Index};
        else
            y=source;x=result.Solution.Times;
        end
        assert(isnumeric(y)&&ismatrix(y)&&isnumeric(x)&&isvector(x)&&size(y,2)==numel(x), ...
            'mdemat:experiment:ResultView','The retained trajectory axes disagree.');
        assert(~isempty(x)&&isreal(x)&&all(isfinite(x)), ...
            'mdemat:experiment:ResultView','The retained trajectory requires its actual finite accepted times.');
        if view.Kind=="trajectory"
            reference=[];
            if iscell(source)&&isfield(result.Details,'referenceValues')&& ...
                    iscell(result.Details.referenceValues)&&numel(result.Details.referenceValues)>=view.Index
                reference=result.Details.referenceValues{view.Index};
            elseif ~iscell(source)&&isfield(result.Solution,'ReferenceValues')
                reference=result.Solution.ReferenceValues;
            end
            if isnumeric(reference)&&isequal(size(reference),size(y))&&~isempty(reference)
                ids=displayIndices(numel(x),options.maxPoints);
                packet=makeReference(view.Id+":exact","Analytic reference","analytic",x(end),[], ...
                    x(ids),reference(view.Component,ids),view.Id);
                packet.Style=struct('Color',[0,0,0],'LineStyle','-','Marker','none','LineWidth',3);
                references=packet;
            end
        end
        if view.Kind=="trajectoryError"
            if iscell(source)
                assert(isfield(result.Details,view.Field)&&iscell(result.Details.(view.Field))&& ...
                    numel(result.Details.(view.Field))>=view.Index, ...
                    'mdemat:experiment:ResultView','The saved method reference is unavailable.');
                reference=result.Details.(view.Field){view.Index};
            else
                assert(isfield(result.Solution,view.Field), ...
                    'mdemat:experiment:ResultView','The accepted reference values are unavailable.');
                reference=result.Solution.(view.Field);
            end
            assert(isnumeric(reference)&&isequal(size(reference),size(y)), ...
                'mdemat:experiment:ResultView','The reference must match the actual accepted trajectory.');
            y=abs(y-reference);
        end
        time=x(end);originalPoints=numel(x);ids=displayIndices(numel(x),options.maxPoints);x=x(ids);y=y(:,ids);
        if view.Kind=="phase"
            assert(size(y,1)==2,'mdemat:experiment:ResultView','A phase view requires two retained components.');
            x=y(1,:);y=y(2,:);phase=true;
        else
            assert(view.Component<=size(y,1),'mdemat:experiment:ResultView','The retained component is unavailable.');
            y=y(view.Component,:);
        end
    case {"profile","profileError"}
        assert(isnumeric(source)&&ismatrix(source)&&view.Index<=size(source,1), ...
            'mdemat:experiment:ResultView','The saved nodal profile is unavailable.');
        x=result.Details.x;y=source(view.Index,:);
        assert(numel(x)==numel(y),'mdemat:experiment:ResultView','Profile coordinates do not match its values.');
        if view.Kind=="profileError"
            assert(isfield(result.Details,view.Field)&&isnumeric(result.Details.(view.Field))&& ...
                isvector(result.Details.(view.Field))&&numel(result.Details.(view.Field))==numel(y), ...
                'mdemat:experiment:ResultView','The saved nodal reference is unavailable or misaligned.');
            y=abs(y-reshape(result.Details.(view.Field),size(y)));
        end
        originalPoints=numel(x);ids=displayIndices(numel(x),options.maxPoints);x=reshape(x(ids),1,[]);y=reshape(y(ids),1,[]);
        samples=mdemat.data.sample.fieldSamples(y,coordinates=x,connectivity=[(1:numel(x)-1).',(2:numel(x)).']);
        if isfield(result.Details,'Mesh'),samples=meshOverlay(samples,result.Details.Mesh);end
        if isfield(result.Details,'finalTime'),time=result.Details.finalTime;end
        if view.Kind=="profile"
            for referenceName=["continuousExact","semiDiscreteExact"]
                if ~isfield(result.Details,referenceName),continue;end
                reference=result.Details.(referenceName);
                if ~isnumeric(reference)||~isvector(reference)||numel(reference)~=numel(result.Details.x),continue;end
                label="Exact continuous solution";kind="analytic";
                if referenceName=="semiDiscreteExact",label="Exact semidiscrete evolution";kind="semidiscrete";end
                packet=makeReference(view.Id+":"+referenceName,label,kind,time,[], ...
                    x,reshape(reference(ids),1,[]),view.Id);
                packet.Style=struct('Color',[0,0,0],'LineStyle','-','Marker','none','LineWidth',3);
                if kind=="semidiscrete",packet.Style.LineStyle='--';packet.Style.LineWidth=2;packet.Style.Color=[.35,.35,.35];end
                references(end+1)=packet; %#ok<AGROW>
            end
        end
    case "history"
        assert(isstruct(source)&&isscalar(source)&&all(isfield(source,{char(view.X),char(view.Y)})), ...
            'mdemat:experiment:ResultView','The physical diagnostic was not retained.');
        x=source.(view.X);y=source.(view.Y);
        assert(isvector(x)&&isvector(y)&&numel(x)==numel(y), ...
            'mdemat:experiment:ResultView','Diagnostic values require their actual saved time labels.');
        originalPoints=numel(x);ids=displayIndices(numel(x),options.maxPoints);x=x(ids);y=y(ids);
    case "table"
        assert(istable(source)&&ismember(view.Y,string(source.Properties.VariableNames)), ...
            'mdemat:experiment:ResultView','The retained table column is unavailable.');
        if isfield(view,'Rows')&&~isempty(view.Rows)
            rows=view.Rows;validateattributes(rows,{'double'},{'vector','integer','positive','<=',height(source)});
            source=source(rows,:);
        end
        y=source.(view.Y);
        if strlength(view.X)>0,x=source.(view.X);else,x=(1:height(source)).';stemPlot=true;end
        if isfield(view,'Category')&&strlength(string(view.Category))>0
            assert(strlength(view.X)==0&&ismember(string(view.Category),string(source.Properties.VariableNames)), ...
                'mdemat:experiment:ResultView','Category labels require an actual retained categorical column and no numeric axis.');
            tickLabels=string(source.(view.Category));
            assert(iscolumn(tickLabels)&&numel(tickLabels)==height(source), ...
                'mdemat:experiment:ResultView','A category label is required for every comparison row.');
        end
        assert(isnumeric(x)&&isvector(x)&&isnumeric(y)&&isvector(y)&&numel(x)==numel(y), ...
            'mdemat:experiment:ResultView','Only numeric scalar table columns form a curve.');
        originalPoints=numel(x);ids=displayIndices(numel(x),options.maxPoints);x=x(ids);y=y(ids);
        if ~isempty(tickLabels),tickLabels=tickLabels(ids);ticks=x;end
    case "fem"
        space=readPath(result,view.SpacePath);assertSpace(space);
        assert(isstruct(source)&&isscalar(source)&&isfield(source,view.Field), ...
            'mdemat:experiment:ResultView','The retained field is unavailable.');
        plan=displayPlan(space,options.maxPoints,result);
        coefficients=source.(view.Field);
        transform="value";if isfield(view,'Transform'),transform=string(view.Transform);end
        if transform=="weightedSum"
            assert(space.Element.ValueShape==1&&isfield(view,'Weights')&&isnumeric(view.Weights)&& ...
                iscolumn(view.Weights)&&size(coefficients,2)==numel(view.Weights)&& ...
                all(isfinite(view.Weights))&&all(view.Weights>0), ...
                'mdemat:experiment:ResultView','A weighted density requires one scalar field per saved positive velocity weight.');
            % Linear velocity contraction commutes with spatial evaluation.
            % Allocate a single spatial coefficient, never every ordinate's
            % sampled field or a phase-space tensor.
            coefficients=coefficients*view.Weights;
        else
            assert(transform=="value",'mdemat:experiment:ResultView','Unknown mathematical field transform.');
        end
        values=fieldValues(space,coefficients,view.Component,plan,options.maxPoints);
        samples=spatialSamples(space,plan,values);time=fieldTime(source,result);
    case "fdm"
        assert(isstruct(source)&&isscalar(source)&&all(isfield(source,{'Grid','Values'})), ...
            'mdemat:experiment:ResultView','The finite-difference result is unavailable.');
        samples=nodalSamples(source,view.Component,options.maxPoints);time=fieldTime(source,result);
    case "kinetic"
        assert(knownState(source),'mdemat:experiment:ResultView','Only explicitly supported physical states can be sampled.');
        space=source.XDisc;assertSpace(space);plan=displayPlan(space,options.maxPoints,result);
        values=kineticValues(source,view,space,plan,options.maxPoints);
        samples=spatialSamples(space,plan,values);time=fieldTime(struct(),result);
    otherwise
        error('mdemat:experiment:ResultView','The selected view kind is not registered.');
end
scale="linear";if isfield(view,'Scale'),scale=string(view.Scale);end
assert(ismember(scale,["linear","loglog","semilogx","semilogy"]),'mdemat:experiment:ResultView','Unknown plot scale.');
requestedScale=scale;scaleNote="";
if ismember(scale,["loglog","semilogy"])
    measured=y;if ~isempty(samples),measured=samples.Values;end
    finite=measured(isfinite(measured));
    if ~isempty(finite)&&all(finite==0)
        if scale=="loglog",scale="semilogx";else,scale="linear";end
        scaleNote="All finite errors are zero. A logarithmic ordinate is undefined; retain true zero values on a linear axis rather than replacing them with epsilon.";
    end
end
data=struct('Samples',samples,'X',x,'Y',y,'Time',time, ...
    'Phase',phase,'Stem',stemPlot,'Note',string(view.Note),'OriginalPoints',originalPoints, ...
    'Scale',scale,'XLabel',string(view.X),'YLabel',string(view.Y), ...
    'XTicks',ticks,'XTickLabels',tickLabels,'RequestedScale',requestedScale,'ScaleNote',scaleNote, ...
    'References',references);
if strlength(scaleNote)>0
    data.Note=data.Note+" "+scaleNote;
    data.YLabel=data.YLabel+" (all finite values are zero)";
end
if isfield(view,'Category')&&strlength(string(view.Category))>0,data.XLabel=string(view.Category);end
if view.Kind=="trajectoryError",data.XLabel="t";
elseif view.Kind=="profileError",data.XLabel="x";end
if view.Kind~="reference"&&isfield(result.Details,'References')&&isstruct(result.Details.References)
    stored=result.Details.References;
    for k=1:numel(stored)
        if ~isfield(stored(k),'TargetViewId')||string(stored(k).TargetViewId)~=string(view.Id),continue;end
        validateReference(stored(k));
        if ~sameTime(stored(k).Time,time),continue;end
        if ~isempty(stored(k).Samples)
            reference=stored(k).Samples;dimension=0;
            if isfield(reference,'Axes'),dimension=numel(reference.Axes);
            elseif isfield(reference,'Coordinates'),dimension=size(reference.Coordinates,1);end
            if dimension>1,continue;end % Multi-dimensional references have independent views.
        end
        if ~any(string({data.References.Id})==string(stored(k).Id))
            data.References(end+1)=stored(k); %#ok<AGROW>
        end
    end
end
end

function values=emptyReferences()
values=struct('Id',{},'Label',{},'Kind',{},'Time',{},'Samples',{},'X',{},'Y',{},'TargetViewId',{},'Style',{},'NumericStyle',{});
end
function value=makeReference(id,label,kind,time,samples,x,y,target)
value=struct('Id',string(id),'Label',string(label),'Kind',string(kind),'Time',time, ...
    'Samples',samples,'X',x,'Y',y,'TargetViewId',string(target),'Style',struct(),'NumericStyle',struct());
end
function validateReference(value)
assert(isstruct(value)&&isscalar(value)&&all(isfield(value, ...
    {'Id','Label','Kind','Time','Samples','X','Y','TargetViewId','Style'}))&& ...
    mdemat.utils.base.isPlainValue(value), ...
    'mdemat:experiment:ResultReference','A retained reference must be an explicit plain numerical record.');
assert((isempty(value.Time)||isnumeric(value.Time)&&isreal(value.Time)&&isscalar(value.Time)&&isfinite(value.Time))&& ...
    isscalar(string(value.Id))&&isscalar(string(value.Label))&&isscalar(string(value.Kind)), ...
    'mdemat:experiment:ResultReference','Reference identity and accepted time must be unambiguous.');
end
function yes=sameTime(a,b)
yes=isempty(a)&&isempty(b);
if isnumeric(a)&&isreal(a)&&isscalar(a)&&isfinite(a)&& ...
        isnumeric(b)&&isreal(b)&&isscalar(b)&&isfinite(b)
    if a==0||b==0
        yes=a==b;
    else
        yes=abs(a-b)<=32*eps(max([abs(a),abs(b)]));
    end
end
end

function plan=displayPlan(space,budget,result)
d=space.NDims;
assert(d>=1&&d<=3,'mdemat:experiment:PlotDimension','A higher-dimensional field needs an explicit slice or projection.');
reference=mdemat.data.mesh.referenceCell(space.Element.CellType);
% Match the closed-cell sampling rule before allocating physical points.
% Coarsen only the samples within every cell: retain all elements, vertices
% and independent DG traces. Simplex n is a subdivision count; tensor n is
% the number of nodes in each direction, including its two endpoints.
degree=space.Element.Degree;preferred=4;
if isnumeric(degree)&&isvector(degree)&&(isscalar(degree)||numel(degree)==d)&& ...
        all(isfinite(degree))&&all(degree>=0)
    preferred=mdemat.utils.visual.samplingResolution(degree);
end
resolution=retainedResolution(result,preferred,d);
perCellBudget=floor(budget/space.NMeshElements);
if reference.Type=="simplex",minimum=d+1;else,minimum=2^d;end
assert(perCellBudget>=minimum, ...
    'mdemat:experiment:PlotBudget','Even one complete vertex trace per cell exceeds the %d-point display budget; no field was expanded.',budget);
if reference.Type=="simplex"
    % C(n+d,d) >= n+1. Bound the search before computing the binomial
    % count, so even an excessive explicit request allocates no large grid.
    upper=min(max(resolution),perCellBudget-1);lower=1;
    while lower<upper
        middle=ceil((lower+upper)/2);
        if nchoosek(middle+d,d)<=perCellBudget,lower=middle;else,upper=middle-1;end
    end
    resolution=lower;
elseif all(resolution==resolution(1))
    % Preserve an isotropic tensor request while coarsening: the largest
    % complete n-by-...-by-n grid uses the budget without favouring an axis.
    lower=2;upper=min(max(2,resolution(1)),floor(perCellBudget/2^(d-1)));
    while lower<upper
        middle=ceil((lower+upper)/2);
        if middle^d<=perCellBudget,lower=middle;else,upper=middle-1;end
    end
    resolution=repmat(lower,1,d);
else
    resolution=min(resolution,max(2,floor(perCellBudget/2^(d-1))));
    while prod(max(2,resolution))>perCellBudget
        % Only coarsen interior display nodes; all cell endpoint traces stay.
        [largest,direction]=max(resolution);others=setdiff(1:d,direction);
        allowed=floor(perCellBudget/prod(max(2,resolution(others))));
        if allowed>=2,resolution(direction)=min(largest-1,allowed);
        else,resolution(direction)=max(2,floor(largest/2));end
    end
end
plan=mdemat.common.fem.interiorSamplingPlan(space,resolution,closedCells=true);
assert(size(plan.Coordinates,2)<=budget,'mdemat:experiment:PlotBudget','The field exceeds the display budget.');
end
function resolution=retainedResolution(result,fallback,d)
% Explicit display sampling is ordinary metadata, never a live callback.
requested=[];
if isfield(result,'Details')&&isstruct(result.Details)&&isscalar(result.Details)&& ...
        isfield(result.Details,'DisplayResolution')
    requested=result.Details.DisplayResolution;
end
if isempty(requested)||isequal(requested,0)
    if isfield(result,'Visualization')&&isstruct(result.Visualization)&& ...
            isscalar(result.Visualization)&&isfield(result.Visualization,'DisplayResolution')
        requested=result.Visualization.DisplayResolution;
    end
end
if isempty(requested)||isequal(requested,0),requested=fallback;end
assert(isnumeric(requested)&&isreal(requested)&&isvector(requested)&& ...
    all(isfinite(requested))&&all(requested>0)&&all(requested==fix(requested))&& ...
    (isscalar(requested)||numel(requested)==d), ...
    'mdemat:experiment:DisplayResolution', ...
    'DisplayResolution must be a positive integer scalar or one count per reference direction; use 0 or [] for the default.');
resolution=double(requested(:).');
if isscalar(resolution),resolution=repmat(resolution,1,d);end
end
function values=kineticValues(source,view,space,plan,budget)
type=string(class(source));field=string(view.Field);
if field=="Distribution"
    assert(isfield(view,'Velocity')&&isnumeric(view.Velocity)&&iscolumn(view.Velocity)&& ...
        all(isfinite(view.Velocity)),'mdemat:experiment:ResultView','Select one finite native velocity/chart coordinate.');
    velocity=view.Velocity;
    if type=="mdemat.application.radiation.MacroMicroState"
        sumSpace=source.VDisc;coefficients=zeros(space.NGlobalDofs,1);
        if source.NVMacroDofs>0
            % Stored U are weighted macro moments, not modal coefficients.
            % Use the actual Gram solve, applying the summand weights first.
            count=source.NVMacroDofs;weights=sumSpace.LhsWeight;
            if isempty(weights),weights=ones(count,1);end
            if count<=space.NGlobalDofs
                macro=sumSpace.Lhs.solveMoments(spdiags(weights,0,count,count));
                angular=sumSpace.Lhs.eval(velocity,macro);
                coefficients=coefficients+source.Dofs.U*angular;
            else
                moments=spdiags(weights,0,count,count)*source.Dofs.U.';
                coefficients=coefficients+sumSpace.Lhs.eval(velocity,sumSpace.Lhs.solveMoments(moments));
            end
        end
        if source.NVMicroDofs>0
            if source.NVMicroDofs<=space.NGlobalDofs
                angular=sumSpace.evalRhs(velocity,speye(source.NVMicroDofs));
                coefficients=coefficients+source.Dofs.G*angular;
            else
                coefficients=coefficients+sumSpace.evalRhs(velocity,source.Dofs.G.');
            end
        end
        values=fieldValues(space,coefficients,1,plan,budget);
    else
        if source.NVDofs<=space.NGlobalDofs
            angular=source.VDisc.eval(velocity,speye(source.NVDofs));
            coefficients=source.Dofs.D*angular;
        else
            coefficients=source.VDisc.eval(velocity,source.Dofs.D.');
        end
        values=fieldValues(space,coefficients,1,plan,budget);
        if type=="mdemat.application.plasma.ApHermiteState"
            values=values.*fieldValues(space,source.Coefs.sqrtRhoInf,1,plan,budget);
        end
    end
elseif type=="mdemat.application.radiation.MacroMicroState"
    assert(field=="Density",'mdemat:experiment:ResultView','This radiation moment is not registered.');
    values=reshape(source.density(plan.Nodes,EI=plan.Elements),1,[]);
elseif type=="mdemat.application.plasma.HermiteState"
    switch field
        case "Density",name="D";
        case "ElectricField",name="E";
        case "Potential",name="P";
        otherwise,error('mdemat:experiment:ResultView','This plasma variable is not registered.');
    end
    values=fieldValues(space,source.Dofs.(name),1,plan,budget);
elseif type=="mdemat.application.plasma.ApHermiteState"
    scale=fieldValues(space,source.Coefs.sqrtRhoInf,1,plan,budget);
    switch field
        case "Density"
            values=scale.*fieldValues(space,source.Dofs.D,1,plan,budget);
        case "ElectricField"
            values=sqrt(source.Coefs.T0)*scale.*fieldValues(space,source.Dofs.Q,1,plan,budget);
        case "Potential"
            assert(all(scale>0),'mdemat:experiment:ResultView','The AP potential requires positive equilibrium density.');
            values=source.Coefs.T0*fieldValues(space,source.Dofs.Psi,1,plan,budget)./scale;
        otherwise,error('mdemat:experiment:ResultView','This AP plasma variable is not registered.');
    end
else
    error('mdemat:experiment:ResultView','This physical moment is not registered.');
end
end
function values=fieldValues(space,coefficients,component,plan,budget)
assert(isnumeric(coefficients)&&ismatrix(coefficients)&&size(coefficients,1)==space.NGlobalDofs, ...
    'mdemat:experiment:ResultView','The coefficients do not belong to this retained space.');
nv=space.Element.ValueShape;column=ceil(component/nv);intrinsic=mod(component-1,nv)+1;
assert(column<=size(coefficients,2),'mdemat:experiment:ResultView','This field component is unavailable.');
% Densify at most one bounded numeric coefficient column, never a kinetic
% mode matrix, MatrixFactors object or high-dimensional tensor.
assert(size(coefficients,1)<=16*budget,'mdemat:experiment:PlotBudget','The selected coefficient column exceeds the plotting budget.');
selected=full(coefficients(:,column));
fields=mdemat.common.fem.sampleFields(space,struct('Value',selected),struct('Value',intrinsic),plan);
values=fields.Value.Values;
end
function samples=spatialSamples(space,plan,values)
samples=mdemat.data.sample.fieldSamples(values,coordinates=plan.Coordinates);
if isfield(plan,'Connectivity'),samples.Connectivity=plan.Connectivity;end
samples=meshOverlay(samples,space.Mesh);
end
function samples=nodalSamples(source,component,budget)
values=source.Values;assert(isnumeric(values)&&ismatrix(values)&&component<=size(values,2), ...
    'mdemat:experiment:ResultView','The retained nodal component is unavailable.');
assert(size(values,1)<=budget,'mdemat:experiment:PlotBudget','The nodal field exceeds the display budget.');
values=full(values(:,component));mesh=source.Grid;
assert(ismember(string(class(mesh)),["mdemat.data.mesh.Grid","mdemat.data.mesh.Triangulation"]), ...
    'mdemat:experiment:ResultView','The nodal mesh representation is not registered.');
assert(mesh.NDims<=3,'mdemat:experiment:PlotDimension','A higher-dimensional nodal field needs an explicit slice.');
if strcmp(class(mesh),'mdemat.data.mesh.Grid') %#ok<STISA> Exact registered representation.
    axes=mesh.Vertices;dimension=numel(axes);location=repmat("node",1,dimension);
    if isfield(source,'Location'),location=reshape(string(source.Location),1,[]);end
    if isscalar(location),location=repmat(location,1,dimension);end
    assert(numel(location)==dimension&&all(ismember(location,["node","cellcenter"])), ...
        'mdemat:experiment:ResultView','Each retained axis needs its actual node/cellcenter location.');
    if any(location=="cellcenter")
        centers=mesh.Centroids;axes(location=="cellcenter")=centers(location=="cellcenter");
    end
    periodic=false(1,numel(axes));
    if isfield(source,'Periodic')
        periodic=reshape(logical(source.Periodic),1,[]);
        if isempty(periodic),periodic=false(1,numel(axes));end
        if isscalar(periodic),periodic=repmat(periodic,1,numel(axes));end
    end
    assert(numel(periodic)==dimension,'mdemat:experiment:ResultView','Periodic flags must match retained axes.');
    nodeLocation=location=="node";
    actual=axes;
    for axis=1:dimension
        if nodeLocation(axis)&&periodic(axis),actual{axis}=actual{axis}(1:end-1);end
    end
    counts=cellfun(@numel,actual);
    if prod(counts)==numel(values)
        if isscalar(counts)
            field=reshape(values,counts(1),1);
        else
            field=reshape(values,counts);
        end
        if any(nodeLocation)
            for axis=1:numel(axes)
                if ~nodeLocation(axis)||~periodic(axis),continue;end
                ids=repmat({':'},1,max(2,numel(axes)));ids{axis}=1;
                field=cat(axis,field,field(ids{:}));
            end
        end
        assert(numel(field)<=budget,'mdemat:experiment:PlotBudget','Closing periodic display endpoints exceeds the budget.');
        samples=mdemat.data.sample.fieldSamples(field(:).',axes=axes);
    elseif isfield(source,'Coordinates')&&numel(source.Coordinates)==numel(values)
        coordinates=reshape(source.Coordinates,1,[]);
        samples=mdemat.data.sample.fieldSamples(values.',coordinates=coordinates, ...
            connectivity=[(1:numel(values)-1).',(2:numel(values)).']);
    else
        error('mdemat:experiment:ResultView','The retained node layout does not match the stored grid.');
    end
else
    coordinates=mesh.Vertices.';
    if isfield(source,'VertexToNode'),values=values(source.VertexToNode);
    elseif isfield(source,'Coordinates')&&size(source.Coordinates,2)==numel(values),coordinates=source.Coordinates;end
    assert(size(coordinates,2)==numel(values),'mdemat:experiment:ResultView','The retained nodal layout is incomplete.');
    assert(numel(values)<=budget,'mdemat:experiment:PlotBudget','The expanded display node map exceeds the budget.');
    samples=mdemat.data.sample.fieldSamples(values.',coordinates=coordinates);
    if isequal(coordinates,mesh.Vertices.')&&mesh.NDims<=2,samples.Connectivity=mesh.Elements;end
    if mesh.NDims==1&&~isfield(samples,'Connectivity')
        [~,order]=sort(coordinates(1,:));samples.Connectivity=[order(1:end-1).',order(2:end).'];
    end
end
samples=meshOverlay(samples,mesh);
end
function samples=meshOverlay(samples,mesh)
if ~ismember(string(class(mesh)),["mdemat.data.mesh.Grid","mdemat.data.mesh.Triangulation"]),return;end
graph=mesh.graphify();
if strcmp(class(graph),'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end %#ok<STISA> Exact registered representation.
samples.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
end
function assertSpace(space)
% Exact matching is intentional: subclasses need their own explicit data
% protocol before postprocessing can inspect a different representation.
registered=strcmp(class(space),'mdemat.common.fem.Space'); %#ok<STISA> Exact protocol, not a subclass contract.
assert(registered&&isscalar(space)&&isvalid(space), ...
    'mdemat:experiment:ResultView','The retained finite-element space is unavailable.');
end
function ids=displayIndices(count,budget)
assert(count>0,'mdemat:experiment:ResultView','No accepted samples were retained.');
ids=unique(round(linspace(1,count,min(count,budget))));
end
function value=readPath(value,path)
assert(iscell(path),'mdemat:experiment:ResultPath','A view path contains explicit field names.');
for k=1:numel(path)
    key=path{k};assert(ischar(key)||isstring(key)&&isscalar(key),'mdemat:experiment:ResultPath','Only named result fields are allowed.');
    if isstruct(value)&&isscalar(value)&&isfield(value,key)
        value=value.(key);
    elseif knownState(value)&&ismember(string(key),["XDisc","Dofs","History"])
        value=value.(key);
    else
        error('mdemat:experiment:ResultPath','This retained result path is unavailable.');
    end
end
end
function yes=knownState(value)
yes=ismember(string(class(value)),["mdemat.custom.execution.State","mdemat.custom.execution.SpatialState", ...
    "mdemat.custom.execution.KineticState","mdemat.application.plasma.HermiteState", ...
    "mdemat.application.plasma.ApHermiteState","mdemat.application.radiation.MacroMicroState"])&&isscalar(value)&&isvalid(value);
end
function time=fieldTime(source,result)
time=retainedTime(result,source);
end
