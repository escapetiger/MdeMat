function [references,status]=numericalReferenceSamples(problem,state,meshType,options)
%NUMERICALREFERENCESAMPLES Retain already-computed physical reference fields.
% The state is sampled once while its true accepted clock is available. No
% solve, interpolation onto a different mesh or all-angle reconstruction is
% performed. These values are numerical references, never exact solutions.
arguments
    problem (1,1) string
    state (1,1) mdemat.custom.execution.SpatialState
    meshType (1,1) string
    options.fields (1,:) string = ["Density","ElectricField","Potential"]
    options.label (1,1) string = "Fine-grid numerical reference"
    options.maxPoints (1,1) double {mustBeInteger,mustBeFinite,mustBePositive} = 12000
end
reference=mdemat.common.execution.exampleResult(problem,"reference",meshType,state=state, ...
    solution=state.Dofs,report=struct('Time',state.AcceptedTime));
presentation=mdemat.application.experiment.resultPresentation(reference);
space=state.XDisc;referenceCell=mdemat.data.mesh.referenceCell(space.Element.CellType);
vertices=2^space.NDims;if referenceCell.Type=="simplex",vertices=space.NDims+1;end
minimum=space.NMeshElements*vertices;budget=max(options.maxPoints,minimum);
status=struct('Available',true,'MinimumPoints',minimum,'SavedPointBudget',budget, ...
    'Kind','numerical','Reason','Already accepted fine solution; complete physical mesh retained');
references=struct('Id',{},'Label',{},'Kind',{},'Time',{},'Samples',{},'X',{},'Y',{},'TargetViewId',{},'Style',{},'NumericStyle',{});
if minimum>200000
    status.Available=false;status.Reason='The complete fine reference needs more than 200000 vertex traces; no partial reference geometry was manufactured.';return;
end
for view=presentation.Views
    if ~ismember(view.Kind,["kinetic","fem"])||~ismember(view.Field,options.fields),continue;end
    data=mdemat.application.experiment.resultViewData(reference,view,maxPoints=budget);
    references(end+1)=struct('Id',view.Id+":reference",'Label',options.label+" · "+view.Field, ...
        'Kind',"numerical",'Time',data.Time,'Samples',data.Samples,'X',data.X,'Y',data.Y, ...
        'TargetViewId',view.Id,'Style',struct(),'NumericStyle',struct()); %#ok<AGROW>
end
end
