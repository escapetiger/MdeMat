function result=finishFdmExample(problem,owner,solution,report,exact,points,options)
%FINISHFDMEXAMPLE Measure physical nodal errors and apply explicit output policy.
difference=solution.Values-exact;
accuracy=table(size(points,2),max(abs(difference),[],'all'), ...
    'VariableNames',{'Samples','LInf'});
accuracy.Properties.UserData=struct('Norm','Maximum over physical nodal samples', ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed);
tables=struct('Accuracy',accuracy);viewer=[];mesh=solution.Grid;
if options.plot
    if isa(mesh,'mdemat.data.mesh.Grid')
        axes=mesh.Vertices;displayValues=solution.Values;
        % This periodic heat example is one-dimensional: display its shared
        % endpoint without introducing a second numerical degree of freedom.
        if mesh.NDims==1&&solution.Periodic
            displayValues=[displayValues;displayValues(1,:)];
        end
        samples=mdemat.data.sample.fieldSamples(displayValues.',axes=axes);
    else
        displayValues=solution.Values;
        if isfield(solution,'VertexToNode'),displayValues=displayValues(solution.VertexToNode,:);end
        samples=mdemat.data.sample.fieldSamples(displayValues.', ...
            coordinates=mesh.Vertices.',connectivity=mesh.Elements);
    end
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    samples.Mesh=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    mode="1d";if mesh.NDims==2,mode="2d";end
    panel=struct('Mode',mode,'Field','U','ComponentId',1,'DatasetIds',"NUMERIC");
    layout=struct('Name',"solution",'Size',[1,1],'Panels',panel);
    viewer=mdemat.utils.visual.Visualizer(layout);
    viewer.render(struct('NUMERIC',struct('Type','numeric','Data',struct('U',samples))));
end
manifest=struct();
if strlength(options.outputDirectory)>0
    manifest=mdemat.utils.io.writeTables(options.outputDirectory,tables,prefix=problem, ...
        metadata=struct('Version','1.0.0','MeshType',options.meshType,'MeshSeed',options.meshSeed), ...
        createDirectory=true,overwrite=options.overwrite);
end
result=mdemat.common.execution.exampleResult(problem,"accuracy",options.meshType, ...
    state=owner,solution=solution,tables=tables,report=report,manifest=manifest, ...
    visualization=viewer,details=struct('MaxError',accuracy.LInf,'Coordinates',points, ...
    'Exact',exact,'SpatialOperator',owner.SpatialOperator));
presentation=mdemat.application.experiment.resultPresentation(result);
views=presentation.Views([presentation.Views.Kind]=="fdm");
try
    if ~isempty(views)
        data=mdemat.application.experiment.resultViewData(result,views(1),maxPoints=200000);
        reference=data.Samples;values=exact.';
        if isfield(solution,'VertexToNode')&&~isa(solution.Grid,'mdemat.data.mesh.Grid')
            values=exact(solution.VertexToNode,:).';
        elseif numel(reference.Values)==numel(values)+1&&isfield(solution,'Periodic')&&solution.Periodic
            values=[values,values(:,1)];
        end
        assert(isequal(size(values),size(reference.Values)), ...
            'mdemat:example:ReferenceNodes','The reference must use the actual physical nodal layout.');
        reference.Values=values;
        result.Details.References=struct('Id',views(1).Id+":reference",'Label',"Analytic nodal reference", ...
            'Kind',"analytic",'Time',data.Time,'Samples',reference,'X',[],'Y',[], ...
            'TargetViewId',views(1).Id,'Style',struct(),'NumericStyle',struct());
    end
catch failure
    if ~strcmp(failure.identifier,'mdemat:experiment:PlotBudget'),rethrow(failure);end
    result.Details.ReferenceErrors=string(failure.identifier)+": "+string(failure.message);
end

end
