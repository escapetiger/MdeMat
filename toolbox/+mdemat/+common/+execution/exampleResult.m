function result=exampleResult(problem,experiment,meshType,options)
%EXAMPLERESULT Standard live result of a scientific example or study.
%   All examples expose the same outer fields. Mathematical differences and
%   additional measurements belong in Details; named tables belong in Tables.
%   State/Solution are opaque caller-owned values: no FEM or physical model
%   is interpreted here. A live state/viewer is not a portable checkpoint.
%   Report records execution; this constructor never certifies accuracy.
arguments
    problem (1,1) string
    experiment (1,1) string
    meshType (1,1) string {mustBeMember(meshType,["structured","unstructured","notApplicable","mixed"])}
    options.state = []
    options.solution = []
    options.tables (1,1) struct = struct()
    options.report (1,1) struct = struct()
    options.manifest (1,1) struct = struct()
    options.visualization = []
    options.details (1,1) struct = struct()
end
for name=fieldnames(options.tables).'
    if ~istable(options.tables.(name{1}))
        error('mdemat:execution:ExampleTables','Tables must contain named MATLAB tables.');
    end
end
result=struct('Version','1.0.0','Problem',problem,'Experiment',experiment, ...
    'MeshType',meshType);
% Assign opaque payloads without STRUCT's cell-array expansion semantics.
result.State=options.state;
result.Solution=options.solution;
result.Tables=options.tables;
result.Report=options.report;
result.Manifest=options.manifest;
result.Visualization=options.visualization;
result.Details=options.details;
end
