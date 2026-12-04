function saveStudyState(filename, state, options)
%SAVESTUDYSTATE Persist explicit scientific identity beside a numeric State.
%   The owner supplies identity (model/preset/time/source parameters). No live
%   callbacks, solver, graphics or executable constructor enter the record.
arguments
    filename {mustBeTextScalar}
    state mdemat.custom.execution.State
    options.identity (1,1) struct = struct()
    options.overwrite (1,1) logical = false
    options.createDirectory (1,1) logical = false
end
if isempty(fieldnames(options.identity))
    error('mdemat:study:IdentityRequired', 'A reusable study state needs an explicit owner identity.');
end
record = struct('format','mdemat.studyState','schemaVersion',1, ...
    'identity',options.identity,'state',state.snapshot(omitCallbacks=true));
mdemat.utils.io.writeRecord(filename,record,overwrite=options.overwrite, ...
    createDirectory=options.createDirectory);
end
