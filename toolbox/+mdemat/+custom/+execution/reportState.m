function description = reportState(state, options)
%REPORTSTATE Print explicit workspace metadata at the execution owner's request.
%   State descriptions are plain values. The workspace owns no stream,
%   verbosity setting or output lifecycle; no solution array is expanded.
arguments
    state (1, 1) mdemat.custom.execution.State
    options.file (1, 1) double {mustBeInteger, mustBePositive} = 1
end
description = state.describe();
fprintf(options.file, '[R] State Type: %s\n', description.Type);
fprintf(options.file, '[R] DOF Names: %s\n', names(description.DofNames));
fprintf(options.file, '[R] Coefficient Names: %s\n', names(description.CoefficientNames));
if isfield(description, 'MeshElements')
    fprintf(options.file, '[R] Mesh Resolution: %d elements\n', description.MeshElements);
end
if isfield(description, 'VelocityDofs')
    fprintf(options.file, '[R] Velocity Resolution: %d DoFs\n', description.VelocityDofs);
end
end

function value = names(values)
if isempty(values), value = '(none)'; else, value = strjoin(values, ', '); end
end
