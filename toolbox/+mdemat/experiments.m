function app=experiments(options)
%EXPERIMENTS Open the MdeMat 1.0.0 MATLAB numerical experiment GUI.
%   app=mdemat.experiments() opens problem selection and experiment controls.
%   The GUI owns its window, rendering resources and a reusable dedicated
%   MATLAB computation process. No Python or browser is required.
%   app.close() requests an accepted-boundary stop and releases owned resources.
arguments
    options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "on"
end
app=mdemat.application.experiment.ExperimentApp(visible=options.visible);
end
