function plasmaObservation(scheme,options)
%PLASMAOBSERVATION Use the existing model viewer for one actual primary run.
% No exact distribution is invented: numerical references retain their own
% verified terminal times through the model's existing reference source.
plan=mdemat.application.experiment.observationPlan(options);
plot=scheme.Observation.Plot;
plot.PointsPerDimension=mdemat.utils.visual.samplingResolution(scheme.getConfig('xBasisOrder')-1);
plot.Times=plan.RequestedTimes;plot.MaxFrameRate=options.frameRate;
plot.Components=struct('D',[],'Psi',[],'Q',[],'F',1);
plot.DatasetTypes.(scheme.getConfig('sId'))='numeric';plot.Modes={'2d'};
scheme.setObservation('plot',plot);
end
