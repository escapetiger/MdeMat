function [options,target]=exampleTestOptions(entry,overrides)
%EXAMPLETESTOPTIONS Explicit numerical inputs for retained application tests.
% This test-only data function preserves each previous bounded numerical
% problem. It neither invokes algorithms nor adds a production execution mode.
arguments
    entry (1,1) string
    overrides (1,1) struct = struct()
end
[~,entry]=fileparts(entry);target=entry;
switch entry
    case "protheroRobinsonExample"
        options=struct('finalTime',.02,'implicitStep',.002,'explicitStep',.002,'imexStep',.002,'splittingStep',.002);
    case "vanDerPolExample"
        options=struct('finalTime',.04,'implicitStep',.005,'explicitStep',.002,'imexStep',.004);
    case "protheroRobinsonConvergenceStudy"
        options=struct('finalTime',.04,'implicitSteps',[.01,.005,.0025],'explicitSteps',[.01,.005,.0025],'imexSteps',[.01,.005,.0025],'splittingSteps',[.01,.005,.0025]);
    case "ellipticStudy"
        options=struct('resolution',2,'levels',2,'repetitions',1);
    case {"poissonStudy","periodicPoissonStudy"}
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0);
    case "poissonExample"
        options=struct();
    case "anisotropicEllipticExample"
        options=struct();
    case "reactionDiffusionExample"
        options=struct();
    case "dirichletPoissonStudy"
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0);
    case "manufacturedBurgersStudy"
        options=struct('resolution',2,'levels',2,'finalTime',.002,'dt',.001,'repetitions',1);
    case "discontinuousTransportStudy"
        options=struct('resolution',4,'degree',1,'verbose',0,'finalTime',.002,'dt',.001,'cfl',[],'ckptTimeStamps',[]);
    case {"transportStudy","periodicTransportStudy"}
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0,'finalTime',.002,'dt',.001,'cfl',[],'ckptTimeStamps',[]);
    case "reflectionTransportStudy"
        options=struct('resolution',2,'levels',2,'finalTime',.002,'dt',.001);
    case "inflowTransportStudy"
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0,'finalTime',.002,'dt',.001,'cfl',[],'ckptTimeStamps',[]);
    case "coupledConservationExample"
        options=struct();
    case "burgersExample"
        options=struct();
    case "boundaryDrivenDiffusionStudy"
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0,'finalTime',.002,'dt',.001,'cfl',[],'ckptTimeStamps',[]);
    case "affineDiffusionExample"
        options=struct();
    case "heatExample"
        options=struct();
    case "diffusionStudy"
        options=struct('resolution',2,'levels',2,'finalTime',.002,'dt',.001,'repetitions',1);
    case {"heatStudy","periodicDiffusionStudy"}
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0,'finalTime',.002,'dt',.001,'cfl',[],'ckptTimeStamps',[]);
    case {"heatConservationStudy","porousMediumExample"}
        options=struct();
    case "heatEquationExample"
        options=struct('interiorPoints',8,'finalTime',.004,'implicitStep',.002,'explicitStep',.0005,'imexStep',.002);
    case "dirichletDiffusionStudy"
        options=struct('resolution',4,'degree',1,'levels',1,'verbose',0,'finalTime',.002,'dt',.001,'cfl',[],'ckptTimeStamps',[]);
    case {"beamRadiationExample","gaussianRadiationExample"}
        options=struct('resolution',4,'finalTime',.002,'dt',.001,'cfl',[], ...
            'reference',false,'numeric',true,'orders',2,'velocityPairs',[1,4], ...
            'integrator',"sdirk2");
    case "isotropicInflowExample"
        options=struct('resolution',4,'finalTime',.002,'dt',.001,'cfl',[], ...
            'epsilon',1,'orders',2,'macroModes',2,'microOrdinates',4);
    case "radiationConvergenceStudy"
        options=struct('resolution',4,'finalTime',.002,'dt',.001,'cfl',[], ...
            'epsilon',1,'orders',2,'levels',1,'macroModes',1,'microOrdinates',4);
    case "plasmaAsymptoticStudy"
        options=struct('resolution',4,'degree',1,'modes',4,'finalTime',.002, ...
            'dt',.001,'cfl',[],'tau0',1,'epsilonLevels',0);
    case "plasmaCollisionExample"
        options=struct('resolution',4,'degree',1,'modes',4,'finalTime',.002, ...
            'dt',.001,'cfl',[],'epsilon',1,'tau0Levels',0);
    case "plasmaConvergenceStudy"
        options=struct('resolution',4,'degree',1,'modes',4,'finalTime',.002, ...
            'dt',.001,'cfl',[],'epsilon',1,'tau0',1,'levels',1);
    case "plasmaTimeStudy"
        % The ordinary temporal study also computes dtList(end)/2. Its final
        % accepted state therefore retains the original .001 step size.
        options=struct('resolution',4,'degree',1,'modes',4,'finalTime',.002, ...
            'dtList',.002);
    case "plasmaOrderStudy"
        options=struct('degree',1,'finalTime',.002,'dt',.001,'cfl',[], ...
            'runTests',struct('parity',false,'joint',false,'dt',false,'tail',true), ...
            'nxList',[4,8],'tailMeshes',4,'tailModes',4);
    case "plasmaReferenceStudy"
        options=struct('degree',1,'finalTime',.002,'dt',.001,'cfl',[], ...
            'tau0',10,'referenceNx',4,'referenceModes',4,'referenceCheck',false, ...
            'studies',struct('name','space','nx',4,'nModes',4),'reuseReference',false);
    otherwise
        error('mdemat:test:ExampleParameters','No numerical fixture is declared for %s.',entry);
end
options.plot=false;options.outputDirectory="";options.configFile="";
if ismember(entry,["protheroRobinsonExample","protheroRobinsonConvergenceStudy", ...
        "vanDerPolExample","heatEquationExample"]),options.verbose=false;end
if entry=="discontinuousTransportStudy",options.outputFile="";end
if startsWith(entry,"plasma")||contains(entry,"Radiation")|| ...
        ismember(entry,["isotropicInflowExample","radiationConvergenceStudy"])
    options.verbosity=0;options.checkpointTimes=[];
end
for key=fieldnames(overrides).',options.(key{1})=overrides.(key{1});end
if isfield(options,'dimension')&&options.dimension==1
    if isfield(options,'velocityPairs')&&~isfield(overrides,'velocityPairs'),options.velocityPairs=[1,2];end
    if isfield(options,'microOrdinates')&&~isfield(overrides,'microOrdinates'),options.microOrdinates=2;end
end
[target,options]=mdemat.application.experiment.migrateSavedExample(entry,options);
end
