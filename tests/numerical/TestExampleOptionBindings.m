classdef TestExampleOptionBindings < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % The public options record must reach the actual mathematics unchanged.
    methods (TestClassSetup)
        function enableExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            for folder=["", "ode", "elliptic", "hyperbolic", "parabolic"]
                test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples',folder)));
            end
        end
    end
    methods (Test)
        function explicitOdeControlsKeepTheOriginalAcceptedHorizon(test)
            args=namedargs2cell(exampleTestOptions("protheroRobinsonExample",struct('methods',"Exrk4")));
            result=protheroRobinsonExample(args{:});
            test.verifyEqual(result.Details.Options.Effective.finalTime,.02);
            test.verifyEqual(result.Tables.FinalError.Properties.UserData.Time,.02);
            test.verifyEqual(result.Tables.FinalError.AcceptedSteps,10);
            test.verifyEqual(result.Details.ResearchStudy.FinalTime,.02);
        end
        function personalDefaultsAndExplicitFinalTimeReachActualHeatSteps(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'heat options.json');
            writeJSON(file,struct('resolution',8,'finalTime',.002,'dt',.001,'plot',false));
            result=heatExample(configFile=file,finalTime=.003);
            test.verifyEqual(result.Solution.Time,.003,AbsTol=2*eps(.003));
            test.verifyEqual(result.Details.Options.Effective.finalTime,.003);
            test.verifyEqual(result.Details.Options.Origins.finalTime,"explicit");
            test.verifyEqual(result.Details.Options.Origins.resolution,"file");
            test.verifyEqual(strlength(result.Details.Options.FileSHA256),64);
            points=result.Details.Coordinates;h=2*pi/8;
            eigenvalue=4*sin(h/2)^2/h^2;
            expected=sin(points(1,:).')/(1+.001*eigenvalue)^3;
            test.verifyEqual(result.Solution.Values,expected,AbsTol=3e-14);
            continuous=exp(-.003)*sin(points(1,:).');
            test.verifyEqual(result.Tables.Accuracy.LInf,max(abs(expected-continuous)),AbsTol=3e-14);
        end
        function explicitDefaultAndEmptyRemainRealOverrides(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'overrides.json');
            writeJSON(file,struct('finalTime',.002,'dt',.0002));
            root=mdemat.utils.environment.toolboxRoot();
            [heat,info]=mdemat.application.experiment.resolveOptions( ...
                fullfile(root,'examples','parabolic','heatExample.m'), ...
                struct('configFile',string(file),'finalTime',.1));
            test.verifyEqual(heat.finalTime,.1);
            test.verifyEqual(info.Origins.finalTime,"explicit");
            [diffusion,info]=mdemat.application.experiment.resolveOptions( ...
                fullfile(root,'examples','parabolic','affineDiffusionExample.m'), ...
                struct('configFile',string(file),'dt',[]));
            test.verifyEmpty(diffusion.dt);
            test.verifyEqual(info.Origins.dt,"explicit");
        end
        function physicalDomainAndVelocityRegenerateTheTransportReference(test)
            result=transportStudy(method="sldg",integrator="be",dimension=1, ...
                resolution=4,degree=1,levels=1,finalTime=.002,dt=.001,cfl=[], ...
                domainBounds=[-2,2],advection=1.25,verbose=0);
            axis=result.State.XDisc.Mesh.Vertices{1};
            test.verifyEqual(axis([1,end]),[-2,2],AbsTol=2*eps(2));
            test.verifyEqual(result.State.AcceptedTime,.002,AbsTol=2*eps(.002));
            test.assertTrue(isfield(result.Details,'References'));
            references=result.Details.References;
            reference=references(find(string({references.Kind})=="analytic",1));
            sample=reference.Samples;
            if isfield(sample,'Axes'),x=sample.Axes{1};else,x=sample.Coordinates(1,:);end
            expected=sin(pi/2*(x-1.25*.002));
            test.verifyEqual(sample.Values(:),expected(:),AbsTol=3e-14);
            test.verifyEqual(result.Details.Options.Effective.domainBounds,[-2,2]);
            test.verifyEqual(result.Details.PhysicalData.WaveNumbers,pi/2);
            test.verifyEqual(result.Details.Options.Effective.advection,1.25);
        end
        function coefficientShapeFailsBeforeConstructingAnIncompatibleProblem(test)
            test.verifyError(@()heatStudy(dimension=3,resolution=2,levels=1, ...
                degree=1,finalTime=.001,dt=.001,diffusion=eye(2),verbose=0), ...
                'mdemat:example:Diffusion');
        end
    end
end

function writeJSON(file,value)
stream=fopen(file,'w','n','UTF-8');assert(stream>=0);
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
fprintf(stream,'%s',jsonencode(value));
end
