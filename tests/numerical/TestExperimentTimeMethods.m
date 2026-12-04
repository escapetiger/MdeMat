classdef TestExperimentTimeMethods < matlab.unittest.TestCase
    % Data-only method names must select the same actual algorithms as code.
    properties (TestParameter)
        entry = {"affineDiffusionExample","heatConservationStudy","porousMediumExample", ...
            "burgersExample"}
    end
    methods (TestClassSetup)
        function enableExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','parabolic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','hyperbolic')));
        end
    end
    methods (Test)
        function selectedNamesRetainTheConcreteMethodNumerics(test,entry)
            definition=mdemat.application.experiment.exampleDefinition(entry);
            parameters=definition.SampleParameters;parameters.plot=false;parameters.outputDirectory="";
            name="exrk4";if entry=="affineDiffusionExample",name="sdirk3";end
            if entry=="affineDiffusionExample",parameters.method="all";end
            parameters.integrator=name;
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest(entry,parameters));
            test.addTeardown(@()delete(owner));
            actual=owner.run();test.assertEqual(owner.State,"COMPLETED");
            parameters.integrator=mdemat.common.ode.createIntegrator(name);
            factory=str2func(entry);args=namedargs2cell(parameters);expected=factory(args{:});
            if entry=="affineDiffusionExample"
                for method=["H1","LDG"]
                    test.verifyEqual(actual.Solution.(method).U,expected.Solution.(method).U);
                    test.verifyEqual(actual.Solution.(method).Time,expected.Solution.(method).Time);
                end
            else
                test.verifyEqual(actual.Solution.U,expected.Solution.U);
                test.verifyEqual(actual.Solution.Time,expected.Solution.Time);
            end
            test.verifyEqual(owner.ObservationReport.Configuration.Parameters.integrator,name);
            test.verifyEmpty(owner.ObservationErrors);
        end
    end
end
