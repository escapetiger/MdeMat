classdef TestModelConfigurationOwnership < matlab.unittest.TestCase
    methods (TestClassSetup)
        function helpers(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function physicalFieldsCannotBeExcludedByTheirNames(test)
            method=PhysicalIdentitySchemeProbe();identity=method.modelIdentity();
            test.verifyEqual(identity.values.components,struct('rho',1));
            test.verifyEqual(identity.values.analysis,2);
            changed=PhysicalIdentitySchemeProbe(config=struct('components',struct('rho',3)));
            test.verifyNotEqual(changed.modelIdentity(),identity);
            test.verifyEmpty(fieldnames(method.Observation.Plot.Components));
        end
        function actualSchemeOwnerSeparatesObservationAndNumericalPolicy(test)
            a=mdemat.application.hyperbolic.UwdgScheme(config=struct('dt',.1,'tFinal',1));
            b=mdemat.application.hyperbolic.UwdgScheme(config=struct('dt',.1,'tFinal',1,'components',struct('U',2)));
            test.verifyEqual(a.modelIdentity(),b.modelIdentity());
            c=mdemat.application.hyperbolic.UwdgScheme(config=struct('dt',.2,'tFinal',1));
            test.verifyNotEqual(a.modelIdentity(),c.modelIdentity());
        end
        function versionTwoNumericSerializerPreservesAllExplicitFields(test)
            values=struct('analysis',1,'components',2,'linearAssemblyMaxBytes',3);
            record=mdemat.internal.checkpoint.checkpointConfiguration(values);
            test.verifyEqual(record.values,orderfields(values));
            test.verifyEqual(mdemat.internal.checkpoint.normalizeCheckpointConfiguration(record),record);
        end
    end
end
