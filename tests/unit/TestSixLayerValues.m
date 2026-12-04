classdef TestSixLayerValues < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableMethodFixturePolicies(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root,'tests','helpers','methodDemos')));
        end
    end
    methods (Test)
        function factorNormBalancesGaugeWithoutExpandingTheField(test)
            f=mdemat.data.lowrank.MatrixFactors(1e200,1e200,1e-200);
            test.verifyEqual(mdemat.common.lowrank.weightedNorm(f),1e200,RelTol=2e-14);
            f=mdemat.data.lowrank.MatrixFactors(1e-200,1e-200,1e200);
            test.verifyEqual(mdemat.common.lowrank.weightedNorm(f),1e-200,RelTol=2e-14);
            test.verifyFalse(ismethod(f,'weightedNorm'));
        end

        function explicitComplexScalarMomentHasItsOwnCovector(test)
            U=[1;1i;0];V=[1;-1i];
            f=mdemat.data.lowrank.MatrixFactors(U,2,V);
            left=[1i;2;0];right=[2;1i];
            target=left'*f.materialize()*right;
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(f,@(~,x)x, ...
                [0,.1],.1,leftMoment=left,rightMoment=right,preserveMoment=true, ...
                RelativeTolerance=0);
            test.verifyEqual(report.ScalarMoments,[target,1.1*target],AbsTol=5e-14);
            test.verifyEqual(left'*actual.materialize()*right,1.1*target,AbsTol=5e-14);
            test.verifyError(@()mdemat.common.lowrank.evolveAdaptive(f,@(~,x)x, ...
                [0,.1],.1,preserveMoment=true),'mdemat:lowrank:MomentRequired');
        end

        function compressionMomentCorrectionIsSeparatedFromTimeError(test)
            f=mdemat.data.lowrank.MatrixFactors(eye(2),diag([1,.1]),eye(2));
            z=f.withFactors(eye(2),zeros(2),eye(2));
            [actual,report]=mdemat.common.lowrank.evolveAdaptive(f,@(~,~)z, ...
                [0,.1],.1,leftMoment=ones(2,1),rightMoment=ones(2,1), ...
                preserveMoment=true,MaxRank=1,RelativeTolerance=.2);
            test.verifyEqual(sum(actual.materialize(),'all'),1.1,AbsTol=2e-14);
            test.verifyGreaterThan(report.MomentCorrectionNorms(end),0);
            test.verifyFalse(report.TimeErrorEstimated);
            test.verifyEqual(report.CompressionDiscardedNorms(end),.1,AbsTol=2e-14);
        end

        function genericProgressHasNoNumericalControllerIdentity(test)
            tracker=mdemat.utils.analyze.progressTracker(struct('Level',0), ...
                initialTime=0,finalTime=1);
            tracker.phase('Work');tracker.accepted(1,.5);
            value=tracker.snapshot();
            test.verifyEqual(value.Progress,.5);
            test.verifyFalse(isfield(value,'Scheme'));
            test.verifyFalse(isfield(value,'Integrator'));
            terminal=tracker.finish('PARTIAL');
            test.verifyEqual(terminal.Schema,'MdeMat.progressReport');
            test.verifyEqual(tracker.snapshot(),terminal);
        end

        function studySmokeIsAnExplicitOwnerPatch(test)
            config=struct('nh',12,'nu',8,'E',1,'nx',32,'dt',.2);
            plain=methodsupport.studyConfig(config,struct('Smoke',true));
            test.verifyEqual(plain,config);
            actual=methodsupport.studyConfig(config,struct('Smoke',true), ...
                struct(),fieldnames(config),struct('Config',struct('nh',4,'nx',4)));
            test.verifyEqual(actual.nh,4);test.verifyEqual(actual.nu,8);
            test.verifyError(@()methodsupport.studyConfig(config,struct('Smoke',true), ...
                struct(),fieldnames(config),struct('Config',struct('unregistered',1))), ...
                'mdemat:execution:ResearchOptions');
        end
    end
end
