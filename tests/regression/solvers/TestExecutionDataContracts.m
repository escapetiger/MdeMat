classdef TestExecutionDataContracts < matlab.unittest.TestCase
    %TESTEXECUTIONDATACONTRACTS Scientific reuse and labelled sampling boundaries.
    methods (TestClassSetup)
        function enableMethodFixturePolicies(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root,'tests','helpers','methodDemos')));
        end
    end
    methods (Test)
        function physicalLabelsAndAllResolveActualAdapterRows(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
            scheme = PhysicalAssessmentProbe();
            state = TestExecutionDataContracts.state(2);
            reductions = struct('F',struct('x',{{'L2'}},'v','sequence'));
            scheme.setObservation('analysis',struct('PointsPerDimension',2, ...
                'Components',struct('F',[4,2]),'Reductions',reductions));
            value = mdemat.custom.execution.assessState(scheme,state);
            testCase.verifyEqual(value.ResolvedComponentIds,[4,2]);
            testCase.verifyEqual(value.ComponentIds,[4,2]);
            testCase.verifyEqual(value.Error,sqrt(29),'AbsTol',2e-14);
            scheme.setObservation('analysis',struct('Components',struct('F','all')));
            value = mdemat.custom.execution.assessState(scheme,state);
            testCase.verifyEqual(value.ComponentIds,'all');
            testCase.verifyEqual(value.ResolvedComponentIds,[2,4]);
            testCase.verifyEqual(value.Error,sqrt(29),'AbsTol',2e-14);
            scheme.setObservation('analysis',struct('Components',struct('F',3)));
            testCase.verifyError(@()mdemat.custom.execution.assessState(scheme,state), ...
                'mdemat:execution:assessState:Components');
        end

        function scientificReuseChecksOwnerTimeSpaceAndExplicitCrossSpace(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder,'accepted.mat');
            original = TestExecutionDataContracts.state(2); original.setHistory('time',[0,.2]);
            identity = struct('Study','independent-reuse','Revision',1,'FinalTime',.2);
            mdemat.custom.execution.saveStudyState(file,original,identity=identity);
            [loaded,proof] = mdemat.custom.execution.loadStudyState(file,original,identity=identity,expectedTime=.2);
            testCase.verifyEqual(loaded.Dofs,original.Dofs); testCase.verifyEqual(proof.IdentityStatus,'VERIFIED');
            wrong = identity; wrong.Revision = 2;
            testCase.verifyError(@()mdemat.custom.execution.loadStudyState(file,original,identity=wrong), ...
                'mdemat:study:ScientificIdentity');
            testCase.verifyError(@()mdemat.custom.execution.loadStudyState(file,original,identity=identity,expectedTime=.3), ...
                'mdemat:study:TimeIdentity');
            other = TestExecutionDataContracts.state(4);
            testCase.verifyError(@()mdemat.custom.execution.loadStudyState(file,other,identity=identity), ...
                'mdemat:study:SpaceIdentity');
            [cross,proof] = mdemat.custom.execution.loadStudyState(file,other,identity=identity,spacePolicy="any");
            testCase.verifyEqual(cross.Dofs,original.Dofs); testCase.verifyEqual(proof.IdentityStatus,'VERIFIED');
            testCase.verifyEqual(cross.XDisc.NGlobalDofs,original.XDisc.NGlobalDofs);
        end

        function legacyImportNeverInventsScientificIdentity(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder,'legacy.mat');
            state = TestExecutionDataContracts.state(2); state.save(file,omitCallbacks=true);
            [loaded,proof] = mdemat.custom.execution.loadStudyState(file,state);
            testCase.verifyEqual(loaded.Dofs,state.Dofs); testCase.verifyEqual(proof.IdentityStatus,'UNVERIFIED');
            identity = struct('Study','new-scientific-purpose');
            testCase.verifyError(@()mdemat.custom.execution.loadStudyState(file,state,identity=identity), ...
                'mdemat:study:MissingIdentity');
            [~,proof] = mdemat.custom.execution.loadStudyState(file,state,identity=identity,legacyPolicy="parameters-only");
            testCase.verifyEqual(proof.IdentityStatus,'LEGACY_PARAMETERS_ONLY');
        end

        function timeIdentityHasNoArtificialUnitSizedAbsoluteFloor(testCase)
            folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder,'tiny-time.mat');
            state = mdemat.custom.execution.State(); state.setHistory('time',[0,1e-290]);
            identity = struct('Study','tiny-physical-time');
            mdemat.custom.execution.saveStudyState(file,state,identity=identity);
            [~,proof] = mdemat.custom.execution.loadStudyState(file,state,identity=identity,expectedTime=1e-290);
            testCase.verifyEqual(proof.AcceptedTime,1e-290);
            testCase.verifyError(@()mdemat.custom.execution.loadStudyState(file,state,identity=identity,expectedTime=1e-300), ...
                'mdemat:study:TimeIdentity');
        end

        function researchAndSmokePoliciesPreserveExactInputVocabulary(testCase)
            config = struct('nDims',1,'nx',8,'xBasisOrder',3,'tFinal',1,'dt',.1, ...
                'cfl',[],'ckptTimeStamps',[0,.1]);
            options = struct('Write',false,'Overwrite',false,'Research', ...
                struct('Config',struct('dt',.01),'Study',struct('NLevels',2)));
            [resolved,study] = methodsupport.studyConfig(config,options,struct('NLevels',5));
            testCase.verifyEqual(resolved.dt,.01); testCase.verifyEqual(study.NLevels,2);
            testCase.verifyEmpty(resolved.ckptTimeStamps); testCase.verifyFalse(resolved.ckptOverwrite);
            [plain,study] = methodsupport.studyConfig(struct(),struct('Smoke',true),struct('NLevels',5),{},struct('Study',struct('NLevels',1)));
            testCase.verifyEmpty(fieldnames(plain)); testCase.verifyEqual(study.NLevels,1);
            [spatial,~] = methodsupport.studyConfig(struct('nDims',2,'nx',[8,8],'xBasisOrder',3),struct('Smoke',true), ...
                struct(),{'nx','xBasisOrder'},struct('Config',struct('nx',[4,4],'xBasisOrder',2)));
            testCase.verifyEqual(spatial.nx,[4,4]); testCase.verifyEqual(spatial.xBasisOrder,2);
            options.Research.Config = struct('unknown',1);
            testCase.verifyError(@()methodsupport.studyConfig(config,options,struct('NLevels',5)), ...
                'mdemat:execution:ResearchOptions');
        end

        function explicitConnectivityRetainsRepeatedAndUnorderedTraces(testCase)
            data = struct('x',[0,1,.5,.5],'U',[1;3;2;4]);
            edges = [1,3;3,2;2,4];
            points = mdemat.custom.execution.sampledDataset(data);
            testCase.verifyEqual(points.Data.U.Coordinates,data.x);
            testCase.verifyEqual(points.Data.U.Values,data.U.');
            testCase.verifyFalse(isfield(points.Data.U,'Axes'));
            testCase.verifyFalse(isfield(points.Data.U,'Connectivity'));
            declared = mdemat.custom.execution.sampledDataset(data,connectivity=edges);
            testCase.verifyEqual(declared.Data.U.Connectivity,edges);
            testCase.verifyEqual(declared.Data.U.Coordinates,data.x);
            testCase.verifyEqual(declared.Data.U.Values,data.U.');
        end
    end
    methods (Static,Access=private)
        function state = state(cells)
            mesh = mdemat.data.mesh.Grid.uniform([0,1],cells);
            element = mdemat.common.fem.orthotopeExpansion(1, 1, representation="nodal");
            space = mdemat.common.fem.Space(mesh,element);
            state = mdemat.custom.execution.SpatialState(space); state.setDof('U',ones(space.NGlobalDofs,1));
        end
    end
end
