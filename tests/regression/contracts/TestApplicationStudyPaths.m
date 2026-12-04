classdef TestApplicationStudyPaths < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Exercise real normal scan/export branches independently of Smoke.
    methods (Test)
        function plasmaNormalStudiesRetainActualScanBranches(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','plasma')));
            folder=tempname; cleanup=onCleanup(@()removeOutput(folder));
            values=struct('resolution',4,'modes',4,'finalTime',.002,'dt',.001,'cfl',[],'verbosity',0);
            entries={'plasmaConvergenceStudy',struct('epsilon',1,'tau0',10,'levels',2); ...
                'plasmaAsymptoticStudy',struct('epsilonLevels',[0,-1]); ...
                'plasmaCollisionExample',struct('tau0Levels',Inf)};
            for index=1:size(entries,1)
                parameters=mergeOptions(values,entries{index,2});args=namedargs2cell(parameters);
                result=feval(entries{index,1},args{:});
                state=result.State;
                test.verifyTrue(all(isfinite(state.Dofs.D),'all'));
                test.verifyEqual(state.History.time(end),0.002,'AbsTol',2e-15);
                test.verifyNotEmpty(result);
                test.verifyFalse(isfolder(folder));
            end
            result=plasmaTimeStudy(resolution=4,modes=4,finalTime=.002, ...
                verbosity=0,dtList=[.002,.001]);
            tables=result.Tables;
            test.verifyNotEmpty(fieldnames(tables));
            test.verifyFalse(isfolder(folder));
            study=struct('runTests',struct('parity',true,'joint',true,'dt',true,'tail',true), ...
                'nxList',[4,8,16],'parityModes',[4,5],'initialModes',4,'splitMode',2, ...
                'dtMeshes',4,'tailMeshes',[4,8],'tailModes',4,'density',2);
            parameters=mergeOptions(rmfield(values,{'resolution','modes'}),study);
            args=namedargs2cell(parameters);result=plasmaOrderStudy(args{:});
            tables=result.Tables;
            test.verifyNotEmpty(fieldnames(tables));
            test.verifyFalse(isfolder(folder));
            studies=struct('name','space','nx',[4,8],'nModes',[4,4]);
            study=struct('tau0',10,'referenceNx',16,'referenceModes',8, ...
                'referenceCheck',true,'studies',studies,'splitMode',2,'density',2,'reuseReference',false);
            parameters=mergeOptions(rmfield(values,{'resolution','modes'}),study);
            args=namedargs2cell(parameters);result=plasmaReferenceStudy(args{:});
            state=result.State;tables=result.Tables;
            test.verifyTrue(all(isfinite(state.Dofs.D),'all'));
            test.verifyNotEmpty(tables.Study1.Properties.UserData);
            test.verifyFalse(isfolder(folder));
        end

        function gaussianStudyRetainsBothHistoricalParameterScans(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','radiation')));
            args=namedargs2cell(exampleTestOptions("gaussianRadiationExample",struct()));
            result=gaussianRadiationExample(args{:});
            test.verifyEqual(result.Details.VelocitySweeps.VaryNv,[6,0;6,4;6,8;6,16]);
            test.verifyEqual(result.Details.VelocitySweeps.VaryNu,[1,4;4,4;8,4;16,4]);
        end

        function radiationNormalStudiesKeepActualModelAndSweepPaths(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','radiation')));
            folder=tempname; cleanup=onCleanup(@()removeOutput(folder));
            values=struct('resolution',[2,2],'finalTime',.002,'dt',.001,'cfl',[],'verbosity',0);
            entries={'radiationConvergenceStudy',struct('orders',2,'epsilon',1,'levels',2); ...
                'isotropicInflowExample',struct('orders',1,'epsilon',1); ...
                'gaussianRadiationExample',struct('reference',false,'numeric',true,'orders',2,'velocityPairs',[1,4]); ...
                'beamRadiationExample',struct('reference',false,'numeric',true,'orders',2,'velocityPairs',[1,4])};
            for index=1:size(entries,1)
                parameters=mergeOptions(values,entries{index,2});args=namedargs2cell(parameters);
                result=feval(entries{index,1},args{:});
                state=result.State;
                test.verifyTrue(all(isfinite(state.Dofs.F),'all'));
                if index>=3
                    % The requested S1 pair nu=1,nv=4 must drive the actual
                    % representation, rather than merely label a report.
                    test.verifyEqual(state.NVMacroDofs,1);
                    test.verifyEqual(state.NVMicroDofs,4);
                    test.verifyEqual(state.NVDofs,5);
                end
                test.verifyEqual(state.History.time(end),0.002,'AbsTol',2e-15);
                test.verifyNotEmpty(result);
                test.verifyFalse(isfolder(folder));
            end
        end

        function nonuniformPlasmaPresetDeclaresItsCompatibleIonBackground(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','plasma')));
            result=plasmaAsymptoticStudy(resolution=16,modes=4,finalTime=0, ...
                dt=.001,cfl=[],verbosity=0,amplitude=0,epsilonLevels=0);
            state=result.State;
            nodes=state.XDisc.Element.Volume.Nodes;
            positions=state.XDisc.Mesh.collocate(nodes).';
            amplitude=0.2; kappa=pi/6;
            rho=exp(-amplitude*sin(kappa*positions))/besseli(0,amplitude);
            curvature=-amplitude*kappa^2*sin(kappa*positions);
            ions=state.XDisc.eval(nodes,state.Coefs.rhoi);
            test.verifyEqual(ions,rho+curvature,'AbsTol',3e-12);
            test.verifyEqual(state.XDisc.eval(nodes,state.Coefs.phiInf), ...
                amplitude*sin(kappa*positions),'AbsTol',3e-12);
            charge=state.XDisc.integrationWeights().'*(state.Coefs.rhoInf-state.Coefs.rhoi);
            test.verifyEqual(charge,0,'AbsTol',2e-12);
            % Analytic E_inf'=rho_inf-rho_i, with matching periodic endpoints.
            endpoints=[-6,6];
            potential=amplitude*sin(kappa*endpoints);
            electric=-amplitude*kappa*cos(kappa*endpoints);
            test.verifyEqual(potential(1),potential(2),'AbsTol',1e-15);
            test.verifyEqual(electric(1),electric(2),'AbsTol',1e-15);
            test.verifyEqual(-curvature,rho-ions,'AbsTol',3e-12);
        end

        function collisionCacheCarriesVerifiedActualTimeAndIdentity(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','plasma')));
            folder=tempname; cleanup=onCleanup(@()removeOutput(folder));
            parameters=struct('resolution',4,'modes',4,'finalTime',.002, ...
                'dt',.001,'cfl',[],'verbosity',0,'checkpointTimes',[],'tau0Levels',Inf);
            args=namedargs2cell(parameters);
            result=plasmaCollisionExample(args{:},outputDirectory=folder);
            state=result.State;
            files=dir(fullfile(folder,'*_state_*.mat'));
            test.assertNumElements(files,1);
            record=mdemat.utils.io.readRecord(fullfile(folder,files.name));
            test.verifyEqual(record.format,'mdemat.studyState');
            test.verifyEqual(record.state.history.time(end),state.History.time(end));
            test.verifyEqual(record.identity.Configuration.values.tFinal,0.002);
            result=plasmaCollisionExample(args{:},outputDirectory=folder);
            loaded=result.State;
            test.verifyEqual(result.Report.Reuse.IdentityStatus,'VERIFIED');
            test.verifyEqual(loaded.History.time,state.History.time);
        end
    end
end
function removeOutput(folder)
if isfolder(folder),rmdir(folder,'s');end
end

function values=mergeOptions(values,patch)
for name=fieldnames(patch).',values.(name{1})=patch.(name{1});end
end
