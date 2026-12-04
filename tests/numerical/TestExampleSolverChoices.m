classdef TestExampleSolverChoices < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Public experiment choices bind real space/time methods on both meshes.
    properties (TestParameter)
        MeshType = {"structured","unstructured"}
        Transport = {"periodicTransportStudy","inflowTransportStudy", ...
            "discontinuousTransportStudy"}
        Poisson = {"periodicPoissonStudy","dirichletPoissonStudy"}
        Diffusion = {"periodicDiffusionStudy","dirichletDiffusionStudy", ...
            "boundaryDrivenDiffusionStudy"}
    end
    methods (TestClassSetup)
        function enableExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            for family=["elliptic","hyperbolic","parabolic"]
                test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                    fullfile(root,'examples',family)));
            end
        end
    end
    methods (Test)
        function transportChoiceSelectsTheRealMethodAndRetainsConfiguredSemantics(test,MeshType,Transport)
            factory=exampleTestFactory(Transport);
            classes=["mdemat.application.hyperbolic.UwdgScheme", ...
                "mdemat.application.hyperbolic.SldgScheme"];
            methods=["uwdg","sldg"];
            for k=1:numel(methods)
                % Direct options override the personal file's real method.
                folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
                file=fullfile(folder.Folder,'transport.json');
                options=transportOptions(Transport);
                options.method=methods(3-k);options.integrator="sdirk3";
                writeOptions(file,options);
                selected=factory(meshType=MeshType,dimension=2,resolution=2, ...
                    degree=1,method=methods(k),integrator="be",configFile=file);
                test.verifyEqual(selected.Details.Solver.Method,methods(k));
                test.verifyEqual(selected.Details.Solver.Class,classes(k));
                test.verifyEqual(selected.Details.Solver.Integrator, ...
                    "mdemat.common.dae.structured.BeIntegrator");
                test.verifyTrue(all(isfinite(selected.State.Dofs.U),'all'));
                test.verifyEqual(selected.State.AcceptedTime,.002,AbsTol=eps);
                expectedMesh="mdemat.data.mesh.Grid";
                if MeshType=="unstructured",expectedMesh="mdemat.data.mesh.Triangulation";end
                test.verifyClass(selected.State.XDisc.Mesh,expectedMesh);
                % The file and ordinary controls execute exactly the same
                % numerical problem, without a second config input surface.
                options.method=methods(k);options.integrator="be";
                writeOptions(file,options);
                configured=factory(meshType=MeshType,dimension=2,resolution=2, ...
                    degree=1,configFile=file);
                test.verifyEqual(selected.Solution,configured.Solution);
                test.verifyEqual(selected.State.AcceptedTime,configured.State.AcceptedTime);
                test.verifyEqual(selected.Details.Solver,configured.Details.Solver);
            end
        end

        function poissonChoiceSelectsPrimalOrMixedDg(test,MeshType,Poisson)
            factory=exampleTestFactory(Poisson);
            classes=["mdemat.application.elliptic.PdgScheme", ...
                "mdemat.application.elliptic.LdgScheme"];
            methods=["pdg","ldg"];
            for k=1:numel(methods)
                args=namedargs2cell(exampleTestOptions(Poisson,struct( ...
                    'meshType',MeshType,'dimension',2,'resolution',2,'degree',1,'method',methods(k))));
                result=factory(args{:});
                test.verifyEqual(result.Details.Solver.Method,methods(k));
                test.verifyEqual(result.Details.Solver.Class,classes(k));
                test.verifyTrue(all(isfinite(result.State.Dofs.U),'all'));
                test.verifyNotEmpty(fieldnames(result.Tables));
                test.verifyEqual(isfield(result.State.Dofs,'Q'),methods(k)=="ldg");
            end
        end

        function diffusionTimeChoiceSelectsTheActualStructuredMethod(test,MeshType,Diffusion)
            factory=exampleTestFactory(Diffusion);
            args=namedargs2cell(exampleTestOptions(Diffusion,struct( ...
                'meshType',MeshType,'dimension',2,'resolution',2,'degree',1,'integrator',"be")));
            result=factory(args{:});
            test.verifyEqual(result.Details.Solver.Method,"ldg");
            test.verifyEqual(result.Details.Solver.Class,"mdemat.application.parabolic.LdgScheme");
            test.verifyEqual(result.Details.Solver.Integrator, ...
                "mdemat.common.dae.structured.BeIntegrator");
            test.verifyTrue(all(isfinite(result.State.Dofs.U),'all'));
            test.verifyEqual(result.State.AcceptedTime,.002,AbsTol=eps);
        end

        function invalidFileMethodFailsExplicitlyInsteadOfFallingBack(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'invalid-method.json');
            for name=["periodicTransportStudy","inflowTransportStudy", ...
                    "discontinuousTransportStudy","periodicPoissonStudy", ...
                    "dirichletPoissonStudy","periodicDiffusionStudy", ...
                    "dirichletDiffusionStudy","boundaryDrivenDiffusionStudy"]
                factory=exampleTestFactory(name);
                if contains(name,"Diffusion"),options=struct('integrator',"unknown");
                else,options=struct('method',"unknown");end
                writeOptions(file,options);
                test.verifyError(@()factory(configFile=file), ...
                    'mdemat:experiment:InvalidParameter',char(name));
            end
        end

        function catalogOffersOnlyImplementedMathematicalAlternatives(test)
            for name="transportStudy"
                entry=mdemat.application.experiment.exampleDefinition(name);
                test.verifyEqual(string(entry.SolverParameter),"method");
                test.verifyEqual(string(entry.IntegratorParameter),"integrator");
                method=entry.Parameters(string({entry.Parameters.Name})=="method");
                test.verifyEqual(method.Choices,["auto","uwdg","sldg"]);
                test.verifySubstring(entry.SolverChoices,"uwdg");
                test.verifySubstring(entry.SolverChoices,"sldg");
                for value=["uwdg","sldg"]
                    request=mdemat.application.experiment.validateRequest(name, ...
                        struct('method',value,'integrator',"sdirk2"));
                    test.verifyEqual(request.Parameters.method,value);
                    test.verifyEqual(request.Parameters.integrator,"sdirk2");
                end
                test.verifyError(@()mdemat.application.experiment.validateRequest(name, ...
                    struct('method',"ConservationLawSolver")), ...
                    'mdemat:experiment:InvalidParameter');
            end
            entry=mdemat.application.experiment.exampleDefinition("manufacturedBurgersStudy");
            method=entry.Parameters(string({entry.Parameters.Name})=="method");
            test.verifyEqual(method.Choices,["auto","dg"]);
            for name=["ellipticStudy","diffusionStudy"]
                entry=mdemat.application.experiment.exampleDefinition(name);
                method=entry.Parameters(string({entry.Parameters.Name})=="method");
                test.verifyEqual(method.Choices,["auto","h1","ldg"]);
            end
        end
    end
end

function options=transportOptions(name)
options=struct('dimension',2,'resolution',[2,2],'degree',1,'finalTime',.002,'dt',.001, ...
    'cfl',[],'verbose',0,'ckptTimeStamps',[]);
if name~="discontinuousTransportStudy",options.levels=1;end
[~,options]=mdemat.application.experiment.migrateSavedExample(name,options);
options=rmfield(options,'configFile');
end

function writeOptions(file,value)
stream=fopen(file,'w','n','UTF-8');assert(stream>=0);
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
fprintf(stream,'%s',jsonencode(value));
end
