classdef TestMeshStudyEntrypoints < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    properties (TestParameter)
        MeshType={"structured","unstructured"}
        Entry=struct( ...
            'ellipticPeriodic',{{'elliptic','periodicPoissonStudy'}}, ...
            'ellipticDirichlet',{{'elliptic','dirichletPoissonStudy'}}, ...
            'advectionPeriodic',{{'hyperbolic','periodicTransportStudy'}}, ...
            'advectionDirichlet',{{'hyperbolic','inflowTransportStudy'}}, ...
            'advectionDiscontinuous',{{'hyperbolic','discontinuousTransportStudy'}}, ...
            'diffusionPeriodic',{{'parabolic','periodicDiffusionStudy'}}, ...
            'diffusionDirichlet',{{'parabolic','dirichletDiffusionStudy'}}, ...
            'diffusionInhomogeneous',{{'parabolic','boundaryDrivenDiffusionStudy'}})
    end
    methods (Test)
        function retainedModelsUseTheRequestedActualMesh(test,MeshType,Entry)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples',Entry{1})));
            args=namedargs2cell(exampleTestOptions(Entry{2},struct('meshType',MeshType,'dimension',2)));
            factory=exampleTestFactory(Entry{2});result=factory(args{:});state=result.State;
            expected='mdemat.data.mesh.Grid';
            if MeshType=="unstructured",expected='mdemat.data.mesh.Triangulation';end
            test.verifyClass(state.XDisc.Mesh,expected);
            test.verifyEqual(state.XDisc.NDims,2);
            test.verifyTrue(all(isfinite(state.Dofs.U),'all'));
            test.verifyNotEmpty(result);
        end

        function callableGuideRunsAllConcreteFamilies(test,MeshType)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','methods')));
            result=meshSolversExample(meshType=MeshType,resolution=2);
            test.verifyNumElements(fieldnames(result.Solution),13);
            names=fieldnames(result.Solution);
            for k=1:numel(names)
                solution=result.Solution.(names{k});
                if isfield(solution,'Values'),values=solution.Values;else,values=solution.U;end
                test.verifyTrue(all(isfinite(values),'all'),names{k});
            end
        end

        function threeDimensionalPresetsKeepTheirActualPhysics(test,MeshType)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            for family=["elliptic","hyperbolic","parabolic"]
                previous=path;guard=onCleanup(@()path(previous));
                addpath(fullfile(root,'toolbox','examples',family));
                options=struct('dimension',3,'resolution',[2,2,2],'degree',1,'verbose',0,'levels',1);
                if family~="elliptic"
                    options.finalTime=.002;options.dt=.001;options.cfl=[];
                end
                names=struct('elliptic','dirichletPoissonStudy','hyperbolic','inflowTransportStudy','parabolic','dirichletDiffusionStudy');
                args=namedargs2cell(options);
                [id,options]=mdemat.application.experiment.migrateSavedExample(string(names.(family)),options);
                args=namedargs2cell(options);result=feval(id,args{:},meshType=MeshType,dimension=3,plot=false);state=result.State;
                test.verifyEqual(state.XDisc.NDims,3);
                test.verifyTrue(all(isfinite(state.Dofs.U),'all'));
                clear guard
            end
        end

        function exampleWrapperScopesItsOwnGuidePath(test,MeshType)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','methods')));
            previous=path;
            result=meshSolversExample(meshType=MeshType,resolution=2);
            test.verifyEqual(path,previous);
            test.verifyNumElements(fieldnames(result.Solution),13);
            test.verifyEqual(result.Details.Spaces.CR.Mesh,result.Details.CRMesh);
        end

        function originalGuideRendersAnActualNumericMesh(test,MeshType)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','methods')));
            visible=get(groot,'DefaultFigureVisible');before=findall(groot,'Type','figure');
            guard=onCleanup(@()restoreGuideGraphics(visible,before)); %#ok<NASGU>
            set(groot,'DefaultFigureVisible','off');result=meshSolversExample(meshType=MeshType,resolution=2,plot=true);
            figures=setdiff(findall(groot,'Type','figure'),before);test.verifyNumElements(figures,1);
            test.verifyNumElements(findall(figures,'Tag','MdeMatMesh'),1);
            result.Visualization.finalize(force=true);
        end
    end
end
function restoreGuideGraphics(visible,before)
delete(setdiff(findall(groot,'Type','figure'),before));set(groot,'DefaultFigureVisible',visible);
end
