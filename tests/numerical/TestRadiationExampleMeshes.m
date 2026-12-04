classdef TestRadiationExampleMeshes < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % The public presets execute their actual spatial PDE on both mesh types.
    methods (TestClassSetup)
        function enableExamples(test)
            root=mdemat.utils.environment.projectRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root,'toolbox','examples','radiation')));
        end
    end
    methods (Test)
        function everyPhysicalPresetSwitchesActualMeshAndRetainsSchema(test)
            entries={@radiationConvergenceStudy,@isotropicInflowExample, ...
                @gaussianRadiationExample,@beamRadiationExample};
            for k=1:numel(entries)
                for type=["structured","unstructured"]
                    args=namedargs2cell(exampleTestOptions(string(func2str(entries{k})),struct( ...
                        'meshType',type,'meshSeed',11)));
                    result=entries{k}(args{:});
                    test.verifyEqual(result.Version,'1.0.0');
                    test.verifyEqual(result.Problem,"radiation");
                    test.verifyEqual(result.MeshType,type);
                    if type=="structured",expected='mdemat.data.mesh.Grid';
                    else,expected='mdemat.data.mesh.Triangulation';end
                    test.verifyClass(result.State.XDisc.Mesh,expected);
                    test.verifyNotEmpty(result.Details.Cases);
                    test.verifyTrue(all(isfinite(result.Solution.F),'all'));
                    test.verifyGreaterThan(result.State.History.time(end),0);
                    test.verifyEmpty(fieldnames(result.Manifest));
                    test.verifyEmpty(result.Visualization);
                end
            end
        end

        function nativeSimplexOutgoingTraceUsesEachPhysicalFaceNormal(test)
            config=struct('nDims',2,'xBBox',[0,1,0,1],'nx',[2,2], ...
                'xBasisOrder',2,'xBasisType','modal','bc',1);
            spatial=mdemat.application.discretizeBox(config,meshType="unstructured",seed=7);
            ordinates=mdemat.custom.kinetic.angularSamples(2,4,reduction='topology');
            state=mdemat.application.radiation.MacroMicroState(spatial, ...
                mdemat.custom.kinetic.WeightedSumSpace([],ordinates));
            state.Dofs.U=zeros(spatial.NGlobalDofs,0);
            state.Dofs.G=spatial.fit(@(x)1+x(1,:)+2*x(2,:))*ones(1,4);
            velocities=state.VRhsNodes;
            sawDifferentNormals=false;
            for localFace=1:spatial.Element.Geometry.NFaces
                plan=mdemat.custom.dg.boundaryFacePlan(spatial,localFace);
                if isempty(plan.Elements),continue;end
                sawDifferentNormals=sawDifferentNormals || ...
                    size(unique(round(plan.Normals.',12),'rows'),1)>1;
                batch=mdemat.common.fem.facetQuadrature(spatial,plan.FacetIds.');
                points=reshape(batch.Boundary.Coordinates,2,[]);
                normal=repelem(plan.Normals.',size(batch.Boundary.Coordinates,2),1);
                expected=repmat((1+points(1,:)+2*points(2,:)).',1,4);
                expected(normal*velocities<=0)=0;
                before=state.Dofs;
                actual=state.microTraceEvaluate(localFace,@(x,v)zeros(1,size(x,2)),x=points);
                test.verifyEqual(actual,expected,'AbsTol',3e-12);
                test.verifyEqual(state.Dofs,before);
            end
            test.verifyTrue(sawDifferentNormals);
        end
    end
end
