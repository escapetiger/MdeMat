classdef TestPlasmaExamples < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Every public plasma case selects a real spatial representation.
    methods (TestClassSetup)
        function addExamples(test)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','plasma')));
        end
    end
    methods (Test)
        function explicitCasesUseRequestedMeshAndSchema(test)
            entries = {@plasmaConvergenceStudy,@plasmaTimeStudy,@plasmaOrderStudy, ...
                @plasmaReferenceStudy,@plasmaAsymptoticStudy,@plasmaCollisionExample};
            expected = sort({'Version';'Problem';'Experiment';'MeshType';'State';'Solution'; ...
                'Tables';'Report';'Manifest';'Visualization';'Details'});
            for meshType = ["structured","unstructured"]
                for index = 1:numel(entries)
                    args=namedargs2cell(exampleTestOptions(string(func2str(entries{index})),struct( ...
                        'meshType',meshType,'meshSeed',3)));
                    result = entries{index}(args{:});
                    test.verifyEqual(sort(fieldnames(result)),expected);
                    test.verifyEqual(result.Version,'1.0.0');
                    test.verifyEqual(result.Problem,"plasma");
                    test.verifyEqual(result.MeshType,meshType);
                    test.verifyEqual(result.State.History.time(end),.002,'AbsTol',2e-15);
                    test.verifyTrue(all(isfinite(result.State.Dofs.D),'all'));
                    if meshType=="structured"
                        test.verifyClass(result.State.XDisc.Mesh,'mdemat.data.mesh.Grid');
                    else
                        test.verifyClass(result.State.XDisc.Mesh,'mdemat.data.mesh.Triangulation');
                        test.verifyNotEmpty(result.State.XDisc.Mesh.Periodicity.Bounds);
                        test.verifyEqual(result.State.XDisc.Element.DualVariant,"gauss");
                    end
                    test.verifyEqual(result.Solution,result.State.Dofs);
                    test.verifyEmpty(fieldnames(result.Manifest));
                end
            end
        end

        function nativeSchemesPreserveHomogeneousMomentsAndSupportPhysicalViews(test)
            mesh = mdemat.common.geometry.boxMesh([0,2*pi],4,type="unstructured",periodic=true,seed=3);
            element = mdemat.common.fem.lagrangeElement("interval",1,conformity="L2",nodeSet="gauss");
            space = mdemat.common.fem.Space(mesh,element);
            velocity = mdemat.common.spm.hermiteSpace(1,4,temperature=1);
            initial = @(x,nh)repmat([1;0;.1;zeros(nh-3,1)],1,size(x,2));
            for method = ["ap","dghs"]
                config = struct('tau',.3,'tau0',.3,'useFilter',true);
                problem = mdemat.application.plasma.problem(space,velocity,initial,.02,.01, ...
                    method=method,config=config);
                result = mdemat.application.plasma.solve(problem);
                test.verifyTrue(all(isfinite(result.state.Dofs.D),'all'));
                test.verifyEqual(result.diagnostics.mass,2*pi*ones(size(result.diagnostics.mass)), ...
                    'AbsTol',3e-10);
                test.verifyEqual(result.diagnostics.totalEnergy, ...
                    result.diagnostics.kineticEnergy+result.diagnostics.potentialEnergy,'AbsTol',3e-13);
                plan = mdemat.common.fem.interiorSamplingPlan(space,2);
                fields = mdemat.application.plasma.plotDistribution(result.state,plan,struct('F',1),[-3,3]);
                view=fields.F;n=size(plan.Coordinates,2);
                test.verifyFalse(isfield(view,'Axes'));
                test.verifyEqual(reshape(view.Coordinates(1,:),n,[]), ...
                    repmat(plan.Coordinates(1,:).',1,512));
                test.verifyEqual(reshape(view.Coordinates(2,:),n,[]), ...
                    repmat(linspace(-3,3,512),n,1));
                % Duplicate physical x nodes remain distinct DG traces in
                % every velocity layer, rather than an invalid tensor axis.
                test.verifyLessThan(numel(unique(view.Coordinates(1,1:n))),n);
                test.verifyEqual(reshape(view.ElementIds,n,[]),repmat(plan.PointElementIds.',1,512));
                faceElements=view.ElementIds(view.Connectivity);
                test.verifyTrue(all(faceElements==faceElements(:,1),'all'));
                test.verifyTrue(all(isfinite(view.Values),'all'));
            end
        end

        function sparsePoissonZeroFieldPreservesPhysicalHistory(test)
            mesh = mdemat.common.geometry.boxMesh([0,2*pi],4,type="unstructured",periodic=true,seed=3);
            element = mdemat.common.fem.lagrangeElement("interval",1,conformity="L2",nodeSet="gauss");
            space = mdemat.common.fem.Space(mesh,element);
            velocity = mdemat.common.spm.hermiteSpace(1,4,temperature=1);
            initial = space.fit(@(x)[ones(1,size(x,2));zeros(3,size(x,2))]);
            histories = cell(1,2);
            for useSparse = 0:1
                state = mdemat.application.plasma.HermiteState(space,velocity);
                state.setDof('D',initial);state.setCoefficient('T0',1);
                electric = zeros(space.NGlobalDofs,1);
                if useSparse,electric=sparse(electric);end
                state.setDof('E',electric);
                state.updateHistory(0);
                test.verifyEqual(issparse(state.Dofs.E),logical(useSparse));
                histories{useSparse+1} = state.History;
            end
            test.verifyEqual(histories{2},histories{1});
            test.verifyEqual(histories{2}.mass,2*pi,'AbsTol',3e-13);
            test.verifyEqual(histories{2}.potentialEnergy,0);
        end

        function explicitRenderingReturnsOnlyItsOwnNewFigures(test)
            oldVisible = get(groot,'DefaultFigureVisible');
            test.addTeardown(@()set(groot,'DefaultFigureVisible',oldVisible));
            set(groot,'DefaultFigureVisible','off');
            before = findall(groot,'Type','figure');
            cleanup = onCleanup(@()removeFigures(before));
            sentinel = figure('Visible','off');axesHandle = axes(sentinel);
            lineHandle = plot(axesHandle,[0,1],[2,3]);
            result = plasmaCollisionExample(meshType="unstructured",plot=true, ...
                resolution=4,modes=4,finalTime=.002,dt=.001,cfl=[], ...
                verbosity=0,checkpointTimes=[],tau0Levels=Inf);
            created = setdiff(findall(groot,'Type','figure'),[before;sentinel]);
            test.verifyNotEmpty(created);
            test.verifyNumElements(result.Visualization,numel(created));
            test.verifyTrue(all(ismember(result.Visualization,created)));
            test.verifyTrue(isgraphics(sentinel));
            test.verifyEqual(lineHandle.YData,[2,3]);
        end

        function unstructuredSpatialStudyRefinesAndExportsAcceptedErrors(test)
            folder = tempname;cleanup = onCleanup(@()removeFolder(folder));
            result = plasmaConvergenceStudy(meshType="unstructured",meshSeed=3, ...
                outputDirectory=folder,resolution=4,modes=4,finalTime=.002, ...
                dt=.001,cfl=[],verbosity=0,epsilon=1,tau0=10,levels=2);
            test.verifyClass(result.State.XDisc.Mesh,'mdemat.data.mesh.Triangulation');
            test.verifyNotEmpty(fieldnames(result.Tables));
            test.verifyNotEmpty(dir(fullfile(folder,'*_manifest.json')));
            test.verifyEqual(result.State.History.time(end),.002,'AbsTol',2e-15);
            test.verifyTrue(all(isfinite(result.State.Dofs.D),'all'));
        end
    end
end
function removeFolder(folder)
if isfolder(folder),rmdir(folder,'s');end
end

function removeFigures(before)
created = setdiff(findall(groot,'Type','figure'),before);
delete(created);
end
