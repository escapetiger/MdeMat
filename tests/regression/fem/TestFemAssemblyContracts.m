classdef TestFemAssemblyContracts < matlab.unittest.TestCase
    % Independent local polynomials, physical integrals and axis contracts.
    methods (Test)
        function reversedSimplexTracesAgreeForConstantRepresentations(test)
            mesh = mdemat.data.mesh.Triangulation( ...
                [0,0; 1,0; 1,1; 0,1], [1,2,3; 3,4,1]);
            space = mdemat.common.fem.Space(mesh, triangleElement());
            assembly = mdemat.custom.dg.AdjointAssembly(space, 'dirichlet', ...
                {'boundary','right';'left',''});
            tensor = [2,0.3;0.3,1];
            numeric = assembly.assemblePair(tensor);
            callback = assembly.assemblePair(@(x) repmat(tensor(:),1,size(x,2)));
            for row = 1:2
                for column = 1:2
                    for d = 1:2
                        test.verifyEqual(callback{row,column}{d},numeric{row,column}{d},AbsTol=5e-12);
                    end
                end
            end
            field = @(x) 1+x(1,:)+2*x(2,:);
            coefficients = space.fit(field);
            boundary = assembly.assembleBoundaryPair(tensor,field);
            exactGradient = tensor*[1;2];
            for d = 1:2
                actual = callback{2,1}{d}*coefficients+boundary{2,1}{d};
                test.verifyEqual(full(actual),space.fit(exactGradient(d)),AbsTol=8e-12);
            end
        end

        function mixedInflowSelectionPreservesElementsAndFieldAxes(test)
            mesh = mdemat.data.mesh.Triangulation( ...
                [0,0;1,0;0,1;3,0;3,1;2,0], [1,2,3;4,5,6]);
            space = mdemat.common.fem.Space(mesh, triangleElement());
            velocity = [1;0];
            field = @(x) [1+x(1,:)+2*x(2,:);-1-x(1,:)-2*x(2,:)];
            assembly = mdemat.custom.dg.UpwindAssembly(space,'dirichlet');
            matrix = assembly.assembleMatrix(velocity);
            lift = assembly.assembleVector(velocity,velocity,field);

            test.verifyEqual(full(matrix*space.fit(field)+lift), ...
                full(mdemat.common.fem.projectField(space,[1;-1])),AbsTol=8e-12);
        end

        function periodicConservativeCoefficientUsesEachSidesOwnTrace(test)
            space = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid.uniform([0,1],4), ...
                mdemat.common.fem.orthotopeExpansion(1, 0));
            assembly = mdemat.custom.dg.AdjointAssembly(space,'periodic', ...
                {'','central';'central',''});
            matrix = assembly.assemblePair(@(x) 1+x);
            derivative = matrix{2,1}{1}*space.fit(1);
            % The periodic extension of D=1+x jumps from2 to1. Central
            % conservative traces give interface flux1.5 at the seam;
            % all interior interface fluxes equal their physical1+x.
            test.verifyEqual(full(derivative),[-1;1;1;-1],AbsTol=2e-13);
            test.verifyEqual(space.integrationWeights().'*derivative,0,AbsTol=2e-14);
            test.verifyEqual(full(matrix{1,2}{1}*space.fit(1)),zeros(4,1),AbsTol=2e-13);
        end

        function sparseLocalSamplesHaveTheSameMathematicalValues(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4), ...
                mdemat.common.fem.orthotopeExpansion(1, 0));

            zero=mdemat.common.fem.multiplicationMatrix(space,@(x)sparse(1,size(x,2)));
            test.verifyTrue(issparse(zero));
            test.verifyEqual(full(zero),zeros(4));
            variable=mdemat.common.fem.multiplicationMatrix(space,@(x)sparse(2+3*x));
            test.verifyEqual(full(variable),diag(2+3*[0.125,0.375,0.625,0.875]),AbsTol=2e-14);
            fields=@(x)sparse([ones(1,size(x,2));2*ones(1,size(x,2))]);
            coefficients=space.fit(fields);
            test.verifyEqual(full(coefficients),repmat([1,2],4,1),AbsTol=2e-14);

            test.verifyEqual(full(mdemat.common.fem.projectField(space,fields)),full(coefficients),AbsTol=2e-14);
            assembly=mdemat.custom.dg.AdjointAssembly(space,'periodic',{'','central';'central',''});
            dense=assembly.assemblePair(@(x)1+x);
            sparseSamples=assembly.assemblePair(@(x)sparse(1+x));
            for row=1:2
                for column=1:2
                    test.verifyEqual(full(sparseSamples{row,column}{1}),full(dense{row,column}{1}),AbsTol=2e-14);
                end
            end
        end

        function singletonWeightedPagesRetainTheirOwnCellCorrection(test)
            space = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid({[0,1,3]}), ...
                mdemat.common.fem.orthotopeExpansion(1, 0));
            assembly = mdemat.custom.dg.WeightedAdjointAssembly(space,'dirichlet', ...
                {'boundary','right';'left',''});
            weight = @(x) exp(x.^2);
            matrix = assembly.assembleWeightedPair(1,weight,dWeight=@(x) 2*x.*exp(x.^2));
            boundary = assembly.assembleWeightedBoundaryPair(1,weight,@(x) ones(1,size(x,2)));
            % a*d(1/a)=-2*x; means on [0,1] and [1,3] are -1 and -4.
            test.verifyEqual(full(matrix{2,1}{1}*space.fit(1)+boundary{2,1}{1}), ...
                [-1;-4],AbsTol=3e-12);
        end

        function referenceIntegralMeanAndPhysicalIntegralHaveDistinctUnits(test)
            mesh = mdemat.data.mesh.Triangulation([0,0;2,0;0,3],[1,2,3]);
            space = mdemat.common.fem.Space(mesh,triangleElement());
            test.verifyEqual(space.referenceIntegral(1),0.5,AbsTol=2e-15);
            test.verifyEqual(space.mean(1),1,AbsTol=2e-15);
            test.verifyEqual(space.integrationWeights().'*space.fit(1),3,AbsTol=2e-14);
            test.verifyEqual(space.mean(@(x) x(1,:)),2/3,AbsTol=2e-14);
        end

        function weightedKnownSummandRemovalUsesCoefficientWeights(test)
            element=mdemat.common.fem.orthotopeExpansion(1, 1);
            spectral=mdemat.common.spm.SpectralSpace(element.Basis,element.Geometry, ...
                struct('Kind','Lebesgue'),element.Volume,mass=element.Mass,design=element.Design,representation=element.RepresentationType);
            space = mdemat.custom.kinetic.WeightedSumSpace(spectral,spectral, ...
                lhsWeight=[2;3],rhsWeight=[5;7]);
            points = [-0.4,-0.1,0.2,0.4];
            left = [1;2];right = [3;4];
            value = space.eval(points,left,right);
            test.verifyEqual(space.invRhs(value,points,left), ...
                space.evalRhs(points,right),AbsTol=2e-14);
            test.verifyEqual(space.invLhs(value,points,right), ...
                space.evalLhs(points,left),AbsTol=2e-14);
        end

        function zeroRefinementCreatesAFreshWorkspaceOnTheSameGeometry(test)
            space = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            state = mdemat.custom.execution.SpatialState(space);
            state.setDof('U',ones(space.NGlobalDofs,1));
            refined = state.refine(0);
            test.verifyFalse(refined == state);
            test.verifyEqual(refined.XDisc.Mesh.Vertices,space.Mesh.Vertices);
            test.verifyEmpty(fieldnames(refined.Dofs));
            test.verifyEqual(state.Dofs.U,ones(space.NGlobalDofs,1));
        end

        function ellipticBoundaryAssemblyHasNoImplicitMatrixPrerequisite(test)
            space = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid.uniform([0,1],3), ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            assembly = mdemat.custom.dg.EllipticAssembly(space,'dirichlet', ...
                {'boundary','right';'left',''});
            field = @(x) 1+x;
            first = assembly.assembleVector(4,field);
            matrix = assembly.assembleMatrix(4);
            test.verifyEqual(full(matrix*space.fit(field)+first), ...
                zeros(space.NGlobalDofs,1),AbsTol=2e-11);
            assembly.assembleMatrix(1);
            test.verifyEqual(assembly.assembleVector(4,field),first,AbsTol=1e-12);
        end

        function clippedFacesHaveIntrinsicMeasureAndCorrectTraceSides(test)
            element = mdemat.custom.sldg.CharacteristicElement(mdemat.common.fem.orthotopeExpansion(2, 1));
            element.clipFlux([0.2;0.3],-0.1,[1;1]);
            for face = 1:4
                pieces = element.FluxPieces(face);
                axis = ceil(face/2);side = mod(face-1,2)+1;
                measure = 0;
                for piece = 1:pieces.n
                    rule = pieces.eulerian(1,piece);
                    measure = measure+sum(rule.Weights);
                    nodes = rule.Nodes;nodes(axis,:) = (-1)^side/2;
                    test.verifyEqual(rule.Values,element.Basis.eval(nodes),AbsTol=2e-14);
                    rule = pieces.eulerian(2,piece);
                    nodes = rule.Nodes;nodes(axis,:) = -(-1)^side/2;
                    test.verifyEqual(rule.Values,element.Basis.eval(nodes),AbsTol=2e-14);
                end
                test.verifyEqual(measure,1,AbsTol=2e-14);
            end
        end

        function semiLagrangianPiecesAreOwnedByEachAssemblyAndCall(test)
            element = mdemat.custom.sldg.CharacteristicElement(mdemat.common.fem.orthotopeExpansion(1, 1));
            space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),element.ReferenceElement);
            first = mdemat.custom.sldg.SemiLagrangianAssembly(space,'dirichlet');
            second = mdemat.custom.sldg.SemiLagrangianAssembly(space,'dirichlet');
            constant = @(x,varargin) ones(1,size(x,2));
            velocity = 0.7;
            matrix = first.assembleMatrix(velocity,0,0.1);
            second.assembleMatrix(-0.4,0,0.2);
            element.clipVolume(0.2,-0.4,1/3);
            boundary = first.assembleVector(velocity,0,0.1,constant);
            test.verifyEqual(full(matrix*space.fit(1)+boundary),space.fit(1),AbsTol=2e-13);
            matrix = first.assembleMatrix(-0.4,0,0.2);
            boundary = first.assembleVector(-0.4,0,0.2,constant);
            test.verifyEqual(full(matrix*space.fit(1)+boundary),space.fit(1),AbsTol=2e-13);
        end
    end
end

function element = triangleElement()
geometry = mdemat.data.geometry.Simplex([0, 1, 0; 0, 0, 1]);
basis = mdemat.data.function.Linear([0, 0; 1, 0; 0, 1], offset=[1; 0; 0]);
approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
volume = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
volume.Nodes = [1/6, 2/3, 1/6; 1/6, 1/6, 2/3];
volume.Weights = [1, 1, 1]/6;
approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
approximation.Design=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
flux = mdemat.common.integrate.Integrator.empty(1, 0);
points = 0.5+[-1, 1]/(2*sqrt(3));
for face = 1:3
    rule = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
    vertices = geometry.Vertices(:, geometry.Faces{face});
    rule.Nodes = vertices(:, 1)+(vertices(:, 2)-vertices(:, 1))*points;
    rule.Weights = repmat(norm(vertices(:, 2)-vertices(:, 1))/2, 1, 2);
    flux(face) = rule;
end
element = mdemat.common.fem.Element(geometry, approximation.Basis, volume, flux, representation=approximation.RepresentationType, mass=approximation.Mass, design=approximation.Design);
end
