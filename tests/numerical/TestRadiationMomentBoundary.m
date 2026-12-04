classdef TestRadiationMomentBoundary < matlab.unittest.TestCase
    % Stored macro moments, weighted expansion, and retained kernel domain.
    methods (Test)
        function factoryS0FitReconstructsAndRoundTripsWithoutChangingU(test)
            for mixed = [false, true]
                spatial = spatialSpace();
                macro =  ...
                    mdemat.common.spm.angularSpace(1, 2, reduction='topology');
                micro = [];
                if mixed
                    micro =  ...
                        mdemat.custom.kinetic.angularSamples(1, 2, reduction='topology');
                end
                state = mdemat.application.radiation.MacroMicroState(spatial, ...
                    mdemat.custom.kinetic.WeightedSumSpace(macro, micro, lhsWeight=[2; -.5]));
                initial = @(x,v)1+.2*v(1,:)+zeros(1,size(x,2));
                state.Dofs.U = state.macroFit(initial);
                state.Dofs.G = state.microFit(initial);
                moments = state.Dofs.U;
                test.verifyEqual(full(macro.Mass), ...
                    diag([1,3]), 'AbsTol', 3e-14);
                expected = repmat([.8,1.2], spatial.NMeshElements, 1);
                test.verifyEqual(state.distribution(0,[-1,1]), expected, 'AbsTol', 2e-12);
                state.kineticReconstruct(v=[-1,1]);
                test.verifyEqual(spatial.eval(0,state.Dofs.F), expected, 'AbsTol', 2e-12);
                test.verifyEqual(state.Dofs.U, moments);
                restored = mdemat.application.radiation.MacroMicroState.fromRecord(state.snapshot());
                test.verifyEqual(restored.Dofs.U, moments);
                test.verifyEqual(restored.distribution(0,[-1,1]), expected, 'AbsTol', 2e-12);
                test.verifyEqual(restored.VDisc.LhsWeight, [2;-.5]);
            end
        end

        function genuineCoupledGramAppliesWeightsBeforeProjection(test)
            spatial = spatialSpace();
            macro = coupledMacroSpace();
            weights = [2; -.5; 3];
            state = mdemat.application.radiation.MacroMicroState(spatial, ...
                mdemat.custom.kinetic.WeightedSumSpace(macro, [], lhsWeight=weights));
            initial = @(x,v)1+.2*v(1,:)+.1*v(1,:).^2+zeros(1,size(x,2));
            state.Dofs.U = state.macroFit(initial);
            state.Dofs.G = [];
            mass = macro.Mass;
            test.verifyGreaterThan(norm(mass*diag(weights)-diag(weights)*mass,'fro'), .1);
            nodes = [-.7,.4];
            expected = repmat(1+.2*nodes+.1*nodes.^2, spatial.NMeshElements, 1);
            test.verifyEqual(state.distribution(0,nodes), expected, 'AbsTol', 2e-12);
            state.kineticReconstruct(v=nodes);
            test.verifyEqual(spatial.eval(0,state.Dofs.F), expected, 'AbsTol', 2e-12);
            restored = mdemat.application.radiation.MacroMicroState.fromRecord(state.snapshot());
            test.verifyEqual(restored.VDisc.Lhs.Mass, mass);
            test.verifyEqual(restored.distribution(0,nodes), expected, 'AbsTol', 2e-12);
        end

        function encodedComplexMetricUsesOrdinaryTransposeAndGeneralWeights(test)
            spatial = spatialSpace();
            macro =  ...
                mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=8);
            % This is an explicit supported moment encoder control, not a
            % claim that the factory's physical Legendre Gram is complex.
            mass = [2,.3i;-.3i,1];
            macro.Mass = mass;
            for weights = {[2;-3+.5i], [0;2-.3i]}
                weight = weights{1};
                state = mdemat.application.radiation.MacroMicroState(spatial, ...
                    mdemat.custom.kinetic.WeightedSumSpace(macro,[],lhsWeight=weight));
                state.Dofs.U = (1:spatial.NGlobalDofs).'*[1+.2i,.3-.7i];
                state.Dofs.G = [];
                reference = [-.3,.2];
                nodes = [-.7,.4];
                macroMoments = weight.*spatial.eval(reference,state.Dofs.U).';
                coefficients = mass \ macroMoments;
                expected = coefficients.'*macro.Basis.eval(nodes);
                test.verifyEqual(state.distribution(reference,nodes), expected, 'AbsTol', 3e-12);
                % For sqrt(E)*normalized Legendre, physical integral is [1;0].
                dual = [1; -.3i]/1.91;
                expectedDensity = spatial.eval(reference,state.Dofs.U*(weight.*dual));
                test.verifyEqual(state.density(reference),expectedDensity,'AbsTol',3e-12);
                restored = mdemat.application.radiation.MacroMicroState.fromRecord(state.snapshot());
                test.verifyEqual(restored.Dofs.U,state.Dofs.U);
                test.verifyEqual(restored.distribution(reference,nodes),expected,'AbsTol',3e-12);
            end
        end

        function refinementOwnsItsScalingAndPreservesDecomposition(test)
            spatial = spatialSpace();
            macro =  ...
                mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=8);
            micro =  ...
                mdemat.custom.kinetic.angularSamples(1,4,reduction='symmetry');
            coarse = mdemat.application.radiation.MacroMicroState(spatial, ...
                mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
            coarse.setDecomposition('full');coarse.setScaling(.2);
            left = coarse.VDisc.LhsWeight;right = coarse.VDisc.RhsWeight;
            fine = coarse.refine(1);
            test.verifyEqual(fine.Levels,coarse.Levels);
            test.verifyEqual(fine.Decomposition,coarse.Decomposition);
            test.verifyEqual(fine.VDisc.LhsWeight,left);
            test.verifyEqual(fine.VDisc.RhsWeight,right);
            test.verifyEmpty(fine.Dofs.U);test.verifyEmpty(fine.Dofs.G);test.verifyEmpty(fine.Dofs.F);
            fine.setScaling(.5);
            test.verifyEqual(coarse.VDisc.LhsWeight,left);
            test.verifyEqual(coarse.VDisc.RhsWeight,right);
            test.verifyEqual(fine.VDisc.LhsWeight,[1;.5]);
            test.verifyEqual(fine.VDisc.RhsWeight,.25*ones(4,1));
        end

        function unsupportedMacroMetricIsRejectedBeforeAnyInitialFit(test)
            calls = 0;
            spatial = spatialSpace();
            macro =  ...
                mdemat.common.spm.angularSpace(1,2,reduction='topology');
            state = mdemat.application.radiation.MacroMicroState(spatial, ...
                mdemat.custom.kinetic.WeightedSumSpace(macro,[]));
            before = state.snapshot();
            config = modelConfig();config.vDimReduction='topology';
            config.nu=2;config.nv=0;config.ic=@initial;
            scheme = mdemat.application.radiation.MmDgScheme(config=config);
            test.verifyError(@()scheme.initialize(state),'mdemat:radiation:UnsupportedMacroMetric');
            test.verifyEqual(calls,0);
            test.verifyEqual(state.snapshot(),before);
            % The data record itself remains usable, without pretending that
            % the current MmDg metric-dependent transport has been derived.
            restored = mdemat.application.radiation.MacroMicroState.fromRecord(before);
            test.verifyEqual(restored.VLhsMass,diag([1,3]),'AbsTol',3e-14);
            function value = initial(x,~)
                calls = calls+1;
                value = ones(1,size(x,2));
            end
        end

        function modalAndNoncardinalMicroscopicKernelsFailAtTheDomainBoundary(test)
            spatial = spatialSpace();
            elements = { ...
                mdemat.common.spm.angularSpace(1,3,reduction='symmetry',np=8), ...
                mdemat.common.spm.angularSpace(1,2,reduction='topology'), ...
                mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry',epsilon=.7)};
            for index = 1:numel(elements)
                micro = elements{index};
                velocity = mdemat.custom.kinetic.WeightedSumSpace([],micro);
                state = mdemat.application.radiation.MacroMicroState(spatial,velocity);
                config=modelConfig();config.nu=0;config.nv=micro.NDofs;
                config.vDimReduction=elements{index}.DimReduction;
                scheme = mdemat.application.radiation.MmDgScheme(config=config);
                test.verifyError(@()scheme.initialize(state), ...
                    'mdemat:radiation:UnsupportedMicroRepresentation');
                record = mdemat.application.radiation.problem(spatial,velocity,1,.01,.01);
                test.verifyError(@()mdemat.application.radiation.solve(record,maxSteps=1), ...
                    'mdemat:radiation:UnsupportedMicroRepresentation');
            end
        end

        function retainedOrthonormalMacroAndNativeOrdinateCasesInitialize(test)
            spatial = spatialSpace();
            macro =  ...
                mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=8);
            micro =  ...
                mdemat.custom.kinetic.angularSamples(1,4,reduction='symmetry');
            pairs = {{macro,[]},{[],micro},{macro,micro}};
            for index = 1:numel(pairs)
                pair = pairs{index};
                velocity = mdemat.custom.kinetic.WeightedSumSpace(pair{1},pair{2});
                state = mdemat.application.radiation.MacroMicroState(spatial,velocity);
                config=modelConfig();config.nu=velocity.NLhsDofs;config.nv=velocity.NRhsDofs;
                scheme=mdemat.application.radiation.MmDgScheme(config=config);
                state=scheme.initialize(state);
                test.verifyEqual(state.distribution(0,micro.Projection.Nodes), ...
                    ones(spatial.NMeshElements,micro.NDofs),'AbsTol',3e-12);
            end
        end

        function realAngularContractAllowsComplexValuesButRejectsComplexModes(test)
            spatial = spatialSpace();
            for phase = [1i, complex(1,0)]
                base = mdemat.common.spm.angularSpace(1,2, ...
                    reduction='symmetry',np=8);
                basis = mdemat.data.function.Product(base.Basis.Lhs, ...
                    mdemat.data.function.Constant(1,phase*sqrt(.5)));
                quadrature = base.Projection.copy();
                approximator = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
                approximator.Mass=mdemat.common.integrate.weightedGram(approximator.Basis.eval(reshape(quadrature.Nodes,size(quadrature.Nodes,1),[])),quadrature.Weights);approximator.Design=approximator.Mass;
                element=mdemat.common.spm.SpectralSpace(basis,base.Domain, ...
                    base.Measure,quadrature,mass=approximator.Mass,design=approximator.Design,representation=approximator.RepresentationType,reduction='symmetry');
                macro = element;
                state = mdemat.application.radiation.MacroMicroState(spatial, ...
                    mdemat.custom.kinetic.WeightedSumSpace(macro,[]));
                config=modelConfig();config.nu=2;config.nv=0;
                config.ic=@(x,v)(1+.2i)*ones(1,size(x,2))+0*v(1,:);
                scheme=mdemat.application.radiation.MmDgScheme(config=config);
                test.verifyEqual(element.Mass,eye(2),'AbsTol',3e-14);
                if imag(phase) ~= 0
                    before=state.snapshot();
                    test.verifyError(@()scheme.initialize(state), ...
                        'mdemat:radiation:UnsupportedComplexAngularBasis');
                    test.verifyEqual(state.snapshot(),before);
                else
                    test.verifyEqual(imag(element.Projection.Values),zeros(size(element.Projection.Values)));
                    state=scheme.initialize(state);
                    test.verifyGreaterThan(max(abs(imag(state.Dofs.U)),[],'all'),.1);
                    test.verifyEqual(state.distribution(0,base.Projection.Nodes), ...
                        (1+.2i)*ones(spatial.NMeshElements,base.Projection.NPoints),'AbsTol',3e-12);
                end
            end
        end
    end
end

function spatial=spatialSpace()
spatial=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
    mdemat.common.fem.orthotopeExpansion(1, 1));
end

function macro=coupledMacroSpace()
geometry=mdemat.data.geometry.Orthotope([-1,1]);
quadrature=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
quadrature.setPoints(geometry,8);quadrature.addWeightFunction(@(v)2+0*v(1,:));
basis=mdemat.data.function.Product(mdemat.data.function.ChebyshevBasis(2), ...
    mdemat.data.function.Constant(1,sqrt(.5)));
approximator=mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
approximator.Mass=mdemat.common.integrate.weightedGram(approximator.Basis.eval(reshape(quadrature.Nodes,size(quadrature.Nodes,1),[])),quadrature.Weights);approximator.Design=approximator.Mass;
element=mdemat.common.spm.SpectralSpace(basis,geometry,struct('Kind','explicit-angular'), ...
    quadrature,mass=approximator.Mass,design=approximator.Design,representation=approximator.RepresentationType,reduction='symmetry');
macro=element;
end

function config=modelConfig()
config=struct('nDims',1,'nu',2,'nv',4,'E',.5,'vDimReduction','symmetry', ...
    'xBasisOrder',2,'xBasisType','modal','xBasisPattern','P','ic',1,'bc',[], ...
    'source',[],'scattering',[],'tOdeIntName','fe','tFinal',.01,'dt',.01, ...
    'cfl',[],'verbose',0);
end
