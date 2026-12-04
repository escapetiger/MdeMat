classdef TestFemRepresentationContracts < matlab.unittest.TestCase
    methods (Test)
        function structuralBindingsStayFixedAndWorkspaceBindingsValidateEarly(test)
            element = mdemat.common.fem.orthotopeExpansion(1, 1);
            space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2),element);
            test.verifyTrue(rejectedAssignment(@() replaceGeometry(element)));
            test.verifyTrue(rejectedAssignment(@() replaceElement(space,element)));
            test.verifyEqual(space.Element,element);
            state = mdemat.custom.execution.SpatialState(space);
            test.verifyError(@() replaceSpatial(state,element),'mdemat:fem:InvalidXDisc');
            test.verifyEqual(state.XDisc,space);
        end

        function weightedOperatorRequiresItsActualMathematicalInputs(test)
            space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            penalty = {'boundary','right';'left',''};
            assembly = mdemat.custom.dg.WeightedAdjointAssembly(space,'dirichlet',penalty);
            test.verifyError(@() assembly.assembleWeightedPair(1,@(x) exp(x)), ...
                'mdemat:fem:MissingWeightDerivative');
            test.verifyError(@() assembly.assembleWeightedPair(1,0), 'mdemat:fem:InvalidWeight');
            positive = assembly.assembleWeightedPair(1,2);
            negative = assembly.assembleWeightedPair(1,-2);
            for row = 1:2
                for column = 1:2
                    test.verifyEqual(negative{row,column}{1},positive{row,column}{1},AbsTol=2e-14);
                end
            end
            space2 = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1,0,1],[1,1]), ...
                mdemat.common.fem.orthotopeExpansion(2, 1));
            test.verifyError(@() mdemat.custom.dg.WeightedAdjointAssembly(space2,'dirichlet',penalty), ...
                'mdemat:fem:WeightedOperatorDimension');
        end

        function zeroSphereHasTwoIndependentModesAndOldNumericRecordsStillLoad(test)
            element = mdemat.common.spm.angularSpace(1,2);
            test.verifyEqual(rank(element.Mass),2);
            test.verifyError(@() mdemat.common.spm.angularSpace(1,3), ...
                'mdemat:fem:ZeroSphereModeCount');
            % A saved redundant numeric representation is still readable;
            % its nonunique projection fails explicitly when requested.
            basis = mdemat.data.function.Product(mdemat.data.function.LegendreBasis(2,isNormalized=true), ...
                mdemat.data.function.Constant(1,1/sqrt(2)));
            approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
            approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(element.Projection.Nodes,size(element.Projection.Nodes,1),[])),element.Projection.Weights);
            approximation.Design=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(element.Projection.Nodes,size(element.Projection.Nodes,1),[])),element.Projection.Weights);
            old = struct('schemaVersion',1,'type','space.spectral','data',struct('element', ...
                struct('schemaVersion',1,'type','element.l2-sphere','data', ...
                struct('geometry',mdemat.custom.execution.State.describeRepresentation(element.Domain), ...
                'approximator',legacyCoefficients(approximation), ...
                'volume',mdemat.custom.execution.State.describeRepresentation(element.Projection),'reduction','topology'))));
            restored = mdemat.common.spm.restoreSpace(old);
            test.verifyEqual(restored.Projection.Values,approximation.Basis.eval(element.Projection.Nodes));
            test.verifyError(@() restored.solveMoments(ones(3,1)), ...
                'mdemat:linalg:RankDeficient');
        end

        function plansRejectUnboundedProductsBeforeAllocating(test)
            space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            test.verifyError(@() mdemat.common.fem.samplingPlan(space,1e8),'mdemat:fem:SamplingBudget');
            test.verifyError(@() mdemat.common.fem.interiorSamplingPlan(space,1e8),'mdemat:fem:SamplingBudget');
            description = mdemat.custom.execution.State.describeRepresentation(space);
            description.data.element.data.mass = eye(3);
            test.verifyError(@() mdemat.custom.execution.State.restoreRepresentation(description), ...
                'mdemat:persistence:InvalidDescriptor');
        end

        function logarithmicCardinalDescriptorsRetainUnderflowedWeights(test)
            basis = mdemat.data.function.CardinalKernelBasis([-1,0,1e-200,2e-200,3e-200,1]);
            test.verifyTrue(any(basis.Weights==0));
            descriptor = mdemat.custom.execution.State.describeRepresentation(basis);
            test.verifyEqual(descriptor.schemaVersion,2);
            restored = mdemat.custom.execution.State.restoreRepresentation(descriptor);
            test.verifyEqual(restored.LogWeights,basis.LogWeights);
            test.verifyEqual(restored.eval(basis.Nodes),eye(6));
            invalid=descriptor;invalid.data.logWeights(1)=invalid.data.logWeights(1)+1;
            test.verifyError(@() mdemat.custom.execution.State.restoreRepresentation(invalid), ...
                'mdemat:persistence:InvalidDescriptor');
            old = mdemat.custom.execution.State.describeRepresentation(mdemat.data.function.CardinalKernelBasis([-1,0,1]));
            old.schemaVersion=1;old.data=rmfield(old.data,'logWeights');
            old.data.weights=37*old.data.weights;
            test.verifyEqual(mdemat.custom.execution.State.restoreRepresentation(old).eval([-1,0,1]),eye(3));
        end
    end
end

function failed = rejectedAssignment(operation)
failed = false;
try, operation(); catch, failed=true; end
end
function replaceGeometry(element)
element.Geometry=mdemat.data.geometry.Orthotope([-0.5,0.5]);
end
function replaceElement(space,element)
space.Element=element;
end
function replaceSpatial(state,value)
state.XDisc=value;
end

function description=legacyCoefficients(owner)
data=struct('basis',mdemat.data.function.describeRepresentation(owner.Basis),'mass',owner.Mass,'design',owner.Design);
description=struct('schemaVersion',1,'type',['approximation.',owner.RepresentationType],'data',data);
end
