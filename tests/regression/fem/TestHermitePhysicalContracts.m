classdef TestHermitePhysicalContracts < matlab.unittest.TestCase
    % Physical Maxwellian modes, probability mass and reciprocal measure
    % have distinct units. Verify contractions against analytic moments.
    methods (Test)
        function highOrdersRetainPhysicalProjectionAndMoments(test)
            temperature = 1.7;
            for order = [192,256,512,640,1024]
                element = mdemat.common.spm.hermiteSpace(1,order,temperature=temperature);
                quadrature = element.Projection;
                test.verifyTrue(all(isfinite(quadrature.Values),'all'));
                test.verifyTrue(all(isfinite(quadrature.LogWeights)));
                test.verifyEqual(quadrature.gram(),eye(order),AbsTol=3e-11);
                ratio = @(v) 1+0.2*v+0.1*(v.^2-temperature);
                expected = zeros(order,1);
                expected(1:3) = [1;0.2*sqrt(temperature);0.1*sqrt(2)*temperature];
                test.verifyEqual(quadrature.projectRatio(ratio),expected,AbsTol=3e-11);
                coefficients = zeros(order,2);
                coefficients(1:3,:) = [1,1i;0.3,-0.2i;0.1,0.4i];
                actual = quadrature.physicalMoments(coefficients,[0;1;2]);
                oracle = [coefficients(1,:);sqrt(temperature)*coefficients(2,:); ...
                    temperature*(coefficients(1,:)+sqrt(2)*coefficients(3,:))];
                test.verifyEqual(actual,oracle,AbsTol=4e-11);
                test.verifyEqual(quadrature.innerProduct(coefficients,coefficients), ...
                    coefficients'*coefficients,AbsTol=2e-15);
                if order >= 512
                    test.verifyError(@() numericWeights(quadrature),'mdemat:fem:UnrepresentableHermiteWeights');
                end
            end
        end

        function lowOrderNumericMeasureAndFusedMeasureAgree(test)
            element = mdemat.common.spm.hermiteSpace(1,5,temperature=0.7);
            volume = element.Projection;
            test.verifyEqual((conj(volume.Values).*volume.Weights)*volume.Values.', ...
                volume.gram(),AbsTol=2e-13);
            points = [-0.8,0,0.3];
            temperature = 0.7;
            density = exp(-points.^2/(2*temperature))/sqrt(2*pi*temperature);
            modes = [ones(1,3);points/sqrt(temperature); ...
                (points.^2/temperature-1)/sqrt(2)];
            physical = element.Basis.eval(points);
            test.verifyEqual(physical(1:3,:),density.*modes,AbsTol=3e-15);
            derivative = element.Basis.diff(points,1);
            test.verifyEqual(derivative(1,:),-points/temperature.*density,AbsTol=3e-15);
        end

        function tensorMomentsUsePhysicalVelocityAndModeOrder(test)
            temperature = 2;
            element = mdemat.common.spm.hermiteSpace(2,4,temperature=temperature);
            modes = element.Projection.ModeIndices;
            coefficients = zeros(element.NDofs,1);
            coefficients(all(modes==[1,1],2)) = 1;
            coefficients(all(modes==[2,1],2)) = 0.4;
            coefficients(all(modes==[1,2],2)) = 0.3;
            test.verifyEqual(element.Projection.physicalMoments(coefficients,[0,0;1,0;0,1;2,0;0,2;1,1]), ...
                [1;0.4*sqrt(temperature);0.3*sqrt(temperature);temperature;temperature;0],AbsTol=3e-13);
        end

        function physicalDerivativesFuseTemperatureBeforeMaterialization(test)
            % Exact integer He_(n+k)(63), exact n!, then 120-digit Decimal
            % exp/sqrt produce an independent oracle for d^k(M_T*h_n)/dv^k.
            % The standalone T^(-k/2) coefficient overflows for k=3,
            % although both of these final physical derivatives are finite.
            temperature = 1e-300;
            basis = mdemat.data.function.MaxwellHermiteBasis(1,1022,temperature);
            velocity = 63*sqrt(temperature);
            third = basis.diff([-velocity,velocity],3);
            test.verifyTrue(all(isfinite(third),'all'));
            expected = [5.577917291623008688795084736697847e172; ...
                5.728447001209177039569177040371989e172];
            test.verifyEqual(third(end-1:end,2),expected,RelTol=3e-11);
            test.verifyEqual(third(end-1:end,1),[-expected(1);expected(2)],RelTol=3e-11);
            second = basis.diff(velocity,2);
            test.verifyEqual(second(end),-1.745658145693073514903540261232775e21,RelTol=3e-11);

            temperature = 0.7;
            basis = mdemat.data.function.MaxwellHermiteBasis(1,2,temperature);
            velocity = [-0.8,0,0.3]; z = velocity/sqrt(temperature);
            density = exp(-z.^2/2)/sqrt(2*pi*temperature);
            expected = -temperature^(-3/2)*density.* ...
                [z.^3-3*z;z.^4-6*z.^2+3];
            test.verifyEqual(basis.diff(velocity,3),expected,AbsTol=3e-14);
        end

        function highOrderDataOnlyRoundTripKeepsFusedOperations(test)
            original = mdemat.common.spm.hermiteSpace(1,512,temperature=1.3);
            descriptor = mdemat.common.spm.describeSpace(original);
            restored = mdemat.common.spm.restoreSpace(descriptor);
            test.verifyEqual(mdemat.common.spm.describeSpace(restored),descriptor);
            test.verifyEqual(restored.Projection.projectRatio(@(v) ones(1,size(v,2))), ...
                [1;zeros(511,1)],AbsTol=3e-11);
            test.verifyEqual(restored.Basis.eval([-1,0,1]), ...
                original.Basis.eval([-1,0,1]),AbsTol=0);
        end

        function momentOrdersAreNotLimitedByTheStoredQuadrature(test)
            temperature = 1.3;
            element = mdemat.common.spm.hermiteSpace(1,1,temperature=temperature);
            test.verifyEqual(element.Projection.physicalMoments(1,[0;2;4;6]), ...
                [1;temperature;3*temperature^2;15*temperature^3],AbsTol=5e-13);
            element = mdemat.common.spm.hermiteSpace(1,2,temperature=temperature);
            test.verifyEqual(element.Projection.physicalMoments([0;1i],[1;3;5]), ...
                1i*[sqrt(temperature);3*temperature^(3/2);15*temperature^(5/2)],AbsTol=5e-13);
            % The standalone 400th normal moment overflows, but its product
            % with these finite coefficients remains representable.
            values = element.Projection.physicalMoments([1e-300,2e-300;0,0],400);
            test.verifyTrue(all(isfinite(values)) && all(values>0));
            test.verifyEqual(values(2),2*values(1),RelTol=3e-13);
        end

        function oldProductAndNumericQuadratureRecordsRemainReadable(test)
            original = mdemat.common.spm.hermiteSpace(1,4,temperature=0.8);
            descriptor = struct('schemaVersion',1,'type','space.spectral','data', ...
                struct('element',struct('schemaVersion',1,'type','element.l2-orthotope','data', ...
                struct('geometry',mdemat.custom.execution.State.describeRepresentation(original.Domain), ...
                'approximator',legacyCoefficients(original), ...
                'volume',mdemat.common.spm.describeSpace(original.Projection)))));
            basis = original.Basis;
            product = mdemat.data.function.Product(basis.Lhs,basis.Rhs);
            descriptor.data.element.data.approximator.data.basis = mdemat.custom.execution.State.describeRepresentation(product);
            descriptor.data.element.data.volume = struct('schemaVersion',1,'type','quadrature.integrator', ...
                'data',struct('rule',mdemat.custom.execution.State.describeRepresentation(original.Projection.Rule), ...
                'nodes',original.Projection.Nodes,'weights',original.Projection.Weights));
            restored = mdemat.common.spm.restoreSpace(descriptor);
            test.verifyEqual(restored.Projection.Nodes,original.Projection.Nodes);
            test.verifyEqual(restored.Projection.Weights,original.Projection.Weights);
            test.verifyEqual(restored.Projection.Values,original.Projection.Values,AbsTol=2e-15);
        end
    end
end

function weights = numericWeights(quadrature)
weights = quadrature.Weights;
end

function description=legacyCoefficients(owner)
% Construct a schema-1 value record without instantiating stored class names.
data=struct('basis',mdemat.data.function.describeRepresentation(owner.Basis), ...
    'mass',owner.Mass,'design',owner.Design);
description=struct('schemaVersion',1,'type',['approximation.',owner.RepresentationType],'data',data);
end
