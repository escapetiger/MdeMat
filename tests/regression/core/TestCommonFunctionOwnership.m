classdef TestCommonFunctionOwnership < matlab.unittest.TestCase
    % Function-only owner codecs and unchanged historical numeric records.
    methods (Test)
        function everyMovedConcreteFamilyHasAStandaloneNumericCodec(test)
            families={mdemat.data.function.LegendreBasis(3), ...
                mdemat.data.function.ChebyshevBasis(3), ...
                mdemat.data.function.HermiteBasis(3,isNormalized=true), ...
                mdemat.data.function.FourierBasis(2,lower=-2,upper=3), ...
                mdemat.data.function.SphericalHarmonicBasis(2), ...
                mdemat.data.function.MaxwellHermiteBasis(2,3,1.3), ...
                mdemat.data.function.CardinalKernelBasis([-1,0,1]), ...
                mdemat.data.function.RbfKernelBasis([-1,0,1])};
            for index=1:numel(families)
                basis=families{index}; points=.2*ones(basis.NDims,3);
                description=mdemat.data.function.describeRepresentation(basis);
                restored=mdemat.data.function.restoreRepresentation(description);
                test.verifyClass(restored,class(basis));
                test.verifyEqual(restored.eval(points),basis.eval(points));
                oldEntry=mdemat.data.function.restoreRepresentation(description);
                test.verifyEqual(oldEntry.eval(points),basis.eval(points));
                if ismethod(basis,'modeInfo')
                    test.verifyEqual(restored.modeInfo(),basis.modeInfo());
                end
            end
        end

        function nestedFunctionsRestoreWithoutAnUpperLayerDecoder(test)
            basis=mdemat.data.function.Product( ...
                mdemat.data.function.Composition(mdemat.data.function.HermiteBasis(3), ...
                    mdemat.data.function.Linear(2)),mdemat.data.function.Maxwellian(1));
            description=mdemat.data.function.describeRepresentation(basis);
            restored=mdemat.data.function.restoreRepresentation(description);
            test.verifyEqual(restored.eval([-.3,.1,.5]),basis.eval([-.3,.1,.5]));
            test.verifyEqual(restored.diff([-.3,.1,.5],1),basis.diff([-.3,.1,.5],1));
        end

        function dynamicPolynomialFamiliesUseTheDataOwner(test)
            points=[-.7,.2,.9];
            families={'LegendreBasis','ChebyshevBasis','HermiteBasis'};
            quadratic=[(3*points.^2-1)/2;2*points.^2-1;points.^2-1];
            derivative=[3*points;4*points;2*points];
            for index=1:numel(families)
                basis=mdemat.data.function.(families{index})(2);
                test.verifyClass(basis,['mdemat.data.function.',families{index}]);
                test.verifyEqual(basis.eval(points), ...
                    [ones(size(points));points;quadratic(index,:)],AbsTol=8e-16);
                test.verifyEqual(basis.diff(points,1), ...
                    [zeros(size(points));ones(size(points));derivative(index,:)],AbsTol=8e-16);
            end
        end

        function functionChildrenCannotDispatchAnAlgorithm(test)
            basis=mdemat.data.function.Product(mdemat.data.function.Constant(1,2), ...
                mdemat.data.function.Constant(1,3));
            description=mdemat.data.function.describeRepresentation(basis);
            description.data.lhs=struct('schemaVersion',1,'type','space.empty','data',struct());
            calls=0;
            test.verifyError(@()mdemat.data.function.restoreRepresentation(description,@decode), ...
                'mdemat:persistence:InvalidDescriptor');
            test.verifyEqual(calls,0);
            function value=decode(~)
                calls=calls+1; value=[];
            end
        end

        function legacyCardinalAndRecurrenceWireTagsRemainStable(test)
            basis=mdemat.data.function.CardinalKernelBasis([-1,0,2]);
            description=mdemat.data.function.describeRepresentation(basis);
            test.verifyEqual(description.type,'basis.cardinal');
            test.verifyEqual(description.schemaVersion,2);
            legacy=description; legacy.schemaVersion=1;
            legacy.data=rmfield(legacy.data,'logWeights');
            legacy.data.weights=7*legacy.data.weights;
            restored=mdemat.data.function.restoreRepresentation(legacy);
            test.verifyEqual(restored.eval([-.5,.5]),basis.eval([-.5,.5]));
            legendre=mdemat.data.function.LegendreBasis(3);
            descriptor=mdemat.data.function.describeRepresentation(legendre);
            test.verifyEqual(descriptor.type,'basis.recurrence');
            test.verifyEqual(descriptor.data.kind,'LegendreBasis');
            info=legendre.modeInfo();
            test.verifyEqual(info.Family,'LegendreBasis');
        end

        function zeroCoordinateRowsAreRejectedBeforeInvalidatingSamples(test)
            rule=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            rule.setData([0,1],[.5,.5]); rule.Values=[2,3];
            test.verifyError(@()setNodes(rule,zeros(0,1)),'mdemat:quadrature:NodeShape');
            test.verifyEqual(rule.Nodes,[0,1]);test.verifyEqual(rule.Values,[2,3]);
        end

        function compiledResourceSuffixCannotDisagreeWithItsComponentCount(test)
            basis=mdemat.data.function.CompiledInterpolationBasis(3,'unit_gauss_legendre_lagrange');
            description=mdemat.data.function.describeRepresentation(basis);
            description.data.resource='unit_gauss_legendre_lagrange_2';
            test.verifyError(@()mdemat.data.function.restoreRepresentation(description), ...
                'mdemat:persistence:ResourceChanged');
        end

        function oldSourceNamespacesDoNotRemainAsPermanentProxies(test)
            root=mdemat.utils.environment.toolboxRoot();
            names={'OrthogonalPolynomialBasis','LegendreBasis','ChebyshevBasis', ...
                'HermiteBasis','MaxwellHermiteBasis','FourierBasis','SphericalHarmonicBasis'};
            for index=1:numel(names)
                test.verifyFalse(isfile(fullfile(root,'+mdemat','+common','+spm',[names{index},'.m'])));
            end
            test.verifyFalse(isfile(fullfile(root,'+mdemat','+common','+spm','CompiledOrthogonalBasis.m')));
            test.verifyTrue(isfile(fullfile(root,'+mdemat','+data','+function','CompiledOrthogonalBasis.m')));
            test.verifyFalse(isfile(fullfile(root,'+mdemat','+common','+interpolate','CompiledInterpolationBasis.m')));
            test.verifyTrue(isfile(fullfile(root,'+mdemat','+data','+function','CompiledInterpolationBasis.m')));
        end
    end
end

function setNodes(rule,nodes)
rule.Nodes=nodes;
end
