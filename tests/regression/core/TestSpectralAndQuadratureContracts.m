classdef TestSpectralAndQuadratureContracts < matlab.unittest.TestCase
    methods (Test)
        function extremeFourierIntervalKeepsFiniteValuesAndPhysicalDerivatives(test)
            basis=mdemat.data.function.FourierBasis(1,lower=-realmax,upper=realmax);
            test.verifyEqual(basis.eval(0),[1;-1;0],AbsTol=4e-16);
            derivative=basis.diff(0,1);
            test.verifyEqual(derivative,[0;0;-pi/realmax], ...
                RelTol=3e-13,AbsTol=4*eps(0));
            normalized=mdemat.data.function.FourierBasis(1, ...
                lower=-realmax,upper=realmax,isNormalized=true);
            expected=[1/sqrt(realmax)/sqrt(2);-1/sqrt(realmax);0];
            test.verifyEqual(normalized.eval(0),expected,RelTol=8e-14,AbsTol=realmin);
            [D,~]=mdemat.common.spm.derivativeMatrix(basis,1);
            test.verifyEqual(full(D(2:3,2:3)),[0,pi/realmax;-pi/realmax,0], ...
                RelTol=5e-15,AbsTol=eps(0));
        end

        function collocationIsIndependentOfModeUnits(test)
            nodes=[1,1;-1,1];
            for scale=[1e-200,1e-20,1,1e200]
                basis=mdemat.data.function.Linear(diag([1,scale]));
                D=mdemat.common.spm.collocationDerivative(basis,nodes,[1,0]);
                test.verifyEqual(D,ones(2)/2,AbsTol=2e-15);
            end
        end

        function fourierHalfTurnsPreserveComplexAnalyticValues(test)
            basis=mdemat.data.function.FourierBasis(2,lower=-2,upper=3);
            points=[.13+.2i,.5-.1i,1.2+.3i];
            theta=2*pi*(points+2)/5;
            expected=[ones(size(points));cos(theta);sin(theta);cos(2*theta);sin(2*theta)];
            test.verifyEqual(basis.eval(points),expected,AbsTol=3e-14);
            for order=1:4
                expected=zeros(5,numel(points));
                for frequency=1:2
                    amplitude=(2*pi*frequency/5)^order;
                    phase=frequency*theta+order*pi/2;
                    expected(2*frequency,:)=amplitude*cos(phase);
                    expected(2*frequency+1,:)=amplitude*sin(phase);
                end
                test.verifyEqual(basis.diff(points,order),expected,RelTol=3e-14,AbsTol=3e-14);
            end
        end

        function malformedDerivativeTablesFailBeforeMutation(test)
            integral=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            integral.setData([0,1],[.5,.5]);
            integral.Values=[1,2]; integral.Partials={ones(1,2)};
            original=integral.Partials;
            test.verifyError(@() assignPartials(integral,{zeros(1,2,1,2)}), ...
                'mdemat:quadrature:PartialShape');
            test.verifyError(@() assignPartials(integral,{ones(2,2)}), ...
                'mdemat:quadrature:PartialShape');
            test.verifyError(@() assignValues(integral,ones(2,2)), ...
                'mdemat:quadrature:PartialShape');
            test.verifyEqual(integral.Partials,original);
            test.verifyEqual(integral.Values,[1,2]);
            test.verifyError(@() assignWeights(integral,[1,2,3]), ...
                'mdemat:quadrature:WeightShape');
            test.verifyEqual(integral.Weights,[.5,.5]);
            integral.Nodes=[0,.5,1];
            test.verifyEmpty(integral.Weights); test.verifyEmpty(integral.Values);
            test.verifyEmpty(integral.Partials);
            integral.Weights=[.25,.5,.25];
            test.verifyEqual(integral.integrate(@(~) 2),2);
        end

        function samplingChartMayDifferFromRuleCoordinates(test)
            integral=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            integral.setData([0,1],[.5,.5]);
            basis=mdemat.data.function.Linear([1,2]);
            coordinates=[0,1;1,2];
            integral.setValues(basis,nodes=coordinates);
            integral.setPartials(basis,1,nodes=coordinates);
            test.verifyEqual(integral.Values,[2,5]);
            test.verifyEqual(sort(reshape(integral.Partials{1}(1,1,:),1,[])),[1,2]);
        end

        function nonextrapolatedIntegralOnlyEvaluatesFinestLevel(test)
            levels=mdemat.common.integrate.MultiLevelIntegrator( ...
                mdemat.common.integrate.GaussLegendreRule(1),nLevels=3);
            levels.setPoints(mdemat.data.geometry.Orthotope([0,1]),3);
            calls=0;
            test.verifyEqual(levels.integrate(@counted),1/3,AbsTol=3e-15);
            test.verifyEqual(calls,1);
            calls=0;
            test.verifyEqual(levels.integrate(@counted,useExtrapolation=true),1/3,AbsTol=3e-15);
            test.verifyEqual(calls,3);
            function values=counted(nodes)
                calls=calls+1; values=nodes.^2;
            end
        end

        function multilevelReplacementPreservesOldChildIsolation(test)
            levels=mdemat.common.integrate.MultiLevelIntegrator(mdemat.common.integrate.GaussLegendreRule(1));
            levels.setPoints(mdemat.data.geometry.Orthotope([0,1]),2);
            levels.setValues(@(x) ones(size(x)));
            previous=levels.Integrators;
            levels.setValues(@(x) 2*ones(size(x)));
            test.verifyEqual(previous(1).Values,[1,1]);
            test.verifyFalse(previous(1)==levels.Integrators(1));
            accepted=levels.Integrators;
            test.verifyError(@() levels.setValues(@failFineLevel),'mdemat:test:FineLevel');
            test.verifyTrue(accepted(1)==levels.Integrators(1));
            test.verifyEqual(levels.integrate(),2,AbsTol=3e-15);
            test.verifyError(@() assignLevels(levels,[]),'mdemat:quadrature:InvalidLevels');
            test.verifyError(@() assignLevels(levels,[accepted(1),accepted(1)]), ...
                'mdemat:quadrature:AliasedLevels');
            incompatible=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLobattoRule(1));
            test.verifyError(@() assignLevels(levels,[accepted(1),incompatible]), ...
                'mdemat:quadrature:IncompatibleLevels');
            test.verifyTrue(accepted(1)==levels.Integrators(1));
        end

        function newtonCotesRetainsSignedWeightsAndBoundedConstruction(test)
            rule=mdemat.common.integrate.ClosedNewtonCotesRule(1);
            geometry=mdemat.data.geometry.Orthotope([0,1]);
            [nodes,weights]=rule.generate(geometry,9);
            rational=[989,5888,-928,10496,-4540,10496,-928,5888,989]/28350;
            test.verifyEqual(weights,rational,AbsTol=2e-14);
            test.verifyTrue(any(weights<0));
            for degree=0:9
                test.verifyEqual(sum(weights.*nodes.^degree),1/(degree+1),AbsTol=2e-14);
            end
            test.verifyError(@() rule.generate(geometry,1000),'mdemat:quadrature:NewtonCotesOrder');
        end

        function streamedLobattoRulesKeepTheirPolynomialExactness(test)
            rule=mdemat.common.integrate.GaussLobattoRule(1);
            for count=[2,3,8,17]
                [nodes,weights]=rule.generate(mdemat.data.geometry.Orthotope([0,1]),count);
                test.verifyEqual(nodes([1,end]),[0,1]);
                test.verifyTrue(all(weights>0));
                for degree=0:2*count-3
                    test.verifyEqual(sum(weights.*nodes.^degree),1/(degree+1),AbsTol=2e-14);
                end
            end
        end

        function ordinarySpectralConstructionSamplesBasisOnce(test)
            basis=CountingPolynomialBasis();
            integral=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            integral.setPoints(mdemat.data.geometry.Orthotope([0,1]),3);
            space=mdemat.common.spm.SpectralSpace(basis,[0,1],'Lebesgue',integral);
            test.verifyEqual(basis.Evaluations,1);
            test.verifyEqual(space.Mass,[1,.5;.5,1/3],AbsTol=3e-15);
        end

        function sharedGramFactorsInvalidateIndependently(test)
            approximation=mdemat.common.spm.SpectralSpace(mdemat.data.function.LegendreBasis(1),[],[],[],representation='modal');
            approximation.Mass=[2,1;1,3]; approximation.Design=approximation.Mass;
            right=[1+1i;2];
            test.verifyEqual(approximation.solveFunctionals(right),approximation.Mass\right,AbsTol=3e-15);
            test.verifyEqual(approximation.solveMoments(right),approximation.Mass\right,AbsTol=3e-15);
            approximation.Mass=diag([3,4]);
            test.verifyEqual(approximation.solveMoments(right),approximation.Mass\right,AbsTol=3e-15);
            test.verifyEqual(approximation.solveFunctionals(right),[2,1;1,3]\right,AbsTol=3e-15);
            approximation.Design=diag([5,6]);
            test.verifyEqual(approximation.solveFunctionals(right),approximation.Design\right,AbsTol=3e-15);
        end

        function structuralSpectralDerivativesStaySparse(test)
            basis=mdemat.data.function.FourierBasis(4096);
            D=mdemat.common.spm.derivativeMatrix(basis,1);
            test.verifyTrue(issparse(D)); test.verifyEqual(nnz(D),8192);
            test.verifyEqual(full(D(end-1:end,end-1:end)),[0,4096;-4096,0],AbsTol=2e-12);
            basis=mdemat.data.function.HermiteBasis(8192,isNormalized=true);
            D=mdemat.common.spm.derivativeMatrix(basis,2);
            test.verifyTrue(issparse(D)); test.verifyEqual(nnz(D),8191);
            test.verifyEqual(full(D(end-2,end)),sqrt(8192)*sqrt(8191),RelTol=5e-15);
        end

        function zeroDerivativeKeepsExactSpaceAndCoefficientAxes(test)
            space=mdemat.common.spm.hermiteSpace(2,3,temperature=.7);
            coefficients=reshape(1:18,9,2)+1i;
            [actual,target]=mdemat.common.spm.differentiateCoefficients(space,coefficients,[0,0]);
            test.verifyEqual(actual,coefficients);
            test.verifyTrue(target==space);
        end
    end
end

function assignPartials(object,values), object.Partials=values; end
function assignValues(object,values), object.Values=values; end
function assignWeights(object,values), object.Weights=values; end
function assignLevels(object,values), object.Integrators=values; end
function values=failFineLevel(nodes)
if size(nodes,2)>2, error('mdemat:test:FineLevel','Controlled fine-level failure.'); end
values=zeros(size(nodes));
end
