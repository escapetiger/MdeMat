classdef TestRepresentationMethodStages < matlab.unittest.TestCase
    methods (Test)
        function projectionOwnsSamplesAndViewsCannotChangeItsFunctional(test)
            [space,external]=constantSpace();
            test.verifyEmpty(external.Values); % Constructor does not sample into caller memory.
            external.Weights=2*external.Weights;
            test.verifyEqual(space.projectSamples(ones(2,1)),1,AbsTol=2e-15);
            view=space.Projection;view.Weights=3*view.Weights;view.Nodes=view.Nodes+7;
            test.verifyEqual(space.Projection.Nodes,external.Nodes);
            test.verifyEqual(space.Mass,1,AbsTol=2e-15);
            test.verifyEqual(space.projectSamples(ones(2,1)),1,AbsTol=2e-15);
            space.setProjection(external);
            test.verifyEqual(space.Mass,2,AbsTol=3e-15);
            test.verifyEqual(space.projectSamples(ones(2,1)),1,AbsTol=3e-15);
            policy=space.coefficientPolicy();test.verifyTrue(policy.AutoMass);test.verifyTrue(policy.AutoDesign);
        end
        function projectionUpdatesPreserveExplicitOperatorsAndFailureIsAtomic(test)
            [space,external]=constantSpace();space.Mass=4;space.Design=5;
            external.Weights=2*external.Weights;space.setProjection(external);
            test.verifyEqual(space.Mass,4);test.verifyEqual(space.Design,5);
            test.verifyEqual(space.projectSamples(ones(2,1)),.5,AbsTol=3e-15);
            before=space.Projection;invalid=mdemat.common.integrate.Integrator(external.Rule);
            test.verifyError(@()space.setProjection(invalid),'mdemat:common:quadrature:Integrator:InvalidState');
            test.verifyEqual(space.Projection.Nodes,before.Nodes);test.verifyEqual(space.Mass,4);
        end
        function projectionPolicyRoundTripRetainsAutomaticDependencies(test)
            [space,external]=constantSpace();description=mdemat.common.spm.describeSpace(space);
            restored=mdemat.common.spm.restoreSpace(description);
            test.verifyEqual(mdemat.common.spm.describeSpace(restored),description);
            external.Weights=3*external.Weights;restored.setProjection(external);
            test.verifyEqual(restored.Mass,3,AbsTol=4e-15);
            test.verifyEqual(restored.projectSamples(ones(2,1)),1,AbsTol=3e-15);
            legacy=description;legacy.schemaVersion=2;legacy.data=rmfield(legacy.data,{'autoMass','autoDesign'});
            old=mdemat.common.spm.restoreSpace(legacy);test.verifyEqual(old.projectSamples(ones(2,1)),1,AbsTol=3e-15);
        end
        function coefficientStagesAreActuallyCalledAndFactorsRemainOwned(test)
            [~,q]=constantSpace();basis=mdemat.data.function.Constant(1,1);
            space=RepresentationSpectralSpace(basis,[],[],q);
            test.verifyEqual(space.solveMoments(2),2,AbsTol=3e-15);
            test.verifyEqual(space.solveFunctionals(3),3,AbsTol=3e-15);
            test.verifyEqual(space.FactorCalls,1);test.verifyEqual(space.SolveCalls,2);
            space.Mass=2;test.verifyEqual(space.solveMoments(4),2,AbsTol=3e-15);
            test.verifyEqual(space.FactorCalls,2);
        end
        function mcAxisStageAndPrivateConfigurationAreRespected(test)
            first=RepresentationMcRule(.25);second=RepresentationMcRule(.75);
            domain=mdemat.data.geometry.Orthotope([0,1,0,1]);
            [nodes,w]=first.generate(domain,[2,3]);
            test.verifyEqual(first.Calls,2);test.verifyEqual(nodes,.25*ones(2,6));
            test.verifyEqual(sum(w),1,AbsTol=3e-15);
            levels=mdemat.common.integrate.MultiLevelIntegrator(first);
            a=mdemat.common.integrate.Integrator(first);b=mdemat.common.integrate.Integrator(second);
            test.verifyError(@()assignLevels(levels,[a,b]),'mdemat:quadrature:IncompatibleLevels');
        end
        function seededAndUnseededRandomStreamsKeepTheirDistinctContracts(test)
            before=rng;guard=onCleanup(@()rng(before));
            domain=mdemat.data.geometry.Orthotope([0,1]);
            seeded=mdemat.common.integrate.MonteCarloOrthotopeRule(1,seed=17);
            [one,~]=seeded.generate(domain,5);test.verifyEqual(rng,before);
            test.verifyEqual(seeded.generate(domain,5),one);
            random=mdemat.common.integrate.MonteCarloOrthotopeRule(1);
            a=random.generate(domain,5);b=random.generate(domain,5);
            test.verifyNotEqual(a,b);test.verifyNotEqual(rng,before);
        end
        function sphereFactorCustomizationPreservesPhysicalMeasure(test)
            rule=RepresentationSphereRule();domain=mdemat.data.geometry.Sphere([2,-1],3);
            [x,w]=rule.generate(domain,8);
            test.verifyEqual(rule.Calls,1);test.verifyEqual(sum(w),6*pi,AbsTol=3e-14);
            centered=x-[2;-1];test.verifyEqual(centered*w(:),[0;0],AbsTol=4e-14);
            test.verifyEqual(centered.^2*w(:),27*pi*ones(2,1),AbsTol=3e-13);
        end
        function ruleWorkspaceBudgetFollowsTheActualLinearLobattoAlgorithm(test)
            rule=mdemat.common.integrate.GaussLobattoRule(1);
            [x,w]=rule.generate(mdemat.data.geometry.Orthotope([0,1]),3000,maxBytes=2*1024^2);
            test.verifyEqual(x([1,end]),[0,1]);test.verifyEqual(sum(w),1,AbsTol=3e-14);
            test.verifyEqual(sum(w.*x.^4),.2,AbsTol=3e-14);
            dense=mdemat.common.integrate.GaussLegendreRule(1);
            test.verifyError(@()dense.generate(mdemat.data.geometry.Orthotope([0,1]),100,maxBytes=100000), ...
                'mdemat:quadrature:WorkspaceBudget');
        end
        function childAndWholeMethodCopiesKeepActualOverrides(test)
            rule=mdemat.common.integrate.GaussLegendreRule(1);
            raw=mdemat.common.integrate.MultiLevelIntegrator(rule,nLevels=3);
            rawCopy=raw.copy();test.verifyEqual(rawCopy.NLevels,3);test.verifyFalse(rawCopy==raw);
            a=RepresentationCopyIntegrator(rule,17);b=RepresentationCopyIntegrator(rule,17);
            levels=mdemat.common.integrate.MultiLevelIntegrator(rule);levels.Integrators=[a,b];
            levels.setPoints(mdemat.data.geometry.Orthotope([0,1]),2);levels.setValues(@(x)x.^2);
            levels.addWeightFunction(@(x)ones(size(x)));
            test.verifyClass(levels.Integrators(1),'RepresentationCopyIntegrator');
            test.verifyEqual(levels.Integrators(1).Marker,17);
            test.verifyEqual(levels.integrate(),1/3,AbsTol=3e-15);
            test.verifyEqual(levels.Integrators(2).Calls,1);
            method=RepresentationRichardson(rule,nLevels=3);method.setPoints(mdemat.data.geometry.Orthotope([0,1]),1);
            copied=method.copy();test.verifyClass(copied,'RepresentationRichardson');
            test.verifyEqual(copied.integrate(@(x)x.^4),.2,AbsTol=3e-15);test.verifyEqual(copied.Calls,1);
        end
        function richardsonMethodHasItsOwnFormulaAndNumericRecord(test)
            rule=mdemat.common.integrate.GaussLegendreRule(1);
            method=mdemat.common.integrate.RichardsonIntegrator(rule,nLevels=3,errorPowers=[2,4]);
            method.setPoints(mdemat.data.geometry.Orthotope([0,1]),1);
            test.verifyEqual(method.integrate(@(x)x.^4),.2,AbsTol=3e-15);
            record=mdemat.common.integrate.describeRepresentation(method);
            restored=mdemat.common.integrate.restoreRepresentation(record);
            test.verifyClass(restored,'mdemat.common.integrate.RichardsonIntegrator');
            test.verifyEqual(restored.integrate(@(x)x.^4),.2,AbsTol=3e-15);
            raw=mdemat.common.integrate.MultiLevelIntegrator(rule,nLevels=3);
            raw.setPoints(mdemat.data.geometry.Orthotope([0,1]),1);
            test.verifyEqual(raw.integrate(@(x)x.^4,useExtrapolation=true),.2,AbsTol=3e-15);
        end
        function barycentricRowsDriveEveryPathAndFailurePreservesOldMap(test)
            p=RepresentationBarycentric([-1;0;1]);q=[-.75;.125;.8];
            samples=cat(3,[1+1i;0;1+1i],[2;0;2]);
            direct=p.evaluate(samples,q);calls=p.Calls;test.verifyGreaterThan(calls,0);
            p.prepare(q);test.verifyGreaterThan(p.Calls,calls);
            test.verifyEqual(p.evaluate(samples),direct,AbsTol=3e-15);
            test.verifyEqual(p.evaluate(samples,[-1;0;1]),samples);
            p.Fail=true;test.verifyError(@()p.prepare(.2),'mdemat:test:InterpolationStage');
            test.verifyEqual(p.evaluate(samples),direct,AbsTol=3e-15);
        end
        function highDimensionalSphereUsesBothActualAngularStages(test)
            rule=RepresentationSphereRule(4);[x,w]=rule.generate(mdemat.data.geometry.Sphere(zeros(1,4),1),[3,4,8]);
            test.verifyEqual(rule.ZenithCalls,2);test.verifyEqual(rule.Calls,1);
            test.verifyEqual(sum(w),2*pi^2,AbsTol=2e-13);
            test.verifyEqual((x.^2)*w(:),.5*pi^2*ones(4,1),AbsTol=3e-13);
        end
        function validatedWorkspaceCopiesKeepIndependentNativeArrays(test)
            q=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            q.setData([0,.5,1],[.25,.5,.25]);q.Values=complex(reshape(1:6,2,3));
            q.Partials={complex(reshape(1:12,2,3,2))};
            clone=q.copy();test.verifyEqual(clone.Values,q.Values);test.verifyEqual(clone.Partials,q.Partials);
            clone.Values(1,1)=9;clone.Partials{1}(1,1,1)=17;clone.Weights(2)=.25;
            test.verifyEqual(q.Values(1,1),1);test.verifyEqual(q.Partials{1}(1,1,1),1);test.verifyEqual(q.Weights(2),.5);
            before=clone.Values;
            test.verifyError(@()assignNonfiniteSample(clone),'mdemat:common:quadrature:Integrator:InvalidValueShape');
            test.verifyEqual(clone.Values,before);
            clone.Nodes=clone.Nodes+1;test.verifyEmpty(clone.Values);test.verifyEmpty(clone.Partials);
            test.verifyEqual(q.Nodes,[0,.5,1]);
        end
        function richardsonSmallPositivePowerUsesAccurateEliminationFactor(test)
            power=1e-15;rule=mdemat.common.integrate.GaussLegendreRule(1);
            method=mdemat.common.integrate.RichardsonIntegrator(rule,nLevels=2,errorPowers=power);
            method.setPoints(mdemat.data.geometry.Orthotope([0,1]),1);
            method.Integrators(1).Values=1;
            method.Integrators(2).Values=(1+eps)*ones(1,2);
            expected=(1+eps)+eps/expm1(power*log(2));
            test.verifyEqual(method.integrate(),expected);
        end
        function builtinSpectralOwnerRestoresAnExplicitCustomQuadraturePrototype(test)
            rule=RepresentationMcRule(.25);q=RepresentationCopyIntegrator(rule,17);
            domain=mdemat.data.geometry.Orthotope([0,1,0,1]);q.setPoints(domain,[2,2]);
            original=mdemat.common.spm.SpectralSpace(mdemat.data.function.Constant(2,1),domain,rule.measureInfo(),q);
            record=mdemat.common.spm.describeSpace(original);
            test.verifyError(@()mdemat.common.spm.restoreSpace(record),'mdemat:persistence:PrototypeRequired');
            restored=mdemat.common.spm.restoreSpace(record,prototype=original);
            test.verifyClass(restored.Projection,'RepresentationCopyIntegrator');
            test.verifyClass(restored.Projection.Rule,'RepresentationMcRule');
            test.verifyEqual(restored.projectSamples(ones(4,1)),1,AbsTol=3e-15);
            test.verifyEqual(mdemat.common.spm.describeSpace(restored),record);
        end
        function trustedRuleWorkspaceAndMethodPrototypesPreserveActualTypes(test)
            rule=RepresentationMcRule(.25);record=mdemat.common.integrate.describeRepresentation(rule);
            test.verifyError(@()mdemat.common.integrate.restoreRepresentation(record),'mdemat:persistence:PrototypeRequired');
            test.verifyError(@()mdemat.common.integrate.restoreRepresentation(record,prototype=RepresentationMcRule(.75)), ...
                'mdemat:persistence:PrototypeMismatch');
            restored=mdemat.common.integrate.restoreRepresentation(record,prototype=RepresentationMcRule(.25));
            restored.generate(mdemat.data.geometry.Orthotope([0,1,0,1]),[2,2]);test.verifyEqual(restored.Calls,2);
            workspace=RepresentationCopyIntegrator(rule,17);workspace.setPoints(mdemat.data.geometry.Orthotope([0,1,0,1]),[2,2]);
            record=mdemat.common.integrate.describeRepresentation(workspace);
            clone=mdemat.common.integrate.restoreRepresentation(record,prototype=RepresentationCopyIntegrator(RepresentationMcRule(.25),17));
            test.verifyClass(clone,'RepresentationCopyIntegrator');test.verifyEqual(clone.integrate(@(x)ones(1,size(x,2))),1,AbsTol=3e-15);
            test.verifyEqual(clone.Calls,1);
            gaussian=mdemat.common.integrate.GaussLegendreRule(1);
            method=RepresentationRichardson(gaussian,nLevels=3);method.setPoints(mdemat.data.geometry.Orthotope([0,1]),1);
            record=mdemat.common.integrate.describeRepresentation(method);
            clone=mdemat.common.integrate.restoreRepresentation(record,prototype=RepresentationRichardson(gaussian,nLevels=3));
            test.verifyClass(clone,'RepresentationRichardson');test.verifyEqual(clone.integrate(@(x)x.^4),.2,AbsTol=3e-15);
            test.verifyEqual(clone.Calls,1);
        end
        function trustedSpectralPrototypeRetainsActualCoefficientStages(test)
            [~,q]=constantSpace();basis=mdemat.data.function.Constant(1,1);
            original=RepresentationSpectralSpace(basis,[],[],q);
            record=mdemat.common.spm.describeSpace(original);
            test.verifyError(@()mdemat.common.spm.restoreSpace(record),'mdemat:persistence:PrototypeRequired');
            prototype=RepresentationSpectralSpace(basis,[],[],q);
            restored=mdemat.common.spm.restoreSpace(record,prototype=prototype);
            test.verifyClass(restored,'RepresentationSpectralSpace');
            test.verifyEqual(restored.projectSamples(ones(2,1)),1,AbsTol=3e-15);
            test.verifyEqual(restored.FactorCalls,1);test.verifyEqual(restored.SolveCalls,1);
            test.verifyEqual(prototype.FactorCalls,0);
            throughOwner=mdemat.custom.execution.State.restoreRepresentation(record,prototype=prototype);
            test.verifyClass(throughOwner,'RepresentationSpectralSpace');
            test.verifyEqual(throughOwner.projectSamples(ones(2,1)),1,AbsTol=3e-15);
        end
        function nativeAngularSamplesOwnProjectionAndPreserveTheirCodec(test)
            original=mdemat.custom.kinetic.angularSamples(1,4,reduction='symmetry');
            projection=original.Projection;
            copy=mdemat.custom.kinetic.AngularSampleSpace(original.Basis,original.Domain,projection,'symmetry');
            before=copy.Mass;projection.Weights=2*projection.Weights;
            test.verifyEqual(copy.Mass,before);test.verifyEqual(copy.Projection.Weights,original.Projection.Weights);
            copy.setProjection(projection);test.verifyEqual(copy.Mass,2*before,AbsTol=3e-14);
            record=mdemat.custom.kinetic.describeRepresentation(copy);
            restored=mdemat.custom.kinetic.restoreRepresentation(record);
            test.verifyEqual(mdemat.custom.kinetic.describeRepresentation(restored),record);
            test.verifyEqual(restored.interpolateSamples(ones(4,1)),ones(4,1),AbsTol=3e-14);
        end
        function modalDampingAccumulatesFiniteCompensatingFactorsBeforeExponentiation(test)
            small=mdemat.common.spm.QuasiTimeConsistentFilter(beta=1e200,gamma=1,cutoff=.25,timeScale=1e-200);
            large=mdemat.common.spm.QuasiTimeConsistentFilter(beta=1e-200,gamma=1,cutoff=.25,timeScale=1e200);
            compensated=mdemat.common.spm.TimeConsistentFilter(beta=1e-310,gamma=1,cutoff=.25,timeScale=1e200);
            test.verifyEqual(small.weights(2,1e-200,modes=2),exp(-.5),AbsTol=1e-13);
            test.verifyEqual(large.weights(2,1e200,modes=2),exp(-.5),AbsTol=1e-13);
            expected=exp(-.5*((1e-310*1e200)*1e110));
            test.verifyEqual(compensated.weights(2,1e110,modes=2),expected,AbsTol=1e-13);
            test.verifyEqual(small.weights(2,0),[1,1]);test.verifyEqual(large.weights(2,0),[1,1]);
            almostOne=mdemat.common.spm.QuasiTimeConsistentFilter(beta=2,gamma=realmin,cutoff=.25);
            test.verifyEqual(almostOne.weights(2,0),[1,1]);
        end
        function concreteFiltersKeepDistinctTimeLawsAndActualStageOverride(test)
            tc=mdemat.common.spm.TimeConsistentFilter(beta=7,gamma=4,cutoff=.5,timeScale=.2);
            h=.3;test.verifyEqual(tc.weights(12,h/13).^13,tc.weights(12,h),AbsTol=3e-15);
            hou=mdemat.common.spm.HouLiFilter(beta=2,gamma=2,cutoff=.25);
            quasi=mdemat.common.spm.QuasiTimeConsistentFilter(beta=2,gamma=2,cutoff=.25);
            test.verifyLessThan(hou.weights(2,0),[1,1]+eps);test.verifyLessThan(hou.weights(2,0,modes=2),1);
            test.verifyEqual(quasi.weights(2,0),[1,1]);test.verifyEqual(tc.weights(2,0),[1,1]);
            probe=RepresentationTcFilter(beta=2,gamma=2,cutoff=.25,timeScale=1);
            weights=probe.weights(2,.1);test.verifyEqual(weights,[1,exp(-.1)],AbsTol=2e-15);test.verifyEqual(probe.Calls,1);
        end
    end
end
function [space,p]=constantSpace()
p=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
domain=mdemat.data.geometry.Orthotope([0,1]);p.setPoints(domain,2);
space=mdemat.common.spm.SpectralSpace(mdemat.data.function.Constant(1,1),domain,p.Rule.measureInfo(),p);
end
function assignLevels(owner,levels),owner.Integrators=levels;end

function assignNonfiniteSample(workspace),workspace.Values(1,1)=NaN;end
