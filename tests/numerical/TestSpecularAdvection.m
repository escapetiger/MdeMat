classdef TestSpecularAdvection < matlab.unittest.TestCase
    methods (Test)
        function bothMethodsExchangeBranchMassAndConserveTheTotal(test)
            grid=mdemat.data.mesh.Grid({[0,.07,.3,.68,1]});
            space=mdemat.common.fem.Space(grid,mdemat.common.fem.orthotopeExpansion(1,1));
            p=mdemat.application.hyperbolic.specularTransportProblem([-1,1],[1;3],weights=[.5;.5]);
            for method=["sldg","uwdg"]
                [u,r,h]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                    mdemat.common.dae.structured.BeIntegrator(.12),method=method,dt=.04,storeHistory=true);
                test.verifyTrue(r.Time.Completed);test.verifyEqual(u.Time,.12,AbsTol=eps);
                test.verifySize(u.U,[space.NGlobalDofs,2]);
                test.verifyEqual(r.InitialMass,2,AbsTol=8e-12);
                test.verifyEqual(r.FinalMass,r.InitialMass,AbsTol=8e-11);
                test.verifyEqual(r.MassChange,0,AbsTol=8e-11);
                test.verifyGreaterThan(norm(r.ComponentMassChange),.01);
                test.verifyEqual(r.ComponentMassChange*p.VelocityWeights,0,AbsTol=8e-11);
                test.verifyEqual(h.CoefficientShape,size(u.U));
                test.verifyEqual(h.Coefficients(:,end),u.U(:));
                test.verifyEqual(u.Velocity,p.Velocity);test.verifyEqual(u.VelocityWeights,p.VelocityWeights);
            end
        end

        function acceptedObserversPublishTheActualJointPhysicalField(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.1,.4,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            p=mdemat.application.hyperbolic.specularTransportProblem([-1,1],[1;1]);times=[];last=[];
            [u,r]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                mdemat.common.dae.structured.BeIntegrator(.1),method="sldg",dt=.04,observer=@observe);
            test.verifyTrue(r.Time.Completed);test.verifyEqual(times,[.04,.08,.1],AbsTol=eps);
            test.verifyEqual(last.U,u.U);test.verifySameHandle(last.Space,space);
            function observe(event,value)
                test.verifyEqual(value.Velocity,p.Velocity);
                test.verifyEqual(value.VelocityWeights,p.VelocityWeights);
                test.verifySize(value.U,[space.NGlobalDofs,2]);
                if strcmp(event.Kind,'accepted'),times(end+1)=event.Time;last=value;end
            end
        end

        function reflectedQ2HasThirdOrderSpatialAccuracyAfterManyBounces(test)
            counts=[8,16,32];errors=zeros(1,3);[z,w]=independentGauss(8);
            V=[-1,1];time=2.173;phase=.37;
            for level=1:3
                n=counts(level);x=((0:n)/n).^1.4;
                space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({x}), ...
                    mdemat.common.fem.orthotopeExpansion(1,2));
                initial=@(X)1+.2*cos(pi*(V.'*X)+phase);
                p=mdemat.application.hyperbolic.specularTransportProblem(V,initial,weights=[.5;.5]);
                [u,r]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                    mdemat.common.dae.structured.BeIntegrator(time),method="sldg",dt=time);
                test.verifyEqual(r.Time.Steps,1);test.verifyEqual(r.MassChange,0,AbsTol=8e-11);
                h=diff(x);coordinates=(x(1:end-1)+h/2)+(z(:)/2)*h;weights=(w(:)/2)*h;
                values=space.eval(z(:).'/2,u.U);sumSquared=0;
                for j=1:2
                    actual=reshape(values(:,j),numel(z),n);
                    exact=1+.2*cos(pi*(V(j)*coordinates-time)+phase);
                    sumSquared=sumSquared+.5*sum(weights.*abs(actual-exact).^2,'all');
                end
                errors(level)=sqrt(sumSquared);
            end
            test.verifyTrue(all(isfinite(errors)));test.verifyLessThan(max(diff(errors)),0);
            test.verifyGreaterThan(min(log(errors(1:end-1)./errors(2:end))/log(2)),2.6);
        end

        function multistepRestartKeepsVelocityMeasureSpaceAndHistory(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.03,.17,.61,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,2));
            V=[-1,1];initial=@(X)1+.2*cos(pi*(V.'*X)+.3);
            p=mdemat.application.hyperbolic.specularTransportProblem(V,initial,weights=[.5;.5]);
            final=.19;dt=.04;
            [whole,~,wholeHistory]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                mdemat.common.dae.structured.Bdf3Integrator(final),method="sldg",dt=dt,storeHistory=true);
            [~,partial,prefix]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                mdemat.common.dae.structured.Bdf3Integrator(final),method="sldg",dt=dt,maxSteps=2,storeHistory=true);
            checkpoint=partial.Time.Checkpoint;
            restored=mdemat.common.fem.restoreSpace(mdemat.common.fem.describeSpace(space));
            [continued,report,suffix]=mdemat.application.hyperbolic.solveAdvection(p,restored, ...
                mdemat.common.dae.structured.Bdf3Integrator(final),method="sldg",dt=dt, ...
                checkpoint=checkpoint,storeHistory=true);
            test.verifyFalse(partial.Time.Completed);test.verifyTrue(report.Time.Completed);
            test.verifyTrue(report.Time.Resumed);test.verifyEqual(continued.U,whole.U,AbsTol=2e-12);
            test.verifyEqual([prefix.Time;suffix.Time(2:end)],wholeHistory.Time);
            test.verifyEqual([prefix.Coefficients,suffix.Coefficients(:,2:end)],wholeHistory.Coefficients,AbsTol=2e-12);
            changed=mdemat.application.hyperbolic.specularTransportProblem(2*V,initial,weights=[.5;.5]);
            test.verifyError(@()mdemat.application.hyperbolic.solveAdvection(changed,restored, ...
                mdemat.common.dae.structured.Bdf3Integrator(final),method="sldg",dt=dt,checkpoint=checkpoint), ...
                'mdemat:hyperbolic:SpecularCheckpoint');
            changed=mdemat.application.hyperbolic.specularTransportProblem(V,initial,weights=[1;1]);
            test.verifyError(@()mdemat.application.hyperbolic.solveAdvection(changed,restored, ...
                mdemat.common.dae.structured.Bdf3Integrator(final),method="sldg",dt=dt,checkpoint=checkpoint), ...
                'mdemat:hyperbolic:SpecularCheckpoint');
            test.verifyError(@()mdemat.application.hyperbolic.solveAdvection(p,restored, ...
                mdemat.common.dae.structured.Bdf3Integrator(final),method="uwdg",dt=dt,checkpoint=checkpoint), ...
                'mdemat:hyperbolic:SpecularCheckpoint');
        end

        function stationaryComplexFieldsAndLegacyScalarMeaningsArePreserved(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.1,.4,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            p=mdemat.application.hyperbolic.specularTransportProblem(0,2+3i);
            for method=["sldg","uwdg"]
                [u,r]=mdemat.application.hyperbolic.solveAdvection(p,space, ...
                    mdemat.common.dae.structured.BeIntegrator(.1),method=method,dt=.1);
                test.verifyEqual(u.U,space.fit(2+3i),AbsTol=8e-12);
                test.verifyEqual(r.MassChange,0,AbsTol=8e-12);
            end
            p=mdemat.application.hyperbolic.advectionProblem([1,2],1);
            test.verifyError(@()mdemat.application.hyperbolic.solveAdvection(p,space, ...
                mdemat.common.dae.structured.BeIntegrator(.1),dt=.1), ...
                'mdemat:hyperbolic:VelocityShape');
            test.verifyError(@()mdemat.application.hyperbolic.specularTransportProblem([-1,1],1), ...
                'mdemat:hyperbolic:SpecularInitial');
        end
    end
end

function [x,w]=independentGauss(n)
k=(1:n-1).';b=k./sqrt(4*k.^2-1);[v,x]=eig(diag(b,1)+diag(b,-1),'vector');
[x,order]=sort(x);w=2*v(1,order).^2;
end
