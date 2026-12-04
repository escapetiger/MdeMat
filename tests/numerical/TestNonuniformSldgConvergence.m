classdef TestNonuniformSldgConvergence < matlab.unittest.TestCase
    % Physical spatial error and resumed multistep histories on graded Grid.
    methods (Test)
        function quadraticTranslationRetainsThirdOrderSpatialAccuracy(test)
            resolutions=[16,32,64];errors=zeros(size(resolutions));
            displacement=.173;
            % Independent eight-point Gauss integration of physical error;
            % neither the production sampling plan nor coefficient norm is
            % used as an error proxy. One exact SL translation removes ODE
            % truncation error from this spatial-convergence experiment.
            [z,w]=gaussLegendre(8);
            for level=1:numel(resolutions)
                n=resolutions(level);vertices=((0:n)/n).^1.5;
                space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({vertices}), ...
                    mdemat.common.fem.orthotopeExpansion(1,2));
                assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
                initial=space.fit(@(X)cos(2*pi*X));
                coefficients=assembly.assembleMatrix(1,displacement,0)*initial;
                h=diff(vertices);mid=vertices(1:end-1)+h/2;
                coordinates=mid+(z(:)/2)*h;
                numerical=reshape(space.eval(z(:).'/2,coefficients),numel(z),n);
                exact=cos(2*pi*(coordinates-displacement));
                physicalWeights=(w(:)/2)*h;
                errors(level)=sqrt(sum(physicalWeights.*abs(numerical-exact).^2,'all'));
            end
            orders=log(errors(1:end-1)./errors(2:end))/log(2);
            test.verifyTrue(all(isfinite(errors)));
            test.verifyGreaterThan(min(errors),1e-8);
            test.verifyLessThan(max(diff(errors)),0);
            test.verifyGreaterThan(min(orders),2.6);
        end

        function restoredGridAndBdfHistoryResumeTheSameSlTrajectory(test)
            space=mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid({[0,.025,.13,.57,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,2));
            problem=mdemat.application.hyperbolic.advectionProblem(.7, ...
                @(X)1+.1*cos(2*pi*X));
            final=.19;dt=.04;
            [whole,wholeReport,fullHistory]=mdemat.application.hyperbolic.solveAdvection( ...
                problem,space,mdemat.common.dae.structured.Bdf3Integrator(final), ...
                method="sldg",dt=dt,storeHistory=true);
            [~,partial,prefix]=mdemat.application.hyperbolic.solveAdvection( ...
                problem,space,mdemat.common.dae.structured.Bdf3Integrator(final), ...
                method="sldg",dt=dt,maxSteps=2,storeHistory=true);
            restored=mdemat.common.fem.restoreSpace(mdemat.common.fem.describeSpace(space));
            [resumed,report,suffix]=mdemat.application.hyperbolic.solveAdvection( ...
                problem,restored,mdemat.common.dae.structured.Bdf3Integrator(final), ...
                method="sldg",dt=dt,checkpoint=partial.Time.Checkpoint,storeHistory=true);
            test.verifyTrue(wholeReport.Time.Completed);
            test.verifyFalse(partial.Time.Completed);
            test.verifyTrue(report.Time.Completed);test.verifyTrue(report.Time.Resumed);
            test.verifyClass(restored.Mesh,'mdemat.data.mesh.Grid');
            test.verifyEqual(restored.Mesh.Vertices,space.Mesh.Vertices);
            test.verifyFalse(restored.Mesh.IsUniform);
            test.verifyEqual(resumed.Time,final,AbsTol=eps);
            test.verifyEqual(resumed.U,whole.U,AbsTol=2e-12);
            test.verifyEqual([prefix.Time;suffix.Time(2:end)],fullHistory.Time);
            test.verifyEqual([prefix.Coefficients,suffix.Coefficients(:,2:end)], ...
                fullHistory.Coefficients,AbsTol=2e-12);
            test.verifyEqual(suffix.Coefficients(:,end),resumed.U);
        end
    end
end

function [nodes,weights]=gaussLegendre(count)
% Golub-Welsch on [-1,1], independent of all production quadrature helpers.
k=(1:count-1).';beta=k./sqrt(4*k.^2-1);
[vectors,nodes]=eig(diag(beta,1)+diag(beta,-1),'vector');
[nodes,order]=sort(nodes);weights=2*vectors(1,order).^2;
end
