classdef TestDoublyConservativeDiffusion < matlab.unittest.TestCase
    % Independent physical norms and a weak-solution reference for DoC-LDG.
    methods (Test)
        function linearPotentialHasSecondOrderPhysicalConvergence(test)
            counts=[8,16,32];errors=zeros(size(counts));T=.05;diffusivity=.1;
            for level=1:numel(counts)
                n=counts(level);mesh=mdemat.data.mesh.Grid.uniform([0,1],n);
                space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
                method=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
                problem=mdemat.application.parabolic.potentialDiffusionProblem(@(u)diffusivity*u, ...
                    @(u)diffusivity+zeros(size(u)),@(X)sin(2*pi*X),diffusivityBound=diffusivity);
                initial=mdemat.common.fem.projectField(space,problem.Initial,quadratureDegree=10);
                % Exact semidiscrete propagation isolates spatial convergence
                % from any particular ODE method and its stability restriction.
                generator=zeros(space.NGlobalDofs);
                for j=1:space.NGlobalDofs
                    unit=zeros(space.NGlobalDofs,1);unit(j)=1;
                    generator(:,j)=method.residual(unit,0,problem);
                end
                test.verifyLessThan(max(real(eig(generator))),2e-9);
                final=expm(T*generator)*initial;
                errors(level)=physicalError(space,final,@(X)exp(-4*pi^2*diffusivity*T)*sin(2*pi*X),2);
                ell=space.integrationWeights();test.verifyLessThan(abs(ell.'*(final-initial)),3e-12);
            end
            rates=log2(errors(1:end-1)./errors(2:end));
            test.verifyGreaterThan(rates,1.9*ones(size(rates)));
            test.verifyLessThan(errors(end),1e-3);
        end
        function porousMediumResolvesTheBarenblattWeakSolution(test)
            counts=[12,24,48];errors=zeros(size(counts));T=.01;
            for level=1:numel(counts)
                n=counts(level);mesh=mdemat.data.mesh.Grid.uniform([-5,5],n);
                space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
                initial=@(X)barenblatt(X,1);
                problem=mdemat.application.parabolic.potentialDiffusionProblem(@(u)u.^3,@(u)3*u.^2, ...
                    initial,diffusivityBound=8,secant=@(a,b)a.^2+a.*b+b.^2);
                [solution,report]=mdemat.application.parabolic.solvePotentialDiffusion(problem,space,[0,T],dt=.001*(10/n)^2);
                errors(level)=physicalError(space,solution.U,@(X)barenblatt(X,1+T),1);
                test.verifyEqual(report.Status,'COMPLETED');
                test.verifyLessThan(abs(report.MassChange),3e-11);
                test.verifyLessThanOrEqual(report.FinalEnergy,report.InitialEnergy+3e-11);
                test.verifyTrue(all(isfinite(solution.AuxiliaryCoefficients)));
            end
            test.verifyLessThan(errors(2:end),errors(1:end-1));
            test.verifyLessThan(errors(end),.03);
        end
    end
end
function value=physicalError(space,U,exact,power)
% Deliberately independent of samplingPlan and weightedError.
[xi,w]=mdemat.common.fem.referenceRule("interval",12);value=0;
for k=1:space.NMeshElements
    geometry=space.cellGeometry(k);tab=mdemat.common.fem.cellTabulation(space,xi,elements=k);
    V=reshape(tab.Values,space.NLocalDofs,[]);x=geometry.Origin+geometry.Jacobian*xi;
    difference=abs(U(space.dofIndices(k)).'*V-exact(x));
    value=value+sum(w.*difference.^power)*abs(geometry.Determinant);
end
value=value^(1/power);
end
function u=barenblatt(x,time)
% u_t=(u^3)_xx, alpha=1/4, C=1: support lies strictly inside [-5,5].
u=time^(-1/4)*sqrt(max(0,1-x.^2/(12*sqrt(time))));
end
