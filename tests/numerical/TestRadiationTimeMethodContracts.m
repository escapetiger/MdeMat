classdef TestRadiationTimeMethodContracts < matlab.unittest.TestCase
    % Actual P0 transport modes, independent RK polynomial and example choice.
    methods (Test)
        function periodicHybridHasAResolvedFeInstabilityAndRk3Stability(test)
            dt=0.5/129;[scheme,state]=model('ssprk3',dt);scheme.initialize(state);
            generator=scheme.M\scheme.L;
            values=eig(full(generator)); % Only76coordinates, not the64x64 operator.
            % Independent exact-pi/6,19x19 Fourier-symbol fixture at(pi,pi).
            reference=-16.4407882211+140.666614978i;
            [distance,index]=min(abs(values-reference));lambda=values(index);
            test.verifyLessThan(distance,1e-7);
            test.verifyGreaterThan(abs(1+dt*lambda),1.05);
            z=dt*lambda;test.verifyLessThan(abs(1+z+z^2/2+z^3/6),0.98);
            z=dt*values;
            test.verifyLessThanOrEqual(max(abs(1+z+z.^2/2+z.^3/6)),1+5e-12);
        end

        function actualPeriodicRk3StepMatchesItsPolynomialAndPhysicalEnergy(test)
            dt=0.5/129;[scheme,state]=model('ssprk3',dt);scheme.initialize(state);
            generator=scheme.M\scheme.L;
            [vectors,values]=eig(full(generator));
            [~,index]=min(abs(diag(values)-(-16.4407882211+140.666614978i)));
            initial=vectors(:,index);initial=initial/norm(initial);
            ng=state.NXDofs;m=state.NVMacroDofs;
            state.Dofs.U=reshape(initial(1:ng*m),ng,m);
            state.Dofs.G=reshape(initial(ng*m+1:end),ng,state.NVMicroDofs);
            state.kineticReconstruct();before=physicalEnergy(state);
            first=generator*initial;second=generator*first;third=generator*second;
            expected=initial+dt*first+(dt^2/2)*second+(dt^3/6)*third;
            state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
            actual=[state.Dofs.U(:);state.Dofs.G(:)];
            test.verifyLessThan(norm(actual-expected)/norm(expected),2e-12);
            lambda=values(index,index);z=dt*lambda;
            test.verifyEqual(physicalEnergy(state)/before,abs(1+z+z^2/2+z^3/6)^2,'AbsTol',5e-10);
            test.verifyLessThan(physicalEnergy(state),before);
        end

        function actualOrderOneExampleUsesRk3WithoutChangingItsStep(test)
            root=mdemat.utils.environment.projectRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','radiation')));
            folder=tempname;dt=0.5/129;
            result=isotropicInflowExample(resolution=[4,4],finalTime=4*dt, ...
                dt=dt,verbosity=0,orders=1,epsilon=1);
            state=result.State;
            test.verifyEqual(result.Report.Integrator,'mdemat.common.dae.structured.Ssprk3Integrator');
            test.verifyEqual(state.XDisc.NLocalDofs,1);
            test.verifyEqual(state.History.time(2)-state.History.time(1),dt,'AbsTol',2e-15);
            test.verifyEqual(state.History.time(end),4*dt,'AbsTol',2e-15);
            test.verifyEqual(result.Report.AcceptedStep,4);
            test.verifyFalse(isfolder(folder));
        end
    end
end
function [scheme,state]=model(method,finalTime)
h=1/64;
mesh=mdemat.data.mesh.Grid.uniform([0,2*h,0,2*h],[2,2]);
spatial=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2, 0,pattern='P'));
macro=mdemat.common.spm.angularSpace(2,2,reduction='topology',np=16);
micro=mdemat.custom.kinetic.angularSamples(2,16,reduction='topology');
state=mdemat.application.radiation.MacroMicroState(spatial,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',2,'nu',2,'nv',16,'E',1/(2*pi),'epsilon',1,'vDimReduction','topology', ...
    'xBasisOrder',1,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'decomposition','', ...
    'ic',0,'bc',[],'scattering',1,'absorption',[],'source',[], ...
    'timeScale',1,'scatteringScale',-1,'absorptionScale',1, ...
    'tOdeIntName',method,'tFinal',finalTime,'dt',0.5/129,'cfl',[],'verbose',0);
scheme=mdemat.application.radiation.MmDgScheme(config=config);
end
function energy=physicalEnergy(state)
field=state.distribution(zeros(2,1),state.VDisc.Rhs.Projection.Nodes);
weights=state.VDisc.Rhs.Projection.Weights(:);
energy=(1/64)^2*sum(abs(field).^2*weights)/(2/(2*pi));
end
