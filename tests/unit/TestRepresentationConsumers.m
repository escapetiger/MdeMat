classdef TestRepresentationConsumers < matlab.unittest.TestCase
    methods (Test)
        function actualPlasmaStepsUsePreparedConcreteFilterStages(test)
            for ap=[false,true]
                mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
                spatial=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1,1));
                velocity=mdemat.common.spm.hermiteSpace(1,4);
                config=struct('tFinal',.02,'dt',.01,'cfl',[],'nh',4,'epsilon',.4, ...
                    'useFilter',true,'dealiasingType','tc','dealiasingBeta',2, ...
                    'dealiasingGamma',2,'dealiasingCutoff',.25);
                config.ic=@(x,n)[1+.03*cos(2*pi*x(1,:));.07*ones(n-1,size(x,2))];
                plain=config;plain.useFilter=false;
                if ap
                    state=mdemat.application.plasma.ApHermiteState(spatial,velocity);
                    oracle=mdemat.application.plasma.ApHermiteState(spatial,velocity);
                    solver=RepresentationApDghsScheme(config=config);
                    reference=mdemat.application.plasma.ApDghsScheme(config=plain);scale=.4;
                else
                    state=mdemat.application.plasma.HermiteState(spatial,velocity);
                    oracle=mdemat.application.plasma.HermiteState(spatial,velocity);
                    solver=RepresentationDghsScheme(config=config);
                    reference=mdemat.application.plasma.DghsScheme(config=plain);scale=1;
                end
                solver.initialize(state);reference.initialize(oracle);
                test.verifyClass(solver.Filter,'RepresentationTcFilter');
                solver.preStep(state);reference.preStep(oracle);
                solver.step(state);reference.step(oracle);
                p=((0:3)/4).^2;sigma=ones(1,4);active=(0:3)/4>.25;
                sigma(active)=exp(-2*p(active)*2*scale*.01);
                test.verifyEqual(state.Dofs.D,oracle.Dofs.D.*sigma,AbsTol=3e-11);
                test.verifyGreaterThan(solver.Filter.Calls,0);
            end
        end
    end
end
