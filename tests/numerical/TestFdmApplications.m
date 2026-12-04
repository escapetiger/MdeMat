classdef TestFdmApplications < matlab.unittest.TestCase
    methods (Test)
        function mixedTwoDimensionalManufacturedPoisson(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[16,12]);
            [x,y]=ndgrid(grid.Vertices{:});exact=1+x(:).^2+y(:).^2;
            vx=grid.Vertices{1}(:);vy=grid.Vertices{2}(:);
            specs=[face(1,"lower",1,0,1+vy.^2),face(1,"upper",1,0,2+vy.^2), ...
                face(2,"lower",0,1,zeros(size(vx))),face(2,"upper",2,3,2*(2+vx.^2)+6)];
            interior=[false;true(numel(vx)-2,1);false];
            [u,r]=mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,-4*ones(size(exact)),specs, ...
                boundaryWidths=4,faceMasks={true(size(vy)),true(size(vy)),interior,interior});
            test.verifyTrue(r.Converged);test.verifyLessThan(norm(u.Values-exact,Inf),3e-11);
            test.verifyLessThan(r.BoundaryResidualNorm,1e-10);
        end
        function gradedMeshSecondOrderAndPeriodicGauge(test)
            sizes=[16,32,64];errors=zeros(size(sizes));
            for k=1:numel(sizes)
                t=linspace(0,1,sizes(k)+1);x=t+.1*sin(2*pi*t)/(2*pi);
                grid=mdemat.data.mesh.Grid({x});f=pi^2*sin(pi*x(:));
                specs=[face(1,"lower",1,0,0),face(1,"upper",1,0,0)];
                u=mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,f,specs,boundaryWidths=4);
                errors(k)=norm(u.Values-sin(pi*x(:)),Inf);
            end
            rates=log2(errors(1:end-1)./errors(2:end));
            test.verifyGreaterThan(rates,[1.8,1.8]);test.verifyLessThan(rates,[2.2,2.2]);
            grid=mdemat.data.mesh.Grid.uniform([0,1],24);x=grid.Vertices{1}(1:end-1).';x=x(:);
            [u,r]=mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,4*pi^2*cos(2*pi*x), ...
                periodic=true,leftNullspace=ones(24,1),rightNullspace=ones(24,1), ...
                gauge=ones(1,24)/24,gaugeValues=0);
            test.verifyLessThan(norm(u.Values-cos(2*pi*x),Inf),.006);
            test.verifyLessThan(abs(mean(u.Values)),1e-13);test.verifyTrue(r.Converged);
            test.verifyError(@() mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,ones(24,1), ...
                periodic=true,leftNullspace=ones(24,1),rightNullspace=ones(24,1),gauge=ones(1,24)/24,gaugeValues=0), ...
                'mdemat:fdm:IncompatibleForcing');
        end
        function pureNeumannUsesActualNonsymmetricLeftNullspace(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],8);x=grid.Vertices{1}(:);h=1/8;n=numel(x);
            specs=[face(1,"lower",0,1,0),face(1,"upper",0,1,2)];
            % Independent exact left null vector for three-point interior D2
            % and three-point outward D1 face rows; it is not ones(n,1).
            left=[1;1.5*h;h*ones(n-4,1);1.5*h;1];
            [u,r]=mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,-2*ones(n,1),specs, ...
                leftNullspace=left,rightNullspace=ones(n,1),gauge=ones(1,n)/n,gaugeValues=mean(x.^2));
            test.verifyEqual(u.Values,x.^2,AbsTol=2e-12);test.verifyTrue(r.Converged);
            test.verifyError(@() mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,-2*ones(n,1),specs, ...
                leftNullspace=ones(n,1),rightNullspace=ones(n,1),gauge=ones(1,n)/n,gaugeValues=0), ...
                'mdemat:fdm:Nullspace');
        end
        function heatUsesExistingBackwardEulerClockAndRate(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],24);x=grid.Vertices{1}(:);initial=sin(pi*x);initial([1,end])=0;
            specs=[face(1,"lower",1,0,0),face(1,"upper",1,0,0)];
            T=.05;h=1/24;lambda=-4*sin(pi*h/2)^2/h^2;steps=[10,20,40];errors=zeros(1,3);
            for k=1:3
                [u,r]=mdemat.application.parabolic.solveFiniteDifferenceHeat(grid,initial,T,specs,dt=T/steps(k));
                semidiscrete=exp(lambda*T)*initial;
                errors(k)=norm(u.Values-semidiscrete,Inf);
                test.verifyEqual(u.Time,T);test.verifyEqual(r.Steps,steps(k));test.verifyTrue(r.Converged);
                expected=initial/(1-(T/steps(k))*lambda)^steps(k);
                test.verifyEqual(u.Values,expected,AbsTol=3e-12);
            end
            test.verifyGreaterThan(log2(errors(1:2)./errors(2:3)),[.95,.95]);
        end
        function nonlinearReactionDiffusionHasIndependentManufacturedResidual(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],30);x=grid.Vertices{1}(:);exact=1+x.*(1-x);
            f=2+exact.^3;specs=[face(1,"lower",1,0,1),face(1,"upper",1,0,1)];
            [u,r]=mdemat.application.elliptic.solveFiniteDifferenceReactionDiffusion(grid,f,@(v)v.^3,@(v)3*v.^2,specs, ...
                initial=ones(size(x)),fTol=1e-10);
            test.verifyTrue(r.Converged);test.verifyLessThan(norm(u.Values-exact,Inf),1e-10);
            h=1/30;independent=-(u.Values(1:end-2)-2*u.Values(2:end-1)+u.Values(3:end))/h^2+u.Values(2:end-1).^3-f(2:end-1);
            test.verifyLessThan(norm(independent),1e-9);test.verifyLessThan(r.BoundaryResidualNorm,1e-12);
        end
        function cellcenterPoissonUsesGhostAffineLoad(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],16);x=grid.Centroids{1}(:);h=1/16;
            lo=mdemat.common.fdm.ghostClosure(x,0,1,0,side="lower",ghostNodes=-h/2,polynomialDegree=3);
            hi=mdemat.common.fdm.ghostClosure(x,1,1,0,side="upper",ghostNodes=1+h/2,polynomialDegree=3);
            [u,r]=mdemat.application.elliptic.solveFiniteDifferencePoisson(grid,-6*x, ...
                location="cellcenter",axisClosures={{lo,hi}},boundaryData={[2,3]});
            test.verifyTrue(r.Converged);test.verifyEqual(u.Values,x.^3+2,AbsTol=2e-11);
        end
    end
end
function s=face(axis,side,alpha,beta,values)
s=struct('Axis',axis,'Side',side,'Alpha',alpha,'Beta',beta,'Values',values);
end
