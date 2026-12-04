classdef TestGeneralizedHeatEvolution < matlab.unittest.TestCase
    % Default perturbed-box GFDM: actual spectra, transient decay and refinement.
    % Lumped vertex volumes define a sampled physical L2 diagnostic, not an
    % exact FEM mass norm or a general energy certificate for arbitrary clouds.
    methods (Test)
        function twoDimensionalDefaultStencilsResolveSmoothDiffusiveDecay(test)
            diagnostics=assessFamily(test,2,[4,8,16]);disp(struct2table(diagnostics));
        end
        function threeDimensionalDefaultStencilsResolveSmoothDiffusiveDecay(test)
            diagnostics=assessFamily(test,3,[3,4,6]);disp(struct2table(diagnostics));
        end
    end
end
function diagnostics=assessFamily(test,d,counts)
T=.025;dt=1e-4;errors=zeros(size(counts));diagnostics=struct('Dimension',{},'Resolution',{}, ...
    'Nodes',{},'GeneratorMaxRealEigenvalue',{},'InitialL2',{},'FinalL2',{},'RelativeError',{},'FinalRate',{});
for level=1:numel(counts)
    n=counts(level);mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),repmat(n,1,d),type="unstructured");
    operator=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);plan=operator.Plan;X=plan.Points;
    initial=prod(sin(pi*X),1).';free=find(all(X>0&X<1,1));G=operator.matrix();G=G(free,free);
    spectral=max(real(eig(full(G))));test.verifyLessThan(spectral,-1e-8);
    volumes=abs(mesh.computeElementJacobianDeterminants())/factorial(d);
    weights=accumarray(mesh.Elements(:),repmat(volumes(:)/(d+1),d+1,1),[operator.NRows,1]);
    bc=struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{});
    for axis=1:d
        for side=["lower","upper"]
            bc(end+1)=struct('Axis',axis,'Side',side,'Alpha',1,'Beta',0,'Values',0); %#ok<AGROW>
        end
    end
    integrator=mdemat.common.ode.BeIntegrator();energies=zeros(ceil(T/dt)+1,1);sample=0;
    solver=mdemat.application.parabolic.FiniteDifferenceHeatSolver(mesh,operator=operator);
    [u,r]=solver.solve(initial,T,bc,dt=dt,integrator=integrator,observer=@observe);
    test.verifyTrue(r.Converged);exact=exp(-d*pi^2*T)*initial;
    start=sqrt(sum(weights.*abs(initial).^2));finish=sqrt(sum(weights.*abs(u.Values).^2));
    errors(level)=sqrt(sum(weights.*abs(u.Values-exact).^2))/sqrt(sum(weights.*abs(exact).^2));
    test.verifyLessThan(finish,start);test.verifyLessThanOrEqual(max(diff(energies(1:sample))),1e-10*start);
    diagnostics(level)=struct('Dimension',d,'Resolution',n,'Nodes',operator.NRows, ...
        'GeneratorMaxRealEigenvalue',spectral,'InitialL2',start,'FinalL2',finish, ...
        'RelativeError',errors(level),'FinalRate',NaN);
end
rate=log(errors(end-1)/errors(end))/log(counts(end)/counts(end-1));
test.verifyLessThan(errors(end),errors(end-1));test.verifyGreaterThan(rate,.8);
diagnostics(end).FinalRate=rate;
    function observe(event,~)
        if strcmp(event.Kind,'accepted')
            sample=sample+1;energies(sample)=sqrt(sum(weights(free).*abs(integrator.State).^2));
        end
    end
end
