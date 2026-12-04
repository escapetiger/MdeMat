function [y,ydot,report]=consistentInitial(problem,t,y0,ydot0,options)
%CONSISTENTINITIAL Solve R(t,y,ydot)=0 with explicitly fixed components.
% Exactly one free scalar per residual equation is required. Satisfying R
% alone does not certify hidden constraints of higher-index systems.
arguments
    problem (1,1) struct
    t (1,1) double {mustBeReal,mustBeFinite}
    y0 {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    ydot0 {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    options.fixedState {mustBeNumericOrLogical}
    options.fixedDerivative {mustBeNumericOrLogical}
    options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-11
    options.maxIterations (1,1) double {mustBeInteger,mustBeFinite,mustBePositive} = 30
end
if ~isequal(size(y0),size(ydot0))||~isfield(problem,'Residual')||~isa(problem.Residual,'function_handle')
    error('mdemat:dae:InvalidInitialData','Initial axes must agree and Residual(t,y,ydot) is required.');
end
fy=options.fixedState(:);fd=options.fixedDerivative(:);n=numel(y0);
if numel(fy)~=n||numel(fd)~=n||any(~ismember([fy;fd],[0,1]))||nnz(~fy)+nnz(~fd)~=n
    error('mdemat:dae:InitialMask','Explicit masks must leave exactly one unknown per residual equation.');
end
fy=logical(fy);fd=logical(fd);base=y0(:);derivative=ydot0(:);guess=[base(~fy);derivative(~fd)];
scale=residualScale(problem,n);
controls=struct('fTol',options.tolerance,'residualScale',scale,'xTol',eps(class(guess)), ...
    'maxIter',options.maxIterations,'differenceScheme','central4');
initial=residual(guess);
if ~isreal(guess)||~isreal(initial)
    [G,x0,unpackComplex,realScale]=mdemat.common.optimize.realifyResidual(@residual,guess,scale);
    controls.residualScale=realScale;controls.derivativeDomain='realified';
    solver=mdemat.common.optimize.NewtonKrylovSolver(controls);[v,stats]=solver.solve(G,x0);x=unpackComplex(v);
else
    controls.derivativeDomain='real';solver=mdemat.common.optimize.NewtonKrylovSolver(controls);[x,stats]=solver.solve(@residual,guess);
end
[y,ydot]=unpack(x);r=problem.Residual(t,y,ydot);
if any(~isfinite(r),'all')||norm(r(:)./scale(:))>options.tolerance,error('mdemat:dae:InitialConsistencyFailed','Initial consistency solve failed its original residual.');end
report=struct('Converged',true,'ResidualNorm',norm(r(:)),'StateCorrection',y-y0, ...
    'DerivativeCorrection',ydot-ydot0,'Statistics',stats);
    function r=residual(v)
        [a,b]=unpack(v);r=problem.Residual(t,a,b);r=r(:);
        if numel(r)~=n||any(~isfinite(r)),error('mdemat:dae:InvalidResidual','One finite residual equation per variable is required.');end
    end
    function [a,b]=unpack(v)
        a=base;b=derivative;count=nnz(~fy);a(~fy)=v(1:count);b(~fd)=v(count+1:end);
        a=reshape(a,size(y0));b=reshape(b,size(y0));
    end
end
