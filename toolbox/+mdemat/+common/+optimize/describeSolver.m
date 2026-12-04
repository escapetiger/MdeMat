function record=describeSolver(solver)
%DESCRIBESOLVER Numeric root-method identity; model callbacks require rebinding.
if ~(isa(solver,'mdemat.common.optimize.NewtonSolver')||isa(solver,'mdemat.common.optimize.FixedPointSolver'))
    error('mdemat:optimize:InvalidPolicy','Expected a concrete root or fixed-point solver.');
end
[options,runtime]=rootIdentityData(solver.Options);linear=[];
if isa(solver,'mdemat.common.optimize.NewtonSolver')&&~isempty(solver.LinearMethod)
    configured=solver.linearConfiguration();
    [linearIdentity,live]=rootIdentityData(configured.identity());runtime=runtime||live;
    linear=struct('Identity',linearIdentity,'Descriptor',[]);
    try,linear.Descriptor=mdemat.common.linalg.describeSolver(configured);
    catch failure
        if ~strcmp(failure.identifier,'mdemat:linalg:UnsupportedPolicy'),rethrow(failure);end
        runtime=true;
    end
    known=["Direct","Gmres","Pcg","FlexibleGmres","Minres","Symmlq","Bicgstab","Bicgstabl","Cgs","Tfqmr"]+"Solver";
    runtime=runtime||~any(string(class(configured))=="mdemat.common.linalg."+known);
end
identity=solver.identity();
known="mdemat.common.optimize."+["FixedPointSolver","NewtonSolver","NewtonKrylovSolver","PreconditionedNewtonKrylovSolver"];
runtime=runtime||~any(string(class(solver))==known);
record=struct('Format','mdemat.rootSolverPolicy','Version',1,'Identity',identity, ...
    'Options',options,'LinearMethod',linear,'RequiresPrototype',runtime);
end
