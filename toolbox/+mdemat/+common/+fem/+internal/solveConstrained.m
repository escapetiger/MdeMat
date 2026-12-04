function [c,report]=solveConstrained(A,b,constraints,tolerance,G,means,solver)
% Solve explicit affine reduction using the common linear solver.
if nargin<5,G=sparse(0,size(A,2));means=zeros(0,size(b,2));end
if nargin<7,solver=[];end
[Ar,br]=mdemat.common.fem.reduceSystem(A,b,constraints);ng=size(G,1);nr=size(Ar,2);
if ng
    g=constraints.g0;if size(g,2)==1&&size(b,2)>1,g=repmat(g,1,size(b,2));end
    Gr=G*constraints.P;rhs=means-G*g;
    Ar=[Ar,Gr';Gr,sparse(ng,ng)];br=[br;rhs];
end
if isempty(Ar)
    z=zeros(nr,size(b,2));stats=struct('converged',true,'relativeResidual',0);
else
    if isempty(solver)
        solver=mdemat.common.linalg.DirectSolver(preconditioner="none",tol=tolerance);
    elseif ~isa(solver,'mdemat.common.linalg.LinearSolver')||~isscalar(solver)
        error('mdemat:fem:LinearSolver','Supply an actual common linear method.');
    end
    solver.setOptions(struct('tol',min(solver.KrylovOpts.tol,tolerance),'absoluteTolerance',0));
    % A retained method must bind the actual newly reduced/gauged operator.
    solver.setLhs(Ar);solver.setRhs(br);
    [z,stats]=solver.solve();
    if ~stats.converged,error('mdemat:fem:LinearSolve','FEM system failed its true residual tolerance.');end
end
multipliers=z(nr+1:end,:);z=z(1:nr,:);c=mdemat.common.fem.expandSolution(z,constraints);
res=constraints.P'*(A*c-b);
report=struct('Converged',stats.converged,'ResidualNorm',norm(res,'fro'), ...
    'RelativeResidual',norm(res,'fro')/max(1,norm(constraints.P'*b,'fro')), ...
    'BoundaryResidualNorm',norm(constraints.Matrix*c-constraints.Values,'fro'), ...
    'GaugeResidualNorm',norm(G*c-means,'fro'),'GaugeMultipliers',multipliers,'LinearSolve',stats);
end
