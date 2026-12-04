function [x,cache]=factorSolve(A,b,cache,index,role)
% Numeric LU factors have value semantics and explicit lifetime in work.
if nargin<5,role="stage";end
if numel(cache)<index||isempty(cache{index})|| ...
        ~strcmp(class(cache{index}.A),class(A))||issparse(cache{index}.A)~=issparse(A)|| ...
        isreal(cache{index}.A)~=isreal(A)||~isequal(cache{index}.A,A)
    if issparse(A)
        [L,U,P,Q,R]=lu(A);factor=struct('A',A,'L',L,'U',U,'P',P,'Q',Q,'R',R,'Sparse',true);
    else
        [L,U,p]=lu(A,'vector');factor=struct('A',A,'L',L,'U',U,'P',p,'Q',[],'R',[],'Sparse',false);
    end
    pivot=diag(factor.U);
    if any(pivot==0|~isfinite(pivot))
        if role=="mass",error('mdemat:ode:SingularMass','Ordinary ODE mass must be nonsingular; declare a residual DAE instead.');
        else,error('mdemat:ode:SingularStage','The implicit stage matrix is singular.');end
    end
    cache{index}=factor;
end
factor=cache{index};
if ~any(b~=0,'all')
    % A nonsingular factor has already been certified. Zero right sides
    % need no triangular solve (or misleading scale-based native warning).
    x=zeros(size(A,2),size(b,2),'like',b);return;
end
if factor.Sparse,x=factor.Q*(factor.U\(factor.L\(factor.P*(factor.R\b))));
else,x=factor.U\(factor.L\b(factor.P,:));end
if any(~isfinite(x),'all'),error('mdemat:ode:SingularMassOrStage','The ordinary mass/stage system is not solvable.');end
end
