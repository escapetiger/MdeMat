function [final,report,continuation]=solveConstrained(problem,initial,initialDerivative,interval,varargin)
%SOLVECONSTRAINED M(t)*u'=L*u+P*z+F(t,[u;z])+s(t), A*u+B*z=c.
% The packed unknown is [u;z]. Constraint blocks may depend on (t,[u;z]);
% a time-only source takes t. Mass has ordinary derivative semantics here; structured product-mass
% workspaces use d(M*u)/dt and therefore represent a different equation.
% This structured entry retains sparse block Jacobians when coefficients
% are numeric. B may be singular; solvability is a property of the full
% stage system, and no general high-index convergence is claimed.
arguments
    problem (1,1) struct
    initial {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    initialDerivative {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    interval (1,2) double {mustBeReal,mustBeFinite}
end
arguments (Repeating)
    varargin
end
allowed={'Mass','Linear','Coupling','Rhs','Source','ConstraintLeft','ConstraintRight','ConstraintValue', ...
    'ResidualScale','Tolerance','MaxIterations','Method','Startup','DerivativeDomain'};
if ~all(ismember(fieldnames(problem),allowed))||~isfield(problem,'Mass')
    error('mdemat:dae:InvalidConstrainedProblem','Declare Mass and supported constraint coefficients explicitly.');
end
M=value('Mass',interval(1),initial(:));n=size(M,1);m=numel(initial)-n;
if m<1||size(M,2)~=n||~isequal(size(initial),[n+m,1])
    error('mdemat:dae:ConstraintAxes','Use a column [differential variables; algebraic variables] and square differential mass.');
end
residualProblem=struct('Residual',@residual,'DifferentialVariables',[true(n,1);false(m,1)], ...
    'DifferentialEquations',[true(n,1);false(m,1)]);
for key={'ResidualScale','Tolerance','MaxIterations','Method','Startup','DerivativeDomain'}
    name=key{1};if isfield(problem,name),residualProblem.(name)=problem.(name);end
end
constant=true;
for key={'Linear','Coupling','ConstraintLeft','ConstraintRight','ConstraintValue','Rhs'}
    name=key{1};if isfield(problem,name)&&isa(problem.(name),'function_handle'),constant=false;end
end
if constant&&(~isfield(problem,'Rhs')||isempty(problem.Rhs))
    residualProblem.Jacobian=@jacobian;residualProblem.DerivativeDomain='complexLinear';
end
[final,report,continuation]=mdemat.common.dae.solve(residualProblem,initial,initialDerivative,interval,varargin{:});
    function r=residual(t,y,d)
        u=y(1:n);z=y(n+1:end);mass=value('Mass',t,y);force=zeros(n,1,'like',y);
        L=value('Linear',t,y);P=value('Coupling',t,y);F=value('Rhs',t,y);S=value('Source',t,y);
        if ~isempty(L),force=force+L*u;end
        if ~isempty(P),force=force+P*z;end
        if ~isempty(F),force=force+F;end
        if ~isempty(S),force=force+S;end
        A=value('ConstraintLeft',t,y);B=value('ConstraintRight',t,y);C=value('ConstraintValue',t,y);
        g=zeros(m,1,'like',y);if ~isempty(A),g=g+A*u;end;if ~isempty(B),g=g+B*z;end;if ~isempty(C),g=g-C;end
        r=[mass*d(1:n)-force;g];
    end
    function [Ry,Rd]=jacobian(t,y,~)
        mass=value('Mass',t,y);L=value('Linear',t,y);P=value('Coupling',t,y);
        A=value('ConstraintLeft',t,y);B=value('ConstraintRight',t,y);
        if isempty(L),L=sparse(n,n);end;if isempty(P),P=sparse(n,m);end
        if isempty(A),A=sparse(m,n);end;if isempty(B),B=sparse(m,m);end
        storage="auto";if issparse(mass),storage="sparse";end
        Ry=mdemat.common.linalg.block({-L,-P;A,B},Storage=storage);
        Rd=mdemat.common.linalg.block({mass,sparse(n,m);sparse(m,n),sparse(m,m)},Storage=storage);
    end
    function v=value(name,t,y)
        if ~isfield(problem,name),v=[];return;end
        v=problem.(name);
        if isa(v,'function_handle')
            if ismember(name,{'Mass','Source'}),v=v(t);else,v=v(t,y);end
        end
        if ~(isnumeric(v)&&all(isfinite(v),'all')),error('mdemat:dae:CoefficientValue','Constraint coefficients must return finite numerical data.');end
    end
end
