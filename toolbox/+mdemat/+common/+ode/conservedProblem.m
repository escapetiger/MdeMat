function [ordinary,q0,readout]=conservedProblem(problem,u0,t0)
%CONSERVEDPROBLEM Explicit q=M(t)*u coordinates for d(M(t)*u)/dt=f(t,u).
% Returns an ordinary q'=f(t,M(t)\q) problem, transformed initial value,
% and readout(t,q). A singular mass belongs in a residual DAE instead.
% Linear actions stay factored: L*(M\q), never an explicit dense L/M.
% Pure linear implicit stages may solve (M-alpha*L)*u=base directly.
arguments
    problem (1,1) struct
    u0 {mustBeNumeric,mustBeFloat,mustBeFinite,mustBeNonempty}
    t0 (1,1) double {mustBeReal,mustBeFinite}
end
if ~isfield(problem,'Mass')||isempty(problem.Mass),error('mdemat:ode:MissingConservedMass','Declare the conserved mass explicitly.');end
shape=size(u0);mass=problem.Mass;validatedMass=[];
M=atMass(t0);q0=reshape(M*reshape(u0,size(u0,1),[]),shape);
ordinary=rmfield(problem,'Mass');readout=@recover;
for name={'Rhs','Implicit','Explicit'}
    key=name{1};
    if isfield(problem,key)&&~isempty(problem.(key))
        action=problem.(key);
        ordinary.(key)=@(t,q) transformed(action,t,q);
    end
end
if isfield(problem,'Linear')&&~isempty(problem.Linear)
    linear=problem.Linear;ordinary=rmfield(ordinary,'Linear');
    oldImplicit=[];if isfield(ordinary,'Implicit'),oldImplicit=ordinary.Implicit;end
    ordinary.Implicit=@linearInQ;
    pure=true;
    for key={'Rhs','Source','Implicit','Explicit'}
        field=key{1};if isfield(problem,field)&&~isempty(problem.(field)),pure=false;end
    end
    if pure,ordinary.SolveStage=@linearStage;end
end
if isfield(problem,'SolveStage')&&~isempty(problem.SolveStage)
    error('mdemat:ode:ConservedStageCoordinates','A u-coordinate custom stage solve must be rederived explicitly in q coordinates.');
end
    function M=atMass(t)
        M=mass;if isa(M,'function_handle'),M=M(t);end
        if ~isfloat(M)||~isequal(size(M),[size(u0,1),size(u0,1)])||any(~isfinite(M),'all')
            error('mdemat:ode:InvalidMass','Conserved mass must be a finite square matrix.');
        end
        % A coordinate map must be invertible even when its current q/RHS is
        % zero. Cache this numerical pivot check, without a condition-number
        % threshold that would reject legitimate changes of physical units.
        if isempty(validatedMass) || ~isequal(M,validatedMass)
            [~,upper]=lu(M);
            if any(diag(upper)==0 | ~isfinite(diag(upper)))
                error('mdemat:ode:SingularConservedMass','A singular mass cannot define q-to-u coordinates.');
            end
            validatedMass=M;
        end
    end
    function u=recover(t,q)
        u=atMass(t)\reshape(q,size(u0,1),[]);
        if any(~isfinite(u),'all'),error('mdemat:ode:SingularConservedMass','The conserved coordinate map is not invertible.');end
        u=reshape(u,shape);
    end
    function value=transformed(action,t,q)
        if isa(action,'function_handle'),value=action(t,recover(t,q));else,value=action;end
    end
    function value=linearInQ(t,q)
        L=linear;if isa(L,'function_handle'),L=L(t);end
        value=reshape(L*reshape(recover(t,q),size(u0,1),[]),shape);
        if ~isempty(oldImplicit),value=value+oldImplicit(t,q);end
    end
    function q=linearStage(t,alpha,base,~)
        M=atMass(t);L=linear;if isa(L,'function_handle'),L=L(t);end
        q=reshape(M*((M-alpha*L)\reshape(base,size(u0,1),[])),shape);
    end
end
