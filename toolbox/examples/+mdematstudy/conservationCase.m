function [record,report]=conservationCase(item,index)
%CONSERVATIONCASE One forced nonlinear scalar conservation-law study sample.
% u_t+div(v*u^2/2)=s, v_j=j/d, on the unit box. The manufactured field is
% exp(-t)*(1+.2*prod_j sin(2*pi*x_j)); s=-u+u*(v'*grad(u)). Source data use
% the exact field, not the trial coefficients. Periodic and exterior-state
% boundaries have distinct mathematical meanings. The ordinary ODE owner
% advances with the exact planned dt and cfl=[]; no second loop is created.
% RECORD contains physical samples and plain metadata, never a Space/owner.
arguments
    item (1,1) struct
    index (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}
end
required={'Problem','Mode','MeshType','Dimension','Resolution','Degree', ...
    'Method','Boundary','FinalTime','Dt','TimeMethod'};
if ~all(isfield(item,required))
    error('mdemat:study:CaseFields','Missing a conservation-law study field.');
end
validateattributes(item.Dimension,{'double'},{'real','finite','scalar','integer','>=',1,'<=',3});
validateattributes(item.Resolution,{'double'},{'real','finite','scalar','integer','positive'});
validateattributes(item.Degree,{'double'},{'real','finite','scalar','integer','nonnegative'});
validateattributes(item.FinalTime,{'double'},{'real','finite','scalar','nonnegative'});
validateattributes(item.Dt,{'double'},{'real','finite','scalar','positive'});
mustBeMember(string(item.Method),"dg");
mustBeMember(string(item.MeshType),["structured","unstructured"]);
mustBeMember(string(item.Boundary),["periodic","exterior"]);
d=item.Dimension;velocity=(1:d).'/d;
meshSeed=7;if isfield(item,'MeshSeed'),meshSeed=item.MeshSeed;end
mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),repmat(item.Resolution,1,d), ...
    type=string(item.MeshType),periodic=string(item.Boundary)=="periodic",seed=meshSeed);
if string(item.MeshType)=="structured",types=["interval","quadrilateral","hexahedron"];
else,types=["interval","triangle","tetrahedron"];end
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(types(d),item.Degree));
flux=@(~,~,U)reshape(U.^2/2,1,1,[]).*reshape(velocity,1,d,1);
% A smooth characteristic upper bound is deliberate for the implicit
% accuracy studies. max(|left|,|right|)*jump is only C1 at equal positive
% traces; the fourth-order finite-difference Jv model assumes more smoothness.
% hypot >= max, preserves Rusanov consistency and conservative face scatter,
% and is smooth in the positive-state neighbourhood of this manufactured law.
waves=@(~,~,left,right,normal)abs(velocity.'*normal)*hypot(left,right);
initial=@(X)mdematstudy.manufacturedField(X,0);
exterior=[];
if string(item.Boundary)=="exterior"
    exterior=@(X,t,~,~)mdematstudy.manufacturedField(X,t);
end
problem=mdemat.application.hyperbolic.conservationLawProblem(flux,waves,initial, ...
    source=@(X,t,~)source(X,t,velocity),boundaryType=string(item.Boundary),boundaryState=exterior);
integrator=mdemat.common.ode.createIntegrator(string(item.TimeMethod));
owner=mdemat.application.hyperbolic.ConservationLawSolver(space,integrator, ...
    quadratureDegree=max(3*item.Degree+2,2*item.Degree+6));
[observer,live]=mdematstudy.caseObserver(item,space,@(t,X)mdematstudy.manufacturedField(X,t));
try
    [solution,report]=owner.solve(problem,[0,item.FinalTime],dt=item.Dt,cfl=[],observer=observer);
catch failure
    if ~isempty(live),live.close();end
    rethrow(failure);
end
if solution.Time~=item.FinalTime
    error('mdemat:study:IncompleteRun','The accuracy sample must reach its requested finalTime.');
end
exact=@(t,X)mdematstudy.manufacturedField(X,t);
record=mdematstudy.sampleBoxCase(space,solution.U,solution.Time,item.Dt,item,index,exact);
record.Metadata.CharacteristicVelocity=velocity;
record.Metadata.WaveSpeedBound='abs(v dot n)*hypot(left,right)';
report.TimeMethod=integrator.Method;
report.TimeMethodClass=class(integrator);
end
function value=source(X,time,velocity)
[u,gradient]=mdematstudy.manufacturedField(X,time);
value=-u+u.*(velocity.'*gradient);
end
