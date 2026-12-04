function c=expandSolution(z,constraints)
%EXPANDSOLUTION Recover global canonical dual coefficients c=P*z+g0.
arguments
    z (:,:) {mustBeNumeric,mustBeFinite}
    constraints (1,1) struct
end
if size(z,1)~=size(constraints.P,2),error('mdemat:fem:ConstraintShape','Reduced coefficient rows differ from P.');end
g=constraints.g0;if size(g,2)==1&&size(z,2)>1,g=repmat(g,1,size(z,2));end
if size(g,2)~=size(z,2),error('mdemat:fem:ConstraintShape','Lift field count differs from solution.');end
c=constraints.P*z+g;
end
