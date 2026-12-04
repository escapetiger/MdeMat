function [A,b,recovery]=reduceSystem(A,b,constraints,options)
%REDUCESYSTEM Apply sparse affine trial lift and conjugate test restriction.
arguments
    A {mustBeNumeric}
    b (:,:) {mustBeNumeric,mustBeFinite}
    constraints (1,1) struct
    options.testConstraints (1,1) struct = constraints
end
trial=constraints;test=options.testConstraints;
if size(A,1)~=test.NGlobalDofs||size(A,2)~=trial.NGlobalDofs||size(b,1)~=size(A,1)
    error('mdemat:fem:ConstraintShape','System rows/columns differ from test/trial constraint spaces.');
end
g=trial.g0;if size(g,2)==1&&size(b,2)>1,g=repmat(g,1,size(b,2));end
if size(g,2)~=size(b,2),error('mdemat:fem:ConstraintShape','Lift field count differs from RHS.');end
b=test.P'*(b-A*g);A=test.P'*A*trial.P;recovery=trial;
end
