function [x,nout,outputP]=prepareAction(test,trial,x,opt)
% Constraint actions use homogeneous P only; affine lifts belong to the RHS.
if opt.action=="adjoint"
    inputSpace=test;outputSpace=trial;inputConstraint=opt.testConstraints;outputConstraint=opt.trialConstraints;
else
    inputSpace=trial;outputSpace=test;inputConstraint=opt.trialConstraints;outputConstraint=opt.testConstraints;
end
nin=inputSpace.NGlobalDofs;nout=outputSpace.NGlobalDofs;outputP=[];
if ~isempty(inputConstraint),validate(inputConstraint,inputSpace);nin=size(inputConstraint.P,2);end
if ~isempty(outputConstraint),validate(outputConstraint,outputSpace);outputP=outputConstraint.P;end
if ~isnumeric(x)||size(x,1)~=nin||any(~isfinite(x(:))),error('mdemat:fem:CoefficientShape','Action input has invalid coefficient rows.');end
if ~isempty(inputConstraint),x=inputConstraint.P*x;end
end
function validate(c,s)
if ~isstruct(c)||~all(isfield(c,{'SpaceId','P','NGlobalDofs'}))||~isequal(c.SpaceId,s.Identity)||c.NGlobalDofs~=s.NGlobalDofs||size(c.P,1)~=s.NGlobalDofs
    error('mdemat:fem:ConstraintIdentity','Action constraints must belong to their declared test/trial space.');
end
end
