function [coefficients,report]=projectSource(space,source,options)
%PROJECTSOURCE Resolve periodic source moments before testing compatibility.
% A low-degree source rule is polynomial-exact but need not integrate a
% smooth nonpolynomial periodic source to the compatibility tolerance on an
% asymmetric simplex mesh. Increase Gaussian exactness until the COMPLETE
% L2 projection converges; never subtract a mean or change the PDE datum.
arguments
    space (1,1) mdemat.common.fem.Space
    source {mustBeA(source,{'numeric','function_handle'})}
    options.args cell = {}
    options.periodic (1,1) logical = false
    options.compatibilityTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-10
end
if ~options.periodic||isempty(space.Element.Recipe)||~isa(source,'function_handle')
    coefficients=mdemat.common.fem.projectField(space,source,args=options.args);
    report=struct('Adaptive',false,'Converged',true,'QuadratureDegree',[],'RelativeChange',0);
    return
end
target=max(64*eps,min(1e-12,options.compatibilityTolerance/64));
degree=max(8,2*space.Element.EmbeddedSuperdegree+2);previous=[];
while degree<=40
    coefficients=mdemat.common.fem.projectField(space,source,args=options.args,quadratureDegree=degree);
    if ~isempty(previous)
        scale=max([abs(real(coefficients(:)));abs(imag(coefficients(:)));abs(real(previous(:)));abs(imag(previous(:)))]);
        if scale==0,change=0;else,change=norm(coefficients/scale-previous/scale,Inf);end
        if change<=target
            report=struct('Adaptive',true,'Converged',true,'QuadratureDegree',degree,'RelativeChange',change);
            return
        end
    end
    previous=coefficients;degree=degree+4;
end
error('mdemat:elliptic:SourceQuadrature', ...
    'Periodic source moments did not converge by Gaussian degree 40; supply resolved source data or refine the spatial mesh.');
end
