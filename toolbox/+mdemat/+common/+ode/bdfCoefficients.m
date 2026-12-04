function [alpha,beta]=bdfCoefficients(step,accepted,order)
%BDFCOEFFICIENTS Dimensionless variable-step BDF derivative coefficients.
% y_new+sum(alpha(j)*y_old_j)=step*beta*yprime_new. This is
% consistency on the supplied nodes, not arbitrary-step-ratio stability.
arguments
    step (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    accepted (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    order (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
end
if numel(accepted)<order-1,error('mdemat:ode:InvalidStepHistory','Insufficient accepted BDF increments.');end
h=[step,accepted(1:order-1)];
if any(h<=0),error('mdemat:ode:InvalidStepHistory','Used increments must be positive.');end
scaled=h/max(h);nodes=-cumsum(scaled);
if any(scaled==0)||numel(unique(nodes))~=order,error('mdemat:ode:UnresolvedStepRatio','BDF time separation is not representable.');end
leading=sum(1./(-nodes));alpha=zeros(1,order);
for k=1:order
    other=[1:k-1,k+1:order];
    alpha(k)=(prod((-nodes(other))./(nodes(k)-nodes(other)))/nodes(k))/leading;
end
beta=(1/leading)/scaled(1);
if any(~isfinite(alpha))||~isfinite(beta)||beta<=0,error('mdemat:ode:UnresolvedStepRatio','BDF coefficients are not representable.');end
end
