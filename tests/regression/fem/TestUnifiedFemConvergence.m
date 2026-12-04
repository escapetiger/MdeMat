classdef TestUnifiedFemConvergence < matlab.unittest.TestCase
    % Physical quadrature errors of actual PDE solutions, on fixed smooth domains.
    methods (Test)
        function hermiteClampedBeamAttainsCubicApproximationOrders(test)
            errors=zeros(3,3);counts=[4,8,16];
            for k=1:3
                s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],counts(k)),mdemat.common.fem.hermiteElement("interval"));
                u=mdemat.application.elliptic.solveBiharmonic(s,24);
                r=mdemat.common.fem.cellQuadrature(s,degree=10);x=r.Coordinates;
                exact=x.^2.*(1-x).^2;grad=2*x-6*x.^2+4*x.^3;hess=2-12*x+12*x.^2;
                values=mdemat.common.fem.evaluateField(s,u.U,r.ReferenceCoordinates);
                gradients=mdemat.common.fem.evaluateGradient(s,u.U,r.ReferenceCoordinates);
                hessians=mdemat.common.fem.evaluateHessian(s,u.U,r.ReferenceCoordinates);
                errors(k,:)=[physicalError(values,exact,r.Weights),physicalError(gradients,grad,r.Weights),physicalError(hessians,hess,r.Weights)];
            end
            rates=log2(errors(2,:)./errors(3,:));test.verifyGreaterThan(rates,[3.6,2.6,1.6]);
        end

        function crPoissonHasSecondOrderValuesAndFirstOrderBrokenGradients(test)
            errors=zeros(3,2);counts=[4,8,16];
            for k=1:3
                s=mdemat.common.fem.Space(triangleGrid(counts(k)),mdemat.common.fem.crouzeixRaviartElement("triangle"));
                force=@(X) 2*pi^2*sin(pi*X(1,:,:)).*sin(pi*X(2,:,:));
                u=mdemat.application.elliptic.solveNonconformingPoisson(s,force);
                r=mdemat.common.fem.cellQuadrature(s,degree=10);x=r.Coordinates;
                exact=sin(pi*x(1,:,:)).*sin(pi*x(2,:,:));
                grad=cat(1,pi*cos(pi*x(1,:,:)).*sin(pi*x(2,:,:)),pi*sin(pi*x(1,:,:)).*cos(pi*x(2,:,:)));
                values=mdemat.common.fem.evaluateField(s,u.U,r.ReferenceCoordinates);
                gradients=mdemat.common.fem.evaluateGradient(s,u.U,r.ReferenceCoordinates);
                errors(k,:)=[physicalError(values,exact,r.Weights),physicalError(gradients,grad,r.Weights)];
            end
            rates=log2(errors(2,:)./errors(3,:));test.verifyGreaterThan(rates,[1.7,.8]);
        end

        function platesAttainTheirFamilySpecificBrokenH2Orders(test)
            factories={@mdemat.common.fem.morleyElement,@mdemat.common.fem.bellElement,@mdemat.common.fem.argyrisElement,@mdemat.common.fem.bognerFoxSchmitElement};
            targets=[2,2,1;5,4,3;6,5,4;4,3,2];counts=[2,4,8];
            for family=1:numel(factories)
                errors=zeros(3,3);
                for k=1:3
                    if family==4,mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[counts(k),counts(k)]);else,mesh=triangleGrid(counts(k));end
                    s=mdemat.common.fem.Space(mesh,factories{family}());
                    u=mdemat.application.elliptic.solveBiharmonic(s,@plateForce);
                    r=mdemat.common.fem.cellQuadrature(s,degree=14);[exact,grad,hess]=plateJet(r.Coordinates);
                    values=mdemat.common.fem.evaluateField(s,u.U,r.ReferenceCoordinates);
                    gradients=mdemat.common.fem.evaluateGradient(s,u.U,r.ReferenceCoordinates);
                    hessians=mdemat.common.fem.evaluateHessian(s,u.U,r.ReferenceCoordinates);
                    errors(k,:)=[physicalError(values,exact,r.Weights),physicalError(gradients,grad,r.Weights),physicalError(hessians,hess,r.Weights)];
                end
                rates=log2(errors(2,:)./errors(3,:));test.verifyGreaterThan(rates,targets(family,:)-.45, ...
                    sprintf('Family %d rates [%g %g %g]',family,rates));
            end
        end
    end
end
function mesh=triangleGrid(n)
[x,y]=ndgrid(linspace(0,1,n+1));vertices=[x(:),y(:)];cells=zeros(2*n*n,3);j=0;
for b=1:n
    for a=1:n
        ll=a+(b-1)*(n+1);lr=ll+1;ul=ll+n+1;ur=ul+1;
        j=j+1;cells(j,:)=[ll,lr,ur];j=j+1;cells(j,:)=[ll,ur,ul];
    end
end
mesh=mdemat.data.mesh.Triangulation(vertices,cells);
end
function e=physicalError(actual,exact,weights)
nq=size(weights,2);ne=size(weights,3);ncomp=numel(actual)/(nq*ne);
a=reshape(actual,ncomp,nq,ne);b=reshape(exact,ncomp,nq,ne);
e=sqrt(sum(reshape(sum(abs(a-b).^2,1).*weights,[],1)));
end
function [v,g,H]=plateJet(X)
x=X(1,:,:);y=X(2,:,:);a=x.^2.*(1-x).^2;b=y.^2.*(1-y).^2;
ap=2*x-6*x.^2+4*x.^3;bp=2*y-6*y.^2+4*y.^3;app=2-12*x+12*x.^2;bpp=2-12*y+12*y.^2;
v=a.*b;g=cat(1,ap.*b,a.*bp);
H=zeros(2,2,size(X,2),size(X,3));H(1,1,:,:)=reshape(app.*b,1,1,size(X,2),size(X,3));H(1,2,:,:)=reshape(ap.*bp,1,1,size(X,2),size(X,3));H(2,1,:,:)=H(1,2,:,:);H(2,2,:,:)=reshape(a.*bpp,1,1,size(X,2),size(X,3));
end
function f=plateForce(X)
x=X(1,:,:);y=X(2,:,:);a=x.^2.*(1-x).^2;b=y.^2.*(1-y).^2;
f=24*(a+b)+2*(2-12*x+12*x.^2).*(2-12*y+12*y.^2);
end
