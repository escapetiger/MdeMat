classdef TestUnifiedScalarElements < matlab.unittest.TestCase
    % Independent physical monomials, exact moments and shared traces.
    methods (Test)
        function positiveRulesIntegrateAnalyticMoments(test)
            cells=["interval","triangle","quadrilateral","tetrahedron","hexahedron"];
            for cellType=cells
                t=mdemat.data.mesh.referenceCell(cellType); d=t.NDims;
                [x,w]=mdemat.common.fem.referenceRule(cellType,8);
                test.verifyGreaterThan(min(w),0);
                E=mdemat.common.fem.polynomialExponents(d,8,"P");
                actual=monomialValues(E,x)*w.'; exact=zeros(size(E,1),1);
                for j=1:size(E,1)
                    e=E(j,:);
                    if t.Type=="simplex"
                        exact(j)=prod(factorial(e))/factorial(sum(e)+d);
                    elseif all(mod(e,2)==0)
                        exact(j)=prod(2*(0.5).^(e+1)./(e+1));
                    end
                end
                test.verifyEqual(actual,exact,AbsTol=5e-14);
            end
        end

        function allNodalAndModalDegreesReproducePhysicalPolynomials(test)
            cells=["interval","triangle","quadrilateral","tetrahedron","hexahedron"];
            for cellType=cells
                t=mdemat.data.mesh.referenceCell(cellType); d=t.NDims;
                g=affineGeometry(cellType,affineMatrix(d),0.2*(1:d).');
                for p=0:4
                    if p==0
                        elements={mdemat.common.fem.lagrangeElement(cellType,p,conformity="L2"), ...
                            mdemat.common.fem.modalElement(cellType,p)};
                    else
                        elements={mdemat.common.fem.lagrangeElement(cellType,p),mdemat.common.fem.modalElement(cellType,p)};
                    end
                    E=mdemat.common.fem.polynomialExponents(d,p,"P");
                    for j=1:numel(elements)
                        verifyReproduction(test,elements{j},g,E,8e-8);
                    end
                end
            end
        end

        function tensorGaussNodalIsExplicitlyDiscontinuous(test)
            e=mdemat.common.fem.lagrangeElement("quadrilateral",4,conformity="L2",nodeSet="gauss");
            test.verifyEqual(e.Recipe.NDofs,25);
            test.verifyTrue(all([e.Recipe.Dofs.EntityDimension]==2));
            test.verifyError(@()mdemat.common.fem.lagrangeElement("triangle",0),'mdemat:fem:Conformity');
            test.verifyError(@()mdemat.common.fem.lagrangeElement("quadrilateral",2,nodeSet="gauss"),'mdemat:fem:NodeSet');
            test.verifyError(@()mdemat.common.fem.lagrangeElement("triangle",5),'mdemat:fem:Degree');
        end

        function tensorCoordinateDegreeIsReproducedInEveryAxis(test)
            for type=["quadrilateral","hexahedron"]
                topology=mdemat.data.mesh.referenceCell(type); d=topology.NDims;
                g=affineGeometry(type,diag(0.7+(1:d)/5),zeros(d,1));
                E=mdemat.common.fem.polynomialExponents(d,4,"Q");
                verifyReproduction(test,mdemat.common.fem.lagrangeElement(type,4),g,E,3e-9);
                verifyReproduction(test,mdemat.common.fem.modalElement(type,4),g,E,3e-9);
            end
        end

        function physicalJetFamiliesReproduceTheirFullPolynomialSubspaces(test)
            cases={mdemat.common.fem.hermiteElement("interval"),"interval",3; ...
                mdemat.common.fem.hermiteElement("triangle"),"triangle",3; ...
                mdemat.common.fem.hermiteElement("tetrahedron"),"tetrahedron",3; ...
                mdemat.common.fem.crouzeixRaviartElement("triangle"),"triangle",1; ...
                mdemat.common.fem.crouzeixRaviartElement("tetrahedron"),"tetrahedron",1; ...
                mdemat.common.fem.morleyElement(),"triangle",2; ...
                mdemat.common.fem.argyrisElement(),"triangle",5; ...
                mdemat.common.fem.bellElement(),"triangle",4};
            for j=1:size(cases,1)
                d=size(cases{j,1}.Recipe.ReferenceVertices,1);
                g=affineGeometry(cases{j,2},affineMatrix(d),[0.3;0.4;0.2]);
                E=mdemat.common.fem.polynomialExponents(d,cases{j,3},"P");
                verifyReproduction(test,cases{j,1},g,E,2e-8);
            end
            e=mdemat.common.fem.bognerFoxSchmitElement();
            g=affineGeometry("quadrilateral",diag([0.7,2.3]),[0.1;0.3]);
            verifyReproduction(test,e,g,mdemat.common.fem.polynomialExponents(2,3,"Q"),2e-9);
        end

        function bellTransformIsRectangularAndEnforcesPhysicalNormalConstraint(test)
            e=mdemat.common.fem.bellElement();
            g=affineGeometry("triangle",[1.7,0.8;-0.4,0.9],[0.4;-0.7]);
            [D,C]=mdemat.common.fem.elementDualMatrix(e.Recipe,g);
            T=mdemat.common.fem.elementBasisTransform(e.Recipe,g);
            test.verifySize(T,[21,18]); test.verifyEqual(D*T,eye(18),AbsTol=3e-11);
            test.verifyEqual(C*T,zeros(3,18),AbsTol=3e-11);
            % x^5 is outside the Bell subspace on this skew triangle.
            E=mdemat.common.fem.polynomialExponents(2,5,"P");
            index=find(all(E==[5,0],2));
            polynomial=zeros(size(E,1),1); polynomial(index)=1;
            r=e.Recipe; r.Exponents=E; r.Coefficients=reshape(polynomial,[],1,1);
            [~,outside]=mdemat.common.fem.elementDualMatrix(r,g);
            test.verifyGreaterThan(norm(outside),1e-3);
        end

        function rotatedAnisotropicJetsKeepCartesianUnits(test)
            angle=0.71; Q=[cos(angle),-sin(angle);sin(angle),cos(angle)];
            g=affineGeometry("triangle",Q*[0.13,0.17;0,2.7],[2.3;-1.4]);
            for e={mdemat.common.fem.morleyElement(),mdemat.common.fem.bellElement(),mdemat.common.fem.argyrisElement()}
                degree=e{1}.Recipe.EmbeddedSubdegree;
                verifyReproduction(test,e{1},g,mdemat.common.fem.polynomialExponents(2,degree,"P"),2e-6);
            end
        end

        function publicBasisHasIndependentCanonicalPhysicalDualIdentity(test)
            elements={mdemat.common.fem.crouzeixRaviartElement("triangle"), ...
                mdemat.common.fem.crouzeixRaviartElement("tetrahedron"), ...
                mdemat.common.fem.hermiteElement("interval"), ...
                mdemat.common.fem.morleyElement(),mdemat.common.fem.bellElement(), ...
                mdemat.common.fem.argyrisElement(), ...
                mdemat.common.fem.argyrisElement("triangle",5,dual="normal-mean"), ...
                mdemat.common.fem.bognerFoxSchmitElement()};
            for j=1:numel(elements)
                e=elements{j}; d=size(e.Recipe.ReferenceVertices,1);
                if e.Family=="BognerFoxSchmit", J=diag([0.7,2.3]); else, J=affineMatrix(d); end
                g=affineGeometry(e.CellType,J,0.2*(1:d).');
                actual=independentDuals(e,g);
                test.verifyEqual(actual,eye(e.NDofs),AbsTol=3e-10);
            end
        end

        function arbitrarySharedPhysicalJetsGiveC1Traces(test)
            vertices=[0,1.3,0.3,1.5;0,0.2,1.1,1.4];
            ids={[1,2,3],[2,4,3]}; points=(vertices(:,2)+vertices(:,3))/2+ ...
                (vertices(:,3)-vertices(:,2))*[-0.41,-0.19,0.08,0.37];
            for family=["Bell","Argyris"]
                if family=="Bell", e=mdemat.common.fem.bellElement(); else, e=mdemat.common.fem.argyrisElement(); end
                traces=cell(1,2); gradients=cell(1,2);
                for c=1:2
                    g=triangleGeometry(vertices(:,ids{c}),ids{c});
                    coefficients=zeros(e.Recipe.NDofs,1);
                    for a=1:e.Recipe.NDofs
                        q=e.Recipe.Dofs(a); entity=g.Entities{q.EntityDimension+1}{q.EntityIndex};
                        if q.EntityDimension==0
                            coefficients(a)=sin(0.7*entity.VertexIds+1.3*q.Slot);
                        else
                            coefficients(a)=cos(sum(entity.VertexIds.*[0.8,1.1]));
                        end
                    end
                    xi=g.Jacobian\(points-g.Origin);
                    table=mdemat.common.fem.cellTabulation(fakeSpace(e,g),xi);
                    traces{c}=coefficients.'*reshape(table.Values,e.Recipe.NDofs,[]);
                    gradients{c}=reshape(coefficients.'*reshape(table.Gradients,e.Recipe.NDofs,[]),2,[]);
                end
                test.verifyEqual(traces{1},traces{2},AbsTol=2e-10);
                test.verifyEqual(gradients{1},gradients{2},AbsTol=2e-9);
            end
        end

        function morleyFullHessianDistinguishesHarmonicQuadratic(test)
            e=mdemat.common.fem.morleyElement(); g=affineGeometry("triangle",[1.2,0.4;0.1,0.9],[0.2;-0.3]);
            jet=polynomialJet([2,0;0,2],[1;-1]);
            c=mdemat.common.fem.applyElementDofs(e.Recipe,g,jet);
            [xi,w]=mdemat.common.fem.referenceRule("triangle",4);
            t=mdemat.common.fem.cellTabulation(fakeSpace(e,g),xi);
            H=reshape(c.'*reshape(t.Hessians,6,[]),2,2,[]);
            energy=sum(reshape(sum(sum(H.^2,1),2),1,[]).*w)*abs(det(g.Jacobian));
            laplacian=reshape(H(1,1,:)+H(2,2,:),1,[]);
            test.verifyEqual(energy,4*abs(det(g.Jacobian)),AbsTol=2e-12);
            test.verifyEqual(laplacian,zeros(size(w)),AbsTol=2e-12);
        end

        function selectionsAndDerivativeUnitsKeepTheirMeaning(test)
            e=mdemat.common.fem.hermiteElement("interval"); g=affineGeometry("interval",2.7,0.8);
            s=fakeSpace(e,g); s.NMeshElements=3;
            t=mdemat.common.fem.cellTabulation(s,[-0.2,0.3],elements=[3,1,3]);
            test.verifyEqual(t.Elements,[3,1,3]); test.verifyEqual(size(t.Values,4),3);
            empty=mdemat.common.fem.cellTabulation(s,zeros(1,0),elements=[]);
            test.verifyEqual(size(empty.Values,3),0); test.verifyEqual(size(empty.Values,4),0);
            verifyReproduction(test,e,g,[0;1;2;3],3e-12);
            test.verifyError(@()mdemat.common.fem.applyElementDofs(e.Recipe,g,@(X)X), 'mdemat:fem:MissingJet');
            bfs=mdemat.common.fem.bognerFoxSchmitElement(); skew=affineGeometry("quadrilateral",[1,0.2;0,1],[0;0]);
            test.verifyError(@()mdemat.common.fem.cellTabulation(fakeSpace(bfs,skew),[0;0]),'mdemat:fem:GeometryCapability');
        end
    end
end

function D=independentDuals(element,g)
r=element.Recipe; nl=r.NDofs; D=zeros(nl); d=size(g.Jacobian,1); space=fakeSpace(element,g);
for i=1:nl
    q=r.Dofs(i); entity=g.Entities{q.EntityDimension+1}{q.EntityIndex};
    if q.Kind=="valueMean"
        % Every CR facet mean of an affine polynomial equals its barycenter.
        xi=mean(entity.ReferenceVertices,2);
    elseif q.EntityDimension==0
        xi=entity.ReferenceVertices;
    elseif q.Kind=="normalDerivativeMean"
        [s,w]=mdemat.common.fem.referenceRule("interval",10);
        xi=mean(entity.ReferenceVertices,2)+diff(entity.ReferenceVertices,1,2)*s;
    else
        xi=mean(entity.ReferenceVertices,2);
    end
    t=mdemat.common.fem.cellTabulation(space,xi); nq=size(xi,2);
    switch q.Kind
        case {"value","valueMean"}, D(i,:)=reshape(t.Values,nl,[]).';
        case "derivative"
            axes=[];
            for a=1:d, axes=[axes,repmat(a,1,q.DerivativeOrders(a))]; end %#ok<AGROW>
            if numel(axes)==1
                D(i,:)=reshape(t.Gradients(:,1,axes,1),1,nl);
            else
                D(i,:)=reshape(t.Hessians(:,axes(1),axes(2),1),1,nl);
            end
        case {"normalDerivativePoint","normalDerivativeMean"}
            derivative=zeros(nl,nq);
            for a=1:d, derivative=derivative+entity.Normal(a)*reshape(t.Gradients(:,1,a,:),nl,nq); end
            if q.Kind=="normalDerivativeMean", D(i,:)=w*derivative.';
            else, D(i,:)=derivative.'; end
    end
end
end

function verifyReproduction(test,element,g,E,tolerance)
d=size(E,2); r=element.Recipe; jet=polynomialJet(E,eye(size(E,1)));
c=mdemat.common.fem.applyElementDofs(r,g,jet);
[xi,~]=mdemat.common.fem.referenceRule(r.CellType,3); nq=size(xi,2);
t=mdemat.common.fem.cellTabulation(fakeSpace(element,g),xi); X=g.Origin+g.Jacobian*xi;
actual=c.'*reshape(t.Values,r.NDofs,nq); exact=monomialValues(E,X);
test.verifyEqual(actual,exact,AbsTol=tolerance);
for a=1:d
    G=reshape(t.Gradients(:,1,a,:,:),r.NDofs,nq);
    test.verifyEqual(c.'*G,monomialDerivative(E,X,a),AbsTol=tolerance*5);
    for b=1:d
        H=reshape(t.Hessians(:,a,b,:,:),r.NDofs,nq);
        test.verifyEqual(c.'*H,monomialDerivative(E,X,[a,b]),AbsTol=tolerance*20);
    end
end
end

function jet=polynomialJet(E,C)
jet=struct('Value',@(X)jetValues(E,C,X), ...
    'Gradient',@(X)jetGradients(E,C,X),'Hessian',@(X)jetHessians(E,C,X));
end

function v=jetValues(E,C,X)
v=reshape((C.'*monomialValues(E,X)).',1,size(X,2),1,size(C,2));
end

function v=jetGradients(E,C,X)
d=size(X,1); nq=size(X,2); nf=size(C,2); v=zeros(1,d,nq,1,nf);
for a=1:d, v(1,a,:,1,:)=reshape((C.'*monomialDerivative(E,X,a)).',1,1,nq,1,nf); end
end

function v=jetHessians(E,C,X)
d=size(X,1); nq=size(X,2); nf=size(C,2); v=zeros(1,d,d,nq,1,nf);
for a=1:d
    for b=1:d
        v(1,a,b,:,1,:)=reshape((C.'*monomialDerivative(E,X,[a,b])).',1,1,1,nq,1,nf);
    end
end
end

function M=monomialValues(E,X)
M=ones(size(E,1),size(X,2));
for j=1:size(E,2), M=M.*reshape(X(j,:),1,[]).^E(:,j); end
end

function M=monomialDerivative(E,X,axes)
f=ones(size(E,1),1);
for a=axes, f=f.*E(:,a); E(:,a)=max(E(:,a)-1,0); end
M=f.*monomialValues(E,X);
end

function J=affineMatrix(d)
switch d
    case 1, J=1.7;
    case 2, J=[1.2,0.4;-0.3,0.9];
    case 3, J=[1.1,0.2,-0.1;0.1,0.8,0.3;-0.2,0.1,1.2];
end
end

function g=affineGeometry(type,J,b)
g=mdemat.common.fem.referenceCellGeometry(type); d=size(J,1); b=b(1:d);
g.Origin=b; g.Jacobian=J; g.Determinant=det(J); g.Vertices=b+J*g.Vertices;
for k=0:d
    for e=1:numel(g.Entities{k+1})
        record=g.Entities{k+1}{e}; record.Vertices=b+J*record.ReferenceVertices;
        record=frames(record,d); g.Entities{k+1}{e}=record;
    end
end
end

function g=triangleGeometry(v,vertexIds)
g=affineGeometry("triangle",v(:,2:3)-v(:,1),v(:,1));
for k=0:2
    for e=1:numel(g.Entities{k+1})
        record=g.Entities{k+1}{e}; [record.VertexIds,order]=sort(vertexIds(record.VertexIds));
        record.Vertices=record.Vertices(:,order); record.ReferenceVertices=record.ReferenceVertices(:,order);
        g.Entities{k+1}{e}=frames(record,2);
    end
end
end

function entity=frames(entity,d)
k=entity.Dimension;
if k>0
    [~,~,A]=mdemat.common.fem.entityEmbedding(entity,zeros(k,1));
    [Q,~]=qr(A,0);
    for a=1:k, if dot(Q(:,a),A(:,a))<0, Q(:,a)=-Q(:,a); end, end
    entity.TangentFrame=Q;
end
if k==d-1
    if d==1
        entity.Normal=1;
    elseif d==2
        entity.Normal=[-Q(2,1);Q(1,1)];
    else
        entity.Normal=cross(Q(:,1),Q(:,2));
    end
end
end

function space=fakeSpace(element,geometry)
space=struct('Element',element,'NMeshElements',1,'Identity',uint64(114), ...
    'cellGeometry',@(id)geometry);
end
