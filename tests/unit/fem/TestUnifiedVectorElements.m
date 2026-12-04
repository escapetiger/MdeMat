classdef TestUnifiedVectorElements < matlab.unittest.TestCase
    methods (Test)
        function mandatoryDimensionsAndPolynomialSpans(test)
            cases=vectorCases();
            for a=1:size(cases,1)
                element=makeElement(cases{a,1},cases{a,2},cases{a,3}); r=element.Recipe;
                test.verifyEqual(element.NDofs,cases{a,4});
                test.verifyEqual(numel(r.Dofs),cases{a,4});
                test.verifyEqual(rank(reshape(r.Coefficients,[],element.NDofs)),element.NDofs);
                test.verifyEqual(r.ValueShape,size(r.ReferenceVertices,1));
                if any(r.Family==["RaviartThomas","BrezziDouglasMarini"])
                    test.verifyEqual(r.MappingKind,"contravariantPiola");
                    test.verifyEqual(r.Conformity,"Hdiv");
                else
                    test.verifyEqual(r.MappingKind,"covariantPiola");
                    test.verifyEqual(r.Conformity,"Hcurl");
                end
                if r.Family=="NedelecFirst"&&r.CellType=="tetrahedron"
                    homogeneous=find(sum(r.Exponents,2)==r.Degree+1);
                    % An independent coefficient oracle for x.q=0.
                    for j=1:size(r.Coefficients,3)
                        E=mdemat.common.fem.polynomialExponents(3,r.Degree+2,"P");
                        polynomial=zeros(size(E,1),1);
                        for row=homogeneous.'
                            for component=1:3
                                exponent=r.Exponents(row,:); exponent(component)=exponent(component)+1;
                                polynomial(all(E==exponent,2))=polynomial(all(E==exponent,2))+r.Coefficients(row,component,j);
                            end
                        end
                        test.verifyEqual(polynomial,zeros(size(polynomial)),AbsTol=1e-14);
                    end
                end
            end
            test.verifyError(@()mdemat.common.fem.raviartThomasElement("triangle",2),'mdemat:fem:UnsupportedDegree');
            test.verifyError(@()mdemat.common.fem.nedelecFirstElement("interval",0),'mdemat:fem:UnsupportedCell');
            test.verifyError(@()mdemat.common.fem.brezziDouglasMariniElement("quadrilateral",1),'mdemat:fem:UnsupportedCell');
            test.verifyError(@()mdemat.common.fem.nedelecSecondElement("hexahedron",2),'mdemat:fem:UnsupportedCell');
        end

        function physicalPolynomialExactnessForEveryMandatoryCombination(test)
            cases=vectorCases();
            for a=1:size(cases,1)
                family=cases{a,1}; type=cases{a,2}; degree=cases{a,3};
                space=mdemat.common.fem.Space(makeMesh(type),makeElement(family,type,degree));
                tensor=any(type==["quadrilateral","hexahedron"]);
                source=@(X) twoFields(polynomialField(X,family,degree,tensor));
                c=mdemat.common.fem.interpolateField(space,source);
                xi=samplePoints(space.NDims,tensor); g=space.cellGeometry(1);
                expected=source(reshape(g.Origin+g.Jacobian*xi,space.NDims,size(xi,2),1));
                actual=mdemat.common.fem.evaluateField(space,c,xi);
                test.verifyEqual(actual,expected,AbsTol=5e-10);
            end
        end

        function lowestMomentsMatchAffineFluxAndCirculationIntegrals(test)
            mesh=makeMesh("triangle");
            source=@(X) [2+X(1,:,:)+2*X(2,:,:);-1+3*X(1,:,:)-X(2,:,:)];
            factories={@mdemat.common.fem.raviartThomasElement,@mdemat.common.fem.nedelecFirstElement};
            for a=1:numel(factories)
                space=mdemat.common.fem.Space(mesh,factories{a}("triangle",0));
                r=space.Element.Recipe; g=space.cellGeometry(1);
                result=mdemat.common.fem.applyElementDofs(r,g,source);
                for j=1:numel(r.Dofs)
                    q=r.Dofs(j); entity=g.Entities{2}{q.EntityIndex};
                    midpoint=mean(entity.Vertices,2); edge=entity.Vertices(:,2)-entity.Vertices(:,1);
                    if a==1, direction=entity.Normal; else, direction=edge/norm(edge); end
                    expected=direction.'*reshape(source(midpoint),2,1)*norm(edge);
                    test.verifyEqual(result(j),expected,AbsTol=5e-13);
                end
            end
        end

        function signedPiolaAndCompleteGradientHaveAnalyticOracle(test)
            for d=2:3
                if d==2, type="triangle"; J=[-1.7,.4;.2,.9];
                else, type="tetrahedron"; J=[-1.7,.4,.1;.2,.9,-.3;.1,.2,1.3]; end
                xi=samplePoints(d,false); g=struct('Jacobian',J,'Origin',zeros(d,1));
                for hdiv=[true,false]
                    if hdiv, element=mdemat.common.fem.raviartThomasElement(type,1);
                    else, element=mdemat.common.fem.nedelecFirstElement(type,1); end
                    r=element.Recipe;
                    [V,G]=mdemat.common.fem.elementCandidateTabulation(r,g,xi,1);
                    % Direct differentiation of monomials, independent of
                    % polynomialTabulation and its derivative layout.
                    [vr,gr]=directPolynomials(r.Exponents,r.Coefficients,xi);
                    if hdiv, M=J/det(J); else, M=J.'\eye(d); end
                    B=J\eye(d);
                    for j=1:size(V,1)
                        for q=1:size(xi,2)
                            expected=M*reshape(vr(j,:,q),d,1);
                            expectedGradient=M*reshape(gr(j,:,:,q),d,d)*B;
                            test.verifyEqual(reshape(V(j,:,q),d,1),expected,AbsTol=3e-14);
                            test.verifyEqual(reshape(G(j,:,:,q),d,d),expectedGradient,AbsTol=4e-14);
                            if hdiv
                                test.verifyEqual(trace(expectedGradient),trace(reshape(gr(j,:,:,q),d,d))/det(J),AbsTol=3e-14);
                            elseif d==2
                                ref=gr(j,2,1,q)-gr(j,1,2,q);
                                test.verifyEqual(expectedGradient(2,1)-expectedGradient(1,2),ref/det(J),AbsTol=3e-14);
                            else
                                ref=curlOfGradient(reshape(gr(j,:,:,q),d,d));
                                test.verifyEqual(curlOfGradient(expectedGradient),J*ref/det(J),AbsTol=3e-14);
                            end
                        end
                    end
                end
            end
        end

        function sharedTetrahedronMomentsGlueExactlyTheRequiredTrace(test)
            vertices=[0,0,0;1.3,.1,0;.2,.9,0;.1,.2,1.1;.3,.1,-.8];
            permutations=perms(1:3);
            families=["RaviartThomas","BrezziDouglasMarini","NedelecFirst","NedelecSecond"];
            for family=families
                if any(family==["RaviartThomas","NedelecFirst"]), degree=1; else, degree=2; end
                for p=1:size(permutations,1)
                    mesh=mdemat.data.mesh.Triangulation(vertices,[1,2,3,4;permutations(p,:),5]);
                    space=mdemat.common.fem.Space(mesh,makeElement(family,"tetrahedron",degree));
                    c=sin((1:space.NGlobalDofs).')+1i*cos((1:space.NGlobalDofs).'/3);
                    g1=space.cellGeometry(1); g2=space.cellGeometry(2);
                    face=[];
                    for j=1:numel(g1.Entities{3})
                        if isequal(sort(g1.Entities{3}{j}.VertexIds),[1,2,3]), face=g1.Entities{3}{j}; break; end
                    end
                    X=face.Vertices(:,1)+ ...
                        (face.Vertices(:,2)-face.Vertices(:,1))*[.17,.31,.22]+ ...
                        (face.Vertices(:,3)-face.Vertices(:,1))*[.26,.12,.43];
                    v1=reshape(mdemat.common.fem.evaluateField(space,c,g1.Jacobian\(X-g1.Origin),elements=1),3,[]);
                    v2=reshape(mdemat.common.fem.evaluateField(space,c,g2.Jacobian\(X-g2.Origin),elements=2),3,[]);
                    if any(family==["RaviartThomas","BrezziDouglasMarini"])
                        test.verifyEqual(face.Normal.'*v1,face.Normal.'*v2,AbsTol=3e-9);
                        test.verifyGreaterThan(norm(face.TangentFrame.'*(v1-v2),'fro'),1e-4);
                    else
                        test.verifyEqual(face.TangentFrame.'*v1,face.TangentFrame.'*v2,AbsTol=3e-9);
                        test.verifyGreaterThan(norm(face.Normal.'*(v1-v2),'fro'),1e-4);
                    end
                end
            end
        end

        function canonicalInterpolationCommutesWithGradientCurlAndDivergence(test)
            for type=["triangle","tetrahedron","quadrilateral","hexahedron"]
                mesh=makeMesh(type); tensor=any(type==["quadrilateral","hexahedron"]);
                d=mesh.NDims; xi=samplePoints(d,tensor);
                for k=0:1
                    H=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(type,k+1));
                    W=mdemat.common.fem.Space(mesh,mdemat.common.fem.nedelecFirstElement(type,k));
                    V=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement(type,k));
                    Q=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(type,k,conformity="L2"));
                    scalar=@(X) sum(X.^3,1);
                    gradient=@(X) 3*X.^2;
                    h=mdemat.common.fem.interpolateCochain(H,scalar);
                    w=mdemat.common.fem.interpolateCochain(W,gradient);
                    gradH=mdemat.common.fem.evaluateGradient(H,h,xi);
                    test.verifyEqual(reshape(gradH,d,size(xi,2)), ...
                        reshape(mdemat.common.fem.evaluateField(W,w,xi),d,size(xi,2)),AbsTol=3e-9);
                    field=@(X) X.^3;
                    div=@(X) 3*sum(X.^2,1);
                    v=mdemat.common.fem.interpolateCochain(V,field);
                    q=mdemat.common.fem.interpolateCochain(Q,div);
                    test.verifyEqual(mdemat.common.fem.evaluateDivergence(V,v,xi), ...
                        mdemat.common.fem.evaluateField(Q,q,xi),AbsTol=3e-9);
                    if d==2
                        source=@(X) [0*X(1,:,:);X(1,:,:).^3];
                        curl=@(X) 3*X(1,:,:).^2;
                        target=Q;
                    else
                        source=@(X) [0*X(1,:,:);0*X(1,:,:);X(1,:,:).^3+X(2,:,:).^3];
                        curl=@(X) [3*X(2,:,:).^2;-3*X(1,:,:).^2;0*X(1,:,:)];
                        target=V;
                    end
                    w=mdemat.common.fem.interpolateCochain(W,source);
                    q=mdemat.common.fem.interpolateCochain(target,curl);
                    test.verifyEqual(mdemat.common.fem.evaluateCurl(W,w,xi), ...
                        mdemat.common.fem.evaluateField(target,q,xi),AbsTol=3e-9);
                end
            end
        end

        function cochainH1UsesEdgeMomentsRatherThanOrdinaryNodalSamples(test)
            mesh=mdemat.data.mesh.Grid({[0,1],[0,1]});
            H=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("quadrilateral",2));
            source=@(X) X(1,:,:).^4;
            c=mdemat.common.fem.interpolateCochain(H,source);
            nodal=mdemat.common.fem.interpolateField(H,source);
            test.verifyGreaterThan(norm(c-nodal),1e-3);
            polynomial=@(X) (1+X(1,:,:)).*(1+X(2,:,:).^2);
            exact=mdemat.common.fem.interpolateCochain(H,polynomial);
            xi=samplePoints(2,true); g=H.cellGeometry(1);
            test.verifyEqual(mdemat.common.fem.evaluateField(H,exact,xi), ...
                polynomial(g.Origin+g.Jacobian*xi),AbsTol=3e-13);
        end
    end
end

function cases=vectorCases()
cases={};
for type=["triangle","tetrahedron","quadrilateral","hexahedron"]
    switch type
        case "triangle", rt=[3,8]; n1=[3,8];
        case "tetrahedron", rt=[4,15]; n1=[6,20];
        case "quadrilateral", rt=[4,12]; n1=[4,12];
        case "hexahedron", rt=[6,36]; n1=[12,54];
    end
    for k=0:1
        cases(end+1,:)={"RaviartThomas",type,k,rt(k+1)}; %#ok<AGROW>
        cases(end+1,:)={"NedelecFirst",type,k,n1(k+1)}; %#ok<AGROW>
    end
    if any(type==["triangle","tetrahedron"])
        if type=="triangle", n=[6,12]; else, n=[12,30]; end
        for p=1:2
            cases(end+1,:)={"BrezziDouglasMarini",type,p,n(p)}; %#ok<AGROW>
            cases(end+1,:)={"NedelecSecond",type,p,n(p)}; %#ok<AGROW>
        end
    end
end
end

function e=makeElement(family,type,degree)
switch family
    case "RaviartThomas", e=mdemat.common.fem.raviartThomasElement(type,degree);
    case "BrezziDouglasMarini", e=mdemat.common.fem.brezziDouglasMariniElement(type,degree);
    case "NedelecFirst", e=mdemat.common.fem.nedelecFirstElement(type,degree);
    case "NedelecSecond", e=mdemat.common.fem.nedelecSecondElement(type,degree);
end
end

function mesh=makeMesh(type)
switch type
    case "triangle"
        mesh=mdemat.data.mesh.Triangulation([.2,-.1;1.9,.3;.6,1.2],[1,2,3]);
    case "tetrahedron"
        mesh=mdemat.data.mesh.Triangulation([.2,-.1,.3;1.9,.3,.2;.6,1.2,.4;.1,.2,1.5],1:4);
    case "quadrilateral", mesh=mdemat.data.mesh.Grid({[-.3,1.7],[.2,1.1]});
    case "hexahedron", mesh=mdemat.data.mesh.Grid({[-.3,1.7],[.2,1.1],[-.4,.8]});
end
end

function xi=samplePoints(d,tensor)
if tensor, xi=[-.31,.07,.28;.22,-.13,.33;-.17,.24,-.29];
else, xi=[.11,.21,.37;.19,.13,.22;.17,.09,.12]; end
xi=xi(1:d,:);
end

function V=polynomialField(X,family,degree,tensor)
d=size(X,1); V=zeros(size(X));
if any(family==["BrezziDouglasMarini","NedelecSecond"])
    V=1+X.^degree;
elseif tensor
    for component=1:d
        if family=="RaviartThomas", powers=degree*ones(1,d); powers(component)=degree+1;
        else, powers=(degree+1)*ones(1,d); powers(component)=degree; end
        value=ones(size(X(1,:,:)));
        for j=1:d, value=value.*X(j,:,:).^powers(j); end
        V(component,:,:)=1+value;
    end
elseif family=="RaviartThomas"
    V=1+X.*X(1,:,:).^degree;
else
    V(1,:,:)=-X(2,:,:).*X(1,:,:).^degree;
    V(2,:,:)=X(1,:,:).^(degree+1);
    V=1+V;
end
end

function F=twoFields(V)
F=cat(4,V,(1+2i)*V);
end

function [V,G]=directPolynomials(E,C,X)
nc=size(C,3); d=size(X,1); nq=size(X,2);
V=zeros(nc,d,nq); G=zeros(nc,d,d,nq);
for candidate=1:nc
    for component=1:d
        for row=1:size(E,1)
            for q=1:nq
                V(candidate,component,q)=V(candidate,component,q)+C(row,component,candidate)*prod(X(:,q).'.^E(row,:));
                for derivative=1:d
                    alpha=E(row,:);
                    if alpha(derivative)==0, continue; end
                    factor=alpha(derivative); alpha(derivative)=alpha(derivative)-1;
                    G(candidate,component,derivative,q)=G(candidate,component,derivative,q)+C(row,component,candidate)*factor*prod(X(:,q).'.^alpha);
                end
            end
        end
    end
end
end

function c=curlOfGradient(G)
c=[G(3,2)-G(2,3);G(1,3)-G(3,1);G(2,1)-G(1,2)];
end
