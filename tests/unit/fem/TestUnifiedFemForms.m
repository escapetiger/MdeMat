classdef TestUnifiedFemForms < matlab.unittest.TestCase
    % Analytic integral/trace oracles, independent of the local contraction code.
    methods (Test)
        function triangleLinearMassAndDiffusionHaveAnalyticEntries(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;2,0;0,3],[1,2,3]);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",1));
            M=mdemat.common.fem.assembleMass(s);K=mdemat.common.fem.assembleStiffness(s);
            x=mdemat.common.fem.interpolateField(s,@(X) X(1,:,:));
            y=mdemat.common.fem.interpolateField(s,@(X) X(2,:,:));
            one=mdemat.common.fem.interpolateField(s,1);
            test.verifyEqual(full(one'*M*one),3,AbsTol=2e-12);
            test.verifyEqual(full(x'*M*y),1.5,AbsTol=2e-12);
            test.verifyEqual(full(x'*K*x),3,AbsTol=2e-12);
            test.verifyEqual(full(x'*K*y),0,AbsTol=2e-12);
            test.verifyEqual(full(one'*K*one),0,AbsTol=2e-12);
            local=full(M(s.dofIndices(1),s.dofIndices(1)));
            test.verifyEqual(sort(diag(local)),repmat(0.5,3,1),AbsTol=2e-12);
            test.verifyEqual(sort(local(~eye(3))),repmat(0.25,6,1),AbsTol=2e-12);
        end

        function reorderedCellCoefficientRecordsUseTheirActualIds(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,.7,1]});
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            coefficient=struct('Layout',"cell",'ElementIds',[3,1,2],'Values',reshape([7,2,5],1,1,3));
            M=mdemat.common.fem.assembleMass(s,coefficient=coefficient,elements=[3,1]);
            one=mdemat.common.fem.interpolateField(s,1);
            test.verifyEqual(full(one'*M*one),7*.3+2*.2,AbsTol=2e-12);
            reversed=mdemat.common.fem.assembleMass(s,coefficient=coefficient,elements=[1,3]);
            test.verifyEqual(full(M),full(reversed),AbsTol=2e-12);
            empty=mdemat.common.fem.assembleMass(s,elements=[]);
            test.verifySize(empty,[s.NGlobalDofs,s.NGlobalDofs]);test.verifyEqual(nnz(empty),0);
            test.verifyError(@() mdemat.common.fem.assembleMass(s,coefficient=struct('Layout',"cell",'ElementIds',[1,1],'Values',ones(1,1,2))), 'mdemat:fem:Coefficient');
        end

        function physicalEvaluationPreservesPointCellAndFieldAxes(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.7,1]}),mdemat.common.fem.lagrangeElement("interval",2));
            f=@(X) 1+X(1,:,:).^2;c=mdemat.common.fem.interpolateField(s,f);X=reshape([.8,.9,.05,.15],1,2,2);
            values=mdemat.common.fem.evaluateField(s,[c,2*c],X,elements=[3,1],coordinateSystem="physical");
            test.verifyEqual(values,cat(4,1+X.^2,2+2*X.^2),AbsTol=2e-11);
            gradient=mdemat.common.fem.evaluateGradient(s,c,X,elements=[3,1],coordinateSystem="physical");
            test.verifyEqual(reshape(gradient,1,2,2),2*X,AbsTol=2e-11);
            test.verifyError(@() mdemat.common.fem.evaluateField(s,c,2,elements=1,coordinateSystem="physical"),'mdemat:fem:OutsideCell');
            outside=mdemat.common.fem.evaluateField(s,c,2,elements=1,coordinateSystem="physical",outside="nan");test.verifyTrue(isnan(outside));
        end

        function rectangularComplexActionsAndAdjointsAgree(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            t=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            u=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",3));
            rho=@(X) 2+1i*X(1,:,:);
            M=mdemat.common.fem.assembleMass(t,u,coefficient=rho);
            x=reshape(1:u.NGlobalDofs,[],1)*(1+.3i);y=reshape(1:t.NGlobalDofs,[],1)*(1-.2i);
            forward=mdemat.common.fem.applyMass(t,u,x,coefficient=rho);
            adjoint=mdemat.common.fem.applyMass(t,u,y,coefficient=rho,action="adjoint");
            test.verifyEqual(forward,M*x,AbsTol=4e-12);test.verifyEqual(adjoint,M'*y,AbsTol=4e-12);
            test.verifyEqual(y'*forward,adjoint'*x,AbsTol=1e-10);
            K=mdemat.common.fem.assembleStiffness(t,u,coefficient=2+1i,reaction=1-2i);
            test.verifyEqual(mdemat.common.fem.applyStiffness(t,u,x,coefficient=2+1i,reaction=1-2i),K*x,AbsTol=2e-10);
            test.verifyEqual(mdemat.common.fem.applyStiffness(t,u,y,coefficient=2+1i,reaction=1-2i,action="adjoint"),K'*y,AbsTol=2e-10);
        end

        function tetrahedronVectorFormsRespectThreeDimensionalCurlAndMeasure(test)
            mesh=mdemat.data.mesh.Triangulation([0,0,0;1,0,0;0,1,0;0,0,1],[1,2,3,4]);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.nedelecFirstElement("tetrahedron",0));
            c=mdemat.common.fem.interpolateField(s,@(X) cat(1,X(3,:,:),0*X(1,:,:),-X(1,:,:)));
            M=mdemat.common.fem.assembleMass(s);K=mdemat.common.fem.assembleCurlCurl(s,coefficient=diag([2,3,4]));
            test.verifyEqual(c'*M*c,1/30,AbsTol=2e-11);test.verifyEqual(c'*K*c,2,AbsTol=2e-11);
            v=mdemat.common.fem.evaluateCurl(s,c,[.1;.2;.3]);test.verifyEqual(reshape(v,3,1),[0;2;0],AbsTol=2e-11);
            test.verifyEqual(mdemat.common.fem.applyCurlCurl(s,s,c,coefficient=diag([2,3,4])),K*c,AbsTol=2e-11);
            r=mdemat.common.fem.facetQuadrature(s);test.verifyEqual(sum(r.Boundary.Weights(:)),1.5+sqrt(3)/2,AbsTol=2e-11);
        end

        function constrainedActionsUseOnlyHomogeneousProlongations(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            t=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            u=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            bt=mdemat.common.fem.dirichletConstraints(t,find(t.Topology.Facets.IsBoundary).',5);
            bu=mdemat.common.fem.dirichletConstraints(u,find(u.Topology.Facets.IsBoundary).',7);
            A=mdemat.common.fem.assembleMass(t,u,coefficient=1+2i);R=bt.P'*A*bu.P;
            x=(1:size(bu.P,2)).'+1i;y=(1:size(bt.P,2)).'-2i;
            actual=mdemat.common.fem.applyMass(t,u,x,coefficient=1+2i,testConstraints=bt,trialConstraints=bu);
            adjoint=mdemat.common.fem.applyMass(t,u,y,coefficient=1+2i,testConstraints=bt,trialConstraints=bu,action="adjoint");
            test.verifyEqual(actual,R*x,AbsTol=2e-11);test.verifyEqual(adjoint,R'*y,AbsTol=2e-11);
        end

        function fullHessianRetainsTraceFreeQuadraticEnergy(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;2,0;.3,1],[1,2,3]);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.morleyElement());
            jet=quadraticJet();c=mdemat.common.fem.interpolateField(s,jet);
            H=mdemat.common.fem.assembleHessian(s);test.verifyEqual(real(c'*H*c),8,AbsTol=2e-10);
            test.verifyEqual(mdemat.common.fem.applyHessian(s,s,c),H*c,AbsTol=2e-10);
            v=mdemat.common.fem.evaluateHessian(s,c,[.2;.3]);
            test.verifyEqual(reshape(v,2,2),[2,0;0,-2],AbsTol=2e-10);
        end

        function boundaryQuadratureUsesIntrinsicMeasureAndOutwardNormals(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;2,0;0,3],[1,2,3]);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",1));
            r=mdemat.common.fem.facetQuadrature(s);b=r.Boundary;
            test.verifyEqual(sum(b.Weights(:)),5+sqrt(13),AbsTol=3e-12);
            total=zeros(2,1);flux=0;
            for k=1:numel(b.FacetIds)
                total=total+sum(b.Normals(:,:,k).*b.Weights(:,:,k),2);
                flux=flux+sum(sum(b.Coordinates(:,:,k).*b.Normals(:,:,k),1).*b.Weights(:,:,k));
            end
            test.verifyEqual(total,zeros(2,1),AbsTol=2e-12);test.verifyEqual(flux,6,AbsTol=3e-12);
            one=mdemat.common.fem.interpolateField(s,1);mass=mdemat.common.fem.assembleBoundaryMass(s);
            load=mdemat.common.fem.assembleBoundaryLoad(s,1);
            test.verifyEqual(full(one'*mass*one),5+sqrt(13),AbsTol=3e-12);
            test.verifyEqual(full(one'*load),5+sqrt(13),AbsTol=3e-12);
            test.verifyEqual(mdemat.common.fem.applyBoundaryMass(s,s,one),mass*one,AbsTol=3e-12);
        end

        function hdivDivergenceAndBoundaryFluxHavePhysicalUnits(test)
            mesh=squareMesh();s=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement("triangle",0));
            q=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",0));
            c=mdemat.common.fem.interpolateField(s,@(X) X);
            one=mdemat.common.fem.interpolateField(q,1);D=mdemat.common.fem.assembleDivergence(q,s);
            test.verifyEqual(full(one'*D*c),2,AbsTol=2e-11);
            trace=mdemat.common.fem.assembleBoundaryLoad(s,1,trace="normal");
            test.verifyEqual(full(c'*trace),2,AbsTol=2e-11);
            test.verifyEqual(mdemat.common.fem.applyDivergence(q,s,c),D*c,AbsTol=2e-11);
            z=(1:q.NGlobalDofs).'+1i;test.verifyEqual(mdemat.common.fem.applyDivergence(q,s,z,action="adjoint"),D'*z,AbsTol=2e-11);
        end

        function clampedStraightEdgeLeavesNormalNormalJetFree(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;2,0;.3,1],[1,2,3]);
            for factory={@mdemat.common.fem.bellElement,@mdemat.common.fem.argyrisElement}
                s=mdemat.common.fem.Space(mesh,factory{1}());
                facets=s.Topology.Facets;fid=find(cellfun(@(v) all(ismember(v,[1,2])),facets.VertexIds),1);
                c=mdemat.common.fem.interpolateField(s,normalSquareJet());
                bc=mdemat.common.fem.clampedConstraints(s,fid,0,0);
                test.verifyEqual(full(bc.Matrix*c),zeros(size(bc.Matrix,1),1),AbsTol=2e-9);
                z=bc.P\c;test.verifyEqual(bc.P*z,c,AbsTol=2e-9);
                test.verifyGreaterThan(norm(c),0);test.verifyGreaterThan(size(bc.P,2),0);
            end
        end

        function hermiteH1DirichletTraceLeavesNormalVertexDerivativeFree(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;2,0;.3,1],[1,2,3]);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.hermiteElement("triangle"));
            f=s.Topology.Facets;fid=find(cellfun(@(v) all(ismember(v,[1,2])),f.VertexIds),1);
            jet=struct('Value',@(X) X(2,:,:),'Gradient',@(X) cat(1,0*X(1,:,:),1+0*X(1,:,:)));
            c=mdemat.common.fem.interpolateField(s,jet);bc=mdemat.common.fem.dirichletConstraints(s,fid,0);
            test.verifyEqual(full(bc.Matrix*c),zeros(size(bc.Matrix,1),1),AbsTol=2e-10);
            test.verifyEqual(bc.P*(bc.P\c),c,AbsTol=2e-10);
        end

        function translatedMomentPeriodicConstraintsRetainDirectionTransforms(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[1,1]);
            for element={mdemat.common.fem.raviartThomasElement("quadrilateral",1),mdemat.common.fem.nedelecFirstElement("quadrilateral",1)}
                s=mdemat.common.fem.Space(mesh,element{1});f=s.Topology.Facets;left=[];right=[];
                for k=1:numel(f.IsBoundary)
                    x=s.Topology.Entities{2}(k).Vertices;
                    if all(abs(x(1,:))<1e-12),left=k;elseif all(abs(x(1,:)-1)<1e-12),right=k;end
                end
                bc=mdemat.common.fem.periodicConstraints(s,[right;left]);
                c=mdemat.common.fem.interpolateField(s,@(X) cat(1,1+X(2,:,:),2+0*X(2,:,:)));
                test.verifyEqual(full(bc.Matrix*c),zeros(size(bc.Matrix,1),1),AbsTol=2e-9);
            end
        end

        function curlAndAnisotropicHessianFormsUseAllPhysicalComponents(test)
            mesh=squareMesh();s=mdemat.common.fem.Space(mesh,mdemat.common.fem.nedelecFirstElement("triangle",1));
            c=mdemat.common.fem.interpolateField(s,@(X) cat(1,X(2,:,:),-X(1,:,:)));
            A=mdemat.common.fem.assembleCurlCurl(s,coefficient=2+1i);
            test.verifyEqual(c'*A*c,8+4i,AbsTol=2e-10);
            z=(1:s.NGlobalDofs).'+.2i;
            test.verifyEqual(mdemat.common.fem.applyCurlCurl(s,s,z,coefficient=2+1i),A*z,AbsTol=2e-9);
            test.verifyEqual(mdemat.common.fem.applyCurlCurl(s,s,z,coefficient=2+1i,action="adjoint"),A'*z,AbsTol=2e-9);
            scalar=mdemat.common.fem.Space(mesh,mdemat.common.fem.morleyElement());
            q=mdemat.common.fem.interpolateField(scalar,quadraticJet());C=zeros(2,2,2,2);C(1,1,1,1)=3;C(2,2,2,2)=2;
            H=mdemat.common.fem.assembleHessian(scalar,coefficient=C);
            test.verifyEqual(q'*H*q,20,AbsTol=2e-9);
        end

        function modalInterpolationAndMassSolveAreDistinctButExactForPolynomials(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.3,1]}),mdemat.common.fem.modalElement("interval",2));
            f=@(X) 1+2*X(1,:,:)+3*X(1,:,:).^2;
            c=mdemat.common.fem.interpolateField(s,f);b=mdemat.common.fem.assembleLoad(s,f);p=mdemat.common.fem.solveMass(s,b);
            test.verifyEqual(p,c,AbsTol=2e-11);
            r=mdemat.common.fem.cellQuadrature(s);v=mdemat.common.fem.evaluateField(s,c,r.ReferenceCoordinates);
            test.verifyEqual(reshape(v,size(r.Coordinates)),f(r.Coordinates),AbsTol=2e-11);
        end
    end
end
function mesh=squareMesh()
mesh=mdemat.data.mesh.Triangulation([0,0;1,0;1,1;0,1],[1,2,3;1,3,4]);
end
function jet=quadraticJet()
jet=struct('Value',@(X) X(1,:,:).^2-X(2,:,:).^2,'Gradient',@(X) cat(1,2*X(1,:,:),-2*X(2,:,:)), ...
    'Hessian',@(X) repmat([2,0;0,-2],1,1,size(X,2)));
end
function jet=normalSquareJet()
jet=struct('Value',@(X) X(2,:,:).^2,'Gradient',@(X) cat(1,0*X(1,:,:),2*X(2,:,:)), ...
    'Hessian',@(X) repmat([0,0;0,2],1,1,size(X,2)));
end
