classdef TestUnifiedSamplingBridge < matlab.unittest.TestCase
    methods (Test)
        function positiveSimplexQuadratureHasIndependentPhysicalMoments(test)
            for d=2:3
                if d==2
                    vertices=[2,-1;3.4,-0.7;2.2,0.8];type="triangle";
                else
                    vertices=[2,-1,0.3;3.2,-0.8,0.4;2.1,0.5,0.7;1.9,-0.9,1.8];type="tetrahedron";
                end
                mesh=mdemat.data.mesh.Triangulation(vertices,1:d+1);
                space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(type,2));
                plan=mdemat.common.fem.samplingPlan(space,5);v=vertices.';
                volume=abs(det(v(:,2:end)-v(:,1)))/factorial(d);
                first=mean(v,2)*volume;
                second=(sum(v.^2,2)+sum(v,2).^2)*volume/((d+1)*(d+2));
                test.verifyGreaterThan(min(plan.Weights),0);
                test.verifyEqual(sum(plan.Weights),volume,AbsTol=2e-13);
                test.verifyEqual(plan.Coordinates*plan.Weights.',first,AbsTol=3e-13);
                test.verifyEqual((plan.Coordinates.^2)*plan.Weights.',second,AbsTol=5e-13);
                one=mdemat.common.fem.samplingPlan(space,1);
                test.verifyEqual(sum(one.Weights),volume,AbsTol=2e-14);
                test.verifyEqual(one.Coordinates*one.Weights.',first,AbsTol=3e-14);
            end
        end

        function centeredTriangulationIntervalsSampleTheActualPhysicalCells(test)
            mesh=mdemat.data.mesh.Triangulation([2;2.7;4],[1,2;2,3]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",2));
            c=mdemat.common.fem.interpolateField(space,@(X)X(1,:,:).^2);
            plan=mdemat.common.fem.samplingPlan(space,5);
            values=mdemat.common.fem.sampleField(space,c,plan);
            test.verifyEqual(values,plan.Coordinates.^2,AbsTol=3e-13);
            test.verifyGreaterThan(min(plan.Coordinates),2);test.verifyLessThan(max(plan.Coordinates),4);
            test.verifyEqual(sum(plan.Weights),2,AbsTol=2e-14);
            test.verifyEqual(values*plan.Weights.',56/3,AbsTol=5e-13);
        end

        function h2SamplingUsesThePhysicalJetBasisOnSkewCells(test)
            mesh=mdemat.data.mesh.Triangulation([0.2,-0.3;1.6,0.1;0.4,1.3],[1,2,3]);
            jet=struct('Value',@(X)X(1,:,:).^2.*X(2,:,:).^2, ...
                'Gradient',@plateGradient,'Hessian',@plateHessian);
            for element={mdemat.common.fem.bellElement(),mdemat.common.fem.argyrisElement()}
                space=mdemat.common.fem.Space(mesh,element{1});c=mdemat.common.fem.interpolateField(space,jet);
                p=mdemat.common.fem.samplingPlan(space,5);values=mdemat.common.fem.sampleField(space,c,p);
                expected=p.Coordinates(1,:).^2.*p.Coordinates(2,:).^2;
                test.verifyEqual(values,expected,AbsTol=4e-12);
                display=mdemat.common.fem.interiorSamplingPlan(space,4);
                fields=mdemat.common.fem.sampleFields(space,struct('U',c),struct('U',1),display);
                test.verifyEqual(fields.U.Values,display.Coordinates(1,:).^2.*display.Coordinates(2,:).^2,AbsTol=4e-12);
            end
        end

        function vectorComponentsAndCoefficientFieldsHaveSeparateAxes(test)
            space=vectorSpace();field=@vectorFields;
            c=mdemat.common.fem.interpolateField(space,field);
            plan=mdemat.common.fem.samplingPlan(space,4);x=plan.Coordinates;
            values=mdemat.common.fem.sampleField(space,c,plan);
            test.verifySize(values,[2,size(x,2),2]);
            test.verifyEqual(values(:,:,1),[1+x(1,:);2-x(2,:)],AbsTol=3e-13);
            test.verifyEqual(values(:,:,2),[3*x(1,:);-x(2,:)],AbsTol=3e-13);
            display=mdemat.common.fem.interiorSamplingPlan(space,3);
            fields=mdemat.common.fem.sampleFields(space,struct('U',c),struct('U',[2,3]),display);
            view=fields.U;x=display.Coordinates;
            test.verifyEqual(view.Values,[2-x(2,:);3*x(1,:)],AbsTol=4e-13);
            test.verifyEqual(view.ComponentIds,[2,3]);test.verifyEqual(view.ValueShape,2);test.verifyEqual(view.FieldCount,2);
            reference=mdemat.custom.execution.plotReferenceFields(space,struct('U',field),struct('U',[2,3]),display,[]);
            test.verifyEqual(reference.U.Values,view.Values,AbsTol=4e-13);
            test.verifyEqual(reference.U.Connectivity,view.Connectivity);
        end

        function sameSizeShiftedOrForeignSpacesCannotReusePlans(test)
            e=mdemat.common.fem.lagrangeElement("interval",2);
            first=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2),e);
            shifted=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([2,3],2),e);
            clone=mdemat.common.fem.Space(first.Mesh,e);plan=mdemat.common.fem.samplingPlan(first,3);
            c=ones(first.NGlobalDofs,1);
            test.verifyError(@()mdemat.common.fem.sampleField(shifted,c,plan),'mdemat:analysis:SamplingIdentity');
            test.verifyError(@()mdemat.common.fem.sampleField(clone,c,plan),'mdemat:analysis:SamplingIdentity');
            wrong=plan;wrong.Nodes(1)=wrong.Nodes(1)+0.01;
            test.verifyError(@()mdemat.common.fem.sampleField(first,c,wrong),'mdemat:analysis:SamplingIdentity');
            wrong=plan;wrong.Weights(1)=2*wrong.Weights(1);
            test.verifyError(@()mdemat.common.fem.sampleField(first,c,wrong),'mdemat:analysis:SamplingIdentity');
        end

        function displayTrianglesKeepCellConnectivityAndDuplicateTraces(test)
            mesh=patchMesh();e=mdemat.common.fem.lagrangeElement("triangle",0,conformity="L2");
            space=mdemat.common.fem.Space(mesh,e);plan=mdemat.common.fem.interiorSamplingPlan(space,3);
            fields=mdemat.common.fem.sampleFields(space,struct('U',[1;2]),struct('U',1),plan);view=fields.U;
            for k=1:size(view.Connectivity,1)
                test.verifyEqual(numel(unique(view.ElementIds(view.Connectivity(k,:)))),1);
            end
            point=[1/3;2/3];duplicates=find(max(abs(view.Coordinates-point),[],1)<1e-14);
            test.verifyEqual(numel(duplicates),2);test.verifyEqual(sort(view.Values(duplicates)),[1,2],AbsTol=2e-14);
            test.verifyEqual(sort(view.ElementIds(duplicates)),[1,2]);
            % Two disconnected triangles leave a genuine gap in the display.
            gap=mdemat.data.mesh.Triangulation([0,0;1,0;0,1;3,0;4,0;3,1],[1,2,3;4,5,6]);
            s=mdemat.common.fem.Space(gap,e);p=mdemat.common.fem.interiorSamplingPlan(s,2);
            for k=1:size(p.Connectivity,1)
                xx=p.Coordinates(1,p.Connectivity(k,:));test.verifyLessThanOrEqual(max(xx)-min(xx),1+eps);
            end
        end

        function closedCompiledGridFillsItsDomainWithoutJoiningDgTraces(test)
            mesh=mdemat.data.mesh.Grid({[2,2.2,3.7],[-4,-3.3,-1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,1,representation="nodal"));
            plan=mdemat.common.fem.interiorSamplingPlan(space,[3,4],closedCells=true);
            test.verifyFalse(isfield(plan,'Axes'));
            test.verifyEqual(min(plan.Coordinates,[],2),[2;-4],AbsTol=2e-14);
            test.verifyEqual(max(plan.Coordinates,[],2),[3.7;-1],AbsTol=2e-14);
            area=0;
            for f=1:size(plan.Connectivity,1)
                ids=plan.Connectivity(f,:);x=plan.Coordinates(:,ids);
                test.verifyEqual(numel(unique(plan.PointElementIds(ids))),1);
                area=area+polyarea(x(1,:),x(2,:));
            end
            test.verifyEqual(area,(3.7-2)*3,AbsTol=5e-14);
            c=zeros(space.NGlobalDofs,1);
            for e=1:space.NMeshElements,c(space.dofIndices(e))=e;end
            fields=mdemat.common.fem.sampleFields(space,struct('U',c),struct('U',1),plan);
            test.verifyEqual(fields.U.Values,double(plan.PointElementIds),AbsTol=2e-14);
            interface=find(max(abs(plan.Coordinates-[2.2;-3.3]),[],1)<2e-14);
            test.verifyNumElements(interface,4);
            test.verifyEqual(sort(fields.U.Values(interface)),1:4,AbsTol=2e-14);
            % The opt-in representation does not silently replace the old
            % public interior tensor ordering used by custom callbacks.
            original=mdemat.common.fem.interiorSamplingPlan(space,[3,4]);
            test.verifyTrue(isfield(original,'Axes'));
            test.verifyGreaterThan(min(original.Coordinates(1,:)),2);
            test.verifyLessThan(max(original.Coordinates(2,:)),-1);
        end

        function nestedNativeSharedDofsUseCanonicalGatherAtCommonPoints(test)
            e=mdemat.common.fem.lagrangeElement("interval",2);
            coarse=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,0.3,1]}),e);
            fine=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,0.15,0.3,0.65,1]}),e);
            c=mdemat.common.fem.interpolateField(coarse,@(X)X(1,:,:).^2);
            f=mdemat.common.fem.interpolateField(fine,@(X)1+X(1,:,:).^2);
            p=mdemat.common.fem.nestedSamplingPlan(fine,coarse,5);
            a=mdemat.common.fem.sampleField(fine,f,p.FinePlan,valueLayout="componentsFirst");
            b=mdemat.common.fem.sampleField(coarse,c,p.CoarsePlan,valueLayout="componentsFirst");
            test.verifyEqual(a-b,ones(size(a)),AbsTol=8e-14);
            test.verifyEqual(sum(p.Weights),1,AbsTol=2e-14);
            test.verifyEqual(p.FineDofIndices,reshape(fine.dofIndices(p.FineElementIndices),[],1));
            test.verifyLessThan(fine.NGlobalDofs,numel(p.FineDofIndices));
        end

        function standardAssessmentUsesPhysicalVectorComponents(test)
            space=vectorSpace();reference=@(X)cat(1,1+X(1,:,:),2-X(2,:,:));
            c=mdemat.common.fem.interpolateField(space,@(X)reference(X)+[1;2]);
            state=mdemat.custom.execution.SpatialState(space);state.Dofs.U=c;
            scheme=mdemat.custom.execution.Scheme();
            scheme.setObservation('analysis',struct('PointsPerDimension',4,'Components',struct('U',[1,2]), ...
                'Exacts',struct('U',reference),'Reductions',struct('U',struct('x',{{'L2'}},'v',''))));
            observations=mdemat.custom.execution.assessState(scheme,state);
            test.verifyEqual([observations.Error],[1,2],AbsTol=8e-13);
            test.verifyEqual([observations.ComponentIds],[1,2]);
        end

        function tetrahedronDisplayDeclaresAnHonestPointCapability(test)
            mesh=mdemat.data.mesh.Triangulation([0,0,0;1,0,0;0,1,0;0,0,1],[1,2,3,4]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("tetrahedron",1));
            p=mdemat.common.fem.interiorSamplingPlan(space,2);
            test.verifyEqual(p.DisplayKind,"points");test.verifyFalse(isfield(p,'Axes'));test.verifyFalse(isfield(p,'Connectivity'));
            c=mdemat.common.fem.interpolateField(space,@(X)sum(X,1));
            views=mdemat.common.fem.sampleFields(space,struct('U',c),struct('U',1),p);
            test.verifyEqual(views.U.Values,sum(p.Coordinates,1),AbsTol=2e-14);
        end
    end
end
function mesh=patchMesh()
mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1;1,1],[1,2,3;2,4,3]);
end
function space=vectorSpace()
space=mdemat.common.fem.Space(patchMesh(),mdemat.common.fem.brezziDouglasMariniElement("triangle",1));
end
function values=vectorFields(X)
values=cat(4,cat(1,1+X(1,:,:),2-X(2,:,:)),cat(1,3*X(1,:,:),-X(2,:,:)));
end
function G=plateGradient(X)
nq=size(X,2);ne=size(X,3);x=X(1,:,:);y=X(2,:,:);G=zeros(1,2,nq,ne);
G(1,1,:,:)=reshape(2*x.*y.^2,1,1,nq,ne);G(1,2,:,:)=reshape(2*x.^2.*y,1,1,nq,ne);
end
function H=plateHessian(X)
nq=size(X,2);ne=size(X,3);x=X(1,:,:);y=X(2,:,:);H=zeros(1,2,2,nq,ne);
H(1,1,1,:,:)=reshape(2*y.^2,1,1,1,nq,ne);H(1,2,2,:,:)=reshape(2*x.^2,1,1,1,nq,ne);
H(1,1,2,:,:)=reshape(4*x.*y,1,1,1,nq,ne);H(1,2,1,:,:)=reshape(4*x.*y,1,1,1,nq,ne);
end
