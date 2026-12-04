classdef TestUnifiedDgConsumers < matlab.unittest.TestCase
    methods (Test)
        function methodDirectionPreservesDeterministicDefaults(test)
            for d=1:3
                grid=mdemat.data.mesh.Grid.uniform(repmat([0,1],1,d),ones(1,d));
                test.verifyEqual(mdemat.custom.dg.chooseFluxDirection(grid),ones(d,1)/sqrt(d));
            end
            mesh=mdemat.data.mesh.Triangulation([0,0;1.3,.1;.2,.9],[1,2,3]);
            expected=cos((1:2).'*(1+sqrt(2)))+sin((1:2).'*(1+sqrt(3)));
            expected=expected/norm(expected);
            actual=mdemat.custom.dg.chooseFluxDirection(mesh);
            test.verifyEqual(actual,expected,AbsTol=1e-15);
            vertices=mesh.Vertices;
            for edge=[1,2;2,3;3,1].'
                tangent=(vertices(edge(2),:)-vertices(edge(1),:)).';
                normal=[tangent(2);-tangent(1)]/norm(tangent);
                test.verifyGreaterThan(abs(normal.'*actual),128*eps);
            end
        end

        function globalCoefficientPagesRespectNoncontiguousRepeatedSelection(test)
            vector=reshape(1:18,2,9); tensor=reshape(1:36,2,2,9); ids=[9,2,7,2];
            test.verifyEqual(mdemat.custom.dg.cellCoefficientPages(vector,2,9,ids),vector(:,ids));
            test.verifyEqual(mdemat.custom.dg.cellCoefficientPages(tensor,[2,2],9,ids),tensor(:,:,ids));
            test.verifyEqual(mdemat.custom.dg.cellCoefficientPages([2;3],2,9,ids),[2;3]);
            test.verifyError(@()mdemat.custom.dg.cellCoefficientPages(vector(:,1:4),2,9,ids), ...
                'mdemat:dg:CoefficientPages');
        end

        function piecewiseUpwindMatchesIndependentFiniteVolumeOracle(test)
            [space,axes]=constantDgSpace(); ne=space.NMeshElements; ids=1:ne;
            velocity=[1+ids/10;(-1).^ids.*(.2+ids/13)];
            bias=[(-1).^ids;(-1).^floor(ids/2)];
            assembly=mdemat.custom.dg.UpwindAssembly(space,'dirichlet');
            actual=assembly.assembleMatrix(velocity,bias);
            load=assembly.assembleVector(velocity,bias,@(X)3*ones(1,size(X,2)));
            expected=zeros(ne); expectedLoad=zeros(ne,1);
            for iy=1:3
                for ix=1:3
                    cell=ix+3*(iy-1); multi=[ix,iy];
                    for axis=1:2
                        for sign=[-1,1]
                            flux=sign*velocity(axis,cell)/diff(axes{axis}(multi(axis)+(0:1)));
                            neighbor=multi; neighbor(axis)=neighbor(axis)+sign;
                            if sign*bias(axis,cell)>=0
                                expected(cell,cell)=expected(cell,cell)+flux;
                            elseif all(neighbor>=1 & neighbor<=3)
                                other=neighbor(1)+3*(neighbor(2)-1);
                                expected(cell,other)=expected(cell,other)+flux;
                            else
                                expectedLoad(cell)=expectedLoad(cell)+3*flux;
                            end
                        end
                    end
                end
            end
            test.verifyEqual(full(actual),expected,AbsTol=3e-13);
            test.verifyEqual(full(load),expectedLoad,AbsTol=3e-13);
        end

        function piecewiseAdjointTensorMatchesIndependentFaceOracle(test)
            [space,axes]=constantDgSpace(); ne=space.NMeshElements;
            tensor=zeros(2,2,ne);
            for cell=1:ne
                tensor(:,:,cell)=[1+cell/10,.2-cell/33;-.1+cell/70,2-cell/31];
            end
            % This oracle is A_K*grad(u): both traces use the local A_K.
            assembly=mdemat.custom.dg.AdjointAssembly(space,'dirichlet',{'','central';'central',''}, ...
                differentialForm="advective");
            actual=assembly.assemblePair(tensor);
            load=assembly.assembleBoundaryPair(tensor,@(X)3*ones(1,size(X,2)));
            expected=zeros(ne,ne,2); expectedLoad=zeros(ne,2);
            for iy=1:3
                for ix=1:3
                    cell=ix+3*(iy-1); multi=[ix,iy];
                    for axis=1:2
                        for sign=[-1,1]
                            flux=sign*tensor(:,axis,cell)/diff(axes{axis}(multi(axis)+(0:1)));
                            neighbor=multi; neighbor(axis)=neighbor(axis)+sign;
                            for component=1:2
                                if all(neighbor>=1 & neighbor<=3)
                                    other=neighbor(1)+3*(neighbor(2)-1);
                                    expected(cell,cell,component)=expected(cell,cell,component)+flux(component)/2;
                                    expected(cell,other,component)=expected(cell,other,component)+flux(component)/2;
                                else
                                    expectedLoad(cell,component)=expectedLoad(cell,component)+3*flux(component);
                                end
                            end
                        end
                    end
                end
            end
            for component=1:2
                test.verifyEqual(full(actual{2,1}{component}),expected(:,:,component),AbsTol=3e-13);
                test.verifyEqual(full(load{2,1}{component}),expectedLoad(:,component),AbsTol=3e-13);
            end
        end

        function canonicalBoundaryPlansResolveLegacyFaceNumbers(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,.8,1],[0,.4,1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2, 0));
            multi=mesh.AllElementMultiIndices;
            for face=1:4
                axis=ceil(face/2); upper=mod(face,2)==0; position=1+upper*(mesh.Resolution(axis)-1);
                ids=find(multi(:,axis)==position);
                plan=mdemat.custom.dg.boundaryFacePlan(space,face);
                normal=zeros(2,1);normal(axis)=2*upper-1;
                test.verifyEqual(plan.Elements,ids);
                test.verifyEqual(plan.Normals,repmat(normal,1,numel(ids)),AbsTol=1e-15);
                test.verifyEqual(plan.DofIndices,space.dofIndices(ids));
            end
            mesh=mdemat.data.mesh.Triangulation([.2,-.1;1.9,.3;.6,1.2],[1,2,3]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",1,conformity="L2"));
            facets=mesh.facetIncidence();
            for face=1:3
                plan=mdemat.custom.dg.boundaryFacePlan(space,face);
                test.verifyEqual(sort(facets.VertexIds{plan.FacetIds}),setdiff(1:3,face));
                test.verifyGreaterThan(plan.Normals.'*(mean(mesh.Vertices(setdiff(1:3,face),:),1)-mean(mesh.Vertices,1)).',0);
            end
        end

        function limiterPreservesTrueNodalMeanAndPositiveSamples(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1],1:3);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("triangle",2,conformity="L2"));
            original=mdemat.common.fem.interpolateField(space,@(X)X(1,:,:)+X(2,:,:)-.3);
            test.verifyNotEqual(original(1),2/3-.3);
            [limited,info]=mdemat.custom.dg.limitPositiveDensity(space,original);
            [xi,w]=mdemat.common.fem.referenceRule("triangle",8);
            U=reshape(mdemat.common.fem.evaluateField(space,limited,xi),1,[]);
            test.verifyEqual(w*U.'/sum(w),2/3-.3,AbsTol=2e-13);
            test.verifyEqual(info.OriginalMeans,2/3-.3,AbsTol=2e-13);
            % The limiter promises its own declared quadrature points.
            [xi,~]=mdemat.common.fem.referenceRule("triangle",6);
            samples=mdemat.common.fem.evaluateField(space,limited,xi);
            test.verifyGreaterThanOrEqual(min(samples(:)),-3e-13);
            negative=mdemat.common.fem.interpolateField(space,@(X)-1+0*X(1,:,:));
            test.verifyEqual(mdemat.custom.dg.limitPositiveDensity(space,negative),zeros(size(negative)),AbsTol=1e-14);
        end

        function modalLimiterRetainsHistoricalMonicLegendreResult(test)
            mesh=mdemat.data.mesh.Grid({[0,.2,1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(1, 2));
            C=[1,.7;4,-3;2,1]; x=space.Element.Volume.Nodes;
            samples=[ones(size(x));x;x.^2-1/12].'*C;
            minimum=min(samples,[],1); factor=min(1,C(1,:)./(C(1,:)-minimum));
            expected=C;expected(2:end,:)=expected(2:end,:).*factor;
            limited=mdemat.custom.dg.limitPositiveDensity(space,C(:));
            test.verifyEqual(limited,expected(:),AbsTol=3e-13);
        end
    end
end

function [space,axes]=constantDgSpace()
axes={[0,.2,.7,1],[0,.4,.9,1.7]};
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid(axes), ...
    mdemat.common.fem.orthotopeExpansion(2, 0));
end
