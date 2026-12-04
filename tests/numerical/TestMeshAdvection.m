classdef TestMeshAdvection < matlab.unittest.TestCase
    % Conservative transport identities on actual Cartesian/simplex meshes.
    methods (TestClassSetup)
        function methodFixtures(test)
            root=fileparts(fileparts(mfilename('fullpath')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'unit','fixtures','methods')));
        end
    end
    methods (Test)
        function upwindAndSlRunBothMeshFamiliesWithActualInflowTimes(test)
            spaces=twoDimensionalSpaces();velocity=[.7;-.2];final=.04;
            initial=@(x) 1+x(1,:)+2*x(2,:);
            exact=@(x,t) initial(x)-.3*t;
            problem=mdemat.application.hyperbolic.advectionProblem(velocity,initial, ...
                boundaryType="dirichlet",boundaryValue=exact);
            for k=1:numel(spaces)
                for method=["uwdg","sldg"]
                    [solution,report]=mdemat.application.hyperbolic.solveAdvection( ...
                        problem,spaces{k},mdemat.common.dae.structured.BeIntegrator(final), ...
                        method=method,dt=.02);
                    test.verifyTrue(report.Time.Completed);
                    test.verifyEqual(solution.U,spaces{k}.fit(@(x) exact(x,final)),AbsTol=4e-10);
                end
            end
        end

        function periodicSimplexOverlapConservesMassAndContractsTheL2Norm(test)
            mesh=skewBox();mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1,0,1]));
            for degree=0:2
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",degree));
                assembly=mdemat.custom.sldg.SemiLagrangianAssembly(s,'periodic');
                T=assembly.assembleMatrix([.8;-.6],.37,0);one=s.fit(1);w=s.integrationWeights();
                test.verifyEqual(T*one,one,AbsTol=8e-11);
                test.verifyEqual(w.'*T,w.',AbsTol=8e-11);
                M=mdemat.common.fem.assembleMass(s);u=sin((1:s.NGlobalDofs).'/3);
                test.verifyLessThanOrEqual(real((T*u)'*M*(T*u)),real(u'*M*u)+8e-11);
                U=mdemat.custom.dg.UpwindAssembly(s,'periodic');D=U.assembleMatrix([.8;-.6]);
                test.verifyEqual(D*one,zeros(size(one)),AbsTol=8e-11);
                test.verifyEqual(w.'*D,zeros(size(w.')),AbsTol=8e-11);
                test.verifyGreaterThanOrEqual(real(u'*M*D*u),-8e-11);
            end
        end

        function nonuniformIntervalsMatchIndependentFiniteVolumeOverlap(test)
            line=mdemat.data.mesh.Triangulation([0;.2;.7;1],[1,2;2,3;3,4]);
            line.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(line,[0,1]));
            meshes={mdemat.data.mesh.Grid({[0,.2,.7,1]}),line};
            value=@(x) 1*(x(1,:)<.2)+2*(x(1,:)>=.2&x(1,:)<.7)+4*(x(1,:)>=.7);
            expected=@(x) 2.5*(x(1,:)<.2)+1.8*(x(1,:)>=.2&x(1,:)<.7)+(10/3)*(x(1,:)>=.7);
            for k=1:numel(meshes)
                s=mdemat.common.fem.Space(meshes{k},mdemat.common.fem.modalElement("interval",0));
                assembly=mdemat.custom.sldg.SemiLagrangianAssembly(s,'periodic');
                transferred=assembly.assembleMatrix(1,.1,0)*s.fit(value);
                test.verifyEqual(transferred,s.fit(expected),AbsTol=3e-12);
            end
        end

        function threeDimensionalSimplexTransferHandlesPeriodicLongDisplacements(test)
            mesh=cubeTetrahedra();mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1,0,1,0,1]));
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("tetrahedron",0));
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(s,'periodic');
            T=assembly.assembleMatrix([1.1;-2.2;3.15],1,0);
            reduced=assembly.assembleMatrix([.1;-.2;.15],1,0);
            test.verifyEqual(full(T),full(reduced),AbsTol=6e-12);
            one=s.fit(1);w=s.integrationWeights();
            test.verifyEqual(T*one,one,AbsTol=6e-12);
            test.verifyEqual(w.'*T,w.',AbsTol=6e-12);
            % A clipped 3D Q2 box needs 12 fan tetrahedra: its 8,748
            % integration points cross the internal 4,852-point table chunk.
            tensor=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.3,1],[0,1],[0,1]}), ...
                mdemat.common.fem.lagrangeElement("hexahedron",2,conformity="L2"));
            cartesian=mdemat.custom.sldg.SemiLagrangianAssembly(tensor,'periodic');
            Q=cartesian.assembleMatrix([.1;.2;.3],1,0);one=tensor.fit(1);w=tensor.integrationWeights();
            test.verifyEqual(Q*one,one,AbsTol=8e-11);
            test.verifyEqual(w.'*Q,w.',AbsTol=8e-11);
        end

        function convexInflowUsesTheFirstWallAndItsTimeEvenForLargeSteps(test)
            s=mdemat.common.fem.Space(skewBox(),mdemat.common.fem.modalElement("triangle",2));
            a=[2;1];from=.1;to=.9;
            initial=@(x) 2+x(1,:)+2*x(2,:)+.2*x(1,:).^2;
            exact=@(x,t) initial(x-a.*(t-from));
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(s,'dirichlet');
            T=assembly.assembleMatrix(a,to,from);
            b=assembly.assembleVector(a,to,from,@(x,varargin) exact(x,varargin{end}));
            test.verifyEqual(T*s.fit(initial)+b,s.fit(@(x) exact(x,to)),AbsTol=5e-10);
            reverse=assembly.assembleMatrix(a,from,to);
            lift=assembly.assembleVector(a,from,to,@(x,varargin) exact(x,varargin{end}));
            test.verifyEqual(reverse*s.fit(@(x) exact(x,to))+lift,s.fit(initial),AbsTol=5e-10);
        end

        function nonconvexInflowFailsExplicitlyButUpwindUsesTheActualBoundary(test)
            vertices=[0,0;1,0;1,.4;.4,.4;.4,1;0,1];
            mesh=mdemat.data.mesh.Triangulation(vertices,[1,2,4;2,3,4;1,4,6;4,5,6]);
            s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("triangle",1));
            sl=mdemat.custom.sldg.SemiLagrangianAssembly(s,'dirichlet');
            test.verifyError(@() sl.assembleVector([1;1],.2,0,@(x,varargin) ones(1,size(x,2))), ...
                'mdemat:sldg:NonconvexInflowDomain');
            upwind=mdemat.custom.dg.UpwindAssembly(s,'dirichlet');
            test.verifyEqual(upwind.assembleMatrix([1;1])*s.fit(1)+ ...
                upwind.assembleVector([1;1],[1;1],@(x) ones(1,size(x,2))), ...
                zeros(s.NGlobalDofs,1),AbsTol=3e-11);
        end

        function actualPolytopeStageAndFailedCandidatesRespectTheOwner(test)
            s=mdemat.common.fem.Space(skewBox(),mdemat.common.fem.modalElement("triangle",1));
            assembly=PolytopeTransferProbe(s,'dirichlet');
            T=assembly.assembleMatrix([1;0],.1,0);saved=assembly.VolumePieces;status=assembly.Status;
            test.verifyEqual(assembly.MatrixCalls,1);
            assembly.RejectNext=true;
            test.verifyError(@() assembly.assembleMatrix([1;0],.1,0),'mdemat:sldg:InvalidCandidate');
            test.verifyEqual(assembly.VolumePieces,saved);test.verifyEqual(assembly.Status,status);
            test.verifyEqual(assembly.assembleMatrix([1;0],.1,0),T,AbsTol=3e-12);
            test.verifyError(@() assembly.assembleVector([1;0],.1,0,@reenter), ...
                'mdemat:sldg:AssemblyRunning');
            assembly.reset();test.verifyEqual(assembly.Status,0);
            fast=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,2]), ...
                mdemat.common.fem.orthotopeExpansion(2,1));
            for space={s,fast}
                transport=mdemat.custom.sldg.SemiLagrangianAssembly(space{1},'dirichlet');
                transport.assembleVector([1;0],.1,0,@(x,varargin) ones(1,size(x,2)));
                test.verifyEqual(transport.Status,transport.ClipVectorMask);
                transport.assembleMatrix([1;0],.1,0);
                test.verifyEqual(transport.Status,bitor(transport.ClipVectorMask,transport.ClipMatrixMask));
            end
            function value=reenter(varargin)
                assembly.reset();value=0;
            end
        end

        function finalScalarFieldsAndHistoryAreValidatedBeforePublication(test)
            s=mdemat.common.fem.Space(skewBox(),mdemat.common.fem.modalElement("triangle",1));
            owner=AdvectionRecoveryProbe(s,mdemat.common.dae.structured.BeIntegrator(.01));
            p=mdemat.application.hyperbolic.advectionProblem([0;0],1);
            % The model is periodic, so the supplied simplex topology is paired.
            s.Mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(s.Mesh,[0,1,0,1]));
            for fault=["row","nan","fields","historyNaN","missing","historyEndpoint"]
                owner.Fault=fault;identifier='mdemat:application:InvalidCandidate';
                if startsWith(fault,"history")||fault=="missing",identifier='mdemat:advection:InvalidHistory';end
                test.verifyError(@() owner.solve(p,dt=.01,storeHistory=true),identifier);
                test.verifyEqual(owner.Status,"FAILED");test.verifyEmpty(fieldnames(owner.Solution));
                owner.Fault="";
                [solution,report,history]=owner.solve(p,dt=.01,storeHistory=true);
                test.verifyTrue(report.Time.Completed);
                test.verifyEqual(solution.U,s.fit(1),AbsTol=2e-12);
                test.verifyEqual(history.Coefficients(:,end),solution.U);
            end
        end
    end
end

function spaces=twoDimensionalSpaces()
grid=mdemat.data.mesh.Grid({[0,.2,.65,1],[0,.4,1]});
spaces={mdemat.common.fem.Space(grid,mdemat.common.fem.lagrangeElement("quadrilateral",1,conformity="L2")), ...
    mdemat.common.fem.Space(skewBox(),mdemat.common.fem.modalElement("triangle",1))};
end
function mesh=skewBox()
mesh=mdemat.data.mesh.Triangulation([0,0;1,0;1,1;0,1;.42,.57], ...
    [1,2,5;2,3,5;3,4,5;4,1,5]);
end
function mesh=cubeTetrahedra()
vertices=[0,0,0;1,0,0;0,1,0;1,1,0;0,0,1;1,0,1;0,1,1;1,1,1];
mesh=mdemat.data.mesh.Triangulation(vertices,[1,2,4,8;1,2,6,8;1,3,4,8;1,3,7,8;1,5,6,8;1,5,7,8]);
end
