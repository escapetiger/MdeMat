classdef TestSldgCartesianTransfer < matlab.unittest.TestCase
    % Exact weak transfers, physical duals and owner stages on nonuniform Grid.
    methods (TestClassSetup)
        function methodFixtures(test)
            root=fileparts(fileparts(mfilename('fullpath')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'fixtures','methods')));
        end
    end
    methods (Test)
        function highOrderCartesianTransferMatchesIndependentConvexClipping(test)
            cases={1,3,"modal";1,3,"nodal";2,2,"modal";2,2,"nodal";3,1,"modal"};
            for row=1:size(cases,1)
                d=cases{row,1};p=cases{row,2};representation=cases{row,3};
                grid=nonuniformGrid(d);types=["interval","quadrilateral","hexahedron"];
                if representation=="modal"
                    element=mdemat.common.fem.modalElement(types(d),p);
                else
                    element=mdemat.common.fem.lagrangeElement(types(d),p,conformity="L2");
                end
                space=mdemat.common.fem.Space(grid,element);velocity=(1:d).'.*(-1).^(1:d).'/7;
                actual=CartesianTransferProbe(space,'periodic');reference=CartesianTransferProbe(space,'periodic');
                reference.UsePolytope=true;
                T=actual.assembleMatrix(velocity,.31,-.17);
                oracle=reference.assembleMatrix(velocity,.31,-.17);
                test.verifyEqual(full(T),full(oracle),AbsTol=8e-11);
                test.verifyGreaterThan(actual.MatrixCalls,0);
                verifyPeriodicIdentities(test,space,T);
            end
        end

        function uniformAndExplicitAxesAgreeAfterTheirDeclaredMassSolves(test)
            affine=mdemat.data.mesh.Grid.uniform([-1,2,0,2],[3,2]);
            explicit=mdemat.data.mesh.Grid(affine.Vertices);
            elements={mdemat.common.fem.orthotopeExpansion(2,2), ...
                mdemat.common.fem.orthotopeExpansion(2,2,pattern="P"), ...
                mdemat.common.fem.orthotopeExpansion(2,2,representation="nodal")};
            for j=1:numel(elements)
                original=mdemat.custom.sldg.SemiLagrangianAssembly( ...
                    mdemat.common.fem.Space(affine,elements{j}),'periodic');
                current=mdemat.custom.sldg.SemiLagrangianAssembly( ...
                    mdemat.common.fem.Space(explicit,elements{j}),'periodic');
                referenceMass=original.assembleMatrix([.7;-.3],0,0);
                referenceMoments=original.assembleMatrix([.7;-.3],.43,0);
                transfer=current.assembleMatrix([.7;-.3],.43,0);
                test.verifyEqual(full(transfer),full(referenceMass\referenceMoments),AbsTol=8e-11);
                test.verifyEqual(current.assembleMatrix([.7;-.3],0,0),speye(current.Space.NGlobalDofs));
            end
        end

        function modalPatternAndNodalTransfersPreservePhysicalInvariants(test)
            for d=1:3
                p=2;if d==3,p=1;end
                elements={mdemat.common.fem.orthotopeExpansion(d,p), ...
                    mdemat.common.fem.orthotopeExpansion(d,p,pattern="P"), ...
                    mdemat.common.fem.orthotopeExpansion(d,p,representation="nodal")};
                for j=1:numel(elements)
                    space=mdemat.common.fem.Space(nonuniformGrid(d),elements{j});
                    assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
                    T=assembly.assembleMatrix((1:d).'/3,.7,0);
                    verifyPeriodicIdentities(test,space,T);
                    test.verifyEqual(assembly.VolumePieces.Mode,"cartesianOverlap");
                end
            end
        end

        function physicalHermiteDualsKeepTheirCellDependentUnits(test)
            % Endpoint derivatives are physical, so reference mass/basis reuse
            % across unequal cells would violate this independent oracle.
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.025,.13,.57,1]}), ...
                mdemat.common.fem.hermiteElement("interval"),conformity="L2");
            actual=CartesianTransferProbe(space,'periodic');reference=CartesianTransferProbe(space,'periodic');
            reference.UsePolytope=true;
            T=actual.assembleMatrix(-.83,.41,0);oracle=reference.assembleMatrix(-.83,.41,0);
            test.verifyEqual(full(T),full(oracle),AbsTol=8e-11);
            verifyPeriodicIdentities(test,space,T);
        end

        function polynomialInflowUsesPhysicalFirstWallAndEntryTime(test)
            for d=1:3
                space=mdemat.common.fem.Space(nonuniformGrid(d),mdemat.common.fem.orthotopeExpansion(d,2));
                velocity=(-1).^(1:d).'.*(1:d).'/2;from=.17;to=.83;
                initial=@polynomial;exact=@(X,t) polynomial(X-velocity.*(t-from));
                assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'dirichlet');
                T=assembly.assembleMatrix(velocity,to,from);
                lift=assembly.assembleVector(velocity,to,from,@(X,varargin) exact(X,varargin{end}));
                test.verifyEqual(T*space.fit(initial)+lift,space.fit(@(X)exact(X,to)),AbsTol=8e-11);
                reverse=assembly.assembleMatrix(velocity,from,to);
                lift=assembly.assembleVector(velocity,from,to,@(X,varargin) exact(X,varargin{end}));
                test.verifyEqual(reverse*space.fit(@(X)exact(X,to))+lift,space.fit(initial),AbsTol=8e-11);
            end
        end

        function translatedCoordinatesRetainCertifiedAffineAndExplicitCellWidths(test)
            % A proven affine Grid uses its declared scale, rather than the
            % rounded differences of large translated display vertices.
            for p=[0,2]
                element=mdemat.common.fem.modalElement("interval",p);
                origin=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],10),element);
                translated=mdemat.common.fem.Space( ...
                    mdemat.data.mesh.Grid.uniform([1e6,1e6+1],10),element);
                verifyTranslation(test,origin,translated,.173);
            end
            offsets=[1e6;-2e6];vertices={offsets(1)+[0,.025,.13,.57,1], ...
                offsets(2)+[0,.11,.65,2]};local=cell(1,2);
            for a=1:2,local{a}=vertices{a}-offsets(a);end
            % Explicit axes describe represented coordinates. Compare with
            % the same represented widths at the origin, not ideal decimals.
            for d=1:2
                element=mdemat.common.fem.orthotopeExpansion(d,2);
                origin=mdemat.common.fem.Space(mdemat.data.mesh.Grid(local(1:d)),element);
                translated=mdemat.common.fem.Space(mdemat.data.mesh.Grid(vertices(1:d)),element);
                verifyTranslation(test,origin,translated,(1:d).'/13);
            end
        end

        function longPeriodicStepsAndReverseTimeRespectEveryAxisPeriod(test)
            for d=1:3
                space=mdemat.common.fem.Space(nonuniformGrid(d),mdemat.common.fem.orthotopeExpansion(d,1));
                assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
                periods=diff(reshape(space.Mesh.BBox,2,[]),1,1).';small=(1:d).'/31;
                long=small+periods.*(7*(-1).^(1:d).');
                for timeDirection=[-1,1]
                    T=assembly.assembleMatrix(long,timeDirection,0);
                    reduced=assembly.assembleMatrix(small,timeDirection,0);
                    test.verifyEqual(full(T),full(reduced),AbsTol=8e-11);
                end
            end
        end

        function actualGridStageFailureRestoresTheAcceptedAssembly(test)
            element=ReferenceExpansionProbe(1,2);
            space=mdemat.common.fem.Space(nonuniformGrid(1),element);
            owner=CartesianTransferProbe(space,'dirichlet');
            T=owner.assembleMatrix(.7,.2,0);pieces=owner.VolumePieces;status=owner.Status;
            test.verifyGreaterThan(numel(element.Queries),0);
            test.verifyEqual(owner.MatrixCalls,1);owner.RejectNext=true;
            test.verifyError(@()owner.assembleMatrix(.7,.3,0),'mdemat:sldg:InvalidCandidate');
            test.verifyEqual(owner.VolumePieces,pieces);test.verifyEqual(owner.Status,status);
            test.verifyEqual(owner.assembleMatrix(.7,.2,0),T,AbsTol=3e-12);
            test.verifyError(@()owner.assembleVector(.7,.2,0,@reenter),'mdemat:sldg:AssemblyRunning');
            test.verifyEqual(owner.VolumePieces,pieces);test.verifyEqual(owner.Status,status);
            owner.reset();test.verifyEqual(owner.Status,0);
            function value=reenter(varargin)
                owner.reset();value=0;
            end
        end

        function applicationPublishesTheNonuniformAcceptedSolutionAndHistory(test)
            space=mdemat.common.fem.Space(nonuniformGrid(2),mdemat.common.fem.orthotopeExpansion(2,2));
            velocity=[.7;-.4];final=.12;initial=@polynomial;
            exact=@(X,t)initial(X-velocity*t);
            problem=mdemat.application.hyperbolic.advectionProblem(velocity,initial, ...
                boundaryType="dirichlet",boundaryValue=exact);
            [solution,report,history]=mdemat.application.hyperbolic.solveAdvection(problem,space, ...
                mdemat.common.dae.structured.BeIntegrator(final),method="sldg",dt=.04,storeHistory=true);
            test.verifyTrue(report.Time.Completed);
            test.verifyEqual(solution.Time,final,AbsTol=8*eps);
            test.verifyEqual(solution.U,space.fit(@(X)exact(X,final)),AbsTol=8e-11);
            test.verifyEqual(history.Coefficients(:,end),solution.U);
        end
    end
end

function mesh=nonuniformGrid(d)
axes={[-1,-.93,-.4,.7,2],[0,.11,.65,2],[.2,.8,1.2]};
mesh=mdemat.data.mesh.Grid(axes(1:d));
end

function value=polynomial(X)
% Tensor degree two, including mixed terms. Translation stays in each Q2.
value=1+sum(X.^2,1)+.3*prod(X,1);
end

function verifyPeriodicIdentities(test,space,T)
if space.Element.Family=="Hermite"
    one=space.fit(struct('Value',1,'Gradient',0,'Hessian',0));
else
    one=space.fit(1);
end
w=space.integrationWeights();M=mdemat.common.fem.assembleMass(space);
test.verifyEqual(T*one,one,AbsTol=8e-11);
test.verifyEqual(w.'*T,w.',AbsTol=8e-11);
u=sin((1:space.NGlobalDofs).'/3)+1i*cos((1:space.NGlobalDofs).'/7);
energy=real(u'*M*u);transported=T*u;
test.verifyLessThanOrEqual(real(transported'*M*transported),energy+8e-11*max(1,energy));
end

function verifyTranslation(test,origin,translated,velocity)
reference=mdemat.custom.sldg.SemiLagrangianAssembly(origin,'periodic');
actual=mdemat.custom.sldg.SemiLagrangianAssembly(translated,'periodic');
expected=reference.assembleMatrix(velocity,1,0);T=actual.assembleMatrix(velocity,1,0);
test.verifyEqual(full(T),full(expected),AbsTol=8e-11);
verifyPeriodicIdentities(test,translated,T);
end
