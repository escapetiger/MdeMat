classdef TestEllipticGrounding < matlab.unittest.TestCase
    % Physical grounding and compatibility, independent of diffusion's units.
    methods (Test)
        function smallReactionKeepsTheUngaugedPhysicalProblem(test)
            for tiny=[2^-30,2^-40]
                for family=["h1","dg"]
                    space=intervalSpace(family,1);
                    record=struct('Layout',"cell",'ElementIds',4:-1:1, ...
                        'Values',reshape(repmat(tiny,1,4),1,1,4));
                    values={tiny,@(X)tiny*ones(1,size(X,2)),record};
                    for k=1:numel(values)
                        reaction=values{k};linear=mdemat.common.linalg.DirectSolver(preconditioner="none");
                        owner=ellipticOwner(space,family,reaction,1,1,linear);
                        [actual,resolved]=solveGrounded(test,owner,linear,tiny,dirichletFacets=[]);
                        if resolved,verifyConstant(test,space,owner,actual,reaction,[],1);end
                    end
                end
            end
            verifyResolvableCoerciveFields(test);
        end
        function smallRobinKeepsTheUngaugedPhysicalProblem(test)
            for tiny=[2^-30,2^-40]
                for family=["h1","dg"]
                    space=intervalSpace(family,1);facets=find(space.Topology.Facets.IsBoundary).';
                    values={tiny,@(X)tiny*ones(1,size(X,2))};
                    for k=1:numel(values)
                        alpha=values{k};linear=mdemat.common.linalg.DirectSolver(preconditioner="none");
                        owner=ellipticOwner(space,family,0,alpha,1,linear);
                        [actual,resolved]=solveGrounded(test,owner,linear,0, ...
                            dirichletFacets=[],robinFacets=facets,robin=tiny);
                        if resolved,verifyConstant(test,space,owner,actual,0,facets,alpha);end
                    end
                end
            end
        end
        function genuineZeroIncludingCallbacksRetainsThePhysicalGauge(test)
            for family=["h1","dg"]
                space=intervalSpace(family,1);values={0,@(X)zeros(1,size(X,2))};
                for k=1:numel(values)
                    for j=1:numel(values)
                        facets=[];
                        if j>1,facets=find(space.Topology.Facets.IsBoundary).';end
                        owner=ellipticOwner(space,family,values{k},values{j});
                        [actual,report]=owner.solve(0,dirichletFacets=[],robinFacets=facets,meanValue=2.5);
                        test.verifyTrue(report.Converged);test.verifySize(report.GaugeMultipliers,[1,1]);
                        test.verifyEqual(actual.U,space.fit(2.5),AbsTol=2e-10);
                        test.verifyError(@()owner.solve(1e-20,dirichletFacets=[],robinFacets=facets), ...
                            'mdemat:elliptic:IncompatibleNeumannData');
                    end
                end
            end
        end
        function compatibilityIsPerFieldAndInvariantToEquationUnits(test)
            for family=["h1","dg"]
                degree=1;
                if family=="dg",degree=0;end
                space=intervalSpace(family,degree);reference=[];
                for unit=[1,2^-40,2^40]
                    owner=ellipticOwner(space,family,0,0,unit);
                    source=@(X)unit*(2*X(1,:)-1);
                    [actual,report]=owner.solve(source,dirichletFacets=[],meanValue=2);
                    test.verifyTrue(report.Converged);test.verifySize(report.GaugeMultipliers,[1,1]);
                    if isempty(reference),reference=actual.U;end
                    test.verifyEqual(actual.U,reference,AbsTol=3e-10);
                    test.verifyError(@()owner.solve(unit*1e-20,dirichletFacets=[]), ...
                        'mdemat:elliptic:IncompatibleNeumannData');
                    fields=@(X)cat(4,unit*1e20*(2*X(1,:)-1),unit*1e-20*ones(1,size(X,2)));
                    test.verifyError(@()owner.solve(fields,dirichletFacets=[]), ...
                        'mdemat:elliptic:IncompatibleNeumannData');
                end
            end
        end
        function onlyTheActuallyFreeDisconnectedComponentGetsAGauge(test)
            tiny=2^-30;
            mesh=mdemat.data.mesh.Triangulation([0;.5;1;2;2.5;3],[1,2;2,3;4,5;5,6]);
            record=struct('Layout',"cell",'ElementIds',[4,2,1,3], ...
                'Values',reshape([tiny,0,0,tiny],1,1,4));
            for family=["h1","dg"]
                if family=="h1"
                    element=mdemat.common.fem.lagrangeElement("interval",1);
                else
                    element=mdemat.common.fem.modalElement("interval",1);
                end
                space=mdemat.common.fem.Space(mesh,element);
                values={record,@(X)tiny*double(X(1,:)>=2)};
                for k=1:numel(values)
                    owner=ellipticOwner(space,family,values{k},0);
                    [actual,report]=owner.solve(@(X)tiny*double(X(1,:)>=2), ...
                        dirichletFacets=[],meanValue=[2;0]);
                    test.verifyTrue(report.Converged);test.verifySize(report.GaugeMultipliers,[1,1]);
                    % c is almost singular next to diffusion. This forward
                    % allowance does not change the solver's residual tol.
                    test.verifyEqual(actual.U,space.fit(@(X)2-double(X(1,:)>=2)),AbsTol=2e-3);
                end
                boundary=find(space.Topology.Facets.IsBoundary).';
                centers=space.Topology.Entities{1}(boundary);
                positions=arrayfun(@(entity)entity.Vertices(1),centers);
                facets=boundary(positions>=2);
                owner=ellipticOwner(space,family,0,tiny);
                [actual,report]=owner.solve(0,dirichletFacets=[],robinFacets=facets, ...
                    robin=tiny,meanValue=[2;0]);
                test.verifyTrue(report.Converged);test.verifySize(report.GaugeMultipliers,[1,1]);
                test.verifyEqual(actual.U,space.fit(@(X)2-double(X(1,:)>=2)),AbsTol=2e-3);
            end
        end
        function signedLegacyTermsAreCheckedTogether(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],1), ...
                mdemat.common.fem.lagrangeElement("interval",1));
            facets=find(space.Topology.Facets.IsBoundary).';
            for phase=[1,1i]
                owner=mdemat.application.elliptic.ConformingPoissonSolver(space, ...
                    reaction=-phase,robinCoefficient=.5*phase);
                % For each affine basis: -int(phi)+.5*sum_boundary(phi)=0.
                [actual,report]=owner.solve(0,dirichletFacets=[],robinFacets=facets,meanValue=3);
                test.verifyTrue(report.Converged);test.verifySize(report.GaugeMultipliers,[1,1]);
                test.verifyEqual(actual.U,space.fit(3),AbsTol=3e-12);
            end
        end
    end
end

function space=intervalSpace(family,degree)
mesh=mdemat.data.mesh.Grid.uniform([0,1],4);
if family=="h1"
    element=mdemat.common.fem.lagrangeElement("interval",degree);
else
    element=mdemat.common.fem.modalElement("interval",degree);
end
space=mdemat.common.fem.Space(mesh,element);
end
function owner=ellipticOwner(space,family,reaction,alpha,coefficient,linearSolver)
if nargin<5,coefficient=1;end
if nargin<6,linearSolver=[];end
if family=="h1"
    owner=mdemat.application.elliptic.ConformingEllipticSolver(space, ...
        coefficient=coefficient,reaction=reaction,robinCoefficient=alpha,linearSolver=linearSolver);
else
    owner=mdemat.application.elliptic.LdgEllipticSolver(space, ...
        coefficient=coefficient,reaction=reaction,robinCoefficient=alpha,linearSolver=linearSolver);
end
end
function verifyConstant(test,space,owner,actual,reaction,facets,alpha)
if isa(owner,'mdemat.application.elliptic.LdgEllipticSolver')
    [A,~,~]=owner.Assembly.assembleSystem();
else
    form=mdemat.common.fem.StiffnessForm(space,reaction=reaction);A=form.assemble();
    if ~isempty(facets)
        boundary=mdemat.common.fem.BoundaryMassForm(space,facets=facets,coefficient=alpha);
        A=A+boundary.assemble();
    end
end
% The exact physical solution is one. Near-singular equations have a
% condition-dependent forward roundoff budget; no old assertion/tol changes.
allowance=min(.25,max(2e-10,64*eps*cond(full(A),Inf)));
reference=space.fit(1);
test.verifyEqual(actual.U,reference,AbsTol=allowance*max(1,norm(reference,Inf)));
end

function [actual,resolved]=solveGrounded(test,owner,linear,source,varargin)
% Preserve the original unscaled cases, including those beyond the true-RHS
% residual resolution of double precision. A false mean must never be added.
actual=struct();resolved=true;
try
    [actual,report]=owner.solve(source,varargin{:});
    test.verifyTrue(report.Converged);test.verifyEmpty(report.GaugeMultipliers);
catch failure
    test.assertEqual(failure.identifier,'mdemat:linalg:ConvergenceFailed');
    resolved=false;test.verifyEqual(owner.Status,"FAILED");
    test.verifyEmpty(fieldnames(owner.Solution));
    test.verifyEqual(owner.Report.ErrorIdentifier,'mdemat:linalg:ConvergenceFailed');
end
% The original physical system has ng rows; a false gauge adds a row.
test.verifySize(linear.Lhs,[owner.Space.NGlobalDofs,owner.Space.NGlobalDofs]);
end

function verifyResolvableCoerciveFields(test)
% These are additional resolvable equations, not replacements or rescalings
% of the original ill-conditioned cases above. Each unit scales its entire PDE.
for family=["h1","dg"]
    space=intervalSpace(family,1);facets=find(space.Topology.Facets.IsBoundary).';
    for unit=[2^-40,1,2^40]
        for ratio=[.25,1,4]
            reaction=unit*ratio;owner=ellipticOwner(space,family,reaction,0,unit);
            [actual,report]=owner.solve(reaction,dirichletFacets=[]);
            test.verifyTrue(report.Converged);test.verifyEmpty(report.GaugeMultipliers);
            test.verifyEqual(actual.U,space.fit(1),AbsTol=2e-10);
        end
        owner=ellipticOwner(space,family,0,unit,unit);
        [actual,report]=owner.solve(0,dirichletFacets=[],robinFacets=facets,robin=unit);
        test.verifyTrue(report.Converged);test.verifyEmpty(report.GaugeMultipliers);
        test.verifyEqual(actual.U,space.fit(1),AbsTol=2e-10);
    end
end
end
