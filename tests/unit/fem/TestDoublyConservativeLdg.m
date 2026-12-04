classdef TestDoublyConservativeLdg < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')),'fixtures')));
        end
    end
    methods (Test)
        function physicalDualHatBalanceOnNonuniformAndReorderedCells(test)
            for kind=["structured","unstructured"]
                space=makeSpace(kind);assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
                U=reshape(.4+.3*sin(1:space.NGlobalDofs),[],1);law=cubicLaw();
                [rhs,details]=assembly.residual(U,.125,law);
                [hat,expected,integrals]=hatBalance(space,details.PotentialFlux,details.Faces);
                test.verifyEqual(hat*rhs,expected,AbsTol=4e-11);
                test.verifyEqual(sum(hat,1).',integrals,AbsTol=2e-14);
                test.verifyLessThan(abs(integrals.'*rhs),2e-11);
                test.verifyGreaterThan(norm(expected),1e-2);
            end
        end
        function modifiedFluxUsesRecoveredPotentialAndSecant(test)
            space=makeSpace("structured");assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
            U=reshape(.2+.1*(1:space.NGlobalDofs),[],1);law=cubicLaw();
            [~,info]=assembly.residual(U,0,law);
            differs=false;
            for k=1:numel(info.Faces)
                face=info.Faces(k);im=space.dofIndices(face.Minus);ip=space.dofIndices(face.Plus);
                ul=face.MinusValues.'*U(im);ur=face.PlusValues.'*U(ip);
                slope=ul^2+ul*ur+ur^2;
                qplus=face.PlusValues.'*info.AuxiliaryCoefficients(ip);
                gradient=face.PlusGradients.'*U(ip);tau=4*law.DiffusivityBound*face.TraceBound;
                expected=2*qplus-slope*gradient+tau*(ur-ul);
                test.verifyEqual(info.PotentialFlux(k),ul^3,AbsTol=2e-14);
                test.verifyEqual(info.DiffusiveFlux(k),expected,AbsTol=2e-12);
                differs=differs||abs(expected-(qplus+tau*(ur-ul)))>1e-3;
            end
            test.verifyTrue(differs);
        end
        function zeroDiffusionAndDegenerateEnergyRate(test)
            space=makeSpace("structured");assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
            U=reshape(sin(1:space.NGlobalDofs),[],1);
            law=cubicLaw();[~,info]=assembly.residual(U,0,law);
            test.verifyLessThanOrEqual(info.DiffusionEnergyRate,2e-10);
            zero=law;zero.Potential=@(u)zeros(size(u));zero.Derivative=@(u)zeros(size(u));zero.DiffusivityBound=0;
            zero.Secant=@(a,b)zeros(size(a))+0*b;
            [rhs,info]=assembly.residual(U,0,zero);
            test.verifyEqual(rhs,zeros(size(U)));test.verifyEqual(info.AuxiliaryCoefficients,zeros(size(U)));
            law.Source=@(x,t,u)2+zeros(size(x))+0*t+0*u;
            [~,info]=assembly.residual(zeros(size(U)),.4,law);
            test.verifyEqual(info.MassRate,2,AbsTol=2e-12);
        end
        function adjacentFloatingStatesUseFiniteContinuousSecant(test)
            space=makeSpace("structured");assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
            law=struct('Potential',@(u).1*u,'Derivative',@(u).1+zeros(size(u)), ...
                'DiffusivityBound',.1,'Source',0,'BoundaryType',"periodic");
            U=ones(space.NGlobalDofs,1);U(2)=1+eps;
            [rhs,info]=assembly.residual(U,0,law);
            test.verifyTrue(all(isfinite(rhs)));test.verifyTrue(all(isfinite(info.DiffusiveFlux)));
        end
        function resolvedStatesUseDerivativeMeanOnlyForRoundingUncertainty(test)
            space=makeSpace("structured");assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
            usedMean=false;law=struct('Potential',@(u).1*u,'Derivative',@derivative, ...
                'DiffusivityBound',.1,'Source',0,'BoundaryType',"periodic");
            U=repmat([1.0003;1],space.NMeshElements,1);
            traces=[1,1.0003];potential=law.Potential(traces);direct=diff(potential)/diff(traces);
            test.verifyGreaterThan(direct,.1+64*eps(.1));
            [actual,info]=assembly.residual(U,0,law);test.verifyTrue(usedMean);
            exact=law;exact.Secant=@(a,b).1+zeros(size(a))+0*b;
            [reference,expected]=assembly.residual(U,0,exact);
            test.verifyEqual(actual,reference,AbsTol=2e-12);
            test.verifyEqual(info.DiffusiveFlux,expected.DiffusiveFlux,AbsTol=2e-14);
            bad=law;bad.Potential=@(u).2*u;
            test.verifyError(@()assembly.residual(U,0,bad),'mdemat:dg:DoCSecant');
            bad.Potential=@(u)-.1*u;
            test.verifyError(@()assembly.residual(U,0,bad),'mdemat:dg:DoCSecant');
            bad=law;bad.Derivative=@(u).05+zeros(size(u));
            test.verifyError(@()assembly.residual(U,0,bad),'mdemat:dg:DoCSecant');
            bad=law;bad.Secant=@(a,b).2+zeros(size(a))+0*b;
            test.verifyError(@()assembly.residual(U,0,bad),'mdemat:dg:DoCSecant');
            function value=derivative(u)
                if numel(u)==3,usedMean=true;end
                value=.1+zeros(size(u));
            end
        end
        function actualStagesCanBeSpecializedAndCannotReenter(test)
            space=makeSpace("structured");actual=DoCFluxProbe(space);
            U=reshape(sin(1:space.NGlobalDofs),[],1);law=cubicLaw();
            standard=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
            first=standard.residual(U,0,law);actual.Scale=.5;second=actual.residual(U,0,law);
            test.verifyEqual(actual.FluxCalls,space.NMeshElements);
            test.verifyGreaterThan(norm(second-first),1e-3);
            bad=law;bad.Potential=@(u)reenter(actual,U,law,u);
            test.verifyError(@()actual.residual(U,0,bad),'mdemat:dg:DoCRunning');
            test.verifyEqual(actual.residual(U,0,law),second,AbsTol=2e-12);
        end
        function invalidSpacesBoundsShapesAndBudgetsAreRejected(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],4);
            p0=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",0));
            test.verifyError(@()mdemat.custom.dg.DoublyConservativeLdgAssembly(p0),'mdemat:dg:DoCSpace');
            h1=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            test.verifyError(@()mdemat.custom.dg.DoublyConservativeLdgAssembly(h1),'mdemat:dg:DoCSpace');
            space=makeSpace("structured");tiny=mdemat.custom.dg.DoublyConservativeLdgAssembly(space,maxBytes=1);
            test.verifyError(@()tiny.prepare(),'mdemat:dg:DoCMemoryBudget');
            assembly=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);law=cubicLaw();U=zeros(space.NGlobalDofs,1);
            bad=law;bad.Derivative=@(u)-ones(size(u));
            test.verifyError(@()assembly.residual(U,0,bad),'mdemat:dg:DoCDiffusivity');
            bad=law;bad.Potential=@(u)ones(2,numel(u));
            test.verifyError(@()assembly.residual(U,0,bad),'mdemat:dg:DoCPotential');
            test.verifyError(@()assembly.residual([U;0],0,law),'mdemat:dg:DoCShape');
        end
        function quadraticNodalModalAndCompiledMethodsAgreePhysically(test)
            mesh=mdemat.data.mesh.Grid({[0,.15,.4,.72,1]});
            elements={mdemat.common.fem.lagrangeElement("interval",2,conformity="L2"), ...
                mdemat.common.fem.modalElement("interval",2), ...
                mdemat.common.fem.orthotopeExpansion(1,2,representation="nodal"), ...
                mdemat.common.fem.orthotopeExpansion(1,2,representation="modal")};
            reference=[];xi=[-.41,-.13,.17,.39];
            for k=1:numel(elements)
                space=mdemat.common.fem.Space(mesh,elements{k});
                U=space.fit(@(X).4+.1*X+.2*X.^2);
                method=mdemat.custom.dg.DoublyConservativeLdgAssembly(space);
                [rhs,info]=method.residual(U,0,cubicLaw());
                values=[space.eval(xi,rhs),space.eval(xi,info.AuxiliaryCoefficients)];
                if isempty(reference),reference=values;
                else,test.verifyEqual(values,reference,AbsTol=2e-9);end
                test.verifyLessThan(abs(info.MassRate),2e-11);
                test.verifyLessThanOrEqual(info.DiffusionEnergyRate,2e-10);
            end
        end
    end
end
function space=makeSpace(kind)
x=[0,.15,.4,.72,1];
if kind=="structured"
    mesh=mdemat.data.mesh.Grid({x});
else
    mesh=mdemat.data.mesh.Triangulation(x(:),flipud([(1:4).',(2:5).']));
    mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1]));
end
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
end
function law=cubicLaw()
law=struct('Potential',@(u)u.^3,'Derivative',@(u)3*u.^2,'Secant',@(a,b)a.^2+a.*b+b.^2, ...
    'DiffusivityBound',12,'Source',0,'BoundaryType',"periodic");
end
function [H,expected,ell]=hatBalance(space,potential,faces)
% Independent closed-form P1 nodal mass and continuous physical hat moments.
knots=sort(unique(space.Topology.Vertices));nv=numel(knots)-1;
H=zeros(nv,space.NGlobalDofs);expected=zeros(nv,1);ell=zeros(space.NGlobalDofs,1);
for k=1:space.NMeshElements
    g=space.cellGeometry(k);lo=min(g.Vertices);hi=max(g.Vertices);length=hi-lo;
    [leftDistance,left]=min(abs(knots-lo));[rightDistance,right]=min(abs(knots-hi));
    % Geometric maps may reconstruct an endpoint with a final rounding unit;
    % identify the already existing topological knot, never silently drop it.
    assert(leftDistance<=16*eps(max(1,abs(lo)))&&rightDistance<=16*eps(max(1,abs(hi))));
    left=1+mod(left-1,nv);right=1+mod(right-1,nv);
    ids=space.dofIndices(k);H(left,ids)=H(left,ids)+length*[2,1]/6;
    H(right,ids)=H(right,ids)+length*[1,2]/6;ell(ids)=length/2;
    minus=find([faces.Plus]==k);plus=find([faces.Minus]==k);
    difference=potential(plus)-potential(minus);
    expected(left)=expected(left)+difference/length;
    expected(right)=expected(right)-difference/length;
end
end
function value=reenter(owner,U,law,u)
owner.residual(U,0,law);value=zeros(size(u));
end
