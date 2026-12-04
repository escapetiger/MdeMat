classdef TestConservationLawAssembly < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixturePath(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
        end
    end
    methods (Test)
        function declaredChangesRebuildCachesAndMidtrialChangesInvalidate(test)
            element=MutableConservationElementProbe();
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),element);
            flux=CountingRusanovFlux();a=CountingConservationAssembly(s,flux);p=burgers();
            C=s.fit(@(X).5+.2*sin(2*pi*X));a.residual(C,0,p);
            test.verifyEqual(a.CellPreparations,3);
            element.Normalization=2;C=s.fit(@(X).5+.2*sin(2*pi*X));
            actual=a.residual(C,0,p);fresh=mdemat.custom.dg.ConservationLawAssembly(s,flux);
            test.verifyEqual(actual,fresh.residual(C,0,p),AbsTol=3e-13);
            test.verifyEqual(a.CellPreparations,6);
            flux.Viscosity=2;actual=a.residual(C,0,p);
            fresh=mdemat.custom.dg.ConservationLawAssembly(s,flux);
            test.verifyEqual(actual,fresh.residual(C,0,p),AbsTol=3e-13);
            test.verifyEqual(a.CellPreparations,9);
            a.Variant=2;a.residual(C,0,p);test.verifyEqual(a.CellPreparations,12);
            changed=p;changed.Source=@changeResidual;
            test.verifyError(@()a.residual(C,0,changed),'mdemat:dg:ConservationConfigurationChanged');
            test.verifyFalse(a.Prepared);test.verifyEqual(a.PreparedBytes,0);
            a.residual(C,0,p);test.verifyTrue(a.Prepared);
            changed=p;changed.WaveSpeed=@changeSpeed;
            test.verifyError(@()a.suggestStep(C,0,changed,.2),'mdemat:dg:ConservationConfigurationChanged');
            test.verifyFalse(a.Prepared);
            a.ChangeDuringPreparation=true;
            test.verifyError(@()a.prepare(),'mdemat:dg:ConservationConfigurationChanged');
            test.verifyFalse(a.Prepared);
            a.ChangeDuringPreparation=false;a.prepare();test.verifyTrue(a.Prepared);
            function value=changeResidual(~,~,U)
                a.Variant=a.Variant+1;value=zeros(size(U));
            end
            function value=changeSpeed(X,~,L,R,~)
                flux.Viscosity=flux.Viscosity+1;value=max(abs(L),abs(R))+zeros(1,size(X,2));
            end
        end

        function nonlinearP0MatchesIndependentFiniteVolumeOnNonuniformIntervals(test)
            x=[0,.17,.43,.81,1];states=[.4;-1.2;.8;1.1];
            meshes={mdemat.data.mesh.Grid({x}),mdemat.data.mesh.Triangulation(x(:),[1,2;2,3;3,4;4,5])};
            for k=1:2
                mesh=meshes{k};
                if k==2,mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1]));end
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",0));
                a=mdemat.custom.dg.ConservationLawAssembly(s);p=burgers();
                C=s.fit(@(X)cellStates(X,x,states));
                [actual,report]=a.residual(C,.13,p);
                left=[states(end);states(1:end-1)];right=[states(2:end);states(1)];
                fluxRight=(states.^2+right.^2)/4-max(abs(states),abs(right)).*(right-states)/2;
                fluxLeft=(left.^2+states.^2)/4-max(abs(left),abs(states)).*(states-left)/2;
                expected=-(fluxRight-fluxLeft)./diff(x).';
                test.verifyEqual(a.integral(actual),0,AbsTol=3e-13);
                test.verifyEqual(report.ConservationDefect,0,AbsTol=3e-13);
                test.verifyEqual(s.eval(0,actual),expected,AbsTol=3e-12);
                test.verifyEqual(s.eval(0,C),states,AbsTol=1e-14);
            end
        end

        function linearFluxMatchesExistingUpwindAcrossBothRepresentations(test)
            grids={mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,3]), ...
                mdemat.data.mesh.Triangulation([0,0;1,0;1,1;0,1;.4,.6],[1,2,5;2,3,5;3,4,5;4,1,5])};
            velocity=[.7;-.3];
            for k=1:2
                mesh=grids{k};if k==2,mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1,0,1]));end
                if k==1,type="quadrilateral";else,type="triangle";end
                s=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement(type,1));
                a=mdemat.custom.dg.ConservationLawAssembly(s);old=mdemat.custom.dg.UpwindAssembly(s,'periodic');
                C=sin((1:s.NGlobalDofs).'/7);p=linear(velocity,1);
                [rate,report]=a.residual(C,.2,p);
                test.verifyEqual(rate,-old.assembleMatrix(velocity)*C,AbsTol=3e-11);
                test.verifyEqual(a.residual(s.fit(1),.2,p),zeros(s.NGlobalDofs,1),AbsTol=3e-11);
                test.verifyEqual(report.ComponentMassRate,0,AbsTol=2e-12);
            end
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4), ...
                mdemat.common.fem.orthotopeExpansion(1,2));
            a=mdemat.custom.dg.ConservationLawAssembly(s);old=mdemat.custom.dg.UpwindAssembly(s,'periodic');
            C=cos((1:s.NGlobalDofs).'/3);
            test.verifyEqual(a.residual(C,0,linear(1,1)),-old.assembleMatrix(1)*C,AbsTol=3e-11);
        end

        function exteriorFluxAndSourceObeyTheComponentBalance(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.3,1]}),mdemat.common.fem.modalElement("interval",1));
            a=mdemat.custom.dg.ConservationLawAssembly(s,boundaryType="exterior");
            p=linear([1],2);p.BoundaryType="exterior";
            p.BoundaryState=@(X,t,U,n)[2+0*X(1,:);-1+0*X(1,:)];
            p.Source=[.4;-.7];C=s.fit([1;3]);
            [rate,report]=a.residual(C,.2,p);
            test.verifyEqual(report.SourceIntegral,[.4,-.7],AbsTol=4e-14);
            test.verifyEqual(report.ConservationDefect,[0,0],AbsTol=5e-13);
            test.verifyEqual(a.integral(rate),report.SourceIntegral-report.OutwardBoundaryFlux,AbsTol=5e-13);
        end

        function threeDimensionalCellsRetainEveryComponent(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1,0,1],[2,1,1]);
            vertices=[0,0,0;1,0,0;1,1,0;0,1,0;0,0,1;1,0,1;1,1,1;0,1,1];
            tet=mdemat.data.mesh.Triangulation(vertices,[1,2,3,7;1,3,4,7;1,4,8,7;1,8,5,7;1,5,6,7;1,6,2,7]);
            tet.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(tet,[0,1,0,1,0,1]));
            for mesh={grid,tet}
                if isa(mesh{1},'mdemat.data.mesh.Grid'),type="hexahedron";else,type="tetrahedron";end
                s=mdemat.common.fem.Space(mesh{1},mdemat.common.fem.modalElement(type,1));
                a=mdemat.custom.dg.ConservationLawAssembly(s);p=linear([.4;-.3;.2],2);
                C=s.fit([1.3;-.7]);[rate,report]=a.residual(C,0,p);
                test.verifyEqual(rate,zeros(s.NGlobalDofs,2),AbsTol=2e-11);
                test.verifyEqual(report.ComponentMassRate,[0,0],AbsTol=2e-12);
            end
        end

        function invalidCallbacksAndBudgetsNeverProduceAResidual(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),mdemat.common.fem.modalElement("interval",1));
            a=mdemat.custom.dg.ConservationLawAssembly(s);p=burgers();C=s.fit(1);
            wrong=p;wrong.Flux=@(X,t,U)NaN(size(U));
            test.verifyError(@()a.residual(C,0,wrong),'mdemat:dg:ConservationFlux');
            wrong=p;wrong.WaveSpeed=@(X,t,L,R,n)-ones(1,size(X,2));
            test.verifyError(@()a.residual(C,0,wrong),'mdemat:dg:ConservationWaveSpeed');
            test.verifyEqual(a.residual(C,0,p),zeros(size(C)),AbsTol=2e-12);
            tiny=mdemat.custom.dg.ConservationLawAssembly(s,maxBytes=1);
            test.verifyError(@()tiny.prepare(),'mdemat:dg:ConservationBudget');
        end
    end
end
function values=cellStates(X,nodes,states)
% The physical discontinuities are the mesh nodes. Nearest cell-center
% interpolation would move them on a nonuniform grid and change the IC.
ids=1+sum(X(1,:)>=nodes(2:end-1).',1);
values=reshape(states(ids),1,[]);
end
function p=burgers()
p=struct('Components',1,'Flux',@(X,t,U)reshape(U.^2/2,1,1,[]), ...
    'WaveSpeed',@(X,t,L,R,n)max(abs(L),abs(R)), ...
    'Source',[],'BoundaryType',"periodic",'BoundaryState',[]);
end
function p=linear(velocity,m)
d=numel(velocity);
p=struct('Components',m,'Flux',@(X,t,U)reshape(U,m,1,[]).*reshape(velocity,1,d,1), ...
    'WaveSpeed',@(X,t,L,R,n)repmat(abs(velocity(:).'*n),1,size(X,2)), ...
    'Source',[],'BoundaryType',"periodic",'BoundaryState',[]);
end
