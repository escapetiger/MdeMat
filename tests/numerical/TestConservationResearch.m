classdef TestConservationResearch < matlab.unittest.TestCase
    methods (TestClassSetup)
        function examplesPath(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples')));
            for family=["elliptic","parabolic","hyperbolic"]
                test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples',family)));
            end
        end
    end
    methods (Test)
        function originalSdirkSpatialPlanCompletesWithControlledPhysicalErrors(test)
            % This is the original failing primary case: n=16, SDIRK3,
            % dt=.005. Keep all three levels and their dt-halving controls.
            result=manufacturedBurgersStudy(experiment="space");
            accuracy=result.Tables.Accuracy;
            test.verifyEqual(accuracy.H,[1/4;1/8;1/16]);
            test.verifyEqual(accuracy.Dt,repmat(.005,3,1));
            test.verifyEqual(accuracy.Time,repmat(.02,3,1));
            test.verifyEqual(result.Report.ActualSolves,6);
            test.verifyTrue(all(accuracy.IsolationPassed));
            test.verifyLessThan(diff(accuracy.L2),zeros(2,1));
            test.verifyGreaterThan(accuracy.L2Order(2:end),1.8*ones(2,1));
            test.verifyEqual(result.Details.Results{3}.Metadata.WaveSpeedBound, ...
                'abs(v dot n)*hypot(left,right)');
        end

        function smoothBoundKeepsRusanovConsistencyAndPeriodicMassBalance(test)
            velocity=[.5;1];normal=[.6;.8];
            left=[-2,0,.7,1.3];right=[1,0,-.4,1.3];
            alpha=abs(velocity.'*normal)*hypot(left,right);
            characteristic=abs(velocity.'*normal)*max(abs(left),abs(right));
            test.verifyGreaterThanOrEqual(alpha,characteristic);
            numerical=mdemat.custom.dg.RusanovFlux();
            physical=@(U)reshape(U.^2/2,1,1,[]).*reshape(velocity,1,2,1);
            equalBound=abs(velocity.'*normal)*hypot(left,left);
            equal=numerical.evaluate(left,left,physical(left),physical(left),normal,equalBound);
            test.verifyEqual(equal,(velocity.'*normal)*(left.^2/2),AbsTol=4e-15);
            flux=numerical.evaluate(left,right,physical(left),physical(right),normal,alpha);
            reversed=numerical.evaluate(right,left,physical(right),physical(left),-normal,alpha);
            test.verifyEqual(reversed,-flux,AbsTol=4e-15);
            % Test the real spatial assembly, rather than only the primitive
            % bound formula. No source or exterior face can change this mass.
            for meshType=["structured","unstructured"]
                mesh=mdemat.common.geometry.boxMesh([0,1],4,type=meshType,periodic=true,seed=7);
                space=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",1));
                initial=@(X)mdematstudy.manufacturedField(X,0);
                problem=mdemat.application.hyperbolic.conservationLawProblem( ...
                    @(~,~,U)reshape(U.^2/2,1,1,[]), ...
                    @(~,~,a,b,n)abs(n)*hypot(a,b),initial);
                assembly=mdemat.custom.dg.ConservationLawAssembly(space,quadratureDegree=8);
                [rate,details]=assembly.residual(space.fit(initial),0,problem);
                test.verifyEqual(assembly.integral(rate),0,AbsTol=5e-13);
                test.verifyEqual(details.ComponentMassRate,0,AbsTol=5e-13);
            end
        end

        function actualSmoothErrorsDecreaseOnBothMeshFamilies(test)
            for meshType=["structured","unstructured"]
                errors=zeros(1,2);
                for level=1:2
                    item=sampleItem(meshType,"periodic","be");item.Resolution=4*2^(level-1);
                    [record,report]=mdematstudy.conservationCase(item,level);
                    errors(level)=record.L2;
                    test.verifyEqual(record.H,1/item.Resolution);
                    test.verifyEqual(record.Dt,item.Dt);
                    test.verifyEqual(record.Time,item.FinalTime);
                    test.verifyEqual(report.Time.Status,'COMPLETED');
                    test.verifyTrue(all(isfinite(record.Values),'all'));
                    test.verifyGreaterThan(min(record.Weights),0);
                    test.verifySize(record.Values,[1,size(record.Coordinates,2)]);
                    difference=record.Values-mdematstudy.manufacturedField(record.Coordinates,record.Time);
                    expected=sqrt(sum(abs(difference).^2.*record.Weights));
                    test.verifyEqual(record.L2,expected,AbsTol=1e-14);
                end
                test.verifyGreaterThan(errors(1),0);
                test.verifyLessThan(errors(2),errors(1));
            end
        end

        function exteriorSourceUsesTheActualMethodAndFixedEndpoint(test)
            item=sampleItem("unstructured","exterior","sdirk3");
            item.FinalTime=.005;item.Dt=.002;
            [record,report]=mdematstudy.conservationCase(item,1);
            test.verifyEqual(record.Time,.005);
            test.verifyEqual(record.Dt,.002);
            test.verifyEqual(report.Schedule,"fixed-anchored");
            test.verifyEqual(report.CflProposals,0);
            test.verifyEqual(report.Time.AcceptedSteps,3);
            test.verifyEqual(report.BoundaryType,"exterior");
            test.verifyEqual(report.TimeMethodClass,'mdemat.common.ode.Sdirk3Integrator');
            test.verifyLessThan(record.L2,.04);
            test.verifyTrue(mdemat.utils.base.isPlainValue(record));
            test.verifyTrue(mdemat.utils.base.isPlainValue(report));
        end

        function unsupportedBoundaryAndMethodFailBeforeSolving(test)
            item=sampleItem("structured","periodic","be");item.Method="h1";
            test.verifyError(@()mdematstudy.conservationCase(item,1),'MATLAB:validators:mustBeMember');
            item.Method="dg";item.Boundary="neumann";
            test.verifyError(@()mdematstudy.conservationCase(item,1),'MATLAB:validators:mustBeMember');
        end
    end
end
function item=sampleItem(meshType,boundary,timeMethod)
item=struct('Problem',"conservation",'Mode',"space",'MeshType',meshType,'Dimension',1, ...
    'Resolution',4,'Degree',1,'Method',"dg",'Boundary',boundary,'FinalTime',.01, ...
    'Dt',.0005,'TimeMethod',timeMethod);
end
