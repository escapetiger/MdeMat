classdef TestOdeSparseAugmentation < matlab.unittest.TestCase
    % Sparse differential axes and full algebraic rows share one stage system.
    methods (Test)
        function explicitBlockStoragePreservesValuesAndAutomaticPolicy(test)
            blocks={sparse([2,0;0,3]),[1;2];[3,4],5};
            expected=[2,0,1;0,3,2;3,4,5];
            automatic=mdemat.common.linalg.block(blocks);
            sparseChoice=mdemat.common.linalg.block(blocks,Storage="sparse");
            denseChoice=mdemat.common.linalg.block(blocks,Storage="dense");
            test.verifyFalse(issparse(automatic));
            test.verifyTrue(issparse(sparseChoice));
            test.verifyFalse(issparse(denseChoice));
            test.verifyEqual(full(sparseChoice),expected);
            test.verifyEqual(automatic,expected);test.verifyEqual(denseChoice,expected);
            % A forced representation cannot silently coerce input classes.
            test.verifyError(@()mdemat.common.linalg.block({speye(2),single(ones(2,1))}, ...
                Storage="sparse"),'mdemat:linalg:BlockType');
            test.verifyError(@()mdemat.common.linalg.block({int32(eye(2))}, ...
                Storage="sparse"),'mdemat:linalg:BlockType');
            % The declared minimum R2025b supports native single sparse
            % values; explicit storage must preserve their numeric class.
            singleChoice=mdemat.common.linalg.block({single([1,0;2,3])},Storage="sparse");
            test.verifyTrue(issparse(singleChoice));test.verifyClass(singleChoice,'single');
            test.verifyEqual(full(singleChoice),single([1,0;2,3]));
        end

        function sparseConstructionBudgetIsCheckedBeforeTripletAllocation(test)
            blocks={speye(4),ones(4,1);ones(1,4),2};
            % Output CSC256 + COO312 + largest-block scratch160 + axes80.
            test.verifyError(@()mdemat.common.linalg.block(blocks,Storage="sparse",MaxBytes=807), ...
                'mdemat:linalg:BlockCapacity');
            value=mdemat.common.linalg.block(blocks,Storage="sparse",MaxBytes=808);
            test.verifyTrue(issparse(value));test.verifyEqual(nnz(value),13);
            test.verifyEqual(full(value),[eye(4),ones(4,1);ones(1,4),2]);
        end

        function everyImplicitFamilyKeepsSparseCoreAboveDenseBudget(test)
            count=8200;mass=speye(count);linear=-mass;
            coupling=zeros(count,1);coupling([1,end])=[1;2];
            left=zeros(1,count);left([1,end])=[1,-1];
            exact=[ones(count,1);3];source=ones(count,1)-3*coupling;
            for name=["be","sdirk2","ars222","bdf2"]
                method=mdemat.common.dae.structured.createIntegrator(name,1,linOpts=struct('method','direct'));
                for iteration=1:2
                    method.setTimeStep(dt=0.1);method.update(exact);
                    value=method.step(M=mass,L=linear,S=source,P=coupling,A=left,B=2,C=6);
                    test.verifyEqual(value,exact,char(name),'AbsTol',2e-12);
                    method.advance();
                end
                matrices=stageMatrices(method);
                test.assertNotEmpty(matrices,char(name));
                for index=1:numel(matrices),test.verifyTrue(issparse(matrices{index}),char(name));end
                % The dense estimate is strictly above the unchanged 1GiB
                % block budget. Passing therefore requires sparse assembly.
                test.verifyGreaterThan(16*(count+1)^2,2^30);
            end
        end

        function allNamedImplicitMethodsMatchReducedScalarAndRebindConstraints(test)
            names=["be","imp","sdirk2","sdirk3","sdirk4","esdirk3", ...
                "ars111","ars222","ars443","bdf2","bdf3"];
            step=0.05;
            for name=names
                method=mdemat.common.dae.structured.createIntegrator(name,1,linOpts=struct('method','direct'));
                value=[1;0;0;-0.5];history=[];
                for iteration=1:4
                    right=2;if iteration==4,right=4;end
                    value(end)=-value(1)/right;
                    method.setTimeStep(dt=step);method.update(value);
                    oldPhysical=value(1);
                    value=method.step(M=speye(3),L=-speye(3),P=[1;0;0], ...
                        A=[1,0,0],B=right,C=0);
                    if iteration==4
                        if name=="bdf2"
                            expected=(4/3*history(end)-1/3*history(end-1))/(1+(2/3)*step*(1+1/right));
                        elseif name=="bdf3"
                            expected=(18/11*history(end)-9/11*history(end-1)+2/11*history(end-2))/ ...
                                (1+(6/11)*step*(1+1/right));
                        else
                            expected=scalarFactor(method,-step*(1+1/right))*oldPhysical;
                        end
                        test.verifyEqual(value(1),expected,char(name),'AbsTol',5e-13);
                    end
                    test.verifyEqual(value(1)+right*value(end),0,char(name),'AbsTol',3e-13);
                    history(end+1)=value(1); %#ok<AGROW>
                    method.advance();
                end
                matrices=stageMatrices(method);
                test.assertNotEmpty(matrices,char(name));
                for index=1:numel(matrices),test.verifyTrue(issparse(matrices{index}),char(name));end
            end
        end

        function genuinelyDensePhysicalCoreKeepsItsRepresentation(test)
            method=mdemat.common.dae.structured.Sdirk2Integrator(1);
            method.setTimeStep(dt=0.1);method.update([1;0]);
            value=method.step(M=1,L=-1,P=1,A=1,B=2,C=0);
            gamma=1-1/sqrt(2);z=-0.15;
            expected=(1+(1-2*gamma)*z)/(1-gamma*z)^2;
            test.verifyEqual(value,[expected;-expected/2],'AbsTol',3e-14);
            matrices=stageMatrices(method);
            for index=1:numel(matrices),test.verifyFalse(issparse(matrices{index}));end
        end

        function complexSparsePhysicalCorePreservesAugmentedEquation(test)
            method=mdemat.common.dae.structured.Sdirk2Integrator(1);
            physical=[1+2i;-1i];multiplier=2-1i;
            mass=speye(2);linear=-mass;coupling=[1i;2];left=[1,-1i];right=2+1i;
            source=-linear*physical-coupling*multiplier;prescribed=left*physical+right*multiplier;
            method.setTimeStep(dt=0.1);method.update([physical;multiplier]);
            value=method.step(M=mass,L=linear,P=coupling,A=left,B=right,C=prescribed,S=source);
            test.verifyEqual(value,[physical;multiplier],'AbsTol',3e-13);
            test.verifyEqual(left*value(1:2)+right*value(3),prescribed,'AbsTol',3e-13);
            matrices=stageMatrices(method);
            for index=1:numel(matrices),test.verifyTrue(issparse(matrices{index}));end
        end
    end
end

function matrices=stageMatrices(method)
solvers=method.Solver;if ~iscell(solvers),solvers={solvers};end
matrices={};
for index=1:numel(solvers)
    if ~isempty(solvers{index}.Lhs),matrices{end+1}=solvers{index}.Lhs;end %#ok<AGROW>
end
end

function value=scalarFactor(method,z)
% Independent algebraic elimination lambda=-u/B yields u'=-(1+1/B)u.
% Solve the tiny declared RK tableau, rather than the augmented stage engine.
if isa(method,'mdemat.common.dae.structured.BeIntegrator')
    value=1/(1-z);
elseif isa(method,'mdemat.common.dae.structured.ImexrkIntegrator')
    value=1+z*method.bI*((eye(size(method.AI))-z*method.AI)\ones(size(method.AI,1),1));
else
    value=1+z*method.b*((eye(size(method.A))-z*method.A)\ones(size(method.A,1),1));
end
end
