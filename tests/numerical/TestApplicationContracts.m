classdef TestApplicationContracts < matlab.unittest.TestCase
    % Independent identities at application/FEM/execution boundaries.
    methods (Test)
        function timeConsistentFilterHasTheExactSubdivisionLaw(test)
            count=12; beta=7; gamma=4; horizon=0.3;
            full=mdemat.common.spm.filterWeights(count,horizon, ...
                type='tc',beta=beta,gamma=gamma,cutoff=0.5,timeScale=0.2);
            part=mdemat.common.spm.filterWeights(count,horizon/13, ...
                type='tc',beta=beta,gamma=gamma,cutoff=0.5,timeScale=0.2);
            eta=(0:count-1)/count;
            exact=ones(1,count); active=eta>0.5;
            exact(active)=exp(-beta*eta(active).^gamma*0.2*horizon);
            test.verifyEqual(full,exact,'AbsTol',2e-15);
            test.verifyEqual(part.^13,full,'AbsTol',3e-15);
            % Independent finite-step scaling law: at eta=1/2 and gamma=2,
            % tc has exponent p=1; published quasi-tc has p=3/4.
            % -log(sigma(h/100))/-log(sigma(h)) must be 100^(-p).
            for kind={'tc','quasi-tc'}
                large=mdemat.common.spm.filterWeights(2,0.01, ...
                    type=kind{1},beta=2,gamma=2,cutoff=0.25);
                small=mdemat.common.spm.filterWeights(2,0.0001, ...
                    type=kind{1},beta=2,gamma=2,cutoff=0.25);
                exponent=1;
                if strcmp(kind{1},'quasi-tc'), exponent=3/4; end
                test.verifyEqual(log(small(2))/log(large(2)),100^(-exponent), ...
                    'RelTol',2e-11);
                test.verifyGreaterThan(small(2),large(2));
                test.verifyLessThanOrEqual(1-small(2),0.5*0.0001^exponent);
                test.verifyEqual(small(1),1);
                zero=mdemat.common.spm.filterWeights(2,0, ...
                    type=kind{1},beta=2,gamma=2,cutoff=0.25);
                test.verifyEqual(zero,[1,1]);
            end
        end

        function highOrderHermiteApplicationAdvancesWithPhysicalMoments(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,2*pi],2);
            spatial=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(1, 0, representation="nodal"));
            initial=@(x,nh)[ones(1,size(x,2));zeros(nh-1,size(x,2))];
            for count=[192,256,512,640,1024]
                velocity= ...
                    mdemat.common.spm.hermiteSpace(1,count);
                for method={'ap','dghs'}
                    problem=mdemat.application.plasma.problem(spatial,velocity,initial, ...
                        0.0001,0.0001,method=method{1});
                    result=mdemat.application.plasma.solve(problem);
                    test.verifyTrue(all(isfinite(result.state.Dofs.D),'all'));
                    test.verifyEqual(result.state.History.time(end),0.0001,'AbsTol',1e-16);
                    test.verifyEqual(result.diagnostics.mass(end),2*pi,'AbsTol',2e-10);
                    test.verifyEqual(result.diagnostics.kineticEnergy(end),pi,'AbsTol',2e-10);
                    test.verifyEqual(result.state.distribution(0,[0,1]), ...
                        repmat(exp(-[0,1].^2/2)/sqrt(2*pi),2,1),'AbsTol',2e-11);
                end
            end
        end

        function unsupportedPlasmaFactorContractsFailBeforeAssembly(test)
            config=struct('tSplitName',[],'tOdeIntName','sdirk2');
            test.verifyError(@()mdemat.application.plasma.DghsScheme(config=config), ...
                'mdemat:plasma:SplittingConfiguration');
            config=struct('tSplitName','strang','tOdeIntName',{{'sdirk2','fe'}});
            for cls={'mdemat.application.plasma.DghsScheme','mdemat.application.plasma.ApDghsScheme'}
                test.verifyError(@()feval(cls{1},config=config), ...
                    'mdemat:plasma:NonlinearTimeMethod');
            end
        end

        function plasmaLieAndStrangSelectDifferentNoncommutingMaps(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,2*pi],6);
            spatial=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(1, 1, representation="nodal"));
            velocity=mdemat.common.spm.hermiteSpace(1,4);
            initial=@(x,nh)[1+0.2*cos(x);zeros(nh-1,size(x,2))];
            values=cell(1,2); names={'lie_trotter','strang'};
            for index=1:2
                config=struct('tSplitName',names{index},'tau0',Inf);
                problem=mdemat.application.plasma.problem(spatial,velocity,initial, ...
                    0.02,0.02,method='dghs',config=config);
                [result,scheme]=mdemat.application.plasma.solve(problem);
                values{index}=result.state.Dofs.D;
                test.verifyEqual(scheme.TDisc.Order,index);
                test.verifyEqual(result.diagnostics.mass(end),2*pi,'AbsTol',2e-10);
            end
            test.verifyGreaterThan(norm(values{1}-values{2},'fro'),1e-9);
        end

        function radiationAxisOrderIsDistinctFromTensorCardinality(test)
            macro= ...
                mdemat.common.spm.angularSpace(2,1,reduction='topology');
            velocity=mdemat.custom.kinetic.WeightedSumSpace(macro,[]);
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[1,1]);
            for pattern={'Q','P'}
                element=mdemat.common.fem.orthotopeExpansion(2, 2,pattern=pattern{1});
                space=mdemat.common.fem.Space(mesh,element);
                problem=mdemat.application.radiation.problem(space,velocity,1,0,0.01);
                [result,scheme]=mdemat.application.radiation.solve(problem);
                test.verifyEqual(scheme.Config.xBasisOrder,3);
                test.verifyEqual(scheme.Config.xBasisPattern,pattern{1});
                test.verifyEqual(result.spatialBasis.PerAxisSizes,[3,3]);
                test.verifyEqual(result.spatialBasis.LocalDofs,space.NLocalDofs);
                bad=problem; bad.config.xBasisOrder=space.NLocalDofs;
                test.verifyError(@()mdemat.application.radiation.solve(bad), ...
                    'MdeMat:Radiation:SpatialOrderMetadata');
            end
        end

        function weightedPhysicalBoundaryTraceUsesInteriorOutflow(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1],[2,3]);
            spatial=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(2, 1, representation="nodal"));
            initial=@(x,v,t)1+0.2*v(1,:)+0.1*v(2,:).^2;
            boundary=@(x,v,t)2-0.1*v(1,:);
            for mode={'micro','combined'}
                for decomposition={'partial','full'}
                    macro=[];
                    if strcmp(mode{1},'combined')
                        macro= ...
                            mdemat.common.spm.angularSpace(2,2,reduction='topology');
                    end
                    micro= ...
                        mdemat.custom.kinetic.angularSamples(2,8,reduction='topology');
                    velocity=mdemat.custom.kinetic.WeightedSumSpace(macro,micro);
                    state=mdemat.application.radiation.MacroMicroState(spatial,velocity);
                    state.setDecomposition(decomposition{1}); state.setScaling(0.2);
                    state.setDof('U',state.macroFit(initial));
                    state.setDof('G',state.microFit(initial));
                    macroTrace=state.macroTraceEvaluate(1,boundary);
                    microTrace=state.microTraceEvaluate(1,boundary);
                    variadic=@(x,v,varargin)2-0.1*v(1,:);
                    test.verifyEqual(state.macroTraceEvaluate(1,variadic),macroTrace,'AbsTol',3e-12);
                    test.verifyEqual(state.microTraceEvaluate(1,variadic),microTrace,'AbsTol',3e-12);
                    chart=micro.Projection.Nodes;
                    actual=velocity.evalRhs(chart,microTrace.');
                    if ~isempty(macro)
                        moments=velocity.LhsWeight.*macroTrace.';
                        coefficients=macro.solveMoments(moments);
                        actual=actual+macro.eval(chart,coefficients);
                    end
                    physical=state.VRhsNodes;
                    expected=boundary([],physical,0);
                    outgoing=physical(1,:)<0; % x=0 has outward normal (-1,0).
                    interior=initial([],physical,0);
                    expected(outgoing)=interior(outgoing);
                    test.verifyEqual(actual,repmat(expected,size(actual,1),1),'AbsTol',3e-11);
                end
            end
        end

        function separateCallbacksCannotReuseStaleMacroWorkspace(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            spatial=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(1, 1));
            macro= ...
                mdemat.common.spm.angularSpace(1,1,reduction='symmetry');
            micro= ...
                mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry');
            velocity=mdemat.custom.kinetic.WeightedSumSpace(macro,micro);
            state=mdemat.application.radiation.MacroMicroState(spatial,velocity);
            initial=@(x,v,t)1+0.1*v;
            other=@(x,v,t)2+0.3*v;
            state.macroFit(initial);
            actual=state.microFit(other);
            fresh=mdemat.application.radiation.MacroMicroState(spatial,velocity);
            expected=fresh.microFit(other);
            test.verifyEqual(actual,expected,'AbsTol',2e-13);
            test.verifyEmpty(state.Cache);
            test.verifyEmpty(fresh.Cache);
        end
    end
end
