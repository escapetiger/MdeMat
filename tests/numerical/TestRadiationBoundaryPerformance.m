classdef TestRadiationBoundaryPerformance < matlab.unittest.TestCase
    methods (Test)
        function stationaryAngularFieldBalancesActualBoundarySource(test)
            % Four face samples and four micro modes deliberately make the
            % old points-by-fields boundary callback a square matrix. Eight
            % modes retain the ordinary rectangular comparison as well.
            for nv=[4,8]
                for budget=[1,2^30]
                    checkStationaryBalance(test,1,[2,2],nv,budget);
                end
            end
        end

        function macroSquareTraceKeepsItsPhysicalComponentAxis(test)
            % On one P2 cell, each face has three quadrature samples: this
            % equals the three macro modes, independently of micro layout.
            for budget=[1,2^30]
                checkStationaryBalance(test,2,[1,1],8,budget);
            end
        end
    end
end

function checkStationaryBalance(test,degree,resolution,nv,budget)
% Any x-independent angular distribution solves free transport when imposed
% on inflow. Its quadratic angular part has a nonzero micro residual.
spatial=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,.5,0,.25],resolution), ...
    mdemat.common.fem.orthotopeExpansion(2,degree,pattern='P'));
macro=mdemat.common.spm.angularSpace(2,2,reduction='topology',np=nv);
micro=mdemat.custom.kinetic.angularSamples(2,nv,reduction='topology');
state=mdemat.application.radiation.MacroMicroState(spatial, ...
    mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
field=@(~,v,~)1+.2*v(1,:)+.3*v(1,:).^2;
config=struct('nDims',2,'xBasisOrder',degree+1,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'vDimReduction','topology', ...
    'nu',2,'nv',nv,'E',1/(2*pi),'epsilon',1,'decomposition','', ...
    'timeScale',0,'scatteringScale',0,'absorptionScale',0, ...
    'ic',field,'bc',field,'scattering',[],'absorption',[],'source',[], ...
    'tOdeIntName','be','tSplitName','','tFinal',.02,'dt',.005,'cfl',[],'verbose',0, ...
    'linearAssemblyMaxBytes',budget);
scheme=mdemat.application.radiation.MmDgScheme(config=config);
cleanup=onCleanup(@()delete(scheme)); %#ok<NASGU>
state=scheme.initialize(state);
packed=[state.Dofs.U(:);state.Dofs.G(:)];
before=state.captureWorkspace();source=scheme.S(packed,.013);
if isempty(scheme.F),transport=scheme.L*packed;else,transport=scheme.F(packed,.013);end
test.verifyGreaterThan(norm(state.Dofs.G,'fro'),1e-3);
test.verifyGreaterThan(norm(source),1e-3);
test.verifyLessThan(norm(transport+source)/max(1,norm(transport)),4e-12);
test.verifyEqual(state.captureWorkspace(),before);
end
