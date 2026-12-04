classdef TestRadiationPreparation < matlab.unittest.TestCase
    % Rebuilding a run is distinct from fitting fresh physical data.
    methods (Test)
        function prepareDoesNotEvaluateFreshCallbacksOrRewriteAcceptedData(test)
            [config,prototype]=model(2);
            % P2 has six modes but nine tensor quadrature points. A coupled
            % nonpolynomial physical coefficient cannot be replaced by its
            % fitted P2 representation without changing the weighted mass.
            scattering=@(X)1+.2*cos(11*X(1,:)+7*X(2,:));
            absorption=@(X).2+.03*sin(9*X(1,:)+5*X(2,:));
            config.scattering=scattering;config.absorption=absorption;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=scheme.initialize(prototype);
            state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
            state.Coefs.SU=42*ones(size(state.Dofs.U));
            state.Coefs.SG=43*ones(size(state.Dofs.G));
            state.Cache=struct('Sentinel',79);state.Status=0;
            before=workspace(state);levels=state.Levels;decomposition=state.Decomposition;
            lhsWeight=state.VDisc.LhsWeight;rhsWeight=state.VDisc.RhsWeight;
            timeline=mdemat.common.dae.structured.snapshotIntegrator(scheme.TDisc);
            linear=scheme.L;mass=scheme.M;candidate=pack(state);
            forcing=scheme.S(candidate,0.03);freshCalls=0;
            raw=mdemat.common.fem.multiplicationMatrix(state.XDisc,scattering);
            fitted=@(X)reshape(mdemat.common.fem.evaluateAtPoints(state.XDisc,state.Coefs.CS,X),1,[]);
            projected=mdemat.common.fem.multiplicationMatrix(state.XDisc,fitted);
            test.verifyGreaterThan(norm(raw-projected,'fro'),1e-6);
            scatteringCalls=0;absorptionCalls=0;
            % Configuration is intentionally frozen after construction.
            % A cold owner receives the same physical coefficient functions
            % and restored method memory. It may evaluate raw model data to
            % rebuild operators, but must never refit accepted coefficient
            % fields or evaluate the initial condition.
            patch=config;
            patch.ic=@forbiddenFreshCallback;
            patch.scattering=@countedScattering;
            patch.absorption=@countedAbsorption;
            replacement=mdemat.application.radiation.MmDgScheme(config=patch);
            replacement.TDisc=mdemat.common.dae.structured.restoreIntegrator(timeline);
            rebuilt=replacement.prepare(state);
            test.verifyEqual(freshCalls,0);
            % One raw quadrature evaluation per operator, without an extra
            % coefficient fit. The assembled and action routes retain their
            % existing physical-coefficient construction contract.
            test.verifyEqual(scatteringCalls,1);test.verifyEqual(absorptionCalls,1);
            test.verifyTrue(rebuilt==state);
            test.verifyEqual(workspace(state),before);
            test.verifyEqual(state.Levels,levels);test.verifyEqual(state.Decomposition,decomposition);
            test.verifyEqual(state.VDisc.LhsWeight,lhsWeight);test.verifyEqual(state.VDisc.RhsWeight,rhsWeight);
            test.verifyEqual(mdemat.common.dae.structured.snapshotIntegrator(replacement.TDisc),timeline);
            test.verifyEqual(replacement.L,linear);test.verifyEqual(replacement.M,mass);
            test.verifyEqual(replacement.S(candidate,0.03),forcing,AbsTol=2e-13);
            test.verifyEqual(workspace(state),before);
            function values=forbiddenFreshCallback(varargin) %#ok<INUSD,STOUT>
                freshCalls=freshCalls+1;
                error('mdemat:test:FreshRadiationCallback','prepare must not evaluate the initial condition.');
            end
            function values=countedScattering(X)
                scatteringCalls=scatteringCalls+1;values=scattering(X);
            end
            function values=countedAbsorption(X)
                absorptionCalls=absorptionCalls+1;values=absorption(X);
            end
        end

        function candidateCallbacksSeeAcceptedDataEvenBeforeAnException(test)
            [config,prototype]=model();
            accepted=[];before=[];callbackCount=0;failSource=false;
            config.source=@checkedSource;config.bc=@checkedBoundary;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            accepted=scheme.initialize(prototype);
            accepted.Coefs.SU=42*ones(size(accepted.Dofs.U));
            accepted.Coefs.SG=43*ones(size(accepted.Dofs.G));
            accepted.Cache=struct('Sentinel',83);accepted.Status=0;
            before=workspace(accepted);
            timeline=mdemat.common.dae.structured.snapshotIntegrator(scheme.TDisc);
            packed=pack(accepted);candidate=packed+0.01*sin((1:numel(packed)).');
            reference=scheme.S(candidate,0.1);unchanged=scheme.S(packed,0.1);
            test.verifyGreaterThan(callbackCount,0);
            test.verifyGreaterThan(norm(reference-unchanged),1e-3);
            test.verifyEqual(workspace(accepted),before);
            failSource=true;
            test.verifyError(@()scheme.S(candidate,0.2),'mdemat:test:RadiationSourceFailure');
            test.verifyEqual(workspace(accepted),before);
            failSource=false;
            test.verifyError(@()scheme.S(candidate,-1),'mdemat:test:RadiationBoundaryFailure');
            test.verifyError(@()scheme.S(candidate(1:end-1),0.1),'mdemat:radiation:StageState');
            test.verifyEqual(workspace(accepted),before);
            test.verifyEqual(mdemat.common.dae.structured.snapshotIntegrator(scheme.TDisc),timeline);
            test.verifyEqual(scheme.S(candidate,0.1),reference,AbsTol=2e-13);
            test.verifyEqual(workspace(accepted),before);
            function values=checkedSource(x,~,time)
                checkAccepted();
                if failSource,error('mdemat:test:RadiationSourceFailure','Deliberate candidate source failure.');end
                values=(1+time)*ones(1,size(x,2));
            end
            function values=checkedBoundary(x,~,time)
                checkAccepted();
                if time<0,error('mdemat:test:RadiationBoundaryFailure','Deliberate boundary failure after source work.');end
                values=zeros(1,size(x,2));
            end
            function checkAccepted()
                if ~isempty(accepted)
                    callbackCount=callbackCount+1;
                    test.verifyEqual(workspace(accepted),before);
                end
            end
        end
    end
end
function value=workspace(state)
value=struct('Dofs',state.Dofs,'Coefs',state.Coefs,'History',state.History, ...
    'Cache',state.Cache,'Status',state.Status);
end
function values=pack(state),values=[state.Dofs.U(:);state.Dofs.G(:)];end
function [config,state]=model(degree)
if nargin<1,degree=0;end
mesh=mdemat.data.mesh.Grid.uniform([0,0.5,0,0.25],[2,1]);
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,degree,pattern='P'));
macro=mdemat.common.spm.angularSpace(2,2,reduction='topology',np=4);
micro=mdemat.custom.kinetic.angularSamples(2,4,reduction='topology');
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',2,'xBasisOrder',degree+1,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'vDimReduction','topology','nu',2,'nv',4, ...
    'E',1/(2*pi),'epsilon',1,'decomposition','','timeScale',1, ...
    'scatteringScale',-1,'absorptionScale',1,'ic',@(x,v)(1+.1*cos(2*pi*x(1,:))).*(1+.2*v(1,:)), ...
    'bc',@(x,v,t)zeros(1,size(x,2)),'scattering',1,'absorption',.2, ...
    'source',@(x,v,t)(1+t)*ones(1,size(x,2)),'tOdeIntName','fe','tSplitName','', ...
    'tFinal',.08,'dt',.02,'cfl',[],'verbose',0);
end
