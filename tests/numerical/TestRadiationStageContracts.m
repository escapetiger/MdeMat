classdef TestRadiationStageContracts < matlab.unittest.TestCase
    % Actual application boundary sources must respect the RK stage state.
    methods (Test)
        function preparePreservesTheAcceptedStateAndIntegratorMemory(test)
            [config,prototype]=model('homogeneous-exterior',0.08);
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=scheme.initialize(prototype);
            state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
            state.Coefs.SU=42*ones(size(state.Dofs.U));
            state.Coefs.SG=43*ones(size(state.Dofs.G));
            state.Cache=struct('Sentinel',71);state.Status=0;
            before=workspace(state);levels=state.Levels;decomposition=state.Decomposition;
            lhsWeight=state.VDisc.LhsWeight;rhsWeight=state.VDisc.RhsWeight;
            timeline=mdemat.common.dae.structured.snapshotIntegrator(scheme.TDisc);
            result=scheme.prepare(state);
            test.verifyTrue(result==state);
            test.verifyEqual(workspace(state),before);
            test.verifyEqual(state.Levels,levels);test.verifyEqual(state.Decomposition,decomposition);
            test.verifyEqual(state.VDisc.LhsWeight,lhsWeight);test.verifyEqual(state.VDisc.RhsWeight,rhsWeight);
            test.verifyEqual(mdemat.common.dae.structured.snapshotIntegrator(scheme.TDisc),timeline);
        end

        function callbacksObserveAnUnmodifiedAcceptedStateDuringEveryTrial(test)
            [config,prototype]=model('homogeneous-exterior',0.08);
            accepted=[];before=[];seen=0;
            config.source=@source;config.bc=@boundary;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            accepted=scheme.initialize(prototype);
            accepted.Cache=struct('Sentinel',73);accepted.Status=0;
            accepted.Coefs.SU=42*ones(size(accepted.Dofs.U));
            accepted.Coefs.SG=43*ones(size(accepted.Dofs.G));
            before=workspace(accepted);
            candidate=pack(accepted)+0.01*sin((1:numel(pack(accepted))).');
            reference=scheme.S(candidate,0.1);
            test.verifyGreaterThan(seen,0);
            test.verifyEqual(workspace(accepted),before);
            test.verifyError(@()scheme.S(candidate,-1),'mdemat:test:StageScratchFailure');
            test.verifyEqual(workspace(accepted),before);
            test.verifyEqual(scheme.S(candidate,0.1),reference,AbsTol=2e-13);
            function values=source(x,~,time)
                checkAccepted();
                if time<0,error('mdemat:test:StageScratchFailure','Deliberate stage source failure.');end
                values=(1+time)*ones(1,size(x,2));
            end
            function values=boundary(x,~,~)
                checkAccepted();values=zeros(1,size(x,2));
            end
            function checkAccepted()
                if ~isempty(accepted)
                    seen=seen+1;
                    test.verifyEqual(workspace(accepted),before);
                end
            end
        end

        function boundaryCandidatesRestoreAcceptedWorkspaceEvenOnFailure(test)
            [config,prototype]=model('homogeneous-exterior',0.08);
            config.source=@(x,v,t)(1+t)*ones(1,size(x,2));
            config.bc=@guardedBoundary;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=scheme.initialize(prototype);
            state.Coefs.SU=42*ones(size(state.Dofs.U));
            state.Coefs.SG=43*ones(size(state.Dofs.G));
            state.Cache=struct('Sentinel',17);state.Status=0;
            before=workspace(state);beforeTime=scheme.TDisc.Time;
            accepted=pack(state);candidate=accepted+0.01*sin((1:numel(accepted)).');
            first=scheme.S(accepted,0.1);second=scheme.S(candidate,0.1);
            test.verifyGreaterThan(norm(second-first),1e-3);
            test.verifyEqual(workspace(state),before);
            test.verifyEqual(scheme.TDisc.Time,beforeTime);
            test.verifyError(@()scheme.S(candidate,-1),'mdemat:test:BoundaryFailure');
            test.verifyEqual(workspace(state),before);
            test.verifyEqual(scheme.TDisc.Time,beforeTime);
            test.verifyError(@()scheme.S(candidate(1:end-1),0.1),'mdemat:radiation:StageState');
            test.verifyEqual(workspace(state),before);
        end

        function boundaryEvolutionMatchesTheFullAffineRkMethodAndOrder(test)
            finalTime=0.08;steps=[0.02,0.01,0.005];
            for kind={'homogeneous-exterior','linear-time-inflow'}
                [config,prototype]=model(kind{1},finalTime);
                scheme=mdemat.application.radiation.MmDgScheme(config=config);
                state=scheme.initialize(prototype);initial=pack(state);count=numel(initial);
                [A,b0,b1]=generator(scheme,state);
                augmented=[A,b1,b0;zeros(1,count),0,1;zeros(1,count+2)];
                exact=expm(finalTime*augmented)*[initial;0;1];exact=exact(1:count);
                for method={'fe','ssprk2','sdirk3'}
                    [tableau,weights,abscissae,order]=rkTableau(method{1});
                    errors=zeros(size(steps));oracleErrors=zeros(size(steps));
                    for index=1:numel(steps)
                        dt=steps(index);nSteps=round(finalTime/dt);
                        runConfig=config;runConfig.tOdeIntName=method{1};runConfig.dt=dt;
                        runScheme=mdemat.application.radiation.MmDgScheme(config=runConfig);
                        actual=runScheme.initialize(prototype.copy());independent=initial;
                        for step=1:nSteps
                            actual=runScheme.preStep(actual);actual=runScheme.step(actual);
                            actual=runScheme.postStep(actual);
                            independent=tableauStep(independent,(step-1)*dt,dt, ...
                                A,b0,b1,tableau,weights,abscissae);
                            if step==1
                                test.verifyLessThan(norm(pack(actual)-independent)/max(1,norm(independent)),1e-10);
                            end
                        end
                        test.verifyEqual(actual.History.time(end),finalTime,'AbsTol',3e-15);
                        errors(index)=norm(pack(actual)-exact)/norm(exact);
                        oracleErrors(index)=norm(independent-exact)/norm(exact);
                    end
                    % Both the independent tableau and production method
                    % must attain their declared order on the same operator.
                    test.verifyGreaterThan(log2(oracleErrors(2)/oracleErrors(3)),order-0.3);
                    test.verifyGreaterThan(log2(errors(2)/errors(3)),order-0.3);
                end
            end
        end

        function sourceOnlyIsAnExplicitTimeFunctionWithScopedWorkspace(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            spatial=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(1, 0));
            micro= ...
                mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry');
            state=mdemat.application.radiation.MacroMicroState(spatial,mdemat.custom.kinetic.WeightedSumSpace([],micro));
            config=struct('nDims',1,'nu',0,'nv',3,'E',0.5,'vDimReduction','symmetry', ...
                'xBasisOrder',1,'xBasisType','modal','xBasisPattern','P', ...
                'ic',0,'bc',[],'source',@guardedSource,'scattering',[], ...
                'tOdeIntName','sdirk3','tFinal',0.08,'dt',0.02,'cfl',[],'verbose',0);
            scheme=mdemat.application.radiation.MmDgScheme(config=config);state=scheme.initialize(state);
            test.verifyTrue(isstruct(scheme.S) && isscalar(scheme.S) && ...
                isequal(fieldnames(scheme.S),{'timeFunction'}));
            state.Coefs.SG=51*ones(size(state.Dofs.G));
            state.Cache=struct('Sentinel',23);state.Status=0;before=workspace(state);
            source=scheme.S.timeFunction(0.15);
            test.verifyEqual(workspace(state),before);
            derivative=state.copy();derivative.Dofs.G=reshape(scheme.M\source,2,3);
            nodes=micro.Projection.Nodes;
            test.verifyEqual(derivative.distribution(0,nodes), ...
                repmat(1.3*(1+0.1*nodes),2,1),'AbsTol',2e-13);
            test.verifyError(@()scheme.S.timeFunction(-1),'mdemat:test:SourceFailure');
            test.verifyEqual(workspace(state),before);
            for step=1:4
                state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
            end
            test.verifyEqual(state.distribution(0,nodes), ...
                repmat((0.08+0.08^2)*(1+0.1*nodes),2,1),'AbsTol',3e-12);
            test.verifyEqual(state.History.time(end),0.08,'AbsTol',2e-15);
        end
    end
end

function values=guardedBoundary(x,~,time)
if time<0,error('mdemat:test:BoundaryFailure','Deliberate boundary failure after source work.');end
values=zeros(1,size(x,2));
end
function values=guardedSource(x,v,time)
if time<0,error('mdemat:test:SourceFailure','Deliberate source failure inside scoped work.');end
values=(1+2*time)*(1+0.1*v(1,:))+zeros(1,size(x,2));
end
function value=workspace(state)
value=struct('Dofs',state.Dofs,'Coefs',state.Coefs,'Cache',state.Cache, ...
    'Status',state.Status,'History',state.History);
end
function [A,b0,b1]=generator(scheme,state)
count=numel(pack(state));zero=zeros(count,1);
b0=completeRhs(scheme,state,zero,0);b1=completeRhs(scheme,state,zero,1)-b0;A=zeros(count,count);
for column=1:count
    unit=zeros(count,1);unit(column)=1;A(:,column)=completeRhs(scheme,state,unit,0)-b0;
end
u=sin((1:count).');
assert(norm(completeRhs(scheme,state,u,0.037)-A*u-b0-0.037*b1)<1e-10*max(1,norm(A,'fro')), ...
    'mdemat:test:AffineOracle','The complete residual differs from its independent affine operator.');
end

function [config,state]=model(kind,finalTime)
mesh=mdemat.data.mesh.Grid.uniform([0,0.5,0,0.25],[2,1]);
space=mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(2, 0,pattern='P'));
macro=mdemat.common.spm.angularSpace(2,2, ...
    reduction='topology',np=4);
micro=mdemat.custom.kinetic.angularSamples(2,4, ...
    reduction='topology');
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',2,'xBasisOrder',1,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'vDimReduction','topology', ...
    'nu',2,'nv',4,'E',1/(2*pi),'epsilon',1,'decomposition','', ...
    'timeScale',1,'scatteringScale',-1,'absorptionScale',1, ...
    'ic',@(x,v)(1+0.1*cos(2*pi*x(1,:))).*(1+0.2*v(1,:)), ...
    'bc',@(x,v,t)zeros(1,size(x,2)),'scattering',1,'absorption',[],'source',[], ...
    'tOdeIntName','fe','tSplitName','','tFinal',finalTime,'dt',0.02,'cfl',[],'verbose',0);
if strcmp(kind,'linear-time-inflow')
    config.ic=0;
    config.bc=@(x,v,t)(1+2*t)*double(any(x==0,1))/(2*pi);
end
end


function next=tableauStep(initial,time,dt,A,b0,b1,tableau,weights,abscissae)
stages=cell(1,numel(weights));identity=eye(numel(initial));
for i=1:numel(weights)
    base=initial;
    for j=1:i-1,base=base+dt*tableau(i,j)*stages{j};end
    forcing=b0+(time+dt*abscissae(i))*b1;
    candidate=(identity-dt*tableau(i,i)*A)\(base+dt*tableau(i,i)*forcing);
    stages{i}=A*candidate+forcing;
end
next=initial;
for i=1:numel(weights),next=next+dt*weights(i)*stages{i};end
end


function [A,b,c,order]=rkTableau(method)
switch method
    case 'fe',A=0;b=1;c=0;order=1;
    case 'ssprk2',A=[0,0;1,0];b=[0.5,0.5];c=[0,1];order=2;
    case 'sdirk3'
        gamma=0.435866521508459;
        b1=-1.5*gamma^2+4*gamma-0.25;b2=1.5*gamma^2-5*gamma+1.25;
        A=[gamma,0,0;(1-gamma)/2,gamma,0;b1,b2,gamma];b=[b1,b2,gamma];
        c=[gamma,(1+gamma)/2,1];order=3;
end
end


function values=completeRhs(scheme,state,vector,time)
dofs=state.Dofs;coefs=state.Coefs;cache=state.Cache;status=state.Status;
guard=onCleanup(@()restore(state,dofs,coefs,cache,status));
ng=state.NXDofs;m=state.NVMacroDofs;
state.Dofs.U=reshape(vector(1:ng*m),ng,m);
state.Dofs.G=reshape(vector(ng*m+1:end),ng,state.NVMicroDofs);
state.reset();state.kineticReconstruct();
source=scheme.S;if isa(source,'function_handle'),source=source(vector,time);end
if isempty(source),source=zeros(size(vector));end
values=full(scheme.M\(scheme.L*vector+source));
end

function restore(state,dofs,coefs,cache,status)
state.Dofs=dofs;state.Coefs=coefs;state.Cache=cache;state.Status=status;
end

function values=pack(state)
values=[state.Dofs.U(:);state.Dofs.G(:)];
end
