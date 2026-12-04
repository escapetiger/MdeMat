classdef TestRadiationUnitFieldContracts < matlab.unittest.TestCase
    % Fixed-bias transport, physical collision and compiled-value contracts.
    methods (Test)
        function allSpatialOrdersAndAngularClosuresMatchLiteralPhysics(test)
            for order=1:3
                for pair=[2,16;6,4;0,4;2,0].'
                    [config,prototype]=model(pair(1),pair(2),order,'periodic-source');
                    [assembled,reference,action,state]=twoRoutes(config,prototype);
                    vector=sin((1:numel(pack(state))).')+1i*cos(sqrt(2)*(1:numel(pack(state))).');
                    expected=assembled.L*vector;before=state.snapshot();cache=state.Cache;status=state.Status;
                    test.verifyLessThan(norm(action.F(vector,0.013)-expected)/max(1,norm(expected)),3e-13);
                    test.verifyEmpty(action.L);test.verifyEqual(action.Pattern.linearStorage.Representation,'unitFieldAction');
                    test.verifyEqual(state.snapshot(),before);test.verifyEqual(state.Cache,cache);test.verifyEqual(state.Status,status);
                    test.verifyEqual(pack(state),pack(reference));
                    closure=functions(action.F);test.verifyFalse(hasOpaque(closure.workspace));
                end
            end
        end

        function threeSourceContractsPreserveActualImplicitAndExplicitStages(test)
            for source={'periodic-source','homogeneous-boundary','time-inflow'}
                for method={'be','sdirk3','ssprk3'}
                    [config,prototype]=model(2,4,2,source{1});config.tOdeIntName=method{1};
                    [assembled,reference,action,state]=twoRoutes(config,prototype);
                    assembled.TDisc.NonlinearTolerance=1e-13;action.TDisc.NonlinearTolerance=1e-13;
                    for step=1:4
                        reference=advance(assembled,reference);state=advance(action,state);
                        test.verifyLessThan(norm(pack(state)-pack(reference))/max(1,norm(pack(reference))),2e-9);
                    end
                    test.verifyEqual(state.History.time,reference.History.time,'AbsTol',3e-15);
                end
            end
        end

        function pureMicroCollisionUsesNonuniformRowScalingAndZeroVelocity(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([-1,1],1), ...
                mdemat.common.fem.orthotopeExpansion(1, 0,pattern='P'));
            micro=mdemat.custom.kinetic.angularSamples(1,3,reduction='symmetry');
            prototype=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace([],micro));
            config=struct('nDims',1,'xBasisOrder',1,'xBasisType','modal','xBasisPattern','P', ...
                'nu',0,'nv',3,'vDimReduction','symmetry','E',0.5,'epsilon',0.7,'decomposition','', ...
                'timeScale',1,'scatteringScale',1,'absorptionScale',1,'ic',0,'bc',[], ...
                'scattering',2,'absorption',0.3,'source',[],'tOdeIntName','be', ...
                'tFinal',0.02,'dt',0.005,'cfl',[],'verbose',0,'linearAssemblyMaxBytes',1);
            scheme=mdemat.application.radiation.MmDgScheme(config=config);state=scheme.initialize(prototype);
            rows=[0.7;1;0.7];weights=[5/18;4/9;5/18];
            test.verifyEqual(state.VRhsNodes(2),0,'AbsTol',2e-15);
            test.verifyEqual(state.VRhsWeights(:)*0.5,weights,'AbsTol',2e-15);
            test.verifyEqual(scheme.Pattern.scaling(:,5),rows,'AbsTol',2e-15);
            values=[1+2i;-3+0.4i;0.2-0.7i];
            expected=2*rows.*((weights.'*values)*ones(3,1)-values)-0.3*rows.*values;
            test.verifyEqual(scheme.F(values,0),expected,'AbsTol',8e-14);
        end

        function obliqueFacesKeepTheCompletePhysicalVelocityBias(test)
            [config,~]=model(2,16,2,'time-inflow');
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;1,1;0,1],[1,2,3;1,3,4]);
            mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,[0,1,0,1]));
            config.bc=[];
            space=mdemat.common.fem.Space(mesh,triangleElement());
            macro=mdemat.common.spm.angularSpace(2,2,reduction='topology',np=16);
            micro=mdemat.custom.kinetic.angularSamples(2,16,reduction='topology');
            prototype=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
            [assembled,~,action,state]=twoRoutes(config,prototype);
            vector=sin((1:numel(pack(state))).')+1i*cos((1:numel(pack(state))).');
            expected=assembled.L*vector;
            test.verifyLessThan(norm(action.F(vector,0)-expected)/max(1,norm(expected)),3e-13);
            bias=[0.2;1];field=[0.3;-0.7];assembly=assembled.UwAmb;
            direct=assembly.assembleMatrix(field,bias);
            independent=field(1)*assembly.assembleMatrix([1;0],bias)+ ...
                field(2)*assembly.assembleMatrix([0;1],bias);
            test.verifyLessThan(norm(direct-independent,'fro')/max(1,norm(direct,'fro')),3e-14);
            % Unit direction used as bias is a different face-mask problem.
            wrong=field(1)*assembly.assembleMatrix([1;0],[1;0])+ ...
                field(2)*assembly.assembleMatrix([0;1],[0;1]);
            test.verifyGreaterThan(norm(direct-wrong,'fro'),1e-3);
        end

        function coefficientCallbacksHaveTheOriginalCompilationCount(test)
            scatteringCalls=0;absorptionCalls=0;
            [config,prototype]=model(2,4,2,'periodic-source');
            config.scattering=@scattering;config.absorption=@absorption;
            assembled=mdemat.application.radiation.MmDgScheme(config=config);assembled.initialize(prototype.copy());
            expected=[scatteringCalls,absorptionCalls];scatteringCalls=0;absorptionCalls=0;
            test.verifyGreaterThan(expected,zeros(size(expected)));
            config.linearAssemblyMaxBytes=1;
            action=mdemat.application.radiation.MmDgScheme(config=config);state=action.initialize(prototype.copy());
            test.verifyEqual([scatteringCalls,absorptionCalls],expected);
            for repeat=1:3,action.F(pack(state),0);end
            test.verifyEqual([scatteringCalls,absorptionCalls],expected);
            function values=scattering(x)
                scatteringCalls=scatteringCalls+1;values=1+0.1*cos(4*pi*x(1,:));
            end
            function values=absorption(x)
                absorptionCalls=absorptionCalls+1;values=0.1+0*x(1,:);
            end
        end

        function effectiveCapCannotRaiseTheGenericConstructionLimit(test)
            [config,prototype]=model(2,4,2,'periodic-source');
            config.linearAssemblyMaxBytes=2^35;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);scheme.initialize(prototype);
            test.verifyEqual(scheme.Pattern.linearStorage.EffectiveConstructionBytes,2^30);
            test.verifyTrue(isnumeric(scheme.L));test.verifyEmpty(scheme.F);
        end
    end
end

function [assembled,reference,action,state]=twoRoutes(config,prototype)
assembled=mdemat.application.radiation.MmDgScheme(config=config);reference=assembled.initialize(prototype.copy());
config.linearAssemblyMaxBytes=1;
action=mdemat.application.radiation.MmDgScheme(config=config);state=action.initialize(prototype.copy());
end
function [config,state]=model(nu,nv,order,source)
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,0.5,0,0.25],[2,2]), ...
    mdemat.common.fem.orthotopeExpansion(2, order-1,pattern='P'));
macro=[];micro=[];
if nu>0,macro=mdemat.common.spm.angularSpace(2,nu,reduction='topology',np=max(nv,4));end
if nv>0,micro=mdemat.custom.kinetic.angularSamples(2,nv,reduction='topology');end
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',2,'xBasisOrder',order,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'vDimReduction','topology','nu',nu,'nv',nv, ...
    'E',1/(2*pi),'epsilon',0.7,'decomposition','','timeScale',1,'scatteringScale',-1,'absorptionScale',1, ...
    'ic',@(x,v)(1+0.1*cos(2*pi*x(1,:))).*(1+0.2*v(1,:)), ...
    'bc',[],'scattering',@(x)1+0.1*cos(4*pi*x(1,:)),'absorption',0.1, ...
    'source',@(x,v,t)(1+2*t).*(1+0.1*v(1,:)).*(1+0.2*cos(4*pi*x(1,:))), ...
    'tOdeIntName','be','tSplitName','','tFinal',0.02,'dt',0.005,'cfl',[],'verbose',0);
if strcmp(source,'homogeneous-boundary'),config.bc=@(x,v,t)zeros(1,size(x,2));end
if strcmp(source,'time-inflow'),config.ic=0;config.bc=@(x,v,t)(1+2*t)*double(any(x==0,1))/(2*pi);end
end
function state=advance(scheme,state)
state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
end
function values=pack(state),values=[state.Dofs.U(:);state.Dofs.G(:)];end
function value=hasOpaque(input)
if iscell(input),value=any(cellfun(@hasOpaque,input),'all');
elseif isstruct(input)
    value=false;names=fieldnames(input);
    for element=1:numel(input)
        for index=1:numel(names),value=value||hasOpaque(input(element).(names{index}));end
    end
else,value=isobject(input)||isa(input,'function_handle');
end
end
function element=triangleElement()
geometry=mdemat.data.geometry.Simplex([0,1,0;0,0,1]);
basis=mdemat.data.function.Linear([0,0;1,0;0,1],offset=[1;0;0]);
approximation=mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
volume=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
volume.Nodes=[1/6,2/3,1/6;1/6,1/6,2/3];volume.Weights=[1,1,1]/6;
approximation.Mass=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);approximation.Design=mdemat.common.integrate.weightedGram(approximation.Basis.eval(reshape(volume.Nodes,size(volume.Nodes,1),[])),volume.Weights);
flux=mdemat.common.integrate.Integrator.empty(1,0);points=0.5+[-1,1]/(2*sqrt(3));
for face=1:3
    rule=mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(2));
    vertices=geometry.Vertices(:,geometry.Faces{face});
    rule.Nodes=vertices(:,1)+(vertices(:,2)-vertices(:,1))*points;
    rule.Weights=repmat(norm(vertices(:,2)-vertices(:,1))/2,1,2);flux(face)=rule;
end
element=mdemat.common.fem.Element(geometry, approximation.Basis, volume, flux, representation=approximation.RepresentationType, mass=approximation.Mass, design=approximation.Design);
end
