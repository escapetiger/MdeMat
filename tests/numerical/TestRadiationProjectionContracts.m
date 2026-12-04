classdef TestRadiationProjectionContracts < matlab.unittest.TestCase
    % Native angular quadrature, full micro projection and physical density.
    methods (Test)
        function resolvedCheckerboardDoesNotGenerateMicroDensity(test)
            [scheme,state]=model(2,false,1,'',1/64);
            h=1/64;nodes=state.VDisc.Rhs.Projection.Nodes;
            theta=nodes(1,:);spatial=state.XDisc.fit(@(x)1-2*(x(1,:)>=h));
            g=cos(2*theta);projection=microProjection(state);
            test.verifyLessThan(norm(projection*g.'),3e-14);
            state.Dofs.U=zeros(state.NXDofs,state.NVMacroDofs);
            state.Dofs.G=spatial*g;
            rhs=fullRhs(scheme,pack(state),0);
            derivative=reshape(rhs(state.NXDofs*state.NVMacroDofs+1:end), ...
                state.NXDofs,state.NVMicroDofs);
            moments=physicalMicroMoments(state,derivative);
            test.verifyLessThan(norm(moments,'fro'),2e-10);
            % Independent negative control for the old top-only projection:
            % |vx| viscosity creates this nonzero density moment from cos2θ.
            weights=state.VDisc.Rhs.Projection.Weights;
            oldDensityDerivative=-2/h*sum(weights.*abs(cos(theta)).*g);
            test.verifyGreaterThan(abs(oldDensityDerivative),100);
            test.verifyLessThan(norm(physicalMicroMoments(state,state.Dofs.G),'fro'),3e-13);
            state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
            test.verifyLessThan(norm(physicalMicroMoments(state,state.Dofs.G),'fro'),2e-12);
        end

        function resolvedPeriodicAndInflowStepsPreserveAllMicroMacroMoments(test)
            for dimensions=[1,2]
                for boundary=[false,true]
                    for epsilon=[1,.2]
                        for decomposition={'partial','full'}
                            [scheme,state]=model(dimensions,boundary,epsilon,decomposition{1},.25);
                            projection=microProjection(state);
                            macro=state.VDisc.Lhs.Basis.eval( ...
                                state.VDisc.Rhs.Projection.Nodes).';
                            test.verifyLessThan(norm(projection*macro-eye(state.NVMacroDofs),'fro'),3e-13);
                            samples=sin(sqrt(2)*(1:state.NVMicroDofs).');
                            samples=samples-macro*(projection*samples);
                            coefficients=state.VDisc.Rhs.fitSamples(samples);
                            spatial=state.XDisc.fit(@(x)1+.2*x(1,:));
                            state.Dofs.G=spatial*(coefficients./state.VDisc.RhsWeight).';
                            state.Dofs.U=(1:state.NXDofs).'*cos(1:state.NVMacroDofs)/10;
                            test.verifyLessThan(norm(physicalMicroMoments(state,state.Dofs.G),'fro'),3e-13);
                            rhs=fullRhs(scheme,pack(state),.031);
                            derivative=reshape(rhs(state.NXDofs*state.NVMacroDofs+1:end), ...
                                state.NXDofs,state.NVMicroDofs);
                            test.verifyLessThan(norm(physicalMicroMoments(state,derivative),'fro'),3e-10);
                            state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
                            test.verifyLessThan(norm(physicalMicroMoments(state,state.Dofs.G),'fro'),3e-12);
                            nodes=state.VDisc.Rhs.Projection.Nodes;
                            weights=state.VDisc.Rhs.Projection.Weights(:);
                            reference=zeros(dimensions,1);
                            test.verifyEqual(state.density(reference), ...
                                state.distribution(reference,nodes)*weights,'AbsTol',3e-12);
                        end
                    end
                end
            end
        end

        function mixedDensityIncludesArbitraryMicroMomentsAndSummandWeights(test)
            [~,state]=model(2,false,1,'',.25);
            count=state.NXDofs;m=state.NVMacroDofs;n=state.NVMicroDofs;
            state.Dofs.U=reshape(1:count*m,count,m)/7+1i/5;
            state.Dofs.G=reshape(1:count*n,count,n)/13-1i/3;
            state.VDisc.setLhsWeight([.3;0;-2]);
            weights=(1:n).'/n;weights(2)=0;weights(3)=-2;
            state.VDisc.setRhsWeight(weights*(1+.2i));
            state.Dofs.F=1e6*ones(count,n);
            reference=[-.2,.3;.1,-.1];
            nodes=state.VDisc.Rhs.Projection.Nodes;
            quadrature=state.VDisc.Rhs.Projection.Weights(:);
            expected=state.distribution(reference,nodes)*quadrature;
            test.verifyEqual(state.density(reference),expected,'AbsTol',3e-12);
            test.verifyGreaterThan(norm(expected-state.XDisc.eval(reference,state.Dofs.U(:,1))),1);
        end

        function pureMacroDensityUsesPhysicalMeasureAndItsWeight(test)
            space=spatialSpace(1,.5,2);
            macro= ...
                mdemat.common.spm.angularSpace(1,3,reduction='symmetry',np=8);
            state=mdemat.application.radiation.MacroMicroState(space, ...
                mdemat.custom.kinetic.WeightedSumSpace(macro,[],lhsWeight=[2;-.5;3]));
            state.Dofs.U=(1:space.NGlobalDofs).'*[1+.2i,.3,-.7];
            state.Dofs.G=[];
            reference=[-.3,.2];
            % ∫[-1,1]phi0=1 and the other normalized Legendre modes
            % have zero physical integral. The first summand weight is2.
            expected=space.eval(reference,2*state.Dofs.U(:,1));
            test.verifyEqual(state.density(reference),expected,'AbsTol',2e-12);
        end

        function pureMicroDensityUsesTwoPhysicalOrdinateWeights(test)
            space=spatialSpace(1,.5,2);
            micro= ...
                mdemat.custom.kinetic.angularSamples(1,2,reduction='topology');
            state=mdemat.application.radiation.MacroMicroState(space, ...
                mdemat.custom.kinetic.WeightedSumSpace([],micro,rhsWeight=[2;-3]));
            count=space.NGlobalDofs;
            state.Dofs.G=[(1:count).'+.3i,-2*(1:count).'-1i];
            reference=[-.3,.2];
            % S^0 has the two unit physical weights, not1/2 probability.
            expected=space.eval(reference,2*state.Dofs.G(:,1)-3*state.Dofs.G(:,2));
            test.verifyEqual(state.density(reference),expected,'AbsTol',2e-12);
        end

        function modalMicroDensityAlsoRemovesTheEnergyMetric(test)
            space=spatialSpace(1,.5,2);
            micro= ...
                mdemat.common.spm.angularSpace(1,3,reduction='symmetry',np=8);
            state=mdemat.application.radiation.MacroMicroState(space, ...
                mdemat.custom.kinetic.WeightedSumSpace([],micro,rhsWeight=[.2;-1;4]));
            state.Dofs.G=(1:space.NGlobalDofs).'*[2-.3i,.7,-.2];
            reference=[-.3,.2];
            expected=space.eval(reference,.2*state.Dofs.G(:,1));
            test.verifyEqual(state.density(reference),expected,'AbsTol',2e-12);
        end

        function unresolvedHybridRemainsAvailableWithoutAnInvarianceClaim(test)
            spatial=spatialSpace(2,.25,1);
            macro= ...
                mdemat.common.spm.angularSpace(2,6,reduction='topology',np=4);
            micro= ...
                mdemat.custom.kinetic.angularSamples(2,4,reduction='topology');
            state=mdemat.application.radiation.MacroMicroState(spatial,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
            config=modelConfig(2,false,1,'');config.nu=6;config.nv=4;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            state=scheme.initialize(state);
            count=state.NXDofs;m=state.NVMacroDofs;n=state.NVMicroDofs;
            state.Dofs.U=reshape(1:count*m,count,m)/19;
            state.Dofs.G=reshape(1:count*n,count,n)/11;
            nodes=micro.Projection.Nodes;
            % Each summand has its own physical quadrature. The macro
            % Fourier rule integrates every nonconstant mode to zero;
            % the four unit-weighted micro ordinates contribute their sum.
            expected=spatial.eval(zeros(2,1),state.Dofs.U(:,1)+(2*pi/n)*sum(state.Dofs.G,2));
            test.verifyEqual(state.density(zeros(2,1)),expected,'AbsTol',2e-12);
            test.verifySize(scheme.L,[count*(m+n),count*(m+n)]);
            % The representation is intentionally underresolved. Availability
            % and physical native quadrature do not imply P*E=I or PG=0.
            projection=microProjection(state);
            angular=macro.Basis.eval(nodes).';
            test.verifyGreaterThan(norm(projection*angular-eye(m),'fro'),1);
        end
    end
end

function [scheme,state]=model(dimensions,boundary,epsilon,decomposition,h)
space=spatialSpace(dimensions,h,1);
if dimensions==1,reduction='symmetry';else,reduction='topology';end
macro= ...
    mdemat.common.spm.angularSpace(dimensions,2,reduction=reduction,np=16);
micro= ...
    mdemat.custom.kinetic.angularSamples(dimensions,16,reduction=reduction);
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
scheme=mdemat.application.radiation.MmDgScheme(config=modelConfig(dimensions,boundary,epsilon,decomposition));
state=scheme.initialize(state);
end

function config=modelConfig(dimensions,boundary,epsilon,decomposition)
if dimensions==1,reduction='symmetry';equilibrium=.5;else,reduction='topology';equilibrium=1/(2*pi);end
config=struct('nDims',dimensions,'xBasisOrder',1,'xBasisType','modal', ...
    'xBasisPattern','P','xPenaltyType',{{'boundary','right';'left',''}}, ...
    'vDimReduction',reduction,'nu',2,'nv',16,'E',equilibrium, ...
    'epsilon',epsilon,'decomposition',decomposition,'timeScale',1, ...
    'scatteringScale',-1,'absorptionScale',1,'ic',0,'bc',[], ...
    'scattering',1,'absorption',[],'source',[], ...
    'tOdeIntName','fe','tSplitName','','tFinal',.02,'dt',1e-4,'cfl',[],'verbose',0);
if boundary
    config.bc=@(x,v,t).7+.2*v(1,:)+.05*(1+t)*v(1,:).^2+0*x(1,:);
    config.source=@(x,v,t).1*(1+t)*v(1,:).^3+0*x(1,:);
end
end

function space=spatialSpace(dimensions,h,order)
mesh=mdemat.data.mesh.Grid.uniform(repmat([0,2*h],1,dimensions),2*ones(1,dimensions));
space=mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(dimensions, order-1,pattern='P'));
end

function projection=microProjection(state)
points=state.VDisc.Rhs.Projection.Nodes;
basis=state.VDisc.Lhs.Basis;
equilibrium=basis.Rhs.eval(points).^2;
projection=basis.eval(points).*(state.VDisc.Rhs.Projection.Weights./equilibrium);
end

function moments=physicalMicroMoments(state,coefficients)
weights=state.VDisc.RhsWeight;
if ~isempty(weights),coefficients=coefficients.*weights.';end
values=coefficients*state.VDisc.Rhs.Projection.Values;
moments=values*microProjection(state).';
end

function value=pack(state)
value=[state.Dofs.U(:);state.Dofs.G(:)];
end

function value=fullRhs(scheme,state,time)
source=scheme.S;
if isa(source,'function_handle'),source=source(state,time);
elseif isstruct(source),source=source.timeFunction(time);end
if isempty(source),source=zeros(size(state));end
value=full(scheme.M\(scheme.L*state+source));
end
