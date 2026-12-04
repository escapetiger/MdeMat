classdef TestRadiationAngularCompatibility < matlab.unittest.TestCase
    % Explicit resolved projection and retained nonconforming angular model.
    methods (Test)
        function retainedPairsExposeTheirCompiledCompatibility(test)
            pairs=[6,0;6,4;6,8;6,16;1,4;4,4;8,4;16,4];
            expected={'macroOnly','highestDegree','highestDegree','fullProjection', ...
                'fullProjection','highestDegree','highestDegree','highestDegree'};
            for index=1:size(pairs,1)
                [scheme,~]=model(pairs(index,1),pairs(index,2),1,false,1/50);
                observed=scheme.Pattern.angularCompatibility;
                test.verifyEqual(observed.Closure,expected{index});
                test.verifyEqual(observed.Defined,pairs(index,2)>0);
                test.verifyEqual(observed.Compatible,strcmp(expected{index},'fullProjection'));
                if observed.Defined && observed.Compatible
                    test.verifyLessThanOrEqual(observed.GramError,observed.GramTolerance);
                    test.verifyTrue(all(observed.TransportMomentErrors<=observed.TransportMomentTolerances));
                end
            end
        end

        function transportAliasingCannotPassOnGramAlone(test)
            [scheme,~]=model(2,3,1,false,.25);
            observed=scheme.Pattern.angularCompatibility;
            test.verifyLessThan(observed.GramError,1e-13);
            % Three shifted trapezoidal nodes integrate degree2 but alias
            % the cubic products needed for velocity transport.
            test.verifyEqual(observed.TransportMomentErrors,[1,1]/sqrt(2),'AbsTol',2e-13);
            test.verifyFalse(observed.Compatible);
            test.verifyEqual(observed.Closure,'highestDegree');
        end

        function nonconformingP1MatchesTheIndependentRetainedDegreeClosure(test)
            for pair={[6,4],[6,8],[4,4],[8,4],[16,4]}
                parameters=pair{1};[scheme,state]=model(parameters(1),parameters(2),2,false,.25);
                expected=independentPeriodicDegreeMatrix(state,parameters(1),parameters(2));
                test.verifyEqual(state.XDisc.NLocalDofs,3);
                test.verifyEqual(scheme.Pattern.angularCompatibility.Closure,'highestDegree');
                test.verifyLessThan(norm(full(scheme.L)-expected,'fro')/max(1,norm(expected,'fro')),3e-12);
            end
        end

        function compatibleP1AndP2PreserveMicroMomentsWithInflow(test)
            for order=[2,3]
                for boundary=[false,true]
                    [scheme,state]=model(6,16,order,boundary,.25);
                    test.verifyEqual(scheme.Pattern.angularCompatibility.Closure,'fullProjection');
                    nodes=state.VDisc.Rhs.Projection.Nodes;theta=nodes(1,:);
                    projection=nativeProjection(state);
                    samples=cos(7*theta).';
                    test.verifyLessThan(norm(projection*samples),3e-14);
                    coefficients=state.VDisc.Rhs.fitSamples(samples);
                    spatial=state.XDisc.fit(@(x)1+.2*x(1,:)+.3*x(2,:));
                    state.Dofs.G=spatial*coefficients.';
                    state.Dofs.U=(1:state.NXDofs).'*cos(1:state.NVMacroDofs)/30;
                    packed=[state.Dofs.U(:);state.Dofs.G(:)];
                    source=scheme.S;
                    if isempty(source),source=zeros(size(packed));
                    elseif isstruct(source),source=source.timeFunction(.031);
                    else,source=source(packed,.031);end
                    derivative=scheme.M\(scheme.L*packed+source);
                    dg=reshape(derivative(state.NXDofs*state.NVMacroDofs+1:end), ...
                        state.NXDofs,state.NVMicroDofs);
                    physical=dg*state.VDisc.Rhs.Projection.Values;
                    test.verifyLessThan(norm(physical*projection.','fro'),3e-9);
                end
            end
        end

        function coarseCos4DensityUsesEachSummandOwnRule(test)
            [~,state]=model(6,4,2,false,.25);
            spatial=state.XDisc.fit(@(x)1+.2*x(1,:));
            state.Dofs.U=zeros(state.NXDofs,state.NVMacroDofs);state.Dofs.U(:,8)=spatial;
            state.Dofs.G=zeros(state.NXDofs,4);
            left=ones(state.NVMacroDofs,1);left(8)=3;state.VDisc.setLhsWeight(left);
            right=[2;0;-1;4];state.VDisc.setRhsWeight(right);
            reference=[-.2,.3;.1,-.1];spatialValues=state.XDisc.eval(reference,spatial);
            % phi_cos4=sqrt(2)/(2pi)*cos4theta has exact macro integral0.
            % Its four micro samples have mean -1/sqrt(2), an alias.
            test.verifyEqual(state.density(reference),zeros(size(spatialValues)),'AbsTol',3e-12);
            nodes=state.VDisc.Rhs.Projection.Nodes;
            common=state.distribution(reference,nodes)*state.VDisc.Rhs.Projection.Weights(:);
            test.verifyEqual(common,-3/sqrt(2)*spatialValues,'AbsTol',3e-12);
            state.Dofs.G=spatial*ones(1,4);
            expected=(pi/2)*sum(right)*spatialValues;
            test.verifyEqual(state.density(reference),expected,'AbsTol',3e-12);
            common=state.distribution(reference,nodes)*state.VDisc.Rhs.Projection.Weights(:);
            test.verifyEqual(common,expected-3/sqrt(2)*spatialValues,'AbsTol',3e-12);
        end

        function macroMomentDensityUsesTheTransposedMassBeforeWeights(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            spatial=mdemat.common.fem.Space(mesh, ...
                mdemat.common.fem.orthotopeExpansion(1, 0));
            macro= ...
                mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=4);
            % A legal non-diagonal moment encoder on the same real basis.
            % Its explicit inverse is[1,-.3i;.3i,2]/1.91.
            macro.Mass=[2,.3i;-.3i,1];
            state=mdemat.application.radiation.MacroMicroState(spatial,mdemat.custom.kinetic.WeightedSumSpace(macro,[]));
            state.Dofs.U=[1+.2i,-.7+.1i;2-.3i,.4+.5i];
            for weights={[2;-.5],[2;0],[1+.3i;-2i]}
                w=weights{1};state.VDisc.setLhsWeight(w);
                % Only the constant Legendre mode has physical integral1.
                expected=(w(1)*state.Dofs.U(:,1)-.3i*w(2)*state.Dofs.U(:,2))/1.91;
                test.verifyEqual(state.density(0),spatial.eval(0,expected),'AbsTol',2e-13);
            end
        end

        function retainedP0SamplesAvoidTheConfirmedAntiUpwindModes(test)
            pairs=[6,0;6,4;6,8;6,16;1,4;4,4;8,4;16,4];
            for index=1:size(pairs,1)
                [scheme,~]=model(pairs(index,1),pairs(index,2),1,false,1/50);
                generator=full(scheme.M\scheme.L);
                test.verifyLessThanOrEqual(max(real(eig(generator))),1e-8);
            end
            % This checks only these four-cell periodic matrices. It is
            % neither a full-grid nor an all-phase stability certificate.
        end
    end
end

function [scheme,state]=model(nu,nv,order,boundary,h)
mesh=mdemat.data.mesh.Grid.uniform([0,2*h,0,2*h],[2,2]);
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2, order-1,pattern='P'));
macro=mdemat.common.spm.angularSpace(2,nu,reduction='topology');
if nv>0,micro=mdemat.custom.kinetic.angularSamples(2,nv,reduction='topology');else,micro=[];end
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',2,'xBasisOrder',order,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'vDimReduction','topology','nu',nu,'nv',nv, ...
    'E',1/(2*pi),'epsilon',1,'decomposition','','timeScale',1,'scatteringScale',-1,'absorptionScale',1, ...
    'ic',0,'bc',[],'scattering',1,'absorption',[],'source',[], ...
    'tOdeIntName','ssprk3','tSplitName','','tFinal',.01,'dt',.001,'cfl',[],'verbose',0);
if boundary
    config.bc=@(x,v,t).7+.2*v(1,:)+.05*(1+t)*v(1,:).^2+0*x(1,:);
    config.source=@(x,v,t).1*(1+t)*(1+v(1,:).^2)+0*x(1,:);
end
scheme=mdemat.application.radiation.MmDgScheme(config=config);state=scheme.initialize(state);
end

function projection=nativeProjection(state)
points=state.VDisc.Rhs.Projection.Nodes;basis=state.VDisc.Lhs.Basis;
projection=basis.eval(points).*(state.VDisc.Rhs.Projection.Weights./basis.Rhs.eval(points).^2);
end

function expected=independentPeriodicDegreeMatrix(state,nu,nv)
% Independent trigonometric angular coefficients + public spatial primitives.
% No MmDg Pattern values or common.block concatenation manufacture the oracle.
m=2*nu-1;qU=2*nu;thetaU=2*pi*(0:qU-1)/qU+pi/6;thetaG=mod(2*pi*(0:nv-1)/nv+pi/6,2*pi);
eu=trigModes(thetaU,nu).';eg=trigModes(thetaG,nu).';projection=eg.'*(4*pi^2/nv);
vu=[cos(thetaU);sin(thetaU)];vg=[cos(thetaG);sin(thetaG)];top=zeros(m);top(end-1:end,end-1:end)=eye(2);
pattern=zeros(m+nv,m+nv,2);
for d=1:2
    V=diag(vg(d,:));uu=eu.'*((4*pi^2/qU)*diag(vu(d,:)))*eu;
    pattern(:,:,d)=[uu,top*projection*V;V*eg-eg*uu,V-eg*top*projection*V];
end
pattern(abs(pattern)<1e-13)=0;
space=state.XDisc;ng=state.NXDofs;
assembly=mdemat.custom.dg.AdjointAssembly(space,'periodic',{'boundary','right';'left',''});
dual=assembly.assemblePair(eye(2));upwind=mdemat.custom.dg.UpwindAssembly(space,'periodic');
unit=cell(2,nv);
for j=1:nv,unit{1,j}=upwind.assembleMatrix([1;0],vg(:,j));unit{2,j}=upwind.assembleMatrix([0;1],vg(:,j));end
collision=@(varargin) mdemat.common.fem.multiplicationMatrix(space,varargin{:});collision=collision(1);
expected=zeros(ng*(m+nv));
for i=1:m+nv
    for j=1:m+nv
        block=sparse(ng,ng);
        for d=1:2
            a=pattern(i,j,d);if a==0,continue;end
            if i<=m && j<=m
                if i<j,D=dual{1,2}{d};else,D=dual{2,1}{d};end
            elseif i<=m,D=dual{1,2}{d};
            elseif j<=m,D=dual{2,1}{d};
            else,D=unit{d,j-m};end
            block=block-a*D;
        end
        if i==j && i>1,block=block-collision;end
        expected((i-1)*ng+(1:ng),(j-1)*ng+(1:ng))=full(block);
    end
end
end

function values=trigModes(theta,nu)
values=zeros(2*nu-1,numel(theta));values(1,:)=1/(2*pi);
for degree=1:nu-1
    values(2*degree,:)=cos(degree*theta)/(sqrt(2)*pi);
    values(2*degree+1,:)=sin(degree*theta)/(sqrt(2)*pi);
end
end
