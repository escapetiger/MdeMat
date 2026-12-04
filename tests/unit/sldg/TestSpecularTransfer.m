classdef TestSpecularTransfer < matlab.unittest.TestCase
    % Independent physical oracles for velocity-coupled weak reflections.
    methods (TestClassSetup)
        function methodFixtures(test)
            folder=fileparts(fileparts(mfilename('fullpath')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(folder,'fixtures','methods')));
        end
    end
    methods (Test)
        function singleCellMixesDirectionsAndRetainsEvenReflectionParity(test)
            L=3;space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([2,5],1), ...
                mdemat.common.fem.orthotopeExpansion(1,0));
            owner=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
            V=[-1,1];a=.3;expected=[1-a,a;a,1-a];
            for time=[a*L,-a*L,34*L+a*L]
                test.verifyEqual(full(owner.assembleMatrix(V,time,0)),expected,AbsTol=8e-12);
            end
            test.verifyEqual(full(owner.assembleMatrix(V,L,0)),[0,1;1,0],AbsTol=8e-12);
            test.verifyEqual(full(owner.assembleMatrix(V,2*L,0)),eye(2),AbsTol=8e-12);
            test.verifyEqual(owner.assembleMatrix(V,0,0),speye(2));
            test.verifyEqual(owner.assembleVector(V,.3,0),sparse(2,1));
            test.verifyError(@()owner.assembleVector(V,.3,0,@(X,varargin)0), ...
                'mdemat:sldg:ReflectionBoundaryData');
        end

        function nonuniformP0MatchesUnreducedAllPairsImageLengths(test)
            x=[-2,-1.91,-.8,.2,1];V=[-2,-1,0,1,2];
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({x}), ...
                mdemat.common.fem.modalElement("interval",0));
            owner=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
            for time=[.17,-.5,3.87,-6.11]
                actual=owner.assembleMatrix(V,time,0);
                expected=p0ImageOracle(x,V,time);
                test.verifyEqual(full(actual),expected,AbsTol=8e-11);
            end
        end

        function twoDimensionalP0MatchesIndependentAxisSystems(test)
            x=[-.5,-.43,.2,1.5];y=[2,2.3,3];c=[.8;1.1];V=orbit(c);time=3.17;
            nx=numel(x)-1;ny=numel(y)-1;ne=nx*ny;
            Tx=p0ImageOracle(x,[c(1),-c(1)],time);
            Ty=p0ImageOracle(y,[c(2),-c(2)],time);
            expected=zeros(4*ne);
            for r=1:4
                rx=1+mod(r-1,2);ry=1+floor((r-1)/2);
                for s=1:4
                    sx=1+mod(s-1,2);sy=1+floor((s-1)/2);
                    for k=1:ne
                        kx=1+mod(k-1,nx);ky=1+floor((k-1)/nx);
                        for j=1:ne
                            jx=1+mod(j-1,nx);jy=1+floor((j-1)/nx);
                            expected(k+(r-1)*ne,j+(s-1)*ne)= ...
                                Tx(kx+(rx-1)*nx,jx+(sx-1)*nx)*Ty(ky+(ry-1)*ny,jy+(sy-1)*ny);
                        end
                    end
                end
            end
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({x,y}), ...
                mdemat.common.fem.orthotopeExpansion(2,0));
            owner=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
            test.verifyEqual(full(owner.assembleMatrix(V,time,0)),expected,AbsTol=8e-11);
        end

        function halfPeriodReflectsHighOrderCoordinatesAndDirection(test)
            grid=mdemat.data.mesh.Grid({[0,.04,.23,.61,1]});
            for p=1:3
                for representation=["modal","nodal"]
                    element=mdemat.common.fem.orthotopeExpansion(1,p,representation=representation);
                    space=mdemat.common.fem.Space(grid,element);
                    owner=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
                    initial=space.fit(@(X)[1+X.^p;2-.3*X.^p]);
                    exact=space.fit(@(X)[2-.3*(1-X).^p;1+(1-X).^p]);
                    actual=reshape(owner.assembleMatrix([-1,1],1,0)*initial(:),size(initial));
                    test.verifyEqual(actual,exact,AbsTol=8e-11);
                end
            end
        end

        function massAdjointContractionAndTotalIntegralHoldInEveryDimension(test)
            axes={[-.7,-.53,.1,1.3],[.2,.47,1.4],[-1,-.6,.8]};c=[1;.7;.3];
            for d=1:3
                space=mdemat.common.fem.Space(mdemat.data.mesh.Grid(axes(1:d)), ...
                    mdemat.common.fem.orthotopeExpansion(d,1));
                V=orbit(c(1:d));w=ones(size(V,2),1)/size(V,2);
                owner=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
                forward=owner.assembleMatrix(V,.47,0);backward=owner.assembleMatrix(V,-.47,0);
                verifyPhaseSpaceIdentities(test,space,w,forward,backward);
            end
        end

        function physicalDerivativeDualsKeepTheirUnitsUnderReflection(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.025,.13,.57,1]}), ...
                mdemat.common.fem.hermiteElement("interval"),conformity="L2");
            owner=mdemat.custom.sldg.SemiLagrangianAssembly(space,'reflecting');
            forward=owner.assembleMatrix([-1,1],.83,0);backward=owner.assembleMatrix([-1,1],-.83,0);
            verifyPhaseSpaceIdentities(test,space,[.5;.5],forward,backward);
        end

        function translatedCertifiedAndExplicitCoordinatesRetainTheSameTransfer(test)
            for affine=[false,true]
                if affine
                    large=mdemat.data.mesh.Grid.uniform([1e6,1e6+1],10);
                    origin=mdemat.data.mesh.Grid.uniform([0,1],10);
                    element=mdemat.common.fem.modalElement("interval",2);
                else
                    x=1e6+[0,.03,.17,.6,1];large=mdemat.data.mesh.Grid({x});
                    origin=mdemat.data.mesh.Grid({x-x(1)});
                    element=mdemat.common.fem.orthotopeExpansion(1,2);
                end
                a=mdemat.custom.sldg.SemiLagrangianAssembly(mdemat.common.fem.Space(large,element),'reflecting');
                b=mdemat.custom.sldg.SemiLagrangianAssembly(mdemat.common.fem.Space(origin,element),'reflecting');
                test.verifyEqual(full(a.assembleMatrix([-1,1],5.173,0)), ...
                    full(b.assembleMatrix([-1,1],5.173,0)),AbsTol=8e-11);
            end
        end

        function realStageValidationRollsBackDiagnosticsAndReentry(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.1,.4,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            owner=SpecularTransferProbe(space);V=[-1,1];
            accepted=owner.assembleMatrix(V,.2,0);pieces=owner.VolumePieces;status=owner.Status;
            test.verifyEqual(owner.Calls,1);owner.RejectNext=true;
            test.verifyError(@()owner.assembleMatrix(V,.3,0),'mdemat:sldg:InvalidCandidate');
            test.verifyEqual(owner.VolumePieces,pieces);test.verifyEqual(owner.Status,status);
            owner.ReenterNext=true;
            test.verifyError(@()owner.assembleMatrix(V,.3,0),'mdemat:sldg:AssemblyRunning');
            test.verifyEqual(owner.VolumePieces,pieces);test.verifyEqual(owner.Status,status);
            test.verifyEqual(owner.assembleMatrix(V,.2,0),accepted,AbsTol=8e-12);
        end
    end
end

function V=orbit(c)
d=numel(c);nv=2^d;V=zeros(d,nv);
for a=1:d,V(a,:)=c(a)*(1-2*mod(floor((0:nv-1)/2^(a-1)),2));end
end

function T=p0ImageOracle(x,V,time)
% Deliberately unreduced, all source/target interval images; no production
% search, pairing, modulo, finite-element tabulation or clipping function.
x=x-x(1);L=x(end);n=numel(x)-1;nv=numel(V);T=zeros(n*nv);
images=ceil(max(abs(V*time))/(2*L))+2;
for r=1:nv
    for orientation=[-1,1]
        s=find(V==orientation*V(r));
        % For a stationary direction the reflected and normal geometric
        % images meet only at walls; their positive-length interiors differ.
        for image=-images:images
            offset=2*image*L+V(r)*time;
            for k=1:n
                for j=1:n
                    endpoints=orientation*x(j:j+1)+offset;
                    overlap=max(0,min(x(k+1),max(endpoints))-max(x(k),min(endpoints)));
                    T(k+(r-1)*n,j+(s-1)*n)=T(k+(r-1)*n,j+(s-1)*n)+overlap/(x(k+1)-x(k));
                end
            end
        end
    end
end
end

function verifyPhaseSpaceIdentities(test,space,w,T,backward)
nv=numel(w);ng=space.NGlobalDofs;
if space.Element.Family=="Hermite"
    one=space.fit(struct('Value',1,'Gradient',0,'Hessian',0));
else
    one=space.fit(1);
end
one=repmat(one,nv,1);ell=kron(w,space.integrationWeights());
M=kron(diag(w),mdemat.common.fem.assembleMass(space));
test.verifyEqual(T*one,one,AbsTol=8e-11);
test.verifyEqual(ell.'*T,ell.',AbsTol=8e-11);
test.verifyEqual(full(M*backward),full(T'*M),AbsTol=8e-11);
u=sin((1:ng*nv).'/3)+1i*cos((1:ng*nv).'/7);v=T*u;
energy=real(u'*M*u);
test.verifyLessThanOrEqual(real(v'*M*v),energy+8e-11*max(1,energy));
end
