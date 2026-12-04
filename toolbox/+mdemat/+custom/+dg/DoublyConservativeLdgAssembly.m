classdef DoublyConservativeLdgAssembly < handle
    %DOUBLYCONSERVATIVELDGASSEMBLY Periodic 1D nonlinear potential diffusion.
    %   u_t=(A(u))_xx+s, q=(A(u))_x. For a left-to-right interface,
    %       Ahat=A(uL),
    %       qhat=2*qR-secant(A;uL,uR)*u_xR+tau*(uR-uL).
    %   The last two terms distinguish the degeneracy-stable DoC-LDG method
    %   from ordinary LDG and LDG-P. Periodic scalar real polynomial L2
    %   spaces must contain P1; p=0 is deliberately unsupported.
    %
    %   problem.Potential/Derivative are vectorized functions of a real row.
    %   DiffusivityBound bounds A' on every state encountered. Source is a
    %   real scalar or source(X,t,u). Optional Secant(uL,uR) supplies an
    %   analytic divided difference. No nonlinear callback is cached.
    %
    %   The second output of residual describes that trial evaluation. It is
    %   never an accepted q cache. Application/ODE owners commit accepted
    %   states and may reconstruct q at their accepted endpoint.
    properties (SetAccess=private)
        Space
        PenaltyFactor
        QuadratureDegree
        MaxBytes
        Prepared = false
    end
    properties (Access=private)
        Cache = struct()
        PreparedIdentity = []
        Running = false
    end
    methods
        function obj=DoublyConservativeLdgAssembly(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.penaltyFactor (1,1) double {mustBeReal,mustBeFinite,mustBeGreaterThanOrEqual(options.penaltyFactor,3)} = 4
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 128*1024^2
            end
            if space.NDims~=1||space.Conformity~="L2"||space.Element.ValueShape~=1||space.Element.EmbeddedSuperdegree<1
                error('mdemat:dg:DoCSpace','DoC-LDG requires a one-dimensional scalar L2 polynomial space of degree at least one.');
            end
            degree=options.quadratureDegree;
            if isempty(degree),degree=4*space.Element.EmbeddedSuperdegree+4;end
            validateattributes(degree,{'double'},{'real','finite','scalar','integer','nonnegative'});
            obj.Space=space;obj.PenaltyFactor=options.penaltyFactor;
            obj.QuadratureDegree=degree;obj.MaxBytes=options.maxBytes;
        end
    end
    methods (Sealed)
        function identity=algorithmIdentity(obj)
            parameters=obj.spatialParameters();
            if ~isstruct(parameters)||~isscalar(parameters)||~mdemat.utils.base.isPlainValue(parameters)
                error('mdemat:dg:DoCIdentity','Declare mathematical parameters as a scalar ordinary-value record.');
            end
            identity=struct('Class',class(obj),'Version',1,'PenaltyFactor',obj.PenaltyFactor, ...
                'QuadratureDegree',obj.QuadratureDegree,'Parameters',parameters);
        end
        function prepare(obj)
            guard=obj.beginOperation(); %#ok<NASGU>
            obj.prepareOwned();
        end
        function reset(obj)
            obj.assertIdle();obj.Cache=struct();obj.PreparedIdentity=[];obj.Prepared=false;
        end
        function q=auxiliary(obj,U,problem)
            %AUXILIARY Recover q at supplied coefficients, without source calls.
            arguments
                obj
                U (:,1) double {mustBeReal,mustBeFinite}
                problem (1,1) struct
            end
            guard=obj.beginOperation(); %#ok<NASGU>
            if size(U,1)~=obj.Space.NGlobalDofs,error('mdemat:dg:DoCShape','Supply one coefficient column on this space.');end
            obj.validateLaw(problem);obj.prepareOwned();identity=obj.currentIdentity();
            q=obj.trialAuxiliary(U,problem,obj.Cache);obj.assertIdentity(identity);
        end
        function [rhs,details]=residual(obj,U,time,problem)
            arguments
                obj
                U (:,1) double {mustBeReal,mustBeFinite}
                time (1,1) double {mustBeReal,mustBeFinite}
                problem (1,1) struct
            end
            guard=obj.beginOperation(); %#ok<NASGU>
            if size(U,1)~=obj.Space.NGlobalDofs,error('mdemat:dg:DoCShape','Supply one coefficient column on this space.');end
            obj.validateLaw(problem);obj.prepareOwned();identity=obj.currentIdentity();data=obj.Cache;
            [q,trace,samples]=obj.trialAuxiliary(U,problem,data);
            left=trace.Left;right=trace.Right;AL=trace.PotentialLeft;AR=trace.PotentialRight;Ahat=trace.Flux;
            qhat=zeros(size(left));
            for j=1:numel(data.Faces)
                face=data.Faces(j);ids=data.Cells{face.Plus}.Ids;
                qplus=face.PlusValues.'*q(ids);gradient=face.PlusGradients.'*U(ids);
                slope=obj.dividedDifference(left(j),right(j),AL(j),AR(j),problem);
                tau=obj.PenaltyFactor*problem.DiffusivityBound*face.TraceBound;
                qhat(j)=obj.diffusionFlux(left(j),right(j),qplus,gradient,slope,tau,problem);
            end
            obj.checkFaceRow(qhat,numel(left));
            if nargout>1
                [rhs,diffusion]=obj.assembleResidual(U,samples,q,qhat,time,problem,data);
            else
                rhs=obj.assembleResidual(U,samples,q,qhat,time,problem,data);
            end
            if ~isequal(size(rhs),size(U))||~isreal(rhs)||any(~isfinite(rhs))
                error('mdemat:dg:DoCResidual','The actual residual stage must return finite real coefficient axes.');
            end
            obj.assertIdentity(identity);
            if nargout>1
                mass=0;energy=0;massRate=0;energyRate=0;diffusionRate=0;
                for k=1:numel(data.Cells)
                    local=data.Cells{k};ids=local.Ids;
                    mass=mass+local.Integrals.'*U(ids);
                    energy=energy+U(ids).'*local.Mass*U(ids)/2;
                    massRate=massRate+local.Integrals.'*rhs(ids);
                    energyRate=energyRate+U(ids).'*local.Mass*rhs(ids);
                    diffusionRate=diffusionRate+U(ids).'*local.Mass*diffusion(ids);
                end
                details=struct('Scope',"Current trial evaluation; not an accepted-state cache", ...
                    'AuxiliaryCoefficients',q,'Mass',mass,'Energy',energy, ...
                    'MassRate',massRate,'EnergyRate',energyRate,'DiffusionEnergyRate',diffusionRate, ...
                    'PotentialFlux',Ahat,'DiffusiveFlux',qhat,'Faces',data.Faces, ...
                    'Time',time,'PenaltyFactor',obj.PenaltyFactor,'QuadratureDegree',obj.QuadratureDegree);
            end
        end
    end
    methods (Access=protected)
        function data=prepareGeometry(obj)
            space=obj.Space;ne=space.NMeshElements;nl=space.NLocalDofs;
            [xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,obj.QuadratureDegree);
            nq=numel(w);estimate=8*ne*(4*nl^2+4*nl*nq+16*nl+5*nq+24);
            if ~isfinite(estimate)||estimate>obj.MaxBytes
                error('mdemat:dg:DoCMemoryBudget','The prepared cell and trace arrays exceed maxBytes.');
            end
            topology=space.Topology;
            if nnz(topology.Facets.IsBoundary)~=2
                error('mdemat:dg:DoCDomain','Periodic one-dimensional diffusion requires one interval with two boundary endpoints.');
            end
            partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,"periodic");
            cells=cell(1,ne);geometries=cell(1,ne);
            for k=1:ne
                g=space.cellGeometry(k);geometries{k}=g;
                tab=mdemat.common.fem.cellTabulation(space,xi,elements=k,derivativeOrder=1);
                V=reshape(tab.Values,nl,nq);G=reshape(tab.Gradients,nl,nq);W=w*abs(g.Determinant);
                if ~isreal(V)||~isreal(G),error('mdemat:dg:DoCSpace','The present DoC method requires a real scalar basis.');end
                M=(V.*W)*V.';
                if any(~isfinite(M),'all'),error('mdemat:dg:DoCMass','The local physical mass exceeds the floating-point range.');end
                [R,flag]=chol((M+M.')/2);
                if flag~=0,error('mdemat:dg:DoCMass','The local physical mass must be positive definite.');end
                X=g.Origin+g.Jacobian*xi;
                cells{k}=struct('Ids',space.dofIndices(k),'Values',V,'Gradients',G,'Weights',W, ...
                    'Coordinates',X,'Mass',M,'Factor',R,'Integrals',V*W.');
                % Dual hats require P1. The energy argument also tests with
                % u_x, so a polynomial subspace must be differentiation-closed.
                for target=[ones(nq,1),X.',G.']
                    coefficients=R\(R.'\((V.*W)*target));
                    if norm(V.'*coefficients-target,Inf)>2e-10*max(1,norm(target,Inf))
                        error('mdemat:dg:DoCSpace','The local space must contain P1 and be closed under physical differentiation.');
                    end
                end
            end
            template=struct('Minus',0,'Plus',0,'MinusValues',[],'PlusValues',[], ...
                'MinusGradients',[],'PlusGradients',[],'MinusCoordinate',0,'PlusCoordinate',0,'TraceBound',0);
            faces=repmat(template,1,ne);
            for k=1:ne
                g=geometries{k};coordinates=cellfun(@(entity)mean(entity.Vertices,2),g.Entities{1});
                [~,lf]=max(coordinates);face=mdemat.custom.dg.internal.recipeFace(space,g,lf,obj.QuadratureDegree,partners);
                if face.Neighbor<1||abs(face.Normal-1)>64*eps
                    error('mdemat:dg:DoCDomain','Every right endpoint requires a unique internal or periodic neighbor.');
                end
                other=geometries{face.Neighbor};xm=face.Coordinates;xp=face.OtherCoordinates;
                tm=mdemat.common.fem.cellTabulation(space,g.Jacobian\(xm-g.Origin),elements=k,derivativeOrder=1);
                tp=mdemat.common.fem.cellTabulation(space,other.Jacobian\(xp-other.Origin),elements=face.Neighbor,derivativeOrder=1);
                vm=reshape(tm.Values,nl,1);vp=reshape(tp.Values,nl,1);
                gm=reshape(tm.Gradients,nl,1);gp=reshape(tp.Gradients,nl,1);
                bound=max(vm.'*(cells{k}.Mass\vm),vp.'*(cells{face.Neighbor}.Mass\vp));
                if ~isfinite(bound)||bound<=0,error('mdemat:dg:DoCTrace','The physical trace inverse bound must be positive and finite.');end
                faces(k)=struct('Minus',k,'Plus',face.Neighbor,'MinusValues',vm,'PlusValues',vp, ...
                    'MinusGradients',gm,'PlusGradients',gp,'MinusCoordinate',xm,'PlusCoordinate',xp,'TraceBound',bound);
            end
            if numel(unique([faces.Plus]))~=ne,error('mdemat:dg:DoCDomain','Right-neighbor incidence must form the periodic interval cycle.');end
            data=struct('Cells',{cells},'Faces',faces,'EstimatedArrayBytes',estimate);
        end
        function [samples,potential]=volumePotential(obj,U,problem,data)
            samples=cell(size(data.Cells));potential=samples;
            for k=1:numel(data.Cells)
                local=data.Cells{k};u=U(local.Ids).'*local.Values;
                samples{k}=u;potential{k}=obj.evaluatePotential(u,problem);obj.evaluateDerivative(u,problem);
            end
        end
        function value=evaluatePotential(~,u,problem)
            value=problem.Potential(u);
            if ~isnumeric(value)||~isreal(value)||~isequal(size(value),size(u))||any(~isfinite(value),'all')
                error('mdemat:dg:DoCPotential','Potential(u) must preserve finite real sample axes.');
            end
        end
        function value=evaluateDerivative(~,u,problem)
            value=problem.Derivative(u);bound=problem.DiffusivityBound;
            if ~isnumeric(value)||~isreal(value)||~isequal(size(value),size(u))||any(~isfinite(value),'all')|| ...
                    any(value<0,'all')||any(value>bound+64*eps(bound),'all')
                error('mdemat:dg:DoCDiffusivity','Derivative(u) must lie in the declared nonnegative diffusivity bound.');
            end
        end
        function flux=potentialFlux(~,left,~,~,~,~)
            flux=left;
        end
        function slope=dividedDifference(obj,left,right,AL,AR,problem)
            if left==right
                slope=obj.evaluateDerivative(left,problem);
            elseif isfield(problem,'Secant')&&~isempty(problem.Secant)
                slope=problem.Secant(left,right);
            elseif abs(right-left)<=32*eps(max(abs([left,right])))
                % A subtractive quotient is unresolved for adjacent floating
                % states. Use its continuous limit, without clipping u or A.
                slope=obj.evaluateDerivative(left/2+right/2,problem);
            else
                du=right-left;dA=AR-AL;
                % A quotient can lose many digits even when the states are
                % farther apart than the adjacent-state branch above. Track
                % an envelope in potential-value units before dividing.
                potentialRoundoff=8*(eps(abs(AL))+eps(abs(AR)));
                if ~isfinite(du)||~isfinite(dA)
                    du=right/2-left/2;dA=AR/2-AL/2;
                    potentialRoundoff=potentialRoundoff/2;
                end
                slope=dA/du;
                differenceRoundoff=potentialRoundoff+eps(abs(dA));
                uncertainty=differenceRoundoff/abs(du);
                if isfinite(slope)
                    uncertainty=uncertainty+eps(abs(slope))+ ...
                        abs(slope)*(eps(abs(du))/abs(du));
                    violation=max([0,-slope,slope-problem.DiffusivityBound]);
                    outOfBounds=slope<0||slope>problem.DiffusivityBound+64*eps(problem.DiffusivityBound);
                    unresolved=uncertainty>sqrt(eps)*max([problem.DiffusivityBound,abs(slope),realmin]);
                    recover=(outOfBounds&&violation<=uncertainty)||(~outOfBounds&&unresolved);
                else
                    % A nonfinite but cancellation-dominated numerator is
                    % recoverable; a resolved overflow quotient is not.
                    recover=abs(dA)<=differenceRoundoff;
                end
                if recover
                    % d_A(l,r)=integral_0^1 A'(l+theta*(r-l)) dtheta.
                    % Positive Gauss weights preserve the derivative bound
                    % without clipping states, potential values or slopes.
                    theta=[(1-sqrt(3/5))/2,.5,(1+sqrt(3/5))/2];
                    points=(1-theta)*left+theta*right;
                    meanSlope=obj.evaluateDerivative(points,problem)*[5/18;4/9;5/18];
                    if isfinite(slope)&&abs(meanSlope-slope)>uncertainty+64*eps(max(abs([slope,meanSlope])))
                        error('mdemat:dg:DoCSecant','The derivative mean disagrees with the potential quotient beyond its rounding envelope; supply a consistent law or analytic secant.');
                    end
                    slope=meanSlope;
                end
            end
            if ~isnumeric(slope)||~isscalar(slope)||~isreal(slope)||~isfinite(slope)|| ...
                    slope<0||slope>problem.DiffusivityBound+64*eps(problem.DiffusivityBound)
                error('mdemat:dg:DoCSecant','The potential divided difference must lie in the declared nonnegative bound.');
            end
        end
        function flux=diffusionFlux(~,left,right,qplus,gradient,slope,tau,~)
            flux=2*qplus-slope*gradient+tau*(right-left);
        end
        function q=recoverAuxiliary(obj,potential,Ahat,data)
            q=zeros(obj.Space.NGlobalDofs,1);
            for k=1:numel(data.Cells)
                local=data.Cells{k};q(local.Ids)=-(local.Gradients.*local.Weights)*potential{k}.';
            end
            for k=1:numel(data.Faces)
                face=data.Faces(k);im=data.Cells{face.Minus}.Ids;ip=data.Cells{face.Plus}.Ids;
                q(im)=q(im)+face.MinusValues*Ahat(k);
                q(ip)=q(ip)-face.PlusValues*Ahat(k);
            end
            for k=1:numel(data.Cells)
                local=data.Cells{k};q(local.Ids)=obj.solveMass(local,q(local.Ids));
            end
        end
        function [rhs,diffusion]=assembleResidual(obj,U,samples,q,qhat,time,problem,data)
            rhs=zeros(size(U));diffusion=rhs;
            for k=1:numel(data.Cells)
                local=data.Cells{k};ids=local.Ids;values=q(ids).'*local.Values;
                diffusion(ids)=-(local.Gradients.*local.Weights)*values.';
                source=0;if isfield(problem,'Source'),source=problem.Source;end
                f=obj.sourceValues(source,local.Coordinates,time,samples{k});
                rhs(ids)=(local.Values.*local.Weights)*f.';
            end
            for k=1:numel(data.Faces)
                face=data.Faces(k);im=data.Cells{face.Minus}.Ids;ip=data.Cells{face.Plus}.Ids;
                diffusion(im)=diffusion(im)+face.MinusValues*qhat(k);
                diffusion(ip)=diffusion(ip)-face.PlusValues*qhat(k);
            end
            for k=1:numel(data.Cells)
                local=data.Cells{k};ids=local.Ids;
                rhs(ids)=obj.solveMass(local,rhs(ids)+diffusion(ids));
                if nargout>1,diffusion(ids)=obj.solveMass(local,diffusion(ids));end
            end
        end
        function values=sourceValues(~,source,X,time,u)
            if isa(source,'function_handle'),values=source(X,time,u);else,values=source;end
            if isscalar(values),values=repmat(values,size(u));end
            if ~isnumeric(values)||~isreal(values)||~isequal(size(values),size(u))||any(~isfinite(values),'all')
                error('mdemat:dg:DoCSource','Source(X,t,u) must return finite real scalar samples.');
            end
        end
        function values=solveMass(~,local,rhs)
            values=local.Factor\(local.Factor.'\rhs);
        end
        function value=spatialParameters(~)
            % A variant declares mathematical knobs here, excluding counters.
            value=struct();
        end
    end
    methods (Access=private)
        function [q,trace,samples]=trialAuxiliary(obj,U,problem,data)
            [samples,potential]=obj.volumePotential(U,problem,data);
            left=zeros(1,numel(data.Faces));right=left;
            for j=1:numel(data.Faces)
                face=data.Faces(j);left(j)=face.MinusValues.'*U(data.Cells{face.Minus}.Ids);
                right(j)=face.PlusValues.'*U(data.Cells{face.Plus}.Ids);
            end
            AL=obj.evaluatePotential(left,problem);AR=obj.evaluatePotential(right,problem);
            obj.evaluateDerivative(left,problem);obj.evaluateDerivative(right,problem);
            Ahat=obj.potentialFlux(AL,AR,left,right,problem);obj.checkFaceRow(Ahat,numel(left));
            q=obj.recoverAuxiliary(potential,Ahat,data);
            if ~isequal(size(q),size(U))||~isreal(q)||any(~isfinite(q))
                error('mdemat:dg:DoCAuxiliary','The actual auxiliary stage must return finite real coefficient axes.');
            end
            trace=struct('Left',left,'Right',right,'PotentialLeft',AL,'PotentialRight',AR,'Flux',Ahat);
        end
        function prepareOwned(obj)
            identity=obj.currentIdentity();
            if obj.Prepared&&isequaln(identity,obj.PreparedIdentity),return;end
            data=obj.prepareGeometry();obj.assertIdentity(identity);
            obj.Cache=data;obj.PreparedIdentity=identity;obj.Prepared=true;
        end
        function value=currentIdentity(obj)
            value=struct('Space',obj.Space.Identity,'Element',obj.Space.Element.algorithmIdentity(), ...
                'Algorithm',obj.algorithmIdentity());
            if isprop(obj.Space.Mesh,'FaceToFaceTable'),value.PeriodicFaces=obj.Space.Mesh.FaceToFaceTable;end
        end
        function assertIdentity(obj,expected)
            if ~isequaln(expected,obj.currentIdentity())
                obj.Cache=struct();obj.PreparedIdentity=[];obj.Prepared=false;
                error('mdemat:dg:DoCConfigurationChanged','Spatial mathematics changed during the residual operation.');
            end
        end
        function validateLaw(~,problem)
            fields={'Potential','Derivative','DiffusivityBound'};
            if ~all(isfield(problem,fields))||~isa(problem.Potential,'function_handle')||~isa(problem.Derivative,'function_handle')|| ...
                    ~isnumeric(problem.DiffusivityBound)||~isscalar(problem.DiffusivityBound)||~isreal(problem.DiffusivityBound)|| ...
                    ~isfinite(problem.DiffusivityBound)||problem.DiffusivityBound<0|| ...
                    isfield(problem,'BoundaryType')&&string(problem.BoundaryType)~="periodic"|| ...
                    isfield(problem,'Secant')&&~isempty(problem.Secant)&&~isa(problem.Secant,'function_handle')
                error('mdemat:dg:DoCProblem','Supply a periodic scalar potential law and a finite nonnegative derivative bound.');
            end
        end
        function checkFaceRow(~,value,count)
            if ~isnumeric(value)||~isreal(value)||~isequal(size(value),[1,count])||any(~isfinite(value))
                error('mdemat:dg:DoCFlux','The actual face stage must preserve finite real face axes.');
            end
        end
        function guard=beginOperation(obj)
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endOperation());
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:dg:DoCRunning','The DoC owner cannot be reentered or reset during an operation.');end
        end
        function endOperation(obj),obj.Running=false;end
    end
end
