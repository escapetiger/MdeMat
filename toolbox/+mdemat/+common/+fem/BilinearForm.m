classdef (Abstract) BilinearForm < handle
    %BILINEARFORM Physical FEM form owner with shared assembly/action stages.
    %   Concrete forms implement their actual localMatrix. The same local
    %   contribution drives sparse assembly, forward and Hermitian-adjoint
    %   action. Coefficient callbacks are sampled afresh on each operation;
    %   only geometry-independent quadrature is cached. No second PDE state
    %   or universal numerical Operator hierarchy is introduced.
    properties (SetAccess=private)
        Test
        Trial
        Coefficient
        Reaction
        Elements
        QuadratureDegree
        MaxBytes
        Status = "READY"
        LastReport = struct()
    end
    properties (Access=private)
        RuleIdentity = []
        RuleNodes = []
        RuleWeights = []
        Running = false
    end
    methods
        function obj=BilinearForm(test,trial,options)
            arguments
                test
                trial = test
                options.coefficient = 1
                options.reaction = 0
                options.elements (1,:) double = 1:test.NMeshElements
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            if ~isequal(test.Mesh,trial.Mesh)||test.NDims~=trial.NDims
                error('mdemat:fem:MeshMismatch','Test and trial spaces must use the same mesh.');
            end
            obj.Test=test;obj.Trial=trial;obj.Coefficient=options.coefficient;obj.Reaction=options.reaction;
            obj.Elements=mdemat.common.fem.internal.selection(test,options.elements);
            obj.QuadratureDegree=options.quadratureDegree;obj.MaxBytes=options.maxBytes;
        end
        function identity=algorithmIdentity(obj)
            version=obj.algorithmVersion();parameters=obj.formParameters();
            if ~isnumeric(version)||~isscalar(version)||~isreal(version)||~isfinite(version)||version<1||version~=fix(version)|| ...
                    ~isstruct(parameters)||~isscalar(parameters)||~femPlainValues(parameters)
                error('mdemat:fem:MethodIdentity','Declare a positive method version and plain mathematical parameter record.');
            end
            identity=struct('Class',class(obj),'Version',version,'Parameters',parameters);
        end
    end
    methods (Sealed)
        function A=assemble(obj)
            A=obj.execute([],struct(),false);
        end
        function Y=apply(obj,X,options)
            arguments
                obj
                X
                options.testConstraints = []
                options.trialConstraints = []
                options.action (1,1) string {mustBeMember(options.action,["forward","adjoint"])} = "forward"
            end
            Y=obj.execute(X,options,true);
        end
    end
    methods (Abstract,Access=protected)
        A=localMatrix(obj,geometry,xi,weights,cellId)
    end
    methods (Access=protected)
        function version=algorithmVersion(~),version=1;end
        function parameters=formParameters(~),parameters=struct();end
        function ids=selectedUnits(obj),ids=obj.Elements;end
        function kind=unitKind(~),kind="cell";end
        function [A,it,iu]=localContribution(obj,cellId,xi,w)
            geometry=obj.Test.cellGeometry(cellId);A=obj.localMatrix(geometry,xi,w,cellId);
            it=obj.Test.dofIndices(cellId);iu=obj.Trial.dofIndices(cellId);
        end
        function [xi,w]=buildQuadrature(obj,degree)
            [xi,w]=mdemat.common.fem.referenceRule(obj.Test.Element.CellType,degree);
        end
        function [T,U]=tabulatePair(obj,xi,cellId,order)
            T=mdemat.common.fem.cellTabulation(obj.Test,xi,elements=cellId,derivativeOrder=order);
            % The two roles have the identical physical dual when they use
            % the same space. Reuse this operation's accepted table, rather
            % than repeating the actual Element stages. Never cache a trial
            % table across distinct spaces or across form operations.
            if isequal(obj.Test,obj.Trial)
                U=T;
            else
                U=mdemat.common.fem.cellTabulation(obj.Trial,xi,elements=cellId,derivativeOrder=order);
            end
        end
        function C=coefficientValues(obj,geometry,xi,n,cellId,shape)
            X=reshape(geometry.Origin+geometry.Jacobian*xi,obj.Test.NDims,numel(xi)/obj.Test.NDims,1);
            C=mdemat.common.fem.internal.coefficientValues(obj.Coefficient,X,n,cellId,shape);
        end
        function R=reactionValues(obj,geometry,xi,cellId)
            X=reshape(geometry.Origin+geometry.Jacobian*xi,obj.Test.NDims,numel(xi)/obj.Test.NDims,1);
            R=mdemat.common.fem.internal.coefficientValues(obj.Reaction,X,1,cellId);
        end
        function A=integratePair(obj,T,U,C,geometry,w)
            nt=obj.Test.NLocalDofs;nu=obj.Trial.NLocalDofs;
            % Contract component and quadrature axes in native matrix
            % multiplication. This is the same Hermitian test pairing as
            % the pointwise sum, including real signed quadrature weights.
            % The workspace is O(nq*nt*ncomponent), not O(nq*nt*nu).
            if isa(T,'double')&&isa(U,'double')&&isa(C,'double')
                if size(T,2)==1
                    paired=conj(T).*C;
                else
                    paired=pagemtimes(conj(T),C);
                end
                weighted=paired.*reshape(abs(geometry.Determinant)*w,1,1,[]);
                % Applying measure before the trial contraction is safe in
                % the normal range. A tiny but nonzero factor can otherwise
                % underflow here, even when the original pointwise product
                % is representable after multiplication by a large trial.
                safe=allfinite(weighted)&& ...
                    ~any(real(paired)~=0&abs(real(weighted))<realmin,'all');
                if safe&&~isreal(paired)
                    safe=~any(imag(paired)~=0&abs(imag(weighted))<realmin,'all');
                end
                if safe
                    A=reshape(weighted,nt,[])*reshape(U,nu,[]).';
                    if allfinite(A),return;end
                end
                % Retain the original association for extreme-range values.
            end
            A=zeros(nt,nu,'like',C);
            for q=1:numel(w)
                A=A+(conj(T(:,:,q))*C(:,:,q)*U(:,:,q).')*(abs(geometry.Determinant)*w(q));
            end
        end
    end
    methods (Access=private)
        function Y=execute(obj,X,options,isAction)
            if obj.Running,error('mdemat:fem:RunInProgress','A form cannot recursively run itself.');end
            obj.Running=true;obj.Status="RUNNING";
            try
                identity=obj.algorithmIdentity();
                elementIdentity={obj.Test.Element.algorithmIdentity(),obj.Trial.Element.algorithmIdentity()};
                test=obj.Test;trial=obj.Trial;ids=obj.selectedUnits();
                if ~isnumeric(ids)||~isreal(ids)||~isvector(ids)&&~isempty(ids)||any(~isfinite(ids)|ids~=fix(ids)|ids<1)
                    error('mdemat:fem:ElementSelection','Assembly units must be finite positive integer IDs.');
                end
                ids=reshape(ids,1,[]);
                if isempty(ids)
                    if isAction
                        [X,nout,P]=mdemat.common.fem.internal.prepareAction(test,trial,X,options);
                        Y=zeros(nout,size(X,2),'like',X);if size(P,1)>0,Y=P'*Y;end
                    else
                        Y=sparse(test.NGlobalDofs,trial.NGlobalDofs);
                    end
                    obj.LastReport=struct('Completed',true,'Algorithm',identity,'Units',0,'UnitKind',obj.unitKind(),'Action',isAction);
                    obj.Status="COMPLETED";obj.Running=false;return
                end
                [xi,w]=obj.referenceRule();nq=numel(w);nt=test.NLocalDofs;nu=trial.NLocalDofs;d=test.NDims;
                nvt=test.Element.ValueShape;nvu=trial.Element.ValueShape;
                st=nvt*(1+d)+(nvt==1)*d*d+(d>1&&nvt==d)*(1+d);
                su=nvu*(1+d)+(nvu==1)*d*d+(d>1&&nvu==d)*(1+d);
                bytes=64*nt*nu+16*nq*(nt*st+nu*su+max(d^4,max(nvt,nvu)^2));
                if bytes>obj.MaxBytes,error('mdemat:fem:MemoryBudget','A single local form exceeds maxBytes.');end
                if isAction
                    [X,nout,P]=mdemat.common.fem.internal.prepareAction(test,trial,X,options);
                    Y=zeros(nout,size(X,2),'like',X);adjoint=options.action=="adjoint";
                else
                    buffer=mdemat.common.fem.internal.cooBuffer(test.NGlobalDofs,trial.NGlobalDofs, ...
                        obj.MaxBytes-bytes,numel(ids)*nt*nu);
                end
                for k=1:numel(ids)
                    e=ids(k);[local,it,iu]=obj.localContribution(e,xi,w);
                    if ~isfloat(local)||~isequal(size(local),[nt,nu])||any(~isfinite(local),'all')
                        error('mdemat:fem:LocalMatrix','A local stage must return finite test-by-trial coefficients.');
                    end
                    if ~isnumeric(it)||~isnumeric(iu)||numel(it)~=nt||numel(iu)~=nu|| ...
                            any(~isfinite(it)|it~=fix(it)|it<1|it>test.NGlobalDofs)|| ...
                            any(~isfinite(iu)|iu~=fix(iu)|iu<1|iu>trial.NGlobalDofs)
                        error('mdemat:fem:DofMap','Local assembly indices do not match the spaces.');
                    end
                    if isAction
                        if adjoint,Y(iu,:)=Y(iu,:)+local'*X(it,:);else,Y(it,:)=Y(it,:)+local*X(iu,:);end
                    else
                        buffer=mdemat.common.fem.internal.cooAppend(buffer,it,iu,local);
                    end
                end
                if isAction
                    if size(P,1)>0,Y=P'*Y;end
                else
                    Y=mdemat.common.fem.internal.cooFinish(buffer);
                end
                if ~allfinite(Y),error('mdemat:fem:FormRange','A form action is outside floating-point range.');end
                if ~isequaln(identity,obj.algorithmIdentity())|| ...
                        ~isequaln(elementIdentity,{obj.Test.Element.algorithmIdentity(),obj.Trial.Element.algorithmIdentity()})
                    error('mdemat:fem:ConfigurationChanged','A form or element changed mathematical parameters during assembly.');
                end
                report=struct('Completed',true,'Algorithm',identity,'Units',numel(ids),'UnitKind',obj.unitKind(),'Action',isAction);
                obj.LastReport=report;obj.Status="COMPLETED";obj.Running=false;
            catch failure
                obj.Status="FAILED";obj.Running=false;rethrow(failure)
            end
        end
        function [xi,w]=referenceRule(obj)
            degree=obj.QuadratureDegree;
            if isempty(degree),degree=obj.Test.Element.EmbeddedSuperdegree+obj.Trial.Element.EmbeddedSuperdegree+2;end
            identity=struct('Algorithm',obj.algorithmIdentity(),'CellType',obj.Test.Element.CellType,'Degree',degree, ...
                'ElementAlgorithms',{{obj.Test.Element.algorithmIdentity(),obj.Trial.Element.algorithmIdentity()}});
            if isequaln(identity,obj.RuleIdentity),xi=obj.RuleNodes;w=obj.RuleWeights;return;end
            [xi,w]=obj.buildQuadrature(degree);
            if ~isfloat(xi)||~isreal(xi)||size(xi,1)~=obj.Test.NDims||~isfloat(w)||~isreal(w)|| ...
                    ~isrow(w)||numel(w)~=size(xi,2)||any(~isfinite(xi),'all')||any(~isfinite(w),'all')
                error('mdemat:fem:Quadrature','A form quadrature stage returned invalid arrays.');
            end
            obj.RuleIdentity=identity;obj.RuleNodes=xi;obj.RuleWeights=w;
        end
    end
end
