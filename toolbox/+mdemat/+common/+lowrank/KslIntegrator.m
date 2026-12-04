classdef KslIntegrator < mdemat.common.lowrank.LowRankIntegrator
    %KSLINTEGRATOR First-order weighted K-S-L projector splitting.
    %   F=U*S*V', U'*Mx*U=I, V'*Mv*V=I. The three subflows are
    %     K'=G(K*V')*Mv*V,
    %     S'=-U'*Mx*G(U*S*V')*Mv*V,
    %     L'=G(U*L')'*Mx*U.
    %   RK4 integrates each subflow; the composition has global order one.
    %   Override advanceK/advanceS/advanceL or orthogonalizeLeft/Right to
    %   specialize an actual stage. Accepted factors are committed by the base.
    properties (Access=private)
        InnerIntegrator = []
    end
    methods
        function obj=KslIntegrator()
            obj@mdemat.common.lowrank.LowRankIntegrator("fixed");
        end
    end
    methods (Access=protected)
        function field=prepareInitial(~,field)
            [field,~]=mdemat.common.lowrank.compress(field.U,field.S,field.V, ...
                LeftMetric=field.LeftMetric,RightMetric=field.RightMetric,Axes=field.Axes, ...
                RelativeTolerance=0,MinRank=field.Rank,MaxRank=field.Rank);
        end
        function validateField(obj,field)
            validateField@mdemat.common.lowrank.LowRankIntegrator(obj,field);
            if field.Rank==0
                error('mdemat:ode:FactorInitialState','Fixed-rank evolution requires positive representation rank.');
            end
        end
        function validateSnapshot(~,field)
            validateOrthonormal(field);
        end
        function validateContinuation(~,field,initial)
            if field.Rank~=initial.Rank
                error('mdemat:execution:InvalidContinuation','Fixed-rank continuation changed representation rank.');
            end
        end
        function identity=configurationIdentity(~,field)
            identity=struct('Name','KSL-RK4-substeps','Rank',field.Rank);
        end
        function [field,report]=computeStep(obj,field,rhs,time,stepSize)
            validateOrthonormal(field);
            rank=field.Rank;V=field.V;
            K=obj.advanceK(@kAction,time,field.U*field.S,stepSize);
            [U,S]=obj.orthogonalizeLeft(K,field.LeftMetric);
            S=obj.advanceS(@sAction,time,S,stepSize);
            L=obj.advanceL(@lAction,time,V*S',stepSize);
            [nextV,R]=obj.orthogonalizeRight(L,field.RightMetric);
            field=field.withFactors(U,R',nextV);
            report=struct('Rank',field.Rank,'SplittingOrder',1,'TimeErrorEstimated',false);
            function value=kAction(t,K)
                G=obj.evaluateRhs(rhs,t,field.withFactors(K,eye(rank),V));
                value=G.U*G.S*(G.V'*metricAction(field.RightMetric,V));
            end
            function value=sAction(t,S)
                G=obj.evaluateRhs(rhs,t,field.withFactors(U,S,V));
                value=-(U'*metricAction(field.LeftMetric,G.U))*G.S ...
                    *(G.V'*metricAction(field.RightMetric,V));
            end
            function value=lAction(t,L)
                G=obj.evaluateRhs(rhs,t,field.withFactors(U,eye(rank),L));
                value=G.V*G.S'*(G.U'*metricAction(field.LeftMetric,U));
            end
        end
        function value=advanceK(obj,rhs,time,value,stepSize)
            value=obj.integrateFactor(rhs,time,value,stepSize);
        end
        function value=advanceS(obj,rhs,time,value,stepSize)
            value=obj.integrateFactor(rhs,time,value,stepSize);
        end
        function value=advanceL(obj,rhs,time,value,stepSize)
            value=obj.integrateFactor(rhs,time,value,stepSize);
        end
        function [Q,R]=orthogonalizeLeft(~,value,metric)
            [Q,R]=mdemat.common.linalg.weightedQr(value,metric);
        end
        function [Q,R]=orthogonalizeRight(~,value,metric)
            [Q,R]=mdemat.common.linalg.weightedQr(value,metric);
        end
        function value=integrateFactor(obj,rhs,time,value,stepSize)
            if isempty(obj.InnerIntegrator)
                obj.InnerIntegrator=mdemat.common.ode.Exrk4Integrator();
            end
            value=obj.InnerIntegrator.applySubflow(struct('Rhs',rhs),value,time,stepSize);
        end
    end
end

function value=metricAction(metric,value)
if ~isempty(metric),value=metric*value;end
end

function validateOrthonormal(field)
r=field.Rank;tolerance=100*eps*max(field.Shape);
left=field.U'*metricAction(field.LeftMetric,field.U);
right=field.V'*metricAction(field.RightMetric,field.V);
if any(~isfinite(left),'all')||any(~isfinite(right),'all')|| ...
        norm(left-eye(r),'fro')>tolerance||norm(right-eye(r),'fro')>tolerance
    error('mdemat:lowrank:OrthonormalFactors', ...
        'K-S-L requires metric-orthonormal factors; canonicalize with compress first.');
end
end
