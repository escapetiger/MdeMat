classdef EulerRetractionIntegrator < mdemat.common.lowrank.LowRankIntegrator
    %EULERRETRACTIONINTEGRATOR Factor-valued Euler step, SVD truncation and moment correction.
    %   Form F+h*G in factor form, truncate once, and optionally correct the
    %   scalar functional ell'*F*r in the retained spaces. Compression and
    %   correction bounds are not estimates of temporal or global error.
    properties (SetAccess=private)
        RelativeTolerance (1,1) double
        AbsoluteTolerance (1,1) double
        MaxRank (1,1) double
        LeftMoment
        RightMoment
        PreserveMoment (1,1) logical
        StoreHistory (1,1) logical
    end
    methods
        function obj=EulerRetractionIntegrator(options)
            arguments
                options.relativeTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-8
                options.absoluteTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
                options.maxRank (1,1) double {mustBeReal,mustBePositive} = Inf
                options.leftMoment (:,1) double {mustBeFinite} = []
                options.rightMoment (:,1) double {mustBeFinite} = []
                options.preserveMoment (1,1) logical = false
                options.storeHistory (1,1) logical = true
            end
            obj@mdemat.common.lowrank.LowRankIntegrator("adaptive");
            if ~(options.maxRank==Inf||isfinite(options.maxRank)&&options.maxRank==fix(options.maxRank))
                error('mdemat:lowrank:RankLimit','maxRank must be a positive integer or Inf.');
            end
            obj.RelativeTolerance=options.relativeTolerance;
            obj.AbsoluteTolerance=options.absoluteTolerance;obj.MaxRank=options.maxRank;
            obj.LeftMoment=options.leftMoment;obj.RightMoment=options.rightMoment;
            obj.PreserveMoment=options.preserveMoment;obj.StoreHistory=options.storeHistory;
        end
    end
    methods (Access=protected)
        function validateField(obj,field)
            validateField@mdemat.common.lowrank.LowRankIntegrator(obj,field);
            has=~isempty(obj.LeftMoment)||~isempty(obj.RightMoment);
            if has&&(numel(obj.LeftMoment)~=field.Shape(1)||numel(obj.RightMoment)~=field.Shape(2))
                error('mdemat:lowrank:MomentShape','Supply both scalar functional vectors on their axes.');
            end
            if obj.PreserveMoment&&~has
                error('mdemat:lowrank:MomentRequired','Moment preservation requires explicit dual vectors.');
            end
        end
        function [left,right]=momentVectors(obj)
            left=obj.LeftMoment;right=obj.RightMoment;
        end
        function value=modelSignature(obj,field)
            value=modelSignature@mdemat.common.lowrank.LowRankIntegrator(obj,field);
            value.LeftMoment=obj.LeftMoment;value.RightMoment=obj.RightMoment;
        end
        function value=configurationIdentity(obj,field)
            value=struct('Name','rank-adaptive-Euler','RelativeTolerance',obj.RelativeTolerance, ...
                'AbsoluteTolerance',obj.AbsoluteTolerance,'MaxRank',obj.rankLimit(field), ...
                'PreserveMoment',obj.PreserveMoment);
        end
        function value=rankLimit(obj,field)
            value=obj.MaxRank;if value==Inf,value=min(field.Shape);end
        end
        function [field,report]=computeStep(obj,field,rhs,time,stepSize)
            derivative=obj.evaluateRhs(rhs,time,field);
            [U,S,V]=obj.eulerCandidate(field,derivative,stepSize);
            [target,targetTolerance]=scalarMoment(U,S,V,obj.LeftMoment,obj.RightMoment);
            [field,compression]=obj.truncateCandidate(field,U,S,V);
            change=0;
            if obj.PreserveMoment
                [field,change]=obj.correctMoment(field,target,targetTolerance);
            end
            [actual,actualTolerance]=scalarMoment(field.U,field.S,field.V,obj.LeftMoment,obj.RightMoment);
            tolerance=max(targetTolerance,actualTolerance);defect=target-actual;
            met=isfinite(tolerance)&abs(defect)<=tolerance;
            if obj.PreserveMoment&&~met
                error('mdemat:lowrank:MomentCorrectionFailed', ...
                    'The corrected scalar moment does not satisfy its floating contraction tolerance.');
            end
            report=struct('CompressionDiscardedNorm',compression.DiscardedNorm, ...
                'MomentCorrectionNorm',change,'RepresentationChangeBound',compression.DiscardedNorm+change, ...
                'CompressionToleranceMet',compression.ToleranceMet,'RankLimitReached',compression.RankLimitReached, ...
                'ScalarMoment',actual,'TargetScalarMoment',target,'MomentDefect',defect, ...
                'MomentTolerance',tolerance,'MomentToleranceMet',met,'TimeErrorEstimated',false,'Rank',field.Rank);
        end
        function [U,S,V]=eulerCandidate(~,field,derivative,stepSize)
            U=[field.U,derivative.U];S=blkdiag(field.S,stepSize*derivative.S);V=[field.V,derivative.V];
        end
        function [field,report]=truncateCandidate(obj,previous,U,S,V)
            [field,report]=mdemat.common.lowrank.compress(U,S,V, ...
                LeftMetric=previous.LeftMetric,RightMetric=previous.RightMetric,Axes=previous.Axes, ...
                RelativeTolerance=obj.RelativeTolerance,AbsoluteTolerance=obj.AbsoluteTolerance, ...
                MaxRank=obj.rankLimit(previous));
        end
        function [field,change]=correctMoment(obj,field,target,tolerance)
            [field,change]=correctScalarMoment(field,target,tolerance,obj.LeftMoment,obj.RightMoment);
        end
        function s=initialDiagnostics(obj,field,time)
            [moment,tolerance]=scalarMoment(field.U,field.S,field.V,obj.LeftMoment,obj.RightMoment);
            s=struct('InitialTime',time,'Times',time,'Ranks',field.Rank,'RepresentationChangeBounds',0, ...
                'CompressionDiscardedNorms',0,'MomentCorrectionNorms',0, ...
                'CompressionToleranceMet',true,'RankLimitReached',false,'ScalarMoments',moment, ...
                'TargetScalarMoments',moment,'MomentDefects',zeros(size(moment)), ...
                'MomentTolerances',tolerance,'MomentToleranceMet',isfinite(tolerance), ...
                'AllCompressionTolerancesMet',true,'AnyRankLimitReached',false, ...
                'AllMomentTolerancesMet',all(isfinite(tolerance),'all'));
        end
        function s=appendDiagnostics(obj,field,time,info)
            s=obj.diagnosticValues();
            index=1;if obj.StoreHistory,index=numel(s.Times)+1;end
            s.Times(index)=time;s.Ranks(index)=field.Rank;
            for pair={'RepresentationChangeBounds','RepresentationChangeBound'; ...
                    'CompressionDiscardedNorms','CompressionDiscardedNorm'; ...
                    'MomentCorrectionNorms','MomentCorrectionNorm'; ...
                    'CompressionToleranceMet','CompressionToleranceMet'; ...
                    'RankLimitReached','RankLimitReached'}.'
                s.(pair{1})(index)=info.(pair{2});
            end
            s.AllCompressionTolerancesMet=s.AllCompressionTolerancesMet&&info.CompressionToleranceMet;
            s.AnyRankLimitReached=s.AnyRankLimitReached||info.RankLimitReached;
            if ~isempty(obj.LeftMoment)
                for pair={'ScalarMoments','ScalarMoment';'TargetScalarMoments','TargetScalarMoment'; ...
                        'MomentDefects','MomentDefect';'MomentTolerances','MomentTolerance'; ...
                        'MomentToleranceMet','MomentToleranceMet'}.'
                    s.(pair{1})(index)=info.(pair{2});
                end
                s.AllMomentTolerancesMet=s.AllMomentTolerancesMet&&info.MomentToleranceMet;
            end
        end
        function report=summary(obj,execution)
            report=obj.diagnosticValues();report.Method='rank-adaptive-Euler';report.Order=1;
            report.StoredEntries=obj.State.StoredEntries;report.Steps=execution.AcceptedSteps;
            report.Time=obj.Time;report.Completed=strcmp(execution.Status,'COMPLETED');
            report.StoredHistory=obj.StoreHistory;report.TimeErrorEstimated=false;
            report.MomentToleranceScope='Scale-aware computed contraction roundoff estimate; not an interval certificate.';
            report.ErrorScope='Per-step computed SVD-tail plus correction norm; excludes floating roundoff, temporal and global error.';
            report.Execution=execution;report.ReportScope='current execution segment';
            report.Resumed=execution.Resumed;
            report.AlgorithmIdentity=obj.methodSignature(obj.State);
        end
    end
end

function [F,change] = correctScalarMoment(F,target,targetTolerance,left,right)
% Compression supplies weighted-orthonormal U,V. The minimum Frobenius
% core correction is delta*p*q'/(||p||^2||q||^2), p=U'*ell,q=V'*r.
[current,currentTolerance]=scalarMoment(F.U,F.S,F.V,left,right);
delta=target-current;
tolerance=max(targetTolerance,currentTolerance);
if ~isfinite(tolerance) || ~isfinite(delta)
    error('mdemat:lowrank:MomentRange','A finite moment correction tolerance and difference are required.');
end
% A roundoff estimate is an acceptance guard, not a per-step drift budget.
% Correct every feasible nonzero defect; repeatedly skipping small feasible
% defects would accumulate a physical moment loss over accepted steps.
if delta==0, change=0; return; end
[p,mp,ep]=unitVector(F.U'*left);
[q,mq,eq]=unitVector(F.V'*right);
if mp==0 || mq==0
    % An unresolved zero functional cannot be repaired in these spaces.
    % Keep the roundoff guard here to avoid manufacturing a lost-subspace
    % error from a contraction cancellation already below its resolution.
    if abs(delta)<=tolerance, change=0; return; end
    error('mdemat:ode:MassSubspaceLost','Retained factor spaces cannot preserve the requested scalar moment.');
end
% Divide by the two positive norms together, with binary exponent scaling.
% Sequential delta/np/nq can underflow before a compensating small nq.
magnitude=divideByNorms(delta,mp*mq,ep+eq);
correction=magnitude*p*q';
if any(~isfinite(correction),'all')
    error('mdemat:lowrank:MomentRange','Moment correction exceeds the representable range.');
end
F=F.withFactors(F.U,F.S+correction,F.V);
change=norm(correction,'fro');
end

function [unit,mantissa,exponent]=unitVector(vector)
scale=max(max(abs(real(vector)),abs(imag(vector))));
if isempty(scale) || scale==0
    unit=vector; mantissa=0; exponent=0; return;
end
scaled=vector/scale; normScaled=norm(scaled);
unit=scaled/normScaled;
[a,ea]=log2(scale); [b,eb]=log2(normScaled);
mantissa=a*b; exponent=ea+eb;
end

function value=divideByNorms(delta,mantissa,exponent)
value=0;
if real(delta)~=0
    [a,e]=log2(abs(real(delta)));
    value=sign(real(delta))*pow2(a/mantissa,e-exponent);
end
if imag(delta)~=0
    [a,e]=log2(abs(imag(delta)));
    value=complex(value,sign(imag(delta))*pow2(a/mantissa,e-exponent));
end
end
