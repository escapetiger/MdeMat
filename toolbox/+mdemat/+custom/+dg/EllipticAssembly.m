classdef EllipticAssembly < handle
    %ELLIPTICASSEMBLY Compose an actual LDG pair into a diffusion generator.
    %   G=sum_r(D12_r*D21_r+J_r). The sign is opposite to the positive
    %   elliptic stiffness. D21 uses the pair's explicit DifferentialForm;
    %   the default is cellwise A*grad(u), including coefficient jumps.
    %   The pair remains an actual object, so specialized penalty/local stages
    %   are used by both matrix and boundary-load assembly.
    properties (SetAccess=private)
        Pair
        Cache = struct()
    end
    properties (Dependent,SetAccess=private)
        Space
        BcType
        PenaltyType
        FluxDirection
        DifferentialForm
    end
    properties (Access=private)
        Running (1,1) logical = false
    end
    methods
        function obj=EllipticAssembly(space,bcType,penaltyType,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                bcType {mustBeMember(bcType,{'periodic','dirichlet'})}
                penaltyType {mustBePenaltyType(penaltyType)}
                options.pair = []
                options.differentialForm (1,1) string {mustBeMember(options.differentialForm,["conservative","advective"])} = "advective"
            end
            pair=options.pair;
            if isempty(pair)
                pair=mdemat.custom.dg.AdjointAssembly(space,bcType,penaltyType,differentialForm=options.differentialForm);
            elseif ~isscalar(pair)||~isa(pair,'mdemat.custom.dg.AdjointAssembly')|| ...
                    pair.Space~=space||~strcmp(pair.BcType,bcType)||~isequal(pair.PenaltyType,penaltyType)
                error('mdemat:dg:PairBinding','The actual pair must match this space, boundary and penalty.');
            end
            obj.Pair=pair;
        end
        function value=get.Space(obj),value=obj.Pair.Space;end
        function value=get.BcType(obj),value=obj.Pair.BcType;end
        function value=get.PenaltyType(obj),value=obj.Pair.PenaltyType;end
        function value=get.FluxDirection(obj),value=obj.Pair.FluxDirection;end
        function value=get.DifferentialForm(obj),value=obj.Pair.DifferentialForm;end
        function obj=setBcType(obj,value)
            obj.assertIdle();obj.Pair.setBcType(value);obj.Cache=struct();
        end
        function obj=setPenaltyType(obj,value)
            obj.assertIdle();obj.Pair.setPenaltyType(value);obj.Cache=struct();
        end
        function obj=reset(obj)
            obj.assertIdle();obj.Cache=struct();
        end
        function [A,b]=forceCompletion(obj,A,b)
            % ell.'*u=0 is a physical integral, not a Hermitian inner product.
            c=mdemat.common.fem.projectField(obj.Space,1);ell=obj.Space.integrationWeights();
            A=[A,c;ell.',0];b=[b;zeros(1,size(b,2))];
        end
    end
    methods (Sealed)
        function matrix=assembleMatrix(obj,field)
            guard=obj.assemblyScope(); %#ok<NASGU>
            identity=obj.pairIdentity();
            pair=obj.assembleOperatorPair(field);
            matrix=obj.condensePair(pair);
            obj.validatePairIdentity(identity);
            if ~isnumeric(matrix)||~isequal(size(matrix),[obj.Space.NGlobalDofs,obj.Space.NGlobalDofs])||any(~isfinite(nonzeros(matrix)))
                error('mdemat:dg:InvalidDiffusion','The actual condensation stage returned an invalid matrix.');
            end
            cache=struct();if strcmp(obj.BcType,'dirichlet'),cache.G12=pair{1,2};end
            obj.Cache=cache;
        end
        function values=assembleVector(obj,field,func,options)
            arguments
                obj
                field {mustBeNumeric}
                func (1,1) function_handle
                options.mode = ''
                options.args cell = {}
            end
            guard=obj.assemblyScope(); %#ok<NASGU>
            identity=obj.pairIdentity();
            if string(options.mode)=="face_full"
                error('mdemat:dg:BoundaryMode','Diffusion combines directional loads; use face or an empty mode.');
            end
            if strcmp(obj.BcType,'periodic'),values=sparse(obj.Space.NGlobalDofs,1);return;end
            pair=obj.assembleOperatorPair(field);
            traces=obj.assembleBoundaryPair(field,func,options.mode,options.args);
            values=obj.condenseBoundaryPair(pair,traces);
            obj.validatePairIdentity(identity);
            if ~isfloat(values)||size(values,1)~=obj.Space.NGlobalDofs||any(~isfinite(values),'all')
                error('mdemat:dg:InvalidDiffusion','The actual boundary condensation returned invalid coefficients.');
            end
        end
    end
    methods (Access=protected)
        function value=assembleOperatorPair(obj,field)
            value=obj.Pair.assemblePair(field);
        end
        function value=assembleBoundaryPair(obj,field,func,mode,args)
            value=obj.Pair.assembleBoundaryPair(field,func,mode=mode,args=args);
        end
        function matrix=condensePair(obj,pair)
            matrix=sparse(obj.Space.NGlobalDofs,obj.Space.NGlobalDofs);
            for r=1:obj.Space.NDims,matrix=matrix+pair{1,2}{r}*pair{2,1}{r}+pair{1,1}{r};end
        end
        function values=condenseBoundaryPair(obj,pair,traces)
            % Keep the native trace storage (sparse compiled, full recipe).
            values=traces{2,1}{1}.*0;
            for r=1:obj.Space.NDims,values=values+pair{1,2}{r}*traces{2,1}{r}+traces{1,1}{r};end
        end
    end
    methods (Access=private)
        function value=pairIdentity(obj)
            value=struct('Boundary',obj.BcType,'Penalty',{obj.PenaltyType}, ...
                'Form',obj.DifferentialForm);
        end
        function validatePairIdentity(obj,expected)
            if ~isequaln(obj.pairIdentity(),expected)
                obj.Cache=struct();
                error('mdemat:dg:PairBindingChanged', ...
                    'The borrowed pair configuration changed during diffusion assembly.');
            end
        end
        function guard=assemblyScope(obj)
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endAssembly());
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:dg:AssemblyRunning','An active diffusion assembly cannot be reconfigured or reentered.');end
        end
        function endAssembly(obj),obj.Running=false;end
    end
end
