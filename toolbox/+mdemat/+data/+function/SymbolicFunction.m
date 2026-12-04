classdef SymbolicFunction < handle
    %SYMBOLICFUNCTION Trusted symbolic authoring definition, without a cache.
    %   This carrier is deliberately independent of numeric Function. Symbolic
    %   algorithms and trusted author files belong to common.symbolic.
    properties (SetAccess = protected)
        Variables
    end
    properties
        Expressions
    end
    properties (Dependent)
        NDims
        NCodims
        DefinitionIdentity
    end
    methods
        function obj=SymbolicFunction(variables)
            arguments
                variables {mustBeA(variables,'sym')}=sym.empty(0,1)
            end
            if ~isempty(variables) && (~isvector(variables) || ...
                    ~all(isSymType(variables,'variable'),'all') || numel(unique(variables))~=numel(variables))
                error('mdemat:symbolic:Variables','Use distinct symbolic input variables.');
            end
            obj.Variables=variables(:); obj.Expressions=sym.empty(0,1);
        end
        function set.Expressions(obj,expressions)
            if ~isa(expressions,'sym') || (~isempty(expressions) && ~isvector(expressions)) || ...
                    ~all(ismember(symvar(expressions),obj.Variables))
                error('mdemat:symbolic:Expressions','Use a symbolic vector containing only declared variables.');
            end
            obj.Expressions=expressions(:);
        end
        function n=get.NDims(obj), n=numel(obj.Variables); end
        function n=get.NCodims(obj), n=numel(obj.Expressions); end
        function identity=get.DefinitionIdentity(obj)
            identity=struct('OwnerClass',class(obj),'VariableNames',{arrayfun(@char,obj.Variables,UniformOutput=false)}, ...
                'ExpressionText',{arrayfun(@char,obj.Expressions,UniformOutput=false)});
        end
    end
end
