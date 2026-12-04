classdef LagrangeBasis < mdemat.data.function.SymbolicFunction
    % LAGRANGEBASIS Lagrange interpolation basis functions.
    %
    %   LagrangeBasis generates Lagrange interpolation basis functions for
    %   given interpolation nodes. Each basis function is a polynomial that
    %   equals 1 at one node and 0 at all other nodes.
    %
    % See also:
    %   mdemat.data.function.SymbolicFunction, mdemat.common.symbolic.LegendreBasis

    properties (SetAccess = protected)
        Nodes % Interpolation nodes
    end

    methods
        function obj = LagrangeBasis(variables, nodes, options)
            % LAGRANGEBASIS Construct Lagrange basis functions.
            %
            %   obj = LagrangeBasis(variables, nodes) creates Lagrange
            %   basis functions using the specified @a variables and
            %   interpolation @a nodes.
            %   maxModes bounds the number of generated polynomials before
            %   any pairwise symbolic construction (default 513).

            arguments   
                variables {mustBeA(variables, 'sym')}
                nodes {mustBeA(nodes, 'sym'), mustBeNonempty}
                options.maxModes (1,1) double {mustBeFinite,mustBePositive,mustBeInteger} = 513
            end

            assert(isscalar(variables), 'mdemat:symbolic:Variables', 'This basis requires exactly one symbolic variable.');
            assert(numel(nodes)<=options.maxModes,'mdemat:symbolic:GenerationBudget', ...
                'Lagrange generation exceeds maxModes; raise the explicit budget if intended.');
            obj = obj@mdemat.data.function.SymbolicFunction(variables);
            assert(isempty(symvar(nodes)), 'mdemat:symbolic:Nodes', 'Interpolation nodes must be symbolic constants.');
            assert(isvector(nodes) && all(isfinite(double(nodes)), 'all') && ...
                isreal(double(nodes)) && numel(unique(nodes)) == numel(nodes), ...
                'mdemat:symbolic:Nodes', 'Use distinct finite real constant interpolation nodes.');
            obj.Nodes = nodes(:).';
            % A derived constructor generates after its own parameters exist.
            if strcmp(class(obj),'mdemat.common.symbolic.LagrangeBasis')
                obj.computeExpressions();
            end
        end
    end

    methods (Access = protected)
        function computeExpressions(obj)
            % COMPUTEEXPRESSIONS Compute Lagrange basis function expressions.

            z = obj.Nodes;
            n = length(obj.Nodes);
            expressions = sym(zeros(n,1));

            x = obj.Variables(1);
            for i = 1:n
                p = sym(1);
                for j = 1:n
                    if i ~= j
                        p = p * (x - z(j)) / (z(i) - z(j));
                    end
                end
                expressions(i) = horner(simplify(p));
            end
            % The data setter validates the complete symbolic vector once.
            obj.Expressions = expressions;
        end
    end
end
