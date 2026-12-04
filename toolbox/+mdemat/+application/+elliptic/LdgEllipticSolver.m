classdef LdgEllipticSolver < mdemat.application.elliptic.PrimalPoissonSolver
    %LDGELLIPTICSOLVER Weighted LDG for a general scalar elliptic equation.
    %   -div(K grad u)+b.grad u+c*u=f. The custom assembly owns the weak
    %   gradient/tensor mass/trace stages; this owner controls linear solve,
    %   compatibility/gauges, accepted solution and reconstruction.
    properties (SetAccess=private)
        BoundaryType
        Assembly = []
    end
    properties (Access=private)
        ProvidedAssembly
        Penalty
        InteriorPenalty
        MaxBytes
        DirichletData = 0
    end
    methods
        function obj=LdgEllipticSolver(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.coefficient = 1
                options.reaction = 0
                options.drift = 0
                options.robinCoefficient = 1
                options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["mixed","dirichlet","periodic"])} = "mixed"
                options.penalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1
                options.interiorPenalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 256*1024^2
                options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
                options.linearSolver = []
                options.assembly = []
            end
            obj@mdemat.application.elliptic.PrimalPoissonSolver(space,"L2",coefficient=options.coefficient, ...
                reaction=options.reaction,drift=options.drift,robinCoefficient=options.robinCoefficient, ...
                quadratureDegree=options.quadratureDegree,tolerance=options.tolerance,linearSolver=options.linearSolver);
            if ~isempty(options.assembly)&&(~isa(options.assembly,'mdemat.custom.dg.LdgEllipticAssembly')|| ...
                    ~isscalar(options.assembly)||options.assembly.Space~=space)
                error('mdemat:elliptic:AssemblyBinding','An injected weighted LDG assembly must use this physical space.');
            end
            if ~isempty(options.assembly)&&(~isequaln(options.assembly.Coefficient,options.coefficient)|| ...
                    ~isequaln(options.assembly.Reaction,options.reaction)||~isequaln(options.assembly.Drift,options.drift)|| ...
                    ~isequaln(options.assembly.RobinCoefficient,options.robinCoefficient))
                error('mdemat:elliptic:AssemblyBinding','Injected assembly coefficients must match the declared physical model.');
            end
            obj.BoundaryType=options.boundaryType;obj.Penalty=options.penalty;
            obj.InteriorPenalty=options.interiorPenalty;obj.MaxBytes=options.maxBytes;
            obj.ProvidedAssembly=options.assembly;
        end
    end
    methods (Access=protected)
        function clearMethodCache(obj)
            if ~isempty(obj.Assembly),obj.Assembly.reset();end
        end
        function facets=defaultDirichletFacets(obj)
            if obj.BoundaryType=="periodic",facets=[];
            else,facets=find(obj.Space.Topology.Facets.IsBoundary).';end
        end
        function parameters=spatialParameters(obj)
            parameters=struct('BoundaryType',obj.BoundaryType,'Penalty',obj.Penalty,'InteriorPenalty',obj.InteriorPenalty);
            if ~isempty(obj.ProvidedAssembly),parameters.Assembly=obj.ProvidedAssembly.algorithmIdentity();end
        end
        function parameters=boundaryParameters(obj),parameters=obj.Boundary;end
        function matrix=assembleOperator(obj)
            assembly=obj.ProvidedAssembly;
            if isempty(assembly)
                assembly=obj.createAssembly();
            elseif ~isequal(assembly.DirichletFacets,obj.Boundary.Dirichlet)|| ...
                    ~isequal(assembly.NeumannFacets,obj.Boundary.Neumann)|| ...
                    ~isequal(assembly.RobinFacets,obj.Boundary.Robin)|| ...
                    (assembly.BoundaryType=="periodic")~=(obj.BoundaryType=="periodic")
                error('mdemat:elliptic:AssemblyBinding','Injected assembly boundary sets must match the actual solve.');
            end
            [matrix,~,~]=assembly.assembleSystem();obj.Assembly=assembly;
        end
        function assembly=createAssembly(obj)
            assembly=mdemat.custom.dg.LdgEllipticAssembly(obj.Space,coefficient=obj.Coefficient, ...
                reaction=obj.Reaction,drift=obj.Drift,robinCoefficient=obj.RobinCoefficient, ...
                boundaryType=obj.BoundaryType,dirichletFacets=obj.Boundary.Dirichlet, ...
                neumannFacets=obj.Boundary.Neumann,robinFacets=obj.Boundary.Robin, ...
                penalty=obj.Penalty,interiorPenalty=obj.InteriorPenalty, ...
                quadratureDegree=obj.QuadratureDegree,maxBytes=obj.MaxBytes);
        end
        function form=createReactionForm(obj,elements)
            % Nullspace classification must sample the actual LDG rule.
            form=mdemat.common.fem.MassForm(obj.Space,obj.Space,coefficient=obj.Reaction, ...
                elements=elements,quadratureDegree=obj.Assembly.QuadratureDegree);
        end
        function form=createRobinForm(obj)
            form=mdemat.common.fem.BoundaryMassForm(obj.Space,obj.Space,facets=obj.Boundary.Robin, ...
                coefficient=obj.RobinCoefficient,quadratureDegree=obj.Assembly.QuadratureDegree);
        end
        function b=assembleRightHandSide(obj,source,options)
            obj.DirichletData=options.dirichlet;
            b=obj.Assembly.assembleLoad(source,dirichlet=options.dirichlet, ...
                neumann=options.neumann,robin=options.robin);
        end
        function constraints=createConstraints(obj,~,~)
            % All LDG traces are weak; no strong Dirichlet elimination.
            constraints=mdemat.common.fem.internal.makeConstraints(obj.Space, ...
                sparse(0,obj.Space.NGlobalDofs),zeros(0,1));
        end
        function result=recoverSolution(obj,u,constraints)
            [q,flux]=obj.Assembly.recoverFlux(u,dirichlet=obj.DirichletData);
            result=struct('Space',obj.Space,'Coefficients',u,'U',u,'Constraints',constraints, ...
                'Q',q,'Flux',flux,'FluxConvention',"K*grad(u)");
        end
    end
end
