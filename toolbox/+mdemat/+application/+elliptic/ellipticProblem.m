function problem=ellipticProblem(force,options)
%ELLIPTICPROBLEM Describe -div(K grad u)+b.grad u+c*u=f.
%   Boundary data are u=gD, n.K.grad(u)=gN, or n.K.grad(u)+alpha*u=gR.
%   BoundaryType="dirichlet" uses all exterior facets unless a nonempty
%   subset is provided. "mixed" allows empty Dirichlet sets; unspecified
%   natural facets have homogeneous flux. "periodic" requires paired mesh
%   facets. This numerical model contains no plotting, files or mesh factory.
arguments
    force = 0
    options.coefficient = 1
    options.reaction = 0
    options.drift = 0
    options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["dirichlet","mixed","periodic"])} = "dirichlet"
    options.dirichletFacets (1,:) double = []
    options.dirichlet = 0
    options.neumannFacets (1,:) double = []
    options.neumann = 0
    options.robinFacets (1,:) double = []
    options.robin = 0
    options.robinCoefficient = 1
    options.meanValue {mustBeNumeric,mustBeFinite} = 0
end
fields={force,options.dirichlet,options.neumann,options.robin};
for k=1:numel(fields)
    value=fields{k};
    if ~(isa(value,'function_handle')&&isscalar(value)||isnumeric(value)&& ...
            ismatrix(value)&&size(value,1)==1&&~isempty(value)&&all(isfinite(value),'all'))
        error('mdemat:elliptic:ProblemField','Scalar PDE data must be finite 1-by-nFields constants or physical callbacks.');
    end
end
if options.boundaryType=="periodic"&&(~isempty(options.dirichletFacets)|| ...
        ~isempty(options.neumannFacets)||~isempty(options.robinFacets))
    error('mdemat:elliptic:BoundaryPartition','Periodic problems have no exterior boundary sets.');
end
problem=struct('Type',"mdemat.ellipticProblem",'Force',force,'Coefficient',options.coefficient, ...
    'Reaction',options.reaction,'Drift',options.drift,'BoundaryType',options.boundaryType, ...
    'DirichletFacets',options.dirichletFacets,'Dirichlet',options.dirichlet, ...
    'NeumannFacets',options.neumannFacets,'Neumann',options.neumann, ...
    'RobinFacets',options.robinFacets,'Robin',options.robin, ...
    'RobinCoefficient',options.robinCoefficient,'MeanValue',options.meanValue);
end
