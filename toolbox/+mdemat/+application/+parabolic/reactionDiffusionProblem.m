function problem=reactionDiffusionProblem(coefficient,initial,options)
%REACTIONDIFFUSIONPROBLEM rho(x)*u_t-div(K(x)*grad u)+c(x)*u=s(x,t).
% INITIAL is a physical field callback or 1-by-nFields constant. Static
% callbacks take X; explicitly time-dependent data takes (t,X). K, rho, c
% and Robin alpha are fixed for a prepared solver lifetime. A mixed boundary
% uses explicit facet sets, with unspecified natural facets having zero flux.
% boundaryType="dirichlet" fills the exterior complement of N/R with D;
% boundaryType="mixed" preserves an explicitly empty D set. Periodic uses
% the existing translated mesh pairings, never a second mesh representation.
arguments
    coefficient
    initial
    options.density = 1
    options.reaction = 0
    options.source = 0
    options.sourceTime = []
    options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["dirichlet","mixed","periodic"])} = "dirichlet"
    options.dirichletFacets (1,:) double = []
    options.dirichlet = 0
    options.dirichletTime = []
    options.dirichletTimeDerivative = []
    options.neumannFacets (1,:) double = []
    options.neumann = 0
    options.neumannTime = []
    options.robinFacets (1,:) double = []
    options.robinCoefficient = 0
    options.robin = 0
    options.robinTime = []
end
coefficients={coefficient,options.density,options.reaction,options.robinCoefficient};
for k=1:numel(coefficients)
    value=coefficients{k};
    if isstruct(value)&&isscalar(value)&&all(isfield(value,{'Layout','ElementIds','Values'}))&&isequal(string(value.Layout),"cell")
        continue % Actual cell IDs/tensor shapes/positivity are checked with the chosen space.
    end
    if ~(isa(value,'function_handle')||isnumeric(value)&&~isempty(value)&&all(isfinite(value),'all'))
        error('mdemat:parabolic:InvalidProblem','Coefficients must be finite numeric data, callbacks or explicit cell records.');
    end
end
data={options.source,initial,options.dirichlet,options.neumann,options.robin};
for k=1:numel(data)
    value=data{k};
    if ~(isa(value,'function_handle')||isnumeric(value)&&~isempty(value)&&all(isfinite(value),'all'))
        error('mdemat:parabolic:InvalidProblem','Model data must be finite numeric values or explicit callbacks.');
    end
end
if isnumeric(initial)&&(size(initial,1)~=1||ndims(initial)>2)
    error('mdemat:parabolic:InitialLayout','Numeric model initial data is a 1-by-nFields physical constant; use a callback or the solver coefficient API for nonconstant data.');
end
times={options.sourceTime,options.dirichletTime,options.dirichletTimeDerivative,options.neumannTime,options.robinTime};
for k=1:numel(times)
    if ~isempty(times{k})&&~isa(times{k},'function_handle')
        error('mdemat:parabolic:TimeData','Time-dependent model fields use explicit (t,X) callbacks.');
    end
end
if options.boundaryType=="periodic"&&(~isempty(options.dirichletFacets)|| ...
        ~isempty(options.neumannFacets)||~isempty(options.robinFacets)|| ...
        ~isempty(options.dirichletTime)||~isempty(options.neumannTime)||~isempty(options.robinTime))
    error('mdemat:parabolic:BoundaryPartition','Periodic models have no external Dirichlet, Neumann or Robin facet data.');
end
problem=struct('Type',"mdemat.reactionDiffusionProblem",'Coefficient',coefficient,'Initial',initial, ...
    'Density',options.density,'Reaction',options.reaction,'Source',options.source, ...
    'SourceTime',options.sourceTime,'BoundaryType',options.boundaryType, ...
    'DirichletFacets',options.dirichletFacets,'Dirichlet',options.dirichlet, ...
    'DirichletTime',options.dirichletTime,'DirichletTimeDerivative',options.dirichletTimeDerivative, ...
    'NeumannFacets',options.neumannFacets,'Neumann',options.neumann,'NeumannTime',options.neumannTime, ...
    'RobinFacets',options.robinFacets,'RobinCoefficient',options.robinCoefficient, ...
    'Robin',options.robin,'RobinTime',options.robinTime);
end
